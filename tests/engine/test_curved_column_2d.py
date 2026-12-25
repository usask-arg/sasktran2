"""Engine tests for CurvedColumn on Geometry2D (local columns) and for its
ladder correction (Config.curved_column_ladder_orders).

See docs/specs/2026-12-09-curved-column-2d-ladder-design.md.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest
import sasktran2 as sk
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools" / "curved_column"))

import scenes

NMOM = 16
# streams with delta-M: the moments from DELTA_M_STREAMS on are truncated
DELTA_M_STREAMS = 8
HORIZONTAL = np.arange(-0.35, 0.35 + 1e-9, np.radians(0.5))
TANGENTS = (10e3, 20e3, 30e3, 40e3)


def _optics(h, front=0.8, width=0.05, g=0.7, ssa_aerosol=0.95):
    """Rayleigh plus a Henyey-Greenstein aerosol (a layer at 20 km and a
    boundary layer) whose amount changes by 1 +- front across h = 0:
    extinction, ssa and moments [horizontal, altitude(, moment)]."""
    rayleigh = scenes.rayleigh_optics([450.0])[0]
    alt = scenes.ALT
    beta_rayleigh = np.zeros((len(alt), NMOM))
    beta_rayleigh[:, :3] = rayleigh["beta"]
    layer = 1e-6 * np.exp(-0.5 * ((alt - 20e3) / 3e3) ** 2) + 5e-6 * np.exp(
        -alt / 1.5e3
    )
    k_aerosol = (1.0 + front * np.tanh(h / width))[:, None] * layer[None, :]
    k = rayleigh["k"][None, :] + k_aerosol
    sca_rayleigh = (rayleigh["k"] * rayleigh["ssa"])[None, :]
    sca_aerosol = k_aerosol * ssa_aerosol
    order = np.arange(NMOM)
    beta = (
        sca_rayleigh[..., None] * beta_rayleigh[None]
        + sca_aerosol[..., None] * ((2 * order + 1) * g**order)
    ) / (sca_rayleigh + sca_aerosol)[..., None]
    return k, (sca_rayleigh + sca_aerosol) / k, beta


def _config(
    source="cc",
    num_columns=15,
    ladder=0,
    num_stokes=1,
    num_threads=2,
    delta_m=False,
    forcing_order=0,
):
    config = sk.Config()
    config.num_stokes = num_stokes
    config.num_threads = num_threads
    config.num_streams = DELTA_M_STREAMS if delta_m else NMOM
    config.num_singlescatter_moments = NMOM
    config.single_scatter_source = sk.SingleScatterSource.Exact
    config.delta_m_scaling = delta_m
    if source == "cc":
        config.multiple_scatter_source = sk.MultipleScatterSource.CurvedColumn
        config.curved_column_ladder_orders = ladder
        config.curved_column_forcing_order = forcing_order
    else:
        config.multiple_scatter_source = sk.MultipleScatterSource.NoSource
    config.num_sza = num_columns
    return config


def _limb(cos_sza, saa, look_azimuth):
    """Limb rays whose look direction has azimuth look_azimuth in the model
    frame (0: along the plane, towards increasing horizontal angle)."""
    return [
        sk.TangentAltitudeSolar(t, saa - look_azimuth, 200000.0, cos_sza)
        for t in TANGENTS
    ]


def _run(geometry, config, rays, k, ssa, beta, derivatives=False):
    viewing = sk.ViewingGeometry()
    for ray in rays:
        viewing.add_ray(ray)
    atmosphere = sk.Atmosphere(
        geometry, config, numwavel=1, calculate_derivatives=derivatives
    )
    atmosphere.storage.total_extinction[:, 0] = k.ravel()
    atmosphere.storage.ssa[:, 0] = ssa.ravel()
    atmosphere.leg_coeff.a1[:, :, 0] = 0.0
    atmosphere.leg_coeff.a1[:NMOM, :, 0] = beta.reshape(-1, NMOM).T
    atmosphere.surface.albedo[:] = 0.3
    radiance = sk.Engine(config, geometry, viewing).calculate_radiance(atmosphere)
    return radiance["radiance"].to_numpy()[0, :, 0]


def _radiance_2d(cos_sza, saa, rays, front=0.8, derivatives=False, **config):
    geometry = sk.Geometry2D(cos_sza, saa, scenes.RG, scenes.ALT, HORIZONTAL)
    # rows of the atmosphere: altitude fastest within each horizontal angle
    k, ssa, beta = _optics(HORIZONTAL, front=front)
    return _run(geometry, _config(**config), rays, k, ssa, beta, derivatives)


def _radiance_1d(cos_sza, saa, rays, **config):
    geometry = sk.Geometry1D(
        cos_sza,
        saa,
        scenes.RG,
        scenes.ALT,
        sk.InterpolationMethod.LinearInterpolation,
        sk.GeometryType.Spherical,
    )
    k, ssa, beta = _optics(np.zeros(1))
    return _run(geometry, _config(**config), rays, k[0], ssa[0], beta[0])


@pytest.mark.parametrize("look_azimuth", [0.0, np.pi])
def test_uniform_atmosphere_matches_geometry1d(look_azimuth):
    # Gate T1: without a horizontal gradient the local columns are the 1D
    # columns, interpolated in horizontal angle instead of cos(SZA).  The
    # remaining difference (< 0.15 % of the multiple scatter) is the 2D ray
    # tracing of the lines of sight and the sun.
    rays = [
        *_limb(0.6, 0.0, look_azimuth),
        sk.GroundViewingSolar(0.6, 0.3, 0.8, 200000.0),
    ]
    single_2d = _radiance_2d(0.6, 0.0, rays, front=0.0, source="none")
    single_1d = _radiance_1d(0.6, 0.0, rays, source="none")
    two_d = _radiance_2d(0.6, 0.0, rays, front=0.0)
    one_d = _radiance_1d(0.6, 0.0, rays)
    np.testing.assert_allclose(two_d, one_d, rtol=1e-3)
    np.testing.assert_allclose(two_d - single_2d, one_d - single_1d, rtol=2e-3)


def test_front_changes_the_limb_on_its_own_side():
    # More aerosol at increasing horizontal angle: the source at the 10 km
    # tangent point sees the aerosol, so the front (equal amounts at the
    # tangent point) changes the multiple scatter by about a percent, by
    # opposite amounts looking along and against the gradient.
    effect = []
    for look_azimuth in (0.0, np.pi):
        rays = _limb(0.6, 0.0, look_azimuth)[:1]
        single = _radiance_2d(0.6, 0.0, rays, source="none")
        front = _radiance_2d(0.6, 0.0, rays) - single
        single = _radiance_2d(0.6, 0.0, rays, front=0.0, source="none")
        uniform = _radiance_2d(0.6, 0.0, rays, front=0.0) - single
        effect.append(front[0] / uniform[0] - 1.0)
    assert 0.005 < abs(effect[0]) < 0.05
    assert 0.005 < abs(effect[1]) < 0.05
    assert np.sign(effect[0]) != np.sign(effect[1])


def test_ladder_orders_round_trip_through_config():
    config = sk.Config()
    assert config.curved_column_ladder_orders == 0
    config.curved_column_ladder_orders = 2
    assert config.curved_column_ladder_orders == 2


def test_ladder_vanishes_in_the_plane_parallel_limit():
    # With the planet radius 1e9 m the streaming operator B is ~0 and column
    # forcing is exact-angle forcing: the ladder must change nothing.
    optics = scenes.add_aerosol(scenes.rayleigh_optics([450.0, 750.0]))
    c0 = np.cos(np.radians(80.0))
    rays = [
        sk.GroundViewingSolar(c0, np.radians(30.0), 0.7, 200000.0),
        sk.GroundViewingSolar(c0, np.radians(120.0), 0.4, 200000.0),
    ]
    kwargs = {"earth_radius_m": 1e9, "num_threads": 2}
    single, _ = scenes.run_engine(optics, c0, rays, "none", **kwargs)
    plain, _ = scenes.run_engine(optics, c0, rays, "cc", **kwargs)
    ladder, _ = scenes.run_engine(optics, c0, rays, "cc", ladder_orders=2, **kwargs)
    np.testing.assert_allclose(ladder - single, plain - single, rtol=1e-4)


@pytest.mark.parametrize("saa_deg", [0.0, 45.0, 90.0])
def test_ladder_in_geometry2d_matches_geometry1d(saa_deg):
    # Gate T5: in a horizontally uniform atmosphere the 2D correction, from
    # the neighbouring columns along the plane and the sub-columns off it,
    # with sine modes when the sun is out of the plane, must add up to the 1D
    # correction in solar zenith angle.  Measured: < 0.01 % of the multiple
    # scatter.
    saa = np.radians(saa_deg)
    rays = _limb(0.2, saa, 0.0)
    single_2d = _radiance_2d(0.2, saa, rays, front=0.0, source="none")
    single_1d = _radiance_1d(0.2, saa, rays, source="none")

    def ratio(run, single):
        with_ladder = run(0.2, saa, rays, ladder=2) - single
        return with_ladder / (run(0.2, saa, rays) - single)

    ratio_2d = ratio(lambda *a, **kw: _radiance_2d(*a, front=0.0, **kw), single_2d)
    ratio_1d = ratio(_radiance_1d, single_1d)
    # the correction is up to ~1 % of the multiple scatter here
    assert np.max(np.abs(ratio_1d - 1.0)) > 1e-3
    np.testing.assert_allclose(ratio_2d, ratio_1d, atol=2e-4)


def test_ladder_rejects_derivatives():
    optics = scenes.rayleigh_optics([450.0])
    config = _config(ladder=1)
    geometry = scenes.geometry(0.5, sk.GeometryType.Spherical)
    viewing = sk.ViewingGeometry()
    viewing.add_ray(sk.GroundViewingSolar(0.5, 0.0, 0.8, 200000.0))
    atmosphere = sk.Atmosphere(geometry, config, numwavel=1, calculate_derivatives=True)
    atmosphere.storage.total_extinction[:, 0] = optics[0]["k"]
    atmosphere.storage.ssa[:, 0] = optics[0]["ssa"]
    atmosphere.leg_coeff.a1[:3, :, 0] = optics[0]["beta"].T
    engine = sk.Engine(config, geometry, viewing)
    with pytest.raises(NotImplementedError, match="radiance only"):
        engine.calculate_radiance(atmosphere)
    with pytest.raises(NotImplementedError, match="linearization"):
        engine.linearize(atmosphere)


def test_ladder_rejects_polarisation():
    geometry = scenes.geometry(0.5, sk.GeometryType.Spherical)
    viewing = sk.ViewingGeometry()
    viewing.add_ray(sk.GroundViewingSolar(0.5, 0.0, 0.8, 200000.0))
    config = _config(ladder=1, num_stokes=3)
    with pytest.raises(RuntimeError, match="Failed to create Engine"):
        sk.Engine(config, geometry, viewing)


# OrbitalPlaneEngine: every time group is a Geometry2D engine of its own.
ORBIT_TRACK = np.arange(-0.8, 0.8 + 1e-9, np.radians(0.5))
ORBIT_START = np.datetime64("2026-01-01T00:00:00", "ns")
OBSERVER_ALTITUDE = 700e3


def test_shifted_forcing_requires_geometry1d():
    # at construction, not at the first calculation
    geometry = sk.Geometry2D(0.5, 0.0, scenes.RG, scenes.ALT, HORIZONTAL)
    viewing = sk.ViewingGeometry()
    for ray in _limb(0.5, 0.0, 0.0):
        viewing.add_ray(ray)
    with pytest.raises(NotImplementedError, match="curved_column_forcing_order"):
        sk.Engine(_config(forcing_order=4), geometry, viewing)
    with pytest.raises(NotImplementedError, match="curved_column_forcing_order"):
        _orbital_engine(np.array([0.0, 0.0, 1.0]), (0.0,), forcing_order=4)


def _orbital_engine(sun, slices, backward=False, **config):
    """Limb views from 700 km of tangent points at track angles ``slices``
    (one 60 s time group each), along the track (towards increasing angle,
    or back).  The track is the x-z plane."""
    directions = np.column_stack(
        (np.sin(ORBIT_TRACK), np.zeros_like(ORBIT_TRACK), np.cos(ORBIT_TRACK))
    )
    geometry = sk.OrbitalPlaneGeometry(scenes.RG, scenes.ALT, scenes.RG * directions)
    times, observers, tangent_points, vertical_slice = [], [], [], []
    for index, angle in enumerate(slices):
        up = np.array([np.sin(angle), 0.0, np.cos(angle)])
        forward = np.array([np.cos(angle), 0.0, -np.sin(angle)])
        if backward:
            forward = -forward
        for tangent in TANGENTS:
            distance = np.sqrt(
                (scenes.RG + OBSERVER_ALTITUDE) ** 2 - (scenes.RG + tangent) ** 2
            )
            tangent_points.append((scenes.RG + tangent) * up)
            observers.append(tangent_points[-1] - distance * forward)
            times.append(ORBIT_START + np.timedelta64(60 * index, "s"))
            vertical_slice.append(index)
    viewing = sk.OrbitalPlaneViewingGeometry.from_tangent_locations(
        np.array(times),
        np.array(observers),
        np.array(tangent_points),
        vertical_slice=np.array(vertical_slice),
    )
    config = _config(**config)
    engine = sk.OrbitalPlaneEngine(
        config,
        geometry,
        viewing,
        time_group_duration_s=30,
        sun_vectors_ecef=np.tile(sun, (len(slices), 1)),
    )
    return engine, geometry, config


def _orbital_atmosphere(geometry, config, front=0.0, derivatives=False):
    k, ssa, beta = _optics(ORBIT_TRACK, front=front)
    atmosphere = sk.Atmosphere(
        geometry,
        config,
        wavelengths_nm=np.array([450.0]),
        calculate_derivatives=derivatives,
    )
    # rows of the atmosphere: altitude fastest within each track position
    atmosphere.storage.total_extinction[:, 0] = k.ravel()
    atmosphere.storage.ssa[:, 0] = ssa.ravel()
    atmosphere.leg_coeff.a1[:, :, 0] = 0.0
    atmosphere.leg_coeff.a1[:NMOM, :, 0] = beta.reshape(-1, NMOM).T
    atmosphere.storage.solar_irradiance[:] = 1.0
    atmosphere.surface.albedo[:] = 0.3
    return atmosphere


def _orbital_radiance(sun, slices, backward=False, **config):
    engine, geometry, config = _orbital_engine(sun, slices, backward, **config)
    atmosphere = _orbital_atmosphere(geometry, config)
    return engine.calculate_radiance(atmosphere)["radiance"].to_numpy()[0, :, 0]


def _unit(vector):
    vector = np.asarray(vector, dtype=float)
    return vector / np.linalg.norm(vector)


@pytest.mark.parametrize("ladder", [0, 2])
@pytest.mark.parametrize(
    "sun",
    [
        # in the plane: SZA 29 and 6 degrees at the two tangent points, the
        # subsolar point on the second group's lines of sight
        _unit([np.sin(0.3), 0.0, np.cos(0.3)]),
        _unit([0.7 * np.sin(0.3), 0.6, 0.7 * np.cos(0.3)]),
    ],
)
def test_orbital_engine_matches_geometry1d_in_a_uniform_atmosphere(sun, ladder):
    # A horizontally uniform atmosphere seen from two time groups equals the
    # 1D source at each tangent point's solar zenith and relative azimuth
    # angles.  The remaining difference (< 0.07 %) is the 2D ray tracing, as
    # in test_uniform_atmosphere_matches_geometry1d.  Near the subsolar point
    # this also checks the 1D ladder there (it once gave 0.9 % here).
    slices = (-0.2, 0.2)
    orbital = _orbital_radiance(sun, slices, ladder=ladder)
    for index, angle in enumerate(slices):
        up = np.array([np.sin(angle), 0.0, np.cos(angle)])
        forward = np.array([np.cos(angle), 0.0, -np.sin(angle)])
        cos_sza = sun @ up
        horizontal = _unit(sun - cos_sza * up)
        relative_azimuth = np.arccos(np.clip(horizontal @ forward, -1.0, 1.0))
        rays = [
            sk.TangentAltitudeSolar(t, relative_azimuth, OBSERVER_ALTITUDE, cos_sza)
            for t in TANGENTS
        ]
        one_d = _radiance_1d(cos_sza, 0.0, rays, ladder=ladder)
        np.testing.assert_allclose(orbital[4 * index : 4 * index + 4], one_d, rtol=1e-3)


def test_orbital_engine_delta_m_matches_geometry1d():
    # Each group's atmosphere is gathered from the delta-M scaled orbital
    # one: with the scaling fraction it reproduces the 1D source as without
    # delta-M (it was 0.6 % off at 20 km, the MS phase untruncated).
    sun = _unit([np.sin(0.3), 0.0, np.cos(0.3)])
    orbital = _orbital_radiance(sun, (0.0,), delta_m=True)
    horizontal = _unit(sun - sun[2] * np.array([0.0, 0.0, 1.0]))
    relative_azimuth = np.arccos(np.clip(horizontal[0], -1.0, 1.0))
    rays = [
        sk.TangentAltitudeSolar(t, relative_azimuth, OBSERVER_ALTITUDE, sun[2])
        for t in TANGENTS
    ]
    one_d = _radiance_1d(sun[2], 0.0, rays, delta_m=True)
    np.testing.assert_allclose(orbital, one_d, rtol=1e-3)


def test_ladder_is_small_with_the_sun_near_overhead():
    # Sub-columns past the subsolar point are mirrored into their column's
    # frame; the field is nearly azimuthally symmetric there, so horizontal
    # transport changes the limb very little.
    cos_sza = np.cos(np.radians(5.7))
    rays = _limb(cos_sza, 0.0, 0.0)
    plain = _radiance_1d(cos_sza, 0.0, rays)
    corrected = _radiance_1d(cos_sza, 0.0, rays, ladder=2)
    np.testing.assert_allclose(corrected, plain, rtol=5e-4)


def test_orbital_engine_spatial_albedo_matches_lambertian():
    sun = _unit([np.sin(0.9), 0.0, np.cos(0.9)])
    engine, geometry, config = _orbital_engine(sun, (0.0,))
    k, ssa, beta = _optics(ORBIT_TRACK)
    moments = np.zeros((config.num_streams, *k.shape, 1))
    moments[:NMOM, ..., 0] = np.moveaxis(beta, -1, 0)
    atmosphere = sk.Atmosphere(
        geometry,
        config,
        wavelengths_nm=np.array([450.0]),
        calculate_derivatives=False,
    )
    atmosphere["optics"] = sk.constituent.Manual(
        k[..., np.newaxis], ssa[..., np.newaxis], moments
    )

    def radiance(surface):
        atmosphere["surface"] = surface
        return engine.calculate_radiance(atmosphere)["radiance"].to_numpy()

    plain = radiance(sk.constituent.LambertianSurface(0.3))
    assert np.all(plain > 0)
    uniform = radiance(
        sk.constituent.LambertianSurface2D(np.full(len(ORBIT_TRACK), 0.3))
    )
    np.testing.assert_allclose(uniform, plain, rtol=1e-10)
    # a darker surface behind the tangent point, a brighter one ahead
    step = radiance(
        sk.constituent.LambertianSurface2D(np.where(ORBIT_TRACK < 0.0, 0.1, 0.5))
    )
    dark = radiance(sk.constituent.LambertianSurface(0.1))
    bright = radiance(sk.constituent.LambertianSurface(0.5))
    assert np.all((dark < step) & (step < bright))


def _orbital_tangent(linearization, atmosphere, delta_m=False):
    """A tangent on extinction, ssa and one moment, localised near the
    tangent points (track angle 0), and with delta-M the moment that sets
    the scaling fraction.  ssa moves by a part of 1 - ssa, so that it stays
    below 1 (Rayleigh's is 1)."""
    names = ["extinction", "ssa", "leg_coeff_2"]
    if delta_m:
        names.append(f"leg_coeff_{DELTA_M_STREAMS}")
    tangent = linearization.tangent_template[names]
    track = ORBIT_TRACK[:, np.newaxis]
    altitude = scenes.ALT[np.newaxis, :]
    near = np.exp(-(((track - 0.02) / 0.05) ** 2))
    tangent["extinction"].data[:] = 2e-7 * np.exp(-altitude / 8000.0) * near
    room = 1.0 - atmosphere.storage.ssa[:, 0].reshape(len(ORBIT_TRACK), -1)
    tangent["ssa"].data[:] = 0.5 * room * near
    tangent["leg_coeff_2"].data[:] = 0.05 * np.exp(-(((track + 0.03) / 0.05) ** 2))
    if delta_m:
        tangent[names[-1]].data[:] = 0.2 * np.exp(-(((track - 0.01) / 0.05) ** 2))
    return tangent, names


@pytest.mark.parametrize("delta_m", [False, True])
def test_orbital_engine_curved_column_derivatives(delta_m):
    # Eager Jacobian, linearize() products and central differences agree.
    # With delta-M the groups also need the scaling fraction's derivatives
    # and the scaled moment derivatives of the orbital atmosphere.
    sun = _unit([np.sin(0.9), 0.0, np.cos(0.9)])
    engine, geometry, config = _orbital_engine(
        sun, (0.0,), num_columns=5, delta_m=delta_m
    )
    # each calculation gets its own atmosphere: raw storage is delta-M
    # scaled in place every time it is used
    eager = engine.calculate_radiance(
        _orbital_atmosphere(geometry, config, front=0.5, derivatives=True)
    )
    atmosphere = _orbital_atmosphere(geometry, config, front=0.5, derivatives=True)
    linearization = engine.linearize(atmosphere)
    tangent, names = _orbital_tangent(linearization, atmosphere, delta_m)
    jvp = linearization.jvp(tangent)
    assert np.all(np.abs(jvp.values) > 0)

    cotangent = xr.ones_like(linearization.value)
    cotangent.data[:] = np.linspace(0.5, 1.2, cotangent.size).reshape(cotangent.shape)
    gradient = linearization.vjp(cotangent, parameters=tuple(names))
    lhs = float((jvp * cotangent).sum())
    rhs = float(sum((tangent[name] * gradient[name]).sum() for name in names))
    np.testing.assert_allclose(lhs, rhs, rtol=1e-10)

    applied = 0
    for name in names:
        product = eager[f"wf_{name}"] * tangent[name]
        applied = applied + product.sum([d for d in product.dims if d not in jvp.dims])
    np.testing.assert_allclose(
        applied.transpose(*jvp.dims).values,
        jvp.values,
        rtol=1e-9,
        atol=1e-10 * float(np.abs(jvp).max()),
    )

    epsilon = 0.1
    perturbed = []
    for sign in (-1.0, 1.0):
        shifted = _orbital_atmosphere(geometry, config, front=0.5)
        shifted.storage.total_extinction[:, 0] += (
            sign * epsilon * tangent["extinction"].values.ravel()
        )
        shifted.storage.ssa[:, 0] += sign * epsilon * tangent["ssa"].values.ravel()
        shifted.leg_coeff.a1[2, :, 0] += (
            sign * epsilon * tangent["leg_coeff_2"].values.ravel()
        )
        if delta_m:
            shifted.leg_coeff.a1[DELTA_M_STREAMS, :, 0] += (
                sign * epsilon * tangent[names[-1]].values.ravel()
            )
        perturbed.append(
            engine.calculate_radiance(shifted)["radiance"].transpose(*jvp.dims).values
        )
    finite_difference = (perturbed[1] - perturbed[0]) / (2.0 * epsilon)
    np.testing.assert_allclose(
        jvp.values, finite_difference, atol=1e-5 * np.abs(finite_difference).max()
    )


def test_orbital_vjp_reuses_the_radiance_only_of_its_atmosphere():
    # The groups' engines share one pool of workers, and a group's tables
    # follow its wavelength to whichever worker runs it, so that its VJP
    # reuses the radiance of its prepared linearization.  Over changing
    # atmospheres, as in a retrieval, and repeated VJPs of one linearization,
    # every value and VJP equals that of a fresh engine.
    sun = _unit([np.sin(0.9), 0.0, np.cos(0.9)])
    slices = (-0.3, 0.0, 0.3)
    engine, geometry, config = _orbital_engine(
        sun, slices, num_columns=5, num_threads=4
    )
    atmosphere = _orbital_atmosphere(geometry, config, front=0.5, derivatives=True)
    base = atmosphere.storage.total_extinction.copy()
    names = ("extinction", "ssa")
    for scale in (1.0, 1.25, 0.8):
        atmosphere.storage.total_extinction[:] = scale * base
        atmosphere.mark_changed()
        linearization = engine.linearize(atmosphere, prepare_parameters=names)

        fresh_engine, fresh_geometry, _ = _orbital_engine(
            sun, slices, num_columns=5, num_threads=4
        )
        fresh_atmosphere = _orbital_atmosphere(
            fresh_geometry, config, front=0.5, derivatives=True
        )
        fresh_atmosphere.storage.total_extinction[:] = scale * base
        reference = fresh_engine.linearize(fresh_atmosphere)
        np.testing.assert_allclose(
            linearization.value.values, reference.value.values, rtol=1e-12
        )
        for weight in (1.0, np.linspace(0.5, 1.2, linearization.value.size)):
            cotangent = xr.ones_like(linearization.value)
            cotangent.data[:] = np.reshape(weight, (1, -1, 1)) * np.ones(
                cotangent.shape
            )
            gradient = linearization.vjp(cotangent, parameters=names)
            expected = reference.vjp(cotangent, parameters=names)
            for name in names:
                np.testing.assert_allclose(
                    gradient[name].values,
                    expected[name].values,
                    rtol=1e-12,
                    atol=1e-12 * float(np.abs(expected[name]).max()),
                )


def test_orbital_engine_spatial_albedo_derivative():
    # The eager weighting function of a LambertianSurface2D field against
    # central differences at the two nodes it is largest at.  Limb lines of
    # sight see the surface only through the columns, so only the nodes
    # next to a column have one.
    sun = _unit([np.sin(0.9), 0.0, np.cos(0.9)])
    engine, geometry, config = _orbital_engine(sun, (0.0,), num_columns=5)
    k, ssa, beta = _optics(ORBIT_TRACK, front=0.5)
    moments = np.zeros((config.num_streams, *k.shape, 1))
    moments[:NMOM, ..., 0] = np.moveaxis(beta, -1, 0)
    albedo = np.linspace(0.1, 0.5, len(ORBIT_TRACK))

    def run(field, derivatives):
        atmosphere = sk.Atmosphere(
            geometry,
            config,
            wavelengths_nm=np.array([450.0]),
            calculate_derivatives=derivatives,
        )
        atmosphere["optics"] = sk.constituent.Manual(
            k[..., np.newaxis], ssa[..., np.newaxis], moments
        )
        atmosphere["surface"] = sk.constituent.LambertianSurface2D(field)
        return engine.calculate_radiance(atmosphere, derivatives=derivatives)

    weighting = run(albedo, True)["wf_surface_albedo"]
    radiance = run(albedo, False)["radiance"]
    size = np.abs(weighting).sum([d for d in weighting.dims if d != "orbital_position"])
    assert int((size > 0).sum()) <= 2 * config.num_sza
    for node in np.argsort(size.values)[-2:]:
        shifted = []
        for sign in (-1.0, 1.0):
            field = albedo.copy()
            field[node] += sign * 1e-3
            shifted.append(run(field, False)["radiance"].values)
        difference = (shifted[1] - shifted[0]) / 2e-3
        analytic = weighting.isel(orbital_position=node).transpose(*radiance.dims)
        assert np.abs(difference).max() > 0
        np.testing.assert_allclose(
            analytic.values, difference, atol=1e-6 * float(np.abs(radiance).max())
        )


def test_orbital_engine_rejects_ladder_derivatives():
    sun = _unit([np.sin(0.9), 0.0, np.cos(0.9)])
    engine, geometry, config = _orbital_engine(sun, (0.0,), ladder=1)
    atmosphere = _orbital_atmosphere(geometry, config, derivatives=True)
    with pytest.raises(NotImplementedError, match="radiance only"):
        engine.calculate_radiance(atmosphere)
    with pytest.raises(NotImplementedError, match="radiance only"):
        engine.linearize(atmosphere)
    radiance = engine.calculate_radiance(atmosphere, derivatives=False)
    assert np.all(np.isfinite(radiance["radiance"].to_numpy()))


def test_orbital_radiance_only_does_not_warn(caplog):
    # Unlike Engine, the orbital engine's radiance-only groups carry no
    # derivatives, so a derivative-enabled atmosphere costs nothing extra.
    sun = _unit([np.sin(0.9), 0.0, np.cos(0.9)])
    engine, geometry, config = _orbital_engine(sun, (0.0,), num_columns=5)
    atmosphere = _orbital_atmosphere(geometry, config, derivatives=True)
    with caplog.at_level("WARNING"):
        engine.calculate_radiance(atmosphere, derivatives=False)
    assert "calculate_derivatives=False" not in caplog.text
