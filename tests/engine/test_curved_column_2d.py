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

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools" / "curved_column"))

import scenes

NMOM = 16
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


def _config(source="cc", num_columns=15, ladder=0, num_stokes=1):
    config = sk.Config()
    config.num_stokes = num_stokes
    config.num_threads = 2
    config.num_streams = NMOM
    config.num_singlescatter_moments = NMOM
    config.single_scatter_source = sk.SingleScatterSource.Exact
    config.delta_m_scaling = False
    if source == "cc":
        config.multiple_scatter_source = sk.MultipleScatterSource.CurvedColumn
        config.curved_column_ladder_orders = ladder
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


def test_geometry2d_rejects_derivatives():
    with pytest.raises(RuntimeError):
        _radiance_2d(0.6, 0.0, _limb(0.6, 0.0, 0.0)[:1], derivatives=True)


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
    with pytest.raises(RuntimeError):
        engine.calculate_radiance(atmosphere)


def test_ladder_rejects_polarisation():
    geometry = scenes.geometry(0.5, sk.GeometryType.Spherical)
    viewing = sk.ViewingGeometry()
    viewing.add_ray(sk.GroundViewingSolar(0.5, 0.0, 0.8, 200000.0))
    config = _config(ladder=1, num_stokes=3)
    with pytest.raises(RuntimeError, match="Failed to create Engine"):
        sk.Engine(config, geometry, viewing)
