"""Engine tests for MultipleScatterSource.CurvedColumn."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest
import sasktran2 as sk
from sasktran2.constituent.base import Constituent

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools" / "curved_column"))

import curved_column as cc
import scenes


def _config(num_stokes=1, delta_m_scaling=False):
    config = sk.Config()
    config.num_stokes = num_stokes
    config.num_threads = 1
    config.single_scatter_source = sk.SingleScatterSource.Exact
    config.multiple_scatter_source = sk.MultipleScatterSource.CurvedColumn
    config.delta_m_scaling = delta_m_scaling
    return config


def _radiance(
    config,
    geometry_type=sk.GeometryType.Spherical,
    derivatives=False,
    flux_observer=False,
):
    geometry = scenes.geometry(0.5, geometry_type)
    viewing = sk.ViewingGeometry()
    # A ground-viewing ray is valid in every geometry type.  A limb ray is
    # rejected in plane-parallel geometry whatever the source, which would
    # let test_rejects_plane_parallel_geometry pass for the wrong reason.
    viewing.add_ray(sk.GroundViewingSolar(0.5, 0.0, 0.8, 200000))
    if flux_observer:
        viewing.add_flux_observer(sk.FluxObserverSolar(0.5, 10000.0))
    atmosphere = sk.Atmosphere(
        geometry, config, numwavel=1, calculate_derivatives=derivatives
    )
    optics = scenes.rayleigh_optics([450.0])[0]
    atmosphere.storage.total_extinction[:, 0] = optics["k"]
    atmosphere.storage.ssa[:, 0] = optics["ssa"]
    atmosphere.leg_coeff.a1[:3, :, 0] = optics["beta"].T
    atmosphere.surface.albedo[:] = scenes.ALBEDO
    return sk.Engine(config, geometry, viewing).calculate_radiance(atmosphere)


def test_enum_round_trips_through_config():
    config = sk.Config()
    config.multiple_scatter_source = sk.MultipleScatterSource.CurvedColumn
    assert config.multiple_scatter_source == sk.MultipleScatterSource.CurvedColumn


# Configuration validation logs the reason and raises RuntimeError without
# the reason in the message.  With DiscreteOrdinates in place of CurvedColumn
# all three calls below return a radiance, so the error can only come from
# the validation added in this task.
def test_rejects_vector_calculation():
    with pytest.raises(RuntimeError):
        _radiance(_config(num_stokes=3))


def test_rejects_plane_parallel_geometry():
    with pytest.raises(RuntimeError):
        _radiance(_config(), geometry_type=sk.GeometryType.PlaneParallel)


def _reference_limb_ms(optics_w, sza_deg, relaz_deg, num_columns=9):
    """Multiple-scatter limb radiance from the Python reference solver."""
    col = scenes.column(optics_w)
    solver = cc.CurvedColumnSolver(col, n_core=16)
    geometries = [scenes.limb_geometry(sza_deg, relaz_deg, t) for t in scenes.TAN]
    grid = scenes.sza_grid_for(geometries, num_columns)
    solutions = [solver.solve(c) for c in grid]
    return np.array(
        [scenes.los_ms_radiance(col, solutions, grid, *g) for g in geometries]
    )


def _engine_limb_ms(optics, sza_deg, relaz_deg, num_sza, num_threads=1):
    c0 = np.cos(np.radians(sza_deg))
    rays = scenes.limb_rays(sza_deg, relaz_deg)
    single, _ = scenes.run_engine(optics, c0, rays, "none", num_threads=num_threads)
    total, _ = scenes.run_engine(
        optics, c0, rays, "cc", num_sza=num_sza, num_threads=num_threads
    )
    return total - single


@pytest.mark.parametrize("relaz_deg", [0.0, 90.0, 180.0])
def test_rayleigh_limb_matches_reference_solver(relaz_deg):
    optics = scenes.rayleigh_optics([450.0])
    engine = _engine_limb_ms(optics, 60.0, relaz_deg, num_sza=9)[0]
    reference = _reference_limb_ms(optics[0], 60.0, relaz_deg)
    np.testing.assert_allclose(engine, reference, rtol=5e-3)


@pytest.mark.parametrize("relaz_deg", [0.0, 180.0])
def test_aerosol_limb_matches_reference_solver(relaz_deg):
    # A forward-peaked phase function makes azimuth 0 and 180 very different,
    # so this fails by several percent if the azimuth convention is wrong.
    optics = scenes.add_aerosol(scenes.rayleigh_optics([750.0]))
    engine = _engine_limb_ms(optics, 60.0, relaz_deg, num_sza=9)[0]
    reference = _reference_limb_ms(optics[0], 60.0, relaz_deg)
    np.testing.assert_allclose(engine, reference, rtol=5e-3)


def test_ground_viewing_matches_high_resolution_successive_orders():
    # Exercises end_of_ray_source: the diffuse surface radiance is a large
    # part of the multiple-scatter signal for a nadir view over albedo 0.3.
    optics = scenes.rayleigh_optics([450.0])
    c0 = 0.5
    rays = [sk.GroundViewingSolar(c0, 0.0, 0.8, 200000)]
    single, _ = scenes.run_engine(optics, c0, rays, "none")
    reference, _ = scenes.run_engine(
        optics, c0, rays, "so", num_sza=1, num_directions=590
    )
    total, _ = scenes.run_engine(optics, c0, rays, "cc", num_sza=1, num_threads=1)
    ms_reference = reference - single
    # Measured with the reference solver: -0.12 % against 1202 directions,
    # while discrete ordinates is off by 1.4 % on this ray.
    np.testing.assert_allclose(total - single, ms_reference, rtol=5e-3)


def test_result_is_independent_of_thread_count():
    optics = scenes.rayleigh_optics([350.0, 450.0, 600.0])
    one = _engine_limb_ms(optics, 60.0, 90.0, num_sza=5, num_threads=1)
    many = _engine_limb_ms(optics, 60.0, 90.0, num_sza=5, num_threads=3)
    np.testing.assert_allclose(one, many, rtol=1e-12)


def test_rejects_derivatives():
    with pytest.raises(NotImplementedError, match="calculate_derivatives"):
        _radiance(_config(), derivatives=True)


def _derivative_engine(multiple_scatter_source):
    """Config, engine and a derivative-enabled atmosphere."""
    config = _config()
    config.multiple_scatter_source = multiple_scatter_source
    geometry = scenes.geometry(0.5)
    viewing = sk.ViewingGeometry()
    viewing.add_ray(sk.GroundViewingSolar(0.5, 0.0, 0.8, 200000))
    atmosphere = sk.Atmosphere(
        geometry,
        config,
        wavelengths_nm=np.array([450.0]),
        calculate_derivatives=True,
    )
    sk.climatology.us76.add_us76_standard_atmosphere(atmosphere)
    atmosphere["rayleigh"] = sk.constituent.Rayleigh()
    return config, sk.Engine(config, geometry, viewing), atmosphere


def test_rejects_derivatives_after_config_changes():
    # The engine keeps the sources it was built with, so changing the config
    # afterwards must not let a derivative request through.
    config, engine, atmosphere = _derivative_engine(
        sk.MultipleScatterSource.CurvedColumn
    )
    config.multiple_scatter_source = sk.MultipleScatterSource.DiscreteOrdinates
    with pytest.raises(NotImplementedError, match="calculate_derivatives"):
        engine.calculate_radiance(atmosphere)


def test_allows_derivatives_after_config_changes_to_curved_column():
    config, engine, atmosphere = _derivative_engine(
        sk.MultipleScatterSource.DiscreteOrdinates
    )
    config.multiple_scatter_source = sk.MultipleScatterSource.CurvedColumn
    result = engine.calculate_radiance(atmosphere)
    assert any(str(name).startswith("wf_") for name in result.data_vars)


def test_engine_rejects_derivatives_without_the_python_check(capfd):
    # The C++ engine refuses derivatives itself, which covers callers of the
    # Rust crate; a radiance-only request on the same atmosphere still works.
    _, engine, atmosphere = _derivative_engine(sk.MultipleScatterSource.CurvedColumn)
    with pytest.raises(RuntimeError):
        engine._calculate_radiance(atmosphere, include_derivatives=True)
    captured = capfd.readouterr()
    # spdlog on Windows writes to the stdout handle cached at start-up,
    # which capfd does not capture.
    if sys.platform != "win32":
        assert "does not support derivatives" in captured.out + captured.err
    radiance = engine.calculate_radiance(atmosphere, derivatives=False)["radiance"]
    assert np.all(np.isfinite(radiance))


def test_rejects_flux_observers(capfd):
    # The source computes no flux, so a flux request would otherwise return
    # fluxes without multiple scattering.  Engine construction fails with a
    # generic RuntimeError and the C++ reason is only logged.
    with pytest.raises(RuntimeError, match="Failed to create Engine"):
        _radiance(_config(), flux_observer=True)
    captured = capfd.readouterr()
    # spdlog on Windows writes to the stdout handle cached at start-up,
    # which capfd does not capture.
    if sys.platform != "win32":
        assert "does not support flux observers" in captured.out + captured.err


# 0.5 km spacing to 10 km, 1 km to 30 km, 2.5 km to 65 km.
NONUNIFORM_ALT = np.concatenate(
    [
        np.arange(0.0, 10000.0, 500.0),
        np.arange(10000.0, 30000.0, 1000.0),
        np.arange(30000.0, 65001.0, 2500.0),
    ]
)


def test_nonuniform_altitude_grid_matches_reference_solver(monkeypatch):
    # The source table is interpolated in altitude.  Assuming uniform level
    # spacing is wrong by 3-16 % on this grid.
    monkeypatch.setattr(scenes, "ALT", NONUNIFORM_ALT)
    optics = scenes.rayleigh_optics([450.0])
    engine = _engine_limb_ms(optics, 60.0, 90.0, num_sza=9)[0]
    reference = _reference_limb_ms(optics[0], 60.0, 90.0)
    np.testing.assert_allclose(engine, reference, rtol=5e-3)


@pytest.mark.parametrize("num_threads", [1, 2])
def test_rejects_non_lambertian_surface(num_threads, capfd):
    # The surface must be checked before the wavelength-parallel loop: an
    # exception that escapes an OpenMP parallel region terminates the
    # process, and the Rust thread pool drops the reason.
    config = _config()
    config.num_threads = num_threads
    geometry = scenes.geometry(0.5)
    viewing = sk.ViewingGeometry()
    viewing.add_ray(sk.GroundViewingSolar(0.5, 0.0, 0.8, 200000))
    atmosphere = sk.Atmosphere(
        geometry,
        config,
        wavelengths_nm=np.array([450.0, 500.0, 550.0, 600.0]),
        calculate_derivatives=False,
    )
    sk.climatology.us76.add_us76_standard_atmosphere(atmosphere)
    atmosphere["rayleigh"] = sk.constituent.Rayleigh()
    atmosphere["surface"] = sk.constituent.brdf.modis.MODIS(0.3, 0.1, 0.05)
    engine = sk.Engine(config, geometry, viewing)
    with pytest.raises(RuntimeError):
        engine.calculate_radiance(atmosphere)
    captured = capfd.readouterr()
    # spdlog on Windows writes to the stdout handle cached at start-up,
    # which capfd does not capture.
    if sys.platform != "win32":
        assert "requires a Lambertian surface" in captured.out + captured.err


@pytest.mark.parametrize(("solar_azimuth", "sza_deg"), [(0.3, 60.0), (-0.7, 85.0)])
def test_relative_azimuth_pi_is_continuous(solar_azimuth, sza_deg):
    # With a rotated model frame the layer azimuths at relative azimuth pi
    # are +pi - eps and -pi + eps; their mean must not be ~0.
    optics = scenes.add_aerosol(scenes.rayleigh_optics([750.0]))
    c0 = np.cos(np.radians(sza_deg))

    def multiple_scatter(relaz):
        rays = [
            sk.TangentAltitudeSolar(20e3, relaz, 200000, c0),
            sk.GroundViewingSolar(c0, relaz, 0.2, 200000),
        ]
        runs = {
            source: scenes.run_engine(
                optics,
                c0,
                rays,
                source,
                num_sza=5,
                num_threads=1,
                solar_azimuth=solar_azimuth,
            )[0]
            for source in ("none", "cc")
        }
        return runs["cc"] - runs["none"]

    np.testing.assert_allclose(
        multiple_scatter(np.pi), multiple_scatter(np.pi + 1e-7), rtol=1e-6
    )


def test_single_nadir_ray_with_several_sza_columns():
    # Every layer of a nadir ray has the same cos(SZA), so the SZA grid must
    # collapse to one column instead of having zero spacing.
    optics = scenes.rayleigh_optics([450.0])
    rays = [sk.GroundViewingSolar(0.5, 0.0, 1.0, 200000)]
    one, _ = scenes.run_engine(optics, 0.5, rays, "cc", num_sza=1, num_threads=1)
    three, _ = scenes.run_engine(optics, 0.5, rays, "cc", num_sza=3, num_threads=1)
    assert np.all(np.isfinite(three))
    np.testing.assert_allclose(three, one, rtol=1e-10)


def test_observer_on_the_surface_looking_down():
    # A ray that starts on the surface has no layers but still sees the
    # diffuse surface radiance.  An observer 0.1 m up sees almost the same:
    # the air in between changes it by 1e-5.
    optics = scenes.rayleigh_optics([450.0])

    def multiple_scatter(altitude):
        rays = [sk.GroundViewingSolar(0.5, 0.0, 0.8, altitude)]
        runs = {
            source: scenes.run_engine(
                optics, 0.5, rays, source, num_sza=3, num_threads=1
            )[0]
            for source in ("none", "cc")
        }
        return runs["cc"] - runs["none"]

    on_surface = multiple_scatter(0.0)
    assert np.all(np.isfinite(on_surface))
    np.testing.assert_allclose(on_surface, multiple_scatter(0.1), rtol=1e-4)


def test_accepts_fewer_moments_than_streams():
    # num_streams only caps the orders that scatter more than once, so a
    # moment count below it changes nothing and must not require lowering
    # num_streams as well.
    optics = scenes.add_aerosol(scenes.rayleigh_optics([750.0]), nmom=8)[0]

    def radiance(num_streams):
        config = _config()
        config.num_singlescatter_moments = 8
        if num_streams is not None:
            config.num_streams = num_streams
        geometry = scenes.geometry(0.5)
        viewing = sk.ViewingGeometry()
        viewing.add_ray(sk.TangentAltitudeSolar(20e3, 0.0, 200000, 0.5))
        viewing.add_ray(sk.GroundViewingSolar(0.5, 0.0, 0.8, 200000))
        atmosphere = sk.Atmosphere(
            geometry, config, numwavel=1, calculate_derivatives=False
        )
        atmosphere.storage.total_extinction[:, 0] = optics["k"]
        atmosphere.storage.ssa[:, 0] = optics["ssa"]
        atmosphere.leg_coeff.a1[:, :, 0] = optics["beta"].T
        atmosphere.surface.albedo[:] = scenes.ALBEDO
        engine = sk.Engine(config, geometry, viewing)
        return engine.calculate_radiance(atmosphere)["radiance"].to_numpy()

    assert sk.Config().num_streams > 8
    np.testing.assert_allclose(radiance(None), radiance(8), rtol=1e-12)


def test_num_streams_caps_the_orders_that_scatter_again():
    # Orders >= num_streams scatter only once more, towards the observer.
    # With 16 aerosol moments a cap of 8 moves the limb multiple scatter by
    # about 0.03 % (tools measurement); a cap of 2 by about 3 %.
    optics = scenes.add_aerosol(scenes.rayleigh_optics([750.0]))
    c0 = np.cos(np.radians(60.0))
    rays = scenes.limb_rays(60.0, 0.0)
    single, _ = scenes.run_engine(optics, c0, rays, "none", num_threads=1)

    def multiple_scatter(num_streams):
        total, _ = scenes.run_engine(
            optics, c0, rays, "cc", num_sza=5, num_streams=num_streams, num_threads=1
        )
        return total - single

    full = multiple_scatter(16)
    eight = np.max(np.abs(multiple_scatter(8) - full) / full)
    two = np.max(np.abs(multiple_scatter(2) - full) / full)
    assert 0.0 < eight < 1e-3
    assert two > 1e-2


def _delta_m_scaled(optics, order):
    """Optics after the engine's delta-M of `order` and the multiple-scatter subtraction.

    Extinction (1 - w f) k, single-scatter albedo w (1 - f) / (1 - w f) and
    moments (beta_l - (2l + 1) f) / (1 - f) for l < order, f = beta_order / (2 order + 1).
    """
    out = []
    degree = np.arange(order)
    for o in optics:
        f = o["beta"][:, order] / (2 * order + 1)
        k = o["k"] * (1 - o["ssa"] * f)
        ssa = (1 - f) / (1 - o["ssa"] * f) * o["ssa"]
        beta = (o["beta"][:, :order] - (2 * degree + 1)[None, :] * f[:, None]) / (
            1 - f
        )[:, None]
        out.append({"k": k, "ssa": ssa, "beta": beta})
    return out


def test_delta_m_changes_nothing_when_f_is_zero():
    # Rayleigh has no moment above l = 2, so f = a1_8 / 17 = 0 and delta-M
    # leaves extinction, single-scatter albedo and moments as they are.
    optics = scenes.rayleigh_optics([450.0])
    c0 = np.cos(np.radians(60.0))
    rays = [*scenes.limb_rays(60.0, 0.0), sk.GroundViewingSolar(c0, 0.0, 0.8, 200000)]

    def radiance(delta_m_scaling):
        return scenes.run_engine(
            optics,
            c0,
            rays,
            "cc",
            num_sza=5,
            num_streams=8,
            num_threads=1,
            delta_m_scaling=delta_m_scaling,
        )[0]

    np.testing.assert_allclose(radiance(True), radiance(False), rtol=1e-12)


@pytest.mark.parametrize("source", ["cc", "do"])
def test_delta_m_uses_the_scaled_truncated_phase_function(source):
    # The multiple-scatter part with delta-M of order 8 must equal a run
    # without delta-M on the scaled, truncated optics written by hand.  Only
    # the single-scatter part differs (with delta-M it evaluates the full
    # phase function, TMS), and each run subtracts its own.  Discrete
    # ordinates passing the same check (to about 3e-9) ties the hand formula,
    # and so the curved column, to its delta-M convention.
    order = 8
    optics = scenes.add_aerosol(scenes.rayleigh_optics([750.0]))  # 16 moments
    c0 = np.cos(np.radians(60.0))
    rays = [*scenes.limb_rays(60.0, 0.0), sk.GroundViewingSolar(c0, 0.0, 0.8, 200000)]

    def multiple_scatter(optics, delta_m_scaling):
        runs = {
            s: scenes.run_engine(
                optics,
                c0,
                rays,
                s,
                num_sza=5,
                num_streams=order,
                num_threads=1,
                delta_m_scaling=delta_m_scaling,
            )[0]
            for s in ("none", source)
        }
        return runs[source] - runs["none"]

    actual = multiple_scatter(optics, True)
    np.testing.assert_allclose(
        actual, multiple_scatter(_delta_m_scaled(optics, order), False), rtol=1e-8
    )
    # f = 0.7**8 = 0.058 in the aerosol, so delta-M visibly changes the
    # diffuse field: the comparison above is not trivially satisfied.
    unscaled = multiple_scatter(optics, False)
    assert np.max(np.abs(unscaled - actual) / np.abs(actual)) > 1e-3


@pytest.mark.parametrize(
    ("delta_m_scaling", "g", "nmom", "rtol"),
    [(False, 0.7, 16, 3e-3), (True, 0.85, 64, 2e-3)],
)
def test_matches_discrete_ordinates_in_the_plane_parallel_limit(
    delta_m_scaling, g, nmom, rtol
):
    # A planet radius of 1e9 m makes the curved column plane-parallel to
    # about 1e-4 over these rays; discrete ordinates is solved in its own
    # plane-parallel geometry with 16 streams.  Without delta-M both use the
    # same 16 moments; with delta-M of order 16 (f = 0.85**16 = 0.074) both
    # truncate 64 moments the same way.  Spec gate M2: within 0.2 % of the
    # multiple scatter (measured at most 0.13 %).  Without delta-M the curved
    # column is 0.11-0.25 % below discrete ordinates, whatever num_sza, while
    # 16 streams are within 0.006 % of 64: the curved column's own
    # discretisation, hence 3e-3 there.
    optics = scenes.add_aerosol(scenes.rayleigh_optics([450.0]), g=g, nmom=nmom)
    c0 = 0.6
    rays = [
        sk.GroundViewingSolar(c0, np.radians(relaz), cos_view, 200000)
        for relaz in (0.0, 45.0, 90.0, 180.0)
        for cos_view in (0.5, 0.9)
    ]

    def multiple_scatter(source, geometry_type, earth_radius_m):
        runs = {
            s: scenes.run_engine(
                optics,
                c0,
                rays,
                s,
                geometry_type=geometry_type,
                num_sza=5,
                num_streams=16,
                num_threads=1,
                delta_m_scaling=delta_m_scaling,
                earth_radius_m=earth_radius_m,
            )[0]
            for s in ("none", source)
        }
        return runs[source] - runs["none"]

    curved = multiple_scatter("cc", sk.GeometryType.Spherical, 1e9)
    discrete = multiple_scatter("do", sk.GeometryType.PlaneParallel, scenes.RG)
    np.testing.assert_allclose(curved, discrete, rtol=rtol)


def test_delta_m_stays_close_to_the_full_phase_function():
    # Total radiance (single scatter with TMS plus delta-M multiple scatter
    # of order 8) against the uncapped run with all 16 moments, as a
    # percentage of the multiple scatter.  Spec gate M3 checks the same
    # against successive orders (tools/curved_column/gate_delta_m.py).
    optics = scenes.add_aerosol(scenes.rayleigh_optics([750.0]))
    c0 = np.cos(np.radians(60.0))
    rays = scenes.limb_rays(60.0, 0.0)
    single, _ = scenes.run_engine(optics, c0, rays, "none", num_threads=1)
    full, _ = scenes.run_engine(
        optics, c0, rays, "cc", num_sza=5, num_streams=16, num_threads=1
    )
    delta_m, _ = scenes.run_engine(
        optics,
        c0,
        rays,
        "cc",
        num_sza=5,
        num_streams=8,
        num_threads=1,
        delta_m_scaling=True,
    )
    assert np.max(np.abs(delta_m - full) / (full - single)) < 1e-2


class _FixedOptics(Constituent):
    """One wavelength of `scenes` optics written through the constituent interface."""

    def __init__(self, optics):
        self._optics = optics

    def add_to_atmosphere(self, atmo):
        # Scattering extinction goes into ssa and weights the moments; the
        # atmosphere normalises both after the constituents have run.
        o = self._optics
        k_scat = o["k"] * o["ssa"]
        atmo.storage.total_extinction[:, 0] += o["k"]
        atmo.storage.ssa[:, 0] += k_scat
        atmo.leg_coeff.a1[: o["beta"].shape[1], :, 0] += (k_scat[:, None] * o["beta"]).T

    def register_derivative(self, atmo, name):
        pass


def test_reused_atmosphere_forgets_delta_m():
    # With constituents the atmosphere zeroes and rebuilds its storage for
    # every calculation.  After a run with delta-M of order 8, a run without
    # it on the same Atmosphere must use all 16 moments in the first and last
    # scattering again (8 only as the cap), exactly as a fresh Atmosphere.
    optics = scenes.add_aerosol(scenes.rayleigh_optics([750.0]))[0]
    geometry = scenes.geometry(0.5)
    viewing = sk.ViewingGeometry()
    for ray in scenes.limb_rays(60.0, 0.0):
        viewing.add_ray(ray)
    config = _config(delta_m_scaling=True)
    config.num_singlescatter_moments = 16
    config.num_streams = 8
    config.num_sza = 5

    def atmosphere():
        atmo = sk.Atmosphere(geometry, config, numwavel=1, calculate_derivatives=False)
        atmo["optics"] = _FixedOptics(optics)
        atmo["surface"] = sk.constituent.LambertianSurface(scenes.ALBEDO)
        return atmo

    def radiance(atmo):
        engine = sk.Engine(config, geometry, viewing)
        return engine.calculate_radiance(atmo)["radiance"].to_numpy()

    reused = atmosphere()
    with_delta_m = radiance(reused)
    config.delta_m_scaling = False
    without = radiance(reused)
    np.testing.assert_allclose(without, radiance(atmosphere()), rtol=1e-12)
    assert np.max(np.abs(without - with_delta_m) / without) > 1e-3


def test_rejects_delta_m_fraction_of_one(capfd):
    # a1_l = 2l + 1 is a pure forward peak: f = 1 leaves nothing to scatter
    # diffusely, and the atmosphere has divided the moments by 1 - f = 0.
    # The single-scatter albedo is below 1 so the scaled one is 0 rather
    # than 0 / 0, which the engine's own input check would reject before the
    # source sees it.
    optics = scenes.rayleigh_optics([450.0])
    optics[0]["beta"] = np.tile(2.0 * np.arange(16) + 1.0, (len(scenes.ALT), 1))
    optics[0]["ssa"] = np.full_like(optics[0]["ssa"], 0.9)
    with pytest.raises(RuntimeError):
        scenes.run_engine(
            optics,
            0.5,
            [sk.GroundViewingSolar(0.5, 0.0, 0.8, 200000)],
            "cc",
            num_streams=8,
            num_threads=1,
            delta_m_scaling=True,
        )
    captured = capfd.readouterr()
    # spdlog on Windows writes to the stdout handle cached at start-up,
    # which capfd does not capture.
    if sys.platform != "win32":
        assert "delta-M fraction" in captured.out + captured.err
