"""Engine tests for MultipleScatterSource.CurvedColumn."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest
import sasktran2 as sk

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


def test_rejects_delta_m_scaling():
    with pytest.raises(RuntimeError):
        _radiance(_config(delta_m_scaling=True))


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
