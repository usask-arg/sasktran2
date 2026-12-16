"""Engine tests for Config.curved_column_altitude_grid_m: curved-column source
levels of their own, with the optical depth between them still taken from the
atmosphere's extinction on its own altitude grid.

See docs/specs/2026-12-10-curved-column-levels-design.md.  The derivatives
with coarse levels are checked in test_curved_column_derivatives.py and
test_curved_column_2d_derivatives.py.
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
TANGENTS = (5e3, 10e3, 15e3, 20e3, 25e3, 30e3, 40e3)
# about 3 km apart, between the atmosphere's 1 km altitudes
COARSE = np.linspace(scenes.ALT[0], scenes.ALT[-1], 23)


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


def _config(levels=None, source=sk.MultipleScatterSource.CurvedColumn, ladder=0):
    config = sk.Config()
    config.num_threads = 2
    config.num_streams = NMOM
    config.num_singlescatter_moments = NMOM
    config.single_scatter_source = sk.SingleScatterSource.Exact
    config.multiple_scatter_source = source
    config.delta_m_scaling = False
    config.num_sza = 9
    config.curved_column_altitude_grid_m = levels
    config.curved_column_ladder_orders = ladder
    return config


def _geometry(dimension, cos_sza=0.6, saa=0.0):
    if dimension == "1d":
        return sk.Geometry1D(
            cos_sza,
            saa,
            scenes.RG,
            scenes.ALT,
            sk.InterpolationMethod.LinearInterpolation,
            sk.GeometryType.Spherical,
        )
    return sk.Geometry2D(cos_sza, saa, scenes.RG, scenes.ALT, HORIZONTAL)


def _radiance(dimension, config, cos_sza=0.6, saa=0.0):
    """Limb radiance looking along the plane (in 2D across an aerosol front)
    and one nadir view."""
    geometry = _geometry(dimension, cos_sza, saa)
    viewing = sk.ViewingGeometry()
    for tangent in TANGENTS:
        viewing.add_ray(sk.TangentAltitudeSolar(tangent, saa, 200000.0, cos_sza))
    viewing.add_ray(sk.GroundViewingSolar(cos_sza, saa + 0.4, 0.8, 200000.0))
    k, ssa, beta = _optics(np.zeros(1) if dimension == "1d" else HORIZONTAL)
    atmosphere = sk.Atmosphere(
        geometry, config, numwavel=1, calculate_derivatives=False
    )
    atmosphere.storage.total_extinction[:, 0] = k.ravel()
    atmosphere.storage.ssa[:, 0] = ssa.ravel()
    atmosphere.leg_coeff.a1[:, :, 0] = 0.0
    atmosphere.leg_coeff.a1[:NMOM, :, 0] = beta.reshape(-1, NMOM).T
    atmosphere.surface.albedo[:] = 0.3
    radiance = sk.Engine(config, geometry, viewing).calculate_radiance(atmosphere)
    return radiance["radiance"].to_numpy()[0, :, 0]


def test_altitude_grid_round_trips_through_config():
    config = sk.Config()
    assert config.curved_column_altitude_grid_m is None
    config.curved_column_altitude_grid_m = [0.0, 3000.0, 65000.0]
    np.testing.assert_array_equal(
        config.curved_column_altitude_grid_m, [0.0, 3000.0, 65000.0]
    )
    config.curved_column_altitude_grid_m = []
    assert config.curved_column_altitude_grid_m is None
    config.curved_column_altitude_grid_m = COARSE
    config.curved_column_altitude_grid_m = None
    assert config.curved_column_altitude_grid_m is None


@pytest.mark.parametrize(
    ("value", "match"),
    [
        ([1000.0], "at least two"),
        ([0.0, 2000.0, 2000.0], "strictly increasing"),
        ([0.0, np.nan, 65000.0], "finite"),
        ([[0.0, 1000.0], [2000.0, 3000.0]], "one-dimensional"),
    ],
)
def test_config_rejects_invalid_altitude_grids(value, match):
    config = sk.Config()
    with pytest.raises(ValueError, match=match):
        config.curved_column_altitude_grid_m = value
    assert config.curved_column_altitude_grid_m is None


@pytest.mark.parametrize("ladder", [0, 2])
@pytest.mark.parametrize("dimension", ["1d", "2d"])
def test_levels_on_the_atmosphere_grid_change_nothing(dimension, ladder):
    # Explicit levels at the atmosphere's altitudes take the own-levels path
    # (the extinction set on its own grid, the levels mapped to the
    # atmosphere by weights) and must reproduce the default.
    default = _radiance(dimension, _config(ladder=ladder))
    own = _radiance(dimension, _config(levels=scenes.ALT, ladder=ladder))
    np.testing.assert_allclose(own, default, rtol=1e-12)


@pytest.mark.parametrize("dimension", ["1d", "2d"])
def test_coarse_levels_stay_close_to_the_atmosphere_grid(dimension):
    # Levels about 3 km apart: the transport between them still sees the
    # 1 km extinction (the aerosol layer, the boundary layer), so only the
    # source's linear interpolation across a level interval is coarser.
    # Measured: < 0.23 % of the radiance (the nadir view; < 0.16 % in the
    # limb), up to 0.65 % of the multiple scatter.
    single = _radiance(dimension, _config(source=sk.MultipleScatterSource.NoSource))
    fine = _radiance(dimension, _config())
    coarse = _radiance(dimension, _config(levels=COARSE))
    assert np.max(np.abs(coarse - fine) / (fine - single)) > 1e-4
    np.testing.assert_allclose(coarse, fine, rtol=3e-3)


@pytest.mark.parametrize("dimension", ["1d", "2d"])
def test_coarse_levels_keep_the_ladder_correction(dimension):
    # The ladder's horizontal transport runs on the same sub-steps, so its
    # correction (up to 0.05 % in 1D, 0.18 % in 2D here) hardly depends on
    # the levels.  Measured: within 5e-5 of the radiance.
    def correction(levels):
        plain = _radiance(dimension, _config(levels=levels))
        return _radiance(dimension, _config(levels=levels, ladder=2)) / plain - 1.0

    fine = correction(None)
    assert np.max(np.abs(fine)) > 3e-4
    np.testing.assert_allclose(correction(COARSE), fine, atol=1e-4)


@pytest.mark.parametrize(
    "levels",
    [
        np.linspace(0.0, 40000.0, 11),
        np.linspace(-1000.0, 65000.0, 23),
        np.linspace(0.0, 70000.0, 23),
    ],
)
def test_rejects_levels_that_do_not_span_the_atmosphere(levels, capfd):
    with pytest.raises(RuntimeError, match="Failed to create Engine"):
        _radiance("1d", _config(levels=levels))
    captured = capfd.readouterr()
    # spdlog on Windows writes to the stdout handle cached at start-up,
    # which capfd does not capture.
    if sys.platform != "win32":
        assert "lowest altitude to its highest" in captured.out + captured.err


def test_levels_within_a_millimetre_of_the_ends_are_accepted():
    levels = COARSE.copy()
    levels[0] += 5e-4
    levels[-1] -= 5e-4
    np.testing.assert_allclose(
        _radiance("1d", _config(levels=levels)),
        _radiance("1d", _config(levels=COARSE)),
        rtol=1e-12,
    )


# OrbitalPlaneEngine: every time group is a Geometry2D engine of its own.
ORBIT_TRACK = np.arange(-0.8, 0.8 + 1e-9, np.radians(0.5))
OBSERVER_ALTITUDE = 700e3


def _orbital(config, sun):
    """Limb views from 700 km of tangent points at track angles -0.2 and
    0.2 (one time group each) along a track in the x-z plane, through the
    aerosol front at track angle 0."""
    directions = np.column_stack(
        (np.sin(ORBIT_TRACK), np.zeros_like(ORBIT_TRACK), np.cos(ORBIT_TRACK))
    )
    geometry = sk.OrbitalPlaneGeometry(scenes.RG, scenes.ALT, scenes.RG * directions)
    start = np.datetime64("2026-01-01T00:00:00", "ns")
    times, observers, tangent_points, vertical_slice = [], [], [], []
    for index, angle in enumerate((-0.2, 0.2)):
        up = np.array([np.sin(angle), 0.0, np.cos(angle)])
        forward = np.array([np.cos(angle), 0.0, -np.sin(angle)])
        for tangent in TANGENTS:
            distance = np.sqrt(
                (scenes.RG + OBSERVER_ALTITUDE) ** 2 - (scenes.RG + tangent) ** 2
            )
            tangent_points.append((scenes.RG + tangent) * up)
            observers.append(tangent_points[-1] - distance * forward)
            times.append(start + np.timedelta64(60 * index, "s"))
            vertical_slice.append(index)
    viewing = sk.OrbitalPlaneViewingGeometry.from_tangent_locations(
        np.array(times),
        np.array(observers),
        np.array(tangent_points),
        vertical_slice=np.array(vertical_slice),
    )
    engine = sk.OrbitalPlaneEngine(
        config,
        geometry,
        viewing,
        time_group_duration_s=30,
        sun_vectors_ecef=np.tile(sun, (2, 1)),
    )
    k, ssa, beta = _optics(ORBIT_TRACK - 0.1)
    atmosphere = sk.Atmosphere(
        geometry,
        config,
        wavelengths_nm=np.array([450.0]),
        calculate_derivatives=False,
    )
    # rows of the atmosphere: altitude fastest within each track position
    atmosphere.storage.total_extinction[:, 0] = k.ravel()
    atmosphere.storage.ssa[:, 0] = ssa.ravel()
    atmosphere.leg_coeff.a1[:, :, 0] = 0.0
    atmosphere.leg_coeff.a1[:NMOM, :, 0] = beta.reshape(-1, NMOM).T
    atmosphere.storage.solar_irradiance[:] = 1.0
    atmosphere.surface.albedo[:] = 0.3
    return engine, atmosphere


def test_orbital_engine_with_coarse_levels():
    sun = np.array([np.sin(0.9), 0.0, np.cos(0.9)])

    def radiance(levels):
        engine, atmosphere = _orbital(_config(levels=levels), sun)
        return engine.calculate_radiance(atmosphere)["radiance"].to_numpy()[0, :, 0]

    fine = radiance(None)
    np.testing.assert_allclose(radiance(scenes.ALT), fine, rtol=1e-12)
    np.testing.assert_allclose(radiance(COARSE), fine, rtol=3e-3)


def test_orbital_engine_rejects_changed_levels():
    sun = np.array([np.sin(0.9), 0.0, np.cos(0.9)])
    config = _config()
    engine, atmosphere = _orbital(config, sun)
    config.curved_column_altitude_grid_m = COARSE
    with pytest.raises(ValueError, match="construct a new engine"):
        engine.calculate_radiance(atmosphere)
