"""Engine tests for the finite-rotation options of CurvedColumn
(Config.curved_column_forcing_order and curved_column_diffuse_rotation), and
for the ladder's intermediate azimuthal modes.

See docs/specs/2026-12-16-curved-column-shifted-forcing-design.md.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest
import sasktran2 as sk

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools" / "curved_column"))

import curved_column as cc
import diffuse_rotation
import gate_rotation
import scenes
import shifted_forcing

ROTATED = {"forcing_order": 4, "diffuse_rotation": True}


def _ms(optics, c0, rays, **kwargs):
    """Multiple-scatter radiance [wavelength, ray] of the curved column."""
    single, _ = scenes.run_engine(optics, c0, rays, "none", **kwargs)
    total, _ = scenes.run_engine(optics, c0, rays, "cc", **kwargs)
    return total - single


def test_forcing_order_round_trips_through_config():
    config = sk.Config()
    assert config.curved_column_forcing_order == 0
    config.curved_column_forcing_order = 4
    assert config.curved_column_forcing_order == 4
    with pytest.raises(Exception, match="from 0 to 4"):
        config.curved_column_forcing_order = 5


def test_diffuse_rotation_round_trips_through_config():
    config = sk.Config()
    assert config.curved_column_diffuse_rotation is False
    config.curved_column_diffuse_rotation = True
    assert config.curved_column_diffuse_rotation is True


@pytest.mark.parametrize(
    "options", [{"forcing_order": 1}, {"forcing_order": 2}, ROTATED]
)
def test_rotation_vanishes_in_the_plane_parallel_limit(options):
    # With the planet radius 1e9 m a ray turns by at most ~3e-3 rad (a grazing
    # ray through the atmosphere), so the emitters see the column's SZA.
    optics = scenes.add_aerosol(scenes.rayleigh_optics([450.0, 750.0]))
    c0 = np.cos(np.radians(80.0))
    rays = [
        sk.GroundViewingSolar(c0, np.radians(30.0), 0.7, 200000.0),
        sk.GroundViewingSolar(c0, np.radians(120.0), 0.4, 200000.0),
    ]
    kwargs = {"earth_radius_m": 1e9, "num_threads": 2}
    plain = _ms(optics, c0, rays, **kwargs)
    shifted = _ms(optics, c0, rays, **options, **kwargs)
    np.testing.assert_allclose(shifted, plain, rtol=1e-4)


def test_shifted_forcing_brightens_the_limb_near_the_terminator():
    # Light arriving from the sunward side was scattered where the sun is
    # higher and the direct beam less attenuated, so near the terminator the
    # shifted forcing brightens the diffuse field: at SZA 85 by several
    # percent, the second order pulling back from the first.
    optics = scenes.add_aerosol(scenes.rayleigh_optics([750.0]))
    c0 = np.cos(np.radians(85.0))
    rays = scenes.limb_rays(85.0, 0.0)
    kwargs = {"num_sza": 5, "num_threads": 2}
    plain = _ms(optics, c0, rays, **kwargs)
    first = _ms(optics, c0, rays, forcing_order=1, **kwargs)
    second = _ms(optics, c0, rays, forcing_order=2, **kwargs)
    assert np.all(first > plain * 1.02)
    assert np.all(second > plain * 1.02)
    assert np.all(second < first)


def test_rotation_matches_the_python_reference(monkeypatch):
    # One column, so only the rotation differs between the runs of each model.
    # Python: the forcing at every emitter's exact solar zenith angle with the
    # azimuth by quadrature, and the diffuse operator's K_1 and K_2 by
    # successive differences over five columns.  Changes in % of the multiple
    # scatter.  The models interpolate the source differently within a layer
    # (optical depth, altitude).  On these 2 km levels that leaves 6 % of the
    # forcing change and up to 0.040 of the diffuse one; on 1 km levels 3 % and
    # 0.019.
    fine = scenes.add_aerosol(scenes.rayleigh_optics([750.0]))[0]
    optics = {"k": fine["k"][::2], "ssa": fine["ssa"][::2], "beta": fine["beta"][::2]}
    monkeypatch.setattr(scenes, "ALT", scenes.ALT[::2])
    sza, relaz = 80.0, 60.0
    c0 = np.cos(np.radians(sza))
    rays = scenes.limb_rays(sza, relaz)
    engine = [
        _ms([optics], c0, rays, num_threads=2, **options)[0]
        for options in ({}, {"forcing_order": 4}, ROTATED)
    ]

    column = scenes.column(optics)
    solver = cc.CurvedColumnSolver(column, max_step=4000.0)
    table = shifted_forcing.TransmissionTable(
        column, np.radians(60.0), np.radians(100.0), spacing=np.radians(0.1)
    )
    theta = np.radians(sza + 0.5 * np.arange(-2, 3))
    solutions = []
    for t in theta:
        first, direct = shifted_forcing.first_order(
            solver, np.cos(t), ["exact"], table, num_phi=32
        )["exact"]
        solutions.append(solver.solve_forcing(np.cos(t), first, direct))
    fields = [
        solver.solve(c0),
        solutions[2],
        diffuse_rotation.correction(solver, solutions, theta),
    ]
    grid = np.array([c0])
    geometries = [scenes.limb_geometry(sza, relaz, t) for t in scenes.TAN]
    frozen, exact, diffuse = (
        np.array([scenes.los_ms_radiance(column, [f], grid, *g) for g in geometries])
        for f in fields
    )

    forcing_change = 100 * (engine[1] - engine[0]) / engine[0]
    diffuse_change = 100 * (engine[2] - engine[1]) / engine[0]
    assert np.max(np.abs(forcing_change)) > 0.5
    assert np.max(np.abs(diffuse_change)) > 0.1
    np.testing.assert_allclose(
        forcing_change, 100 * (exact - frozen) / frozen, atol=0.08
    )
    np.testing.assert_allclose(diffuse_change, 100 * diffuse / frozen, atol=0.045)


def test_limb_rotation_matches_successive_orders():
    # The converged reference of tools/curved_column/gate_rotation.py (three
    # grids refined separately): SZA 85 towards the sun, 750 nm, where the
    # default is up to 8 % low.
    stored = json.loads(gate_rotation.REFERENCE.read_text())
    reference = np.array(stored["85_0"])[1, :4]
    kwargs = {"spacing": 500.0, "num_sza": 17, "num_threads": 2}
    plain = gate_rotation.multiple_scatter(85, 0, "cc", **kwargs)[1, :4]
    rotated = gate_rotation.multiple_scatter(85, 0, "cc", **kwargs, **ROTATED)[1, :4]
    assert np.max(np.abs(plain / reference - 1.0)) > 0.05
    np.testing.assert_allclose(rotated, reference, rtol=6e-3)


@pytest.mark.parametrize("modis", [None, (0.3, 0.1, 0.05)])
def test_rotation_is_smooth_towards_an_overhead_sun(modis):
    # The solar azimuth is undefined at SZA 0 and cos(SZA) is stationary: the
    # fits and the diffuse correction must neither blow up nor jump there.
    optics = scenes.add_aerosol(scenes.rayleigh_optics([750.0]))
    change = []
    for sza in (0.0, 0.01, 0.5, 1.9, 2.1, 4.0):
        c0 = np.cos(np.radians(sza))
        rays = [sk.GroundViewingSolar(c0, 0.0, 0.6, 200000.0)]
        kwargs = {"num_threads": 2, "modis": modis}
        plain = _ms(optics, c0, rays, **kwargs)
        change.append(_ms(optics, c0, rays, **ROTATED, **kwargs) / plain - 1.0)
    change = np.ravel(change)
    assert np.max(np.abs(change)) < 1e-3
    assert np.max(np.abs(np.diff(change))) < 2e-4


def _logged_range_warning(capfd):
    captured = capfd.readouterr()
    return "is not accurate for solar zenith angles above 88 degrees" in (
        captured.out + captured.err
    )


@pytest.mark.parametrize(
    ("sza", "forcing_order", "warns"),
    [(87.9, 4, False), (89.0, 4, True), (89.0, 0, False)],
)
def test_forcing_warns_past_its_range(sza, forcing_order, warns, capfd):
    # Towards the sun the far end of a limb ray is several degrees further
    # round than its tangent point; only the tangent point counts.
    optics = scenes.rayleigh_optics([750.0])
    c0 = np.cos(np.radians(sza))
    rays = scenes.limb_rays(sza, 0.0)
    scenes.run_engine(
        optics, c0, rays, "cc", num_sza=3, num_threads=1, forcing_order=forcing_order
    )
    # spdlog on Windows writes to the stdout handle cached at start-up,
    # which capfd does not capture.
    if sys.platform != "win32":
        assert _logged_range_warning(capfd) == warns


@pytest.mark.skipif(sys.platform == "win32", reason="capfd misses spdlog there")
@pytest.mark.parametrize(("sza", "warns"), [(88.0, False), (88.04, True)])
def test_forcing_range_includes_its_end(sza, warns, capfd):
    # rounding puts the ground point of this view a little past 88 degrees
    c0 = np.cos(np.radians(sza))
    rays = [sk.GroundViewingSolar(c0, 0.7, 0.6, 200e3)]
    optics = scenes.rayleigh_optics([750.0])
    scenes.run_engine(optics, c0, rays, "cc", num_threads=1, forcing_order=4)
    assert _logged_range_warning(capfd) == warns


def test_an_isotropic_brdf_rotates_as_a_lambertian_surface():
    # Several azimuthal modes and an azimuth quadrature against one mode.
    optics = scenes.add_aerosol(scenes.rayleigh_optics([750.0]))
    c0 = np.cos(np.radians(80.0))
    rays = scenes.limb_rays(80.0, 30.0)
    kwargs = {"num_sza": 5, "num_threads": 2, **ROTATED}
    lambertian, _ = scenes.run_engine(optics, c0, rays, "cc", albedo=0.3, **kwargs)
    brdf, _ = scenes.run_engine(optics, c0, rays, "cc", modis=(0.3, 0, 0), **kwargs)
    np.testing.assert_allclose(brdf, lambertian, rtol=1e-8)


@pytest.mark.parametrize("options", [{"forcing_order": 2}, ROTATED])
def test_vector_rotation_without_polarisation_is_scalar(options):
    # Only a1: I of the vector calculation is the scalar one, so the vector
    # layout couples the azimuthal modes as the scalar one does.
    optics = scenes.add_aerosol(scenes.rayleigh_optics([750.0]))
    c0 = np.cos(np.radians(80.0))
    rays = scenes.limb_rays(80.0, 30.0)
    kwargs = {"num_sza": 5, "num_threads": 2, **options}
    scalar, _ = scenes.run_engine(optics, c0, rays, "cc", **kwargs)
    vector, _ = scenes.run_engine(optics, c0, rays, "cc", num_stokes=3, **kwargs)
    np.testing.assert_allclose(vector[..., 0], scalar, rtol=1e-12)


def test_vector_diffuse_rotation_matches_successive_orders():
    # Rayleigh, 450 nm, SZA 85, relative azimuth 90 on 2 km levels: the change
    # in I, Q and U (% of I) when successive orders' solar zenith angle grid is
    # widened from the lines of sight (one angle) to -/+ 16 degrees, i.e. when
    # its diffuse field starts to rotate.  110 directions, 17 and 33 columns
    # extrapolated in their spacing.  U changes sign with the coupling of the
    # sine modes.
    reference = np.array(
        [
            [-0.026, -0.038, -0.054, -0.065, -0.073],
            [-0.027, -0.035, -0.045, -0.051, -0.055],
            [0.054, 0.081, 0.118, 0.155, 0.189],
        ]
    )
    optics = scenes.rayleigh_optics([450.0], num_stokes=3)
    c0 = np.cos(np.radians(85.0))
    rays = scenes.limb_rays(85.0, 90.0)
    kwargs = {"num_sza": 2, "num_threads": 2, "num_stokes": 3, "forcing_order": 4}
    without, _ = scenes.run_engine(optics, c0, rays, "cc", **kwargs)
    rotated, _ = scenes.run_engine(
        optics, c0, rays, "cc", diffuse_rotation=True, **kwargs
    )
    change = 100 * (rotated - without)[0].T / without[0, :, 0]
    np.testing.assert_allclose(change, reference, atol=0.03)


def test_diffuse_rotation_rejects_derivatives():
    optics = scenes.rayleigh_optics([450.0])
    config = sk.Config()
    config.multiple_scatter_source = sk.MultipleScatterSource.CurvedColumn
    config.curved_column_forcing_order = 2
    config.curved_column_diffuse_rotation = True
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


@pytest.mark.parametrize(
    ("forcing", "ladder", "diffuse"), [(1, 1, False), (0, 0, True)]
)
def test_invalid_combinations_are_rejected(forcing, ladder, diffuse):
    # the ladder already contains the shift; the diffuse rotation needs it
    config = sk.Config()
    config.multiple_scatter_source = sk.MultipleScatterSource.CurvedColumn
    config.curved_column_forcing_order = forcing
    config.curved_column_ladder_orders = ladder
    config.curved_column_diffuse_rotation = diffuse
    geometry = scenes.geometry(0.5, sk.GeometryType.Spherical)
    viewing = sk.ViewingGeometry()
    viewing.add_ray(sk.GroundViewingSolar(0.5, 0.0, 0.8, 200000.0))
    with pytest.raises(RuntimeError, match="Failed to create Engine"):
        sk.Engine(config, geometry, viewing)


def _isotropic(beta1):
    """A conservative isotropic atmosphere, scale height 7 km, optical depth 0.2."""
    alt = scenes.ALT
    k = 0.2 / (7000.0 * (1 - np.exp(-alt[-1] / 7000.0))) * np.exp(-alt / 7000.0)
    beta = np.zeros((len(alt), 3))
    beta[:, 0] = 1.0
    beta[:, 1] = beta1
    return [{"k": k, "ssa": np.ones_like(k), "beta": beta}]


def test_ladder_keeps_the_mode_above_an_isotropic_phase_function():
    # Second order of the ladder for isotropic scattering goes through the
    # m = 1 streaming mode (0 -> 1 -> 0).  It must not vanish because no
    # Legendre moment above l = 0 is stored: a 1e-6 first moment, physically
    # the same atmosphere, gives the same correction.
    c0 = np.cos(np.radians(85.0))
    rays = [
        sk.TangentAltitudeSolar(t, np.radians(az), 600e3, c0)
        for az in (0.0, 180.0)
        for t in (10e3, 30e3)
    ]
    kwargs = {"num_sza": 9, "num_threads": 2, "albedo": 0.3}
    change = {}
    for beta1 in (0.0, 1e-6):
        optics = _isotropic(beta1)
        plain = _ms(optics, c0, rays, **kwargs)
        ladder = _ms(optics, c0, rays, ladder_orders=2, **kwargs)
        change[beta1] = ladder / plain - 1.0
    assert np.max(np.abs(change[0.0])) > 1e-3
    np.testing.assert_allclose(change[0.0], change[1e-6], atol=1e-6)
