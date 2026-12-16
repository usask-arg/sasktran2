"""One engine reused across atmospheres whose derivative layouts differ.

Sources keep per-engine memory between calculations, sized for the derivatives
of the atmosphere they last saw.  Every result from a reused engine has to
match a fresh engine on the same atmosphere.
"""

from __future__ import annotations

import numpy as np
import pytest
import sasktran2 as sk

ALTITUDES_M = np.arange(0.0, 40_001.0, 4_000.0)
WAVELENGTHS_NM = np.array([510.0, 690.0])
NUM_MOMENTS = 6

# no derivatives, derivatives with the phase moments, and derivatives
# without them (fewer scattering derivative groups, so a different layout)
ATMOSPHERE_KINDS = {
    "none": {"calculate_derivatives": False},
    "full": {"calculate_derivatives": True, "legendre_derivative": True},
    "no_legendre": {"calculate_derivatives": True, "legendre_derivative": False},
}

SEQUENCES = [
    ["none", "full", "no_legendre", "none"],
    ["no_legendre", "full", "none", "full"],
]

CASES = [
    "do_spherical",
    "do_spherical_2_threads",
    "do_spherical_3_sza",
    "do_spherical_stokes_3",
    "do_plane_parallel",
    "do_pseudo_spherical",
    "do_single_scatter_flux",
    "twostream",
    "successive_orders",
    "successive_orders_legacy_do_init",
    "curved_column",
]


def _scene(case):
    config = sk.Config()
    config.num_threads = 1
    config.num_streams = 4
    config.num_singlescatter_moments = NUM_MOMENTS
    config.multiple_scatter_source = sk.MultipleScatterSource.DiscreteOrdinates
    geometry_type = sk.GeometryType.Spherical
    flux = False

    if case == "do_spherical_2_threads":
        # each thread keeps its own memory
        config.num_threads = 2
    elif case == "do_spherical_3_sza":
        config.num_sza = 3
    elif case == "do_spherical_stokes_3":
        config.num_stokes = 3
    elif case == "do_plane_parallel":
        geometry_type = sk.GeometryType.PlaneParallel
    elif case == "do_pseudo_spherical":
        geometry_type = sk.GeometryType.PseudoSpherical
    elif case == "do_single_scatter_flux":
        config.single_scatter_source = sk.SingleScatterSource.DiscreteOrdinates
        geometry_type = sk.GeometryType.PlaneParallel
        flux = True
    elif case == "twostream":
        config.num_streams = 2
        config.num_sza = 3
        config.do_backprop = True
        config.single_scatter_source = sk.SingleScatterSource.NoSource
        config.multiple_scatter_source = sk.MultipleScatterSource.TwoStream
    elif case == "successive_orders":
        config.num_streams = NUM_MOMENTS
        config.multiple_scatter_source = sk.MultipleScatterSource.SuccessiveOrders
    elif case == "successive_orders_legacy_do_init":
        # initialised by the discrete ordinates solver
        config.num_streams = NUM_MOMENTS
        config.multiple_scatter_source = sk.MultipleScatterSource.SuccessiveOrdersLegacy
        config.init_successive_orders_with_discrete_ordinates = True
    elif case == "curved_column":
        config.num_streams = NUM_MOMENTS
        config.multiple_scatter_source = sk.MultipleScatterSource.CurvedColumn

    geometry = sk.Geometry1D(
        0.55,
        0.15,
        6_372_000.0,
        ALTITUDES_M,
        sk.InterpolationMethod.LinearInterpolation,
        geometry_type,
    )
    viewing = sk.ViewingGeometry()
    if geometry_type == sk.GeometryType.Spherical:
        viewing.add_ray(sk.TangentAltitudeSolar(11_000.0, -0.4, 100_000.0, 0.55))
    viewing.add_ray(sk.GroundViewingSolar(0.55, 0.3, 0.7, 100_000.0))
    if flux:
        viewing.add_flux_observer(sk.FluxObserverSolar(0.55, 20_000.0))
    return config, geometry, viewing


def _atmosphere(config, geometry, kind):
    atmosphere = sk.Atmosphere(
        geometry, config, wavelengths_nm=WAVELENGTHS_NM, **ATMOSPHERE_KINDS[kind]
    )
    atmosphere.storage.total_extinction[:] = (
        3.0e-5 * np.exp(-ALTITUDES_M / 7_600.0)[:, np.newaxis] + 2.0e-9
    ) * np.array([0.9, 1.1])[np.newaxis, :]
    atmosphere.storage.ssa[:] = 0.9
    for degree in range(NUM_MOMENTS):
        atmosphere.leg_coeff.a1[degree] = (2 * degree + 1) * 0.6**degree
    if config.num_stokes == 3:
        atmosphere.leg_coeff.a2[2] = 3.0
        atmosphere.leg_coeff.a3[2] = 0.4
        atmosphere.leg_coeff.b1[2] = -np.sqrt(6.0) / 2.0
    atmosphere.surface.albedo[:] = 0.12
    return atmosphere


@pytest.mark.parametrize("sequence", SEQUENCES, ids=["-".join(s) for s in SEQUENCES])
@pytest.mark.parametrize("case", CASES)
def test_reused_engine_matches_fresh_engine(case, sequence):
    config, geometry, viewing = _scene(case)
    engine = sk.Engine(config, geometry, viewing)
    # successive orders starts from the previous solution, so a reused engine
    # agrees with a fresh one to the convergence tolerance only
    rtol = 1e-6 if case == "successive_orders" else 1e-10

    for kind in sequence:
        reused = engine.calculate_radiance(_atmosphere(config, geometry, kind))
        fresh = sk.Engine(config, geometry, viewing).calculate_radiance(
            _atmosphere(config, geometry, kind)
        )

        assert set(reused.data_vars) == set(fresh.data_vars)
        for name in fresh.data_vars:
            expected = fresh[name].to_numpy()
            np.testing.assert_allclose(
                reused[name].to_numpy(),
                expected,
                rtol=rtol,
                atol=rtol * np.abs(expected).max(),
                err_msg=f"{name} after switching to {kind}",
            )
