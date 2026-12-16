"""Regression tests for the curved-column reference solver in tools/curved_column.

The reference solver is the specification for the C++ port; these tests pin it
to an independent oracle, to plane-parallel discrete ordinates, and to the
numbers that the C++ unit tests use.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools" / "curved_column"))

import curved_column as cc
import gate_oracle
import gate_plane_parallel
import make_cpp_reference as small


def test_level_quadrature_integrates_low_order_polynomials():
    z = np.arange(0.0, 80001.0, 1000.0)
    col = cc.Column(
        6371000.0,
        z,
        1e-5 * np.exp(-z / 7e3),
        np.ones(len(z)),
        np.ones((len(z), 1)),
        0.3,
    )
    rays = cc.build_rays(col, n_core=16)
    assert rays.n_nodes == len(z) ** 2 + 2 * len(z) * 16
    for level in range(1, len(z)):
        on_level = rays.node_level == level
        w, mu = rays.node_weight[on_level], rays.node_mu[on_level]
        assert abs(w.sum() - 2.0) < 1e-3
        assert abs((w * mu**2).sum() - 2.0 / 3.0) < 1e-5
        assert abs((w * np.abs(mu)).sum() - 1.0) < 1e-12


def test_isotropic_source_matches_brute_force_oracle():
    for source_error, ground_error in gate_oracle.errors(
        0.3, 0.3, sza_deg=(60.0, 85.0)
    ).values():
        assert source_error < 0.1
        assert abs(ground_error) < 0.02


def test_plane_parallel_limit_matches_discrete_ordinates():
    for _, _, engine, solver, wrong_azimuth in gate_plane_parallel.differences(
        "rayleigh"
    ):
        assert abs(solver - engine) / engine < 2e-3
        # the other azimuth convention must be clearly distinguishable
        assert abs(wrong_azimuth - engine) / engine > 0.03


def test_small_case_matches_numbers_used_by_cpp_tests():
    col = cc.Column(
        small.RADIUS,
        small.ALTITUDES,
        small.EXTINCTION,
        small.SSA,
        small.LEGENDRE,
        small.ALBEDO,
    )
    solver = cc.CurvedColumnSolver(col, n_core=small.N_CORE, max_step=small.MAX_STEP)
    transmission = cc.solar_transmission(col, small.COS_SZA, small.MAX_STEP)
    sol = solver.solve(small.COS_SZA, transmission=transmission)

    assert solver.rays.n_nodes == 65
    assert len(solver.rays.seg_from) == 52
    np.testing.assert_allclose(
        transmission,
        [
            7.426174615759608e-01,
            9.195692648602145e-01,
            9.776722746250853e-01,
            9.949757259457823e-01,
            1.0,
        ],
        rtol=1e-12,
    )
    np.testing.assert_allclose(
        sol.psi[0][:, 0],
        [
            5.660486497882565e-02,
            5.107178887366311e-02,
            4.477123818337168e-02,
            4.143119302795718e-02,
            3.929594747944669e-02,
        ],
        rtol=1e-10,
    )
    np.testing.assert_allclose(
        sol.psi[1][:, 0],
        [
            2.984517452072316e-03,
            1.900668844371037e-03,
            9.022390265973623e-04,
            4.448409224650829e-04,
            2.046217699628772e-04,
        ],
        rtol=1e-10,
    )
    np.testing.assert_allclose(
        sol.psi[2][:, 0],
        [
            1.281486544557373e-03,
            1.891457112378439e-03,
            1.590026836722371e-03,
            1.369789519869765e-03,
            1.205996862376940e-03,
        ],
        rtol=1e-10,
    )
    np.testing.assert_allclose(
        sol.ground_radiance_diffuse, 1.227245667579857e-02, rtol=1e-10
    )
