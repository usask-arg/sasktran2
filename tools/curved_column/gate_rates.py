"""Gate 5: how fast would a matrix-free two-level source iteration converge?

Spectral radius of the error-propagation matrix of
  * plain source iteration  x <- K x + q, and
  * one source-iteration sweep followed by an exact solve restricted to the
    Legendre orders l <= l_c (and the ground unknown),
per azimuthal mode.  Iterations to reach a tolerance = log(tol) / log(radius).

Run:  python tools/curved_column/gate_rates.py
"""

from __future__ import annotations

import time

import curved_column as cc
import numpy as np


def rates(solver, exact_orders=(1, 2, 3), max_modes=8):
    """Rows of (m, plain radius, radius for each entry of exact_orders)."""
    n = len(solver.col.altitudes)
    num_legendre = solver.col.legendre.shape[1]
    rows = []
    for m in range(min(solver.num_modes, max_modes)):
        system = np.linalg.inv(solver._lu[m])  # I - K
        size = system.shape[0]
        kernel = np.eye(size) - system
        order = np.concatenate(
            [np.tile(np.arange(m, num_legendre), n), [-1] if m == 0 else []]
        ).astype(int)
        row = [m, float(np.max(np.abs(np.linalg.eigvals(kernel))))]
        for cutoff in exact_orders:
            low = np.nonzero(order <= cutoff)[0]
            if len(low) == 0:
                row.append(row[1])
                continue
            coarse = np.zeros((size, size))
            coarse[np.ix_(low, low)] = np.linalg.inv(system[np.ix_(low, low)])
            row.append(
                float(
                    np.max(
                        np.abs(
                            np.linalg.eigvals((np.eye(size) - coarse @ system) @ kernel)
                        )
                    )
                )
            )
        rows.append(row)
    return rows


if __name__ == "__main__":
    z = np.arange(0, 65001, 1000.0)
    n = len(z)
    for label, tau_r, tau_a, g, albedo, nmom in (
        ("Rayleigh only, 350 nm", 0.63, 0.0, 0.0, 0.3, 3),
        ("UV Rayleigh + haze", 0.63, 0.85, 0.7, 0.3, 16),
        ("thick cloud-like layer", 0.10, 8.0, 0.85, 0.8, 16),
    ):
        k_r = tau_r / 8.0e3 * np.exp(-z / 8.0e3)
        k_a = np.exp(-0.5 * ((z - 3e3) / 1.5e3) ** 2)
        k_a *= tau_a / np.trapezoid(k_a, z)
        l = np.arange(nmom)
        beta_r = np.zeros(nmom)
        beta_r[0], beta_r[2] = 1.0, 0.5
        k = k_r + k_a
        beta = (k_r[:, None] * beta_r + k_a[:, None] * ((2 * l + 1) * g**l)) / k[
            :, None
        ]
        start = time.time()
        solver = cc.CurvedColumnSolver(
            cc.Column(6372000.0, z, k, np.ones(n), beta, albedo), n_core=16
        )
        print(
            f"\n{label}: optical depth {np.trapezoid(k, z):.2f}, albedo {albedo}, {nmom} moments; "
            f"dense build {time.time() - start:.2f} s; {solver.rays.n_nodes} nodes, "
            f"{len(solver.rays.seg_from)} segments, {len(solver.rays.sub_c)} sub-steps"
        )
        print("   m   plain   exact l<=1   exact l<=2   exact l<=3")
        for m, plain, r1, r2, r3 in rates(solver):
            print(f"  {m:2d}  {plain:.4f}     {r1:.4f}       {r2:.4f}       {r3:.4f}")
