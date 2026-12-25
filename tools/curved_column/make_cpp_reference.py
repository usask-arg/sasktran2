"""Print the reference numbers used by the C++ unit tests of the curved-column kernel.

Run:  python tools/curved_column/make_cpp_reference.py
The case is deliberately tiny (5 levels, 4 core rays, 3 Legendre moments) so the
C++ port can be compared entry by entry.  The source is interpolated in vertical
optical depth within a layer, as the C++ operator does.
"""

from __future__ import annotations

import curved_column as cc
import numpy as np
import pp_tau_interp

RADIUS = 6372000.0
ALTITUDES = np.array([0.0, 10e3, 20e3, 30e3, 40e3])
EXTINCTION = 2.0e-5 * np.exp(-ALTITUDES / 8.0e3)
SSA = np.array([0.90, 0.92, 0.94, 0.96, 0.98])
LEGENDRE = np.tile(np.array([1.0, 0.3, 0.5]), (len(ALTITUDES), 1))
ALBEDO = 0.4
COS_SZA = 0.6
N_CORE = 4
MAX_STEP = 2.0e3


def cpp(name, values):
    body = ", ".join(f"{v:.15e}" for v in np.atleast_1d(values))
    return f"const std::vector<double> {name} = {{{body}}};"


if __name__ == "__main__":
    col = cc.Column(RADIUS, ALTITUDES, EXTINCTION, SSA, LEGENDRE, ALBEDO)
    cc.build_rays = pp_tau_interp.build_rays_tau
    solver = cc.CurvedColumnSolver(col, n_core=N_CORE, max_step=MAX_STEP)
    rays = solver.rays
    transmission = cc.solar_transmission(col, COS_SZA, MAX_STEP)
    sol = solver.solve(COS_SZA, transmission=transmission)
    n = len(ALTITUDES)
    print(f"// nodes {rays.n_nodes}, segments {len(rays.seg_from)}")
    print(cpp("extinction", EXTINCTION))
    print(cpp("transmission", transmission))
    print(
        cpp("sum_w", [rays.node_weight[rays.node_level == j].sum() for j in range(n)])
    )
    print(
        cpp(
            "sum_w_mu2",
            [
                (rays.node_weight * rays.node_mu**2)[rays.node_level == j].sum()
                for j in range(n)
            ],
        )
    )
    print(
        cpp(
            "sum_w_abs_mu",
            [
                (rays.node_weight * np.abs(rays.node_mu))[rays.node_level == j].sum()
                for j in range(n)
            ],
        )
    )
    print(cpp("seg_trans_first4", rays.seg_trans[:4]))
    print(cpp("seg_trans_sum", [rays.seg_trans.sum()]))
    for m in range(3):
        for li in range(3 - m):
            print(cpp(f"psi_m{m}_l{m + li}", sol.psi[m][:, li]))
    print(
        cpp(
            "ground_radiance_direct",
            [sol.ground_radiance - sol.ground_radiance_diffuse],
        )
    )
    print(cpp("ground_radiance_diffuse", [sol.ground_radiance_diffuse]))
