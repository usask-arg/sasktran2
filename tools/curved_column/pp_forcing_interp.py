"""Python-reference test: how the first-order forcing is interpolated between levels.

The curved-column operator (curved_column.CurvedColumnSolver.first_order and
the C++ ColumnOperator) takes the direct-beam transmission T at the levels and
integrates W_l = H @ (ssa beta_l T): ssa beta_l T is linear in ALTITUDE between
levels.  In a thick boundary layer T varies by a large factor across one level
interval.  Variant "exactT" keeps ssa beta_l linear but evaluates T exactly at
every sub-step (equivalently: the slant optical depth, not T, is linear).

Planet radius 1e9 m (plane-parallel to ~1e-4), scene "linear1km" of
pp_residual.py.  Prints the TOA total radiance (first order + multiple scatter,
mode sum at the requested azimuths) at upward core directions for:
  linT  levels at 1 km, T linear (what the code does)
  expT  levels at 1 km, T exact at sub-steps
  fine  levels at dz_fine in the boundary layer, T linear
Run: python tools/curved_column/pp_forcing_interp.py [scale] [dz_fine]
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import curved_column as cc
import numpy as np
import pp_residual as pr
import scenes

R = 1e9


def transmission_fn(col, cos_sza):
    """Exact plane-parallel direct-beam transmission T(z) for piecewise-linear extinction."""
    z = col.altitudes
    k = col.extinction
    seg = 0.5 * (k[1:] + k[:-1]) * np.diff(z)
    tau_lvl = np.concatenate(
        [np.cumsum(seg[::-1])[::-1], [0.0]]
    )  # vertical OD above level

    def T(zq):
        zq = np.asarray(zq, float)
        j = np.clip(np.searchsorted(z, zq) - 1, 0, len(z) - 2)
        dz = z[j + 1] - z[j]
        f = (zq - z[j]) / dz
        kq = k[j] + f * (k[j + 1] - k[j])
        # OD from zq to z[j+1] (trapezoid exact for linear k)
        part = 0.5 * (kq + k[j + 1]) * (z[j + 1] - zq)
        return np.exp(-(tau_lvl[j + 1] + part) / cos_sza)

    return T


def exact_T_response(solver, Tfn):
    """Isotropic m=0 response H' whose sub-step weights carry T(z_q)/T(level)."""
    rays, col = solver.rays, solver.col
    n = len(col.altitudes)
    z = col.altitudes
    Tl = Tfn(z)
    seg_of_sub = np.repeat(np.arange(len(rays.seg_from)), np.diff(rays.seg_ptr))
    j0 = rays.seg_layer[seg_of_sub]
    zq = z[j0] + rays.sub_frac * (z[j0 + 1] - z[j0])
    Tq = Tfn(zq)
    lo = rays.sub_c * (1 - rays.sub_frac) * Tq / Tl[j0]
    hi = rays.sub_c * rays.sub_frac * Tq / Tl[j0 + 1]
    lo = np.add.reduceat(lo, rays.seg_ptr[:-1])
    hi = np.add.reduceat(hi, rays.seg_ptr[:-1])
    H = np.zeros((rays.n_nodes, n))
    for s in range(len(rays.seg_from)):
        a, b, j = rays.seg_from[s], rays.seg_to[s], rays.seg_layer[s]
        H[b] = rays.seg_trans[s] * H[a]
        H[b, j] += lo[s]
        H[b, j + 1] += hi[s]
    return H, Tl


def first_order_with(solver, cos_sza, H, T):
    col, rays = solver.col, solver.rays
    GB = solver._response[0][1]
    b_direct = col.albedo / np.pi * cos_sza * T[0]
    L = col.legendre.shape[1]
    out = []
    for m in range(solver.num_modes):
        radiance = np.zeros(rays.n_nodes)
        for l in range(m, L):
            W = H @ (col.ssa * col.legendre[:, l] * T)
            radiance += (
                (-1.0) ** l * cc.pbar(l, m, rays.node_mu) * cc.pbar(l, m, cos_sza) * W
            )
        radiance *= (2.0 - (m == 0)) / (4.0 * np.pi)
        if m == 0:
            radiance += GB * b_direct
        out.append(radiance)
    return out, b_direct


def toa(solver, sol, mus, relaz_deg):
    """TOA radiance at upward core directions nearest to mus, azimuth relaz (phi = pi - relaz)."""
    rays = solver.rays
    top = len(solver.col.altitudes) - 1
    nodes = np.array(
        [
            n
            for n in range(rays.n_nodes)
            if rays.node_level[n] == top and rays.node_mu[n] > 0.05
        ]
    )
    out = []
    for mu in mus:
        n = nodes[np.argmin(np.abs(rays.node_mu[nodes] - mu))]
        for relaz in relaz_deg:
            phi = np.pi - np.radians(relaz)
            out.append(
                (
                    rays.node_mu[n],
                    relaz,
                    sum(
                        sol.node_radiance[m][n] * np.cos(m * phi)
                        for m in range(solver.num_modes)
                    ),
                )
            )
    return out


def solve(levels, scale, variant, n_core=16, max_step=2000.0, nmodes=None):
    o = pr.optics(levels, scale)[0]
    col = cc.Column(R, levels, o["k"], o["ssa"], o["beta"], scenes.ALBEDO)
    solver = cc.CurvedColumnSolver(
        col, n_core=n_core, max_step=max_step, max_modes=nmodes
    )
    Tfn = transmission_fn(col, pr.C0)
    if variant == "linT":
        T = Tfn(levels)
        sol = solver.solve(pr.C0, transmission=T)
    else:
        H, T = exact_T_response(solver, Tfn)
        first, bd = first_order_with(solver, pr.C0, H, T)
        sol = solver.solve_forcing(pr.C0, first, bd)
    return solver, sol


if __name__ == "__main__":
    scale = float(sys.argv[1]) if len(sys.argv) > 1 else 26.0
    dz = float(sys.argv[2]) if len(sys.argv) > 2 else 250.0
    mus, relaz = (0.5, 0.9), (0.0, 90.0, 180.0)
    coarse = pr.ALT1
    fine = np.unique(np.concatenate([np.arange(0, 6000, dz), coarse]))
    res = {}
    for name, lv, var in (
        ("linT", coarse, "linT"),
        ("expT", coarse, "expT"),
        ("fine", fine, "linT"),
        ("fine_expT", fine, "expT"),
    ):
        s, sol = solve(lv, scale, var, nmodes=8)
        res[name] = toa(s, sol, mus, relaz)
        print(name, "done", flush=True)
    print(f"scale {scale}, fine dz {dz} m: TOA total radiance; % vs fine_expT")
    for i, (mu, az, ref) in enumerate(res["fine_expT"]):
        row = "  ".join(
            f"{k}: {100 * (res[k][i][2] - ref) / ref:+7.3f}"
            for k in ("linT", "expT", "fine")
        )
        print(f" mu {mu:.4f} relaz {az:5.0f}  ref {ref:.5e}  {row}")
