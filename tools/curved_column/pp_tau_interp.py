"""Python-reference test: source interpolated linearly in optical depth instead of altitude.

The curved-column sweep (curved_column._substeps / build_rays, and the C++
ColumnOperator) gives each sub-step the source (1 - f) J_j + f J_{j+1} with f
the ALTITUDE fraction of its level interval.  Variant "tau" uses the vertical
optical-depth fraction f_tau = tau(z_j -> z) / tau(z_j -> z_j+1) instead
(extinction linear in altitude between levels).  Same scene, rays and TOA
output as pp_forcing_interp.py; 1 km levels.
Run: python tools/curved_column/pp_tau_interp.py [scale] [dz_fine]
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import curved_column as cc
import numpy as np
import pp_forcing_interp as pf

_build_rays = cc.build_rays


def build_rays_tau(col, n_core=16, max_step=2.0e3):
    rays = _build_rays(col, n_core=n_core, max_step=max_step)
    z, k = col.altitudes, col.extinction
    seg_of_sub = np.repeat(np.arange(len(rays.seg_from)), np.diff(rays.seg_ptr))
    j = rays.seg_layer[seg_of_sub]
    dz = z[j + 1] - z[j]
    x = rays.sub_frac * dz
    tau_x = k[j] * x + 0.5 * (k[j + 1] - k[j]) * x**2 / dz
    tau_l = 0.5 * (k[j] + k[j + 1]) * dz
    rays.sub_frac = np.clip(tau_x / tau_l, 0.0, 1.0)
    return rays


if __name__ == "__main__":
    scale = float(sys.argv[1]) if len(sys.argv) > 1 else 26.0
    dz = float(sys.argv[2]) if len(sys.argv) > 2 else 250.0
    mus, relaz = (0.5, 0.9), (0.0, 90.0, 180.0)
    coarse = pf.pr.ALT1
    fine = np.unique(np.concatenate([np.arange(0, 6000, dz), coarse]))
    res = {}
    s, sol = pf.solve(coarse, scale, "linT", nmodes=8)
    res["alt"] = pf.toa(s, sol, mus, relaz)
    cc.build_rays = build_rays_tau
    try:
        s, sol = pf.solve(coarse, scale, "linT", nmodes=8)
        res["tau"] = pf.toa(s, sol, mus, relaz)
        s, sol = pf.solve(coarse, scale, "expT", nmodes=8)
        res["tau_expT"] = pf.toa(s, sol, mus, relaz)
        s, sol = pf.solve(fine, scale, "expT", nmodes=8)
        res["fine_tau_expT"] = pf.toa(s, sol, mus, relaz)
    finally:
        cc.build_rays = _build_rays
    s, sol = pf.solve(fine, scale, "expT", nmodes=8)
    res["fine_expT"] = pf.toa(s, sol, mus, relaz)
    print(
        f"scale {scale}: TOA total radiance, % vs fine ({dz} m BL levels, altitude interpolation, exact T)"
    )
    for i, (mu, az, ref) in enumerate(res["fine_expT"]):
        row = "  ".join(
            f"{k}: {100 * (res[k][i][2] - ref) / ref:+7.3f}"
            for k in ("alt", "tau", "tau_expT", "fine_tau_expT")
        )
        print(f" mu {mu:.4f} relaz {az:5.0f}  {row}")


def against_truth(scale=26.0, n_core=32, level_sets=None):
    """TOA total radiance of the Python solver (all modes) against the engine truth
    (do_full, 32 streams, 25 m layers, plane-parallel) at the same directions.

    Rows: (label, mu, relaz, % difference)."""
    import sasktran2 as sk

    pr = pf.pr
    if level_sets is None:
        level_sets = {
            "1km": pr.ALT1,
            "500m": np.unique(np.concatenate([np.arange(0, 6000, 500.0), pr.ALT1])),
        }
    mus, relaz = (0.5, 0.9), (0.0, 90.0, 180.0)
    rows, sols = [], {}
    for name, levels in level_sets.items():
        for interp in ("alt", "tau"):
            cc.build_rays = build_rays if interp == "alt" else build_rays_tau
            try:
                s, sol = pf.solve(levels, scale, "linT", n_core=n_core)
            finally:
                cc.build_rays = _build_rays
            sols[f"{name}/{interp}"] = pf.toa(s, sol, mus, relaz)
    first = next(iter(sols.values()))
    alt = pr.grid(25.0, dz_mid=250.0)
    pr.RAYS[:] = [(az, mu) for mu, az, _ in first]
    truth = pr.run(pr.optics(alt, scale), alt, "do_full", pp=True, num_streams=32)
    for key, vals in sols.items():
        for i, (mu, az, v) in enumerate(vals):
            rows.append((key, mu, az, 100 * (v - truth[i]) / truth[i]))
    return rows


build_rays = _build_rays
