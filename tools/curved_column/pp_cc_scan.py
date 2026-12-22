"""Plane-parallel residual study (see pp_residual.py). Needs pp_diag_env.patch applied and built for CC_DIAG_* overrides. Run from the repo root."""

from __future__ import annotations
import sys
import time

sys.path.insert(0, "tools/curved_column")
import pp_residual as pr
import numpy as np

for scale in (1.0, 3.0, 26.0):
    atm = pr.grid(50.0)
    ref = pr.ms(pr.grid(25.0, dz_mid=250.0), scale, "do_full", num_streams=32)
    do1 = pr.ms(pr.ALT1, scale, "do")
    print(
        f"=== scale {scale}: CC (atmosphere 50 m BL) vs do_full(32, 25 m); DO(16, 1 km) is {pr.pct(do1, ref)} ===",
        flush=True,
    )
    print("  BL level dz \\ core:   " + "".join(f"{c:>22d}" for c in (8, 16, 32, 64)))
    for dz in (1000, 500, 250, 100, 50):
        L = pr.grid(dz) if dz < 1000 else pr.ALT1
        cells = []
        for c in (8, 16, 32, 64):
            v = pr.ms(atm, scale, "cc", cc_levels=L, env={"CC_DIAG_NUM_CORE": c})
            d = 100 * (v - ref) / ref
            cells.append(f"{np.abs(d).max():7.3f} ({d.mean():+7.3f})")
        print(
            f"  {dz:6d} m ({len(L):3d} lv)  " + "".join(f"{x:>22s}" for x in cells),
            flush=True,
        )
