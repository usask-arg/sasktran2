"""Plane-parallel residual study (see pp_residual.py). Needs pp_diag_env.patch applied and built for CC_DIAG_* overrides. Run from the repo root."""

from __future__ import annotations
import sys
import time

sys.path.insert(0, "tools/curved_column")
import pp_residual as pr
import numpy as np

scale = 26.0
ref = pr.ms(
    pr.grid(25.0, dz_mid=250.0), scale, "do_full", scene="analytic", num_streams=32
)
print("analytic scene scale 26, vs do_full(32, 25 m):")
print(
    "  DO 16, atm 1 km          ",
    pr.pct(pr.ms(pr.ALT1, scale, "do", scene="analytic"), ref),
)
print(
    "  DO 16, atm 250 m         ",
    pr.pct(pr.ms(pr.grid(250.0), scale, "do", scene="analytic"), ref),
)
atm = pr.grid(50.0)
for dz in (1000, 250, 100):
    L = pr.grid(dz) if dz < 1000 else pr.ALT1
    for c in (16, 32):
        print(
            f"  CC atm 50 m, levels {dz} m, core {c}",
            pr.pct(
                pr.ms(
                    atm,
                    scale,
                    "cc",
                    scene="analytic",
                    cc_levels=L,
                    env={"CC_DIAG_NUM_CORE": c},
                ),
                ref,
            ),
            flush=True,
        )
print(
    "CC cost (1 thread, 1 wavelength, scale 26, atm 50 m BL; seconds incl. engine construction, best of 3)"
)
opt = pr.optics(atm, scale)
for dz in (1000, 500, 250, 100):
    L = pr.grid(dz) if dz < 1000 else pr.ALT1
    for c in (16, 32):
        ts = []
        for _ in range(3):
            t = time.time()
            pr.run(
                opt, atm, "cc", cc_levels=L, num_threads=1, env={"CC_DIAG_NUM_CORE": c}
            )
            ts.append(time.time() - t)
        print(f"  levels {dz:5d} m ({len(L)} lv) core {c}: {min(ts):.3f} s", flush=True)
ts = []
for _ in range(3):
    t = time.time()
    pr.run(opt, atm, "none", num_threads=1)
    ts.append(time.time() - t)
print(f"  single scatter only: {min(ts):.3f} s")
