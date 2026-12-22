"""Plane-parallel residual study (see pp_residual.py). Needs pp_diag_env.patch applied and built for CC_DIAG_* overrides. Run from the repo root."""

from __future__ import annotations
import sys
import time

sys.path.insert(0, "tools/curved_column")
import pp_residual as pr
import numpy as np

scale = float(sys.argv[1])
atm = pr.grid(50.0)
ref = pr.ms(pr.grid(25.0, dz_mid=250.0), scale, "do_full", num_streams=32)


def lv(dz):
    return pr.grid(dz) if dz < 1000 else pr.ALT1


def show(label, **kw):
    t = time.time()
    v = pr.ms(kw.pop("alt", atm), scale, "cc", **kw)
    d = 100 * (v - ref) / ref
    print(
        f"  {label:48s} max|%| {np.abs(d).max():6.3f} mean {d.mean():+6.3f}  per-ray {np.array2string(d, precision=2)}  {time.time() - t:.1f}s",
        flush=True,
    )


print(f"=== scale {scale}: CC vs do_full(32, 25 m); atmosphere 50 m in BL ===")
show(
    "diag check: num_core 8 (1 km levels)",
    cc_levels=pr.ALT1,
    env={"CC_DIAG_NUM_CORE": 8},
)
for dz in (1000, 500, 250, 100):
    show(f"levels {dz} m in BL", cc_levels=lv(dz))
show("levels 1 km, atmosphere 1 km (gate)", alt=pr.ALT1)
L = lv(100)
for k, v in (
    ("CC_DIAG_NUM_CORE", 32),
    ("CC_DIAG_NUM_CORE", 64),
    ("CC_DIAG_TANGENT_STRIDE", 1),
    ("CC_DIAG_MAX_SUBSTEP", 2000),
    ("CC_DIAG_MAX_DTAU", 0.05),
    ("CC_DIAG_MAX_SUB_PER_SEG", 1024),
):
    show(f"levels 100 m + {k}={v}", cc_levels=L, env={k: v})
show(
    "levels 100 m + dtau .02, persg 4096",
    cc_levels=L,
    env={"CC_DIAG_MAX_DTAU": 0.02, "CC_DIAG_MAX_SUB_PER_SEG": 4096},
)
show(
    "levels 100 m + core 64 + dtau .02 persg 4096",
    cc_levels=L,
    env={
        "CC_DIAG_NUM_CORE": 64,
        "CC_DIAG_MAX_DTAU": 0.02,
        "CC_DIAG_MAX_SUB_PER_SEG": 4096,
    },
)
show(
    "levels 1 km + core 64 + dtau .02 persg 4096",
    cc_levels=pr.ALT1,
    env={
        "CC_DIAG_NUM_CORE": 64,
        "CC_DIAG_MAX_DTAU": 0.02,
        "CC_DIAG_MAX_SUB_PER_SEG": 4096,
    },
)
