"""Plane-parallel residual study (see pp_residual.py). Needs pp_diag_env.patch applied and built for CC_DIAG_* overrides. Run from the repo root."""

from __future__ import annotations
import sys

sys.path.insert(0, "tools/curved_column")
import pp_tau_interp as pt

for scale in (3.0, 26.0):
    rows = pt.against_truth(scale)
    print(
        f"scale {scale}: Python CC (32 core, all modes) TOA total vs do_full truth, %"
    )
    keys = sorted({r[0] for r in rows}, key=lambda k: [r[0] for r in rows].index(k))
    for k in keys:
        d = [r[3] for r in rows if r[0] == k]
        print(f"  {k:10s} " + " ".join(f"{x:+7.3f}" for x in d), flush=True)
