"""Plane-parallel residual study (see pp_residual.py). Needs pp_diag_env.patch applied and built for CC_DIAG_* overrides. Run from the repo root."""

from __future__ import annotations
import sys
import time

sys.path.insert(0, "tools/curved_column")
import pp_residual as pr
import numpy as np

np.set_printoptions(precision=4, suppress=True)
for scale in (3.0, 26.0):
    print(f"=== scale {scale}  (scene linear1km) ===", flush=True)
    G = {
        "1km": pr.ALT1,
        "250m": pr.grid(250.0),
        "100m": pr.grid(100.0),
        "50m": pr.grid(50.0),
        "25m": pr.grid(25.0, dz_mid=250.0),
    }
    ref = pr.ms(G["25m"], scale, "do_full", num_streams=32)
    print("ref = do_full 32 streams, 25 m grid; MS ref:", ref)
    for g in G:
        for src in ("do", "do_full"):
            for ns in (16, 32):
                t = time.time()
                v = pr.ms(G[g], scale, src, num_streams=ns)
                print(
                    f"  {src:8s} ns={ns:2d} grid={g:5s} ({len(G[g])} lv): vs ref {pr.pct(v, ref)}  {time.time() - t:.1f}s",
                    flush=True,
                )
    for g in ("1km", "250m", "100m", "50m"):
        v = pr.ms(G[g], scale, "cc")
        print(
            f"  cc (levels=atm grid) grid={g:5s}: vs ref {pr.pct(v, ref)}", flush=True
        )
