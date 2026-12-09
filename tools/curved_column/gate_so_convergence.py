"""Gate 4: which solver is converged?  Successive orders vs its direction count, and the
tangent-ray solver vs its own resolution (Rayleigh, SZA 60, relative azimuth 90, one column).

Run:  python tools/curved_column/gate_so_convergence.py
Expected: the tangent-ray solver changes by < 0.01 % between n_core=16/2 km steps and
n_core=32/500 m steps, and successive orders approaches it as directions are added
(about 3 % with 110, 0.9 % with 302, 0.4 % with 590, 0.15 % with 1202).
"""

from __future__ import annotations

import curved_column as cc
import numpy as np
import scenes

WAVELENGTHS = [350.0, 450.0, 600.0]
SZA, RELAZ = 60.0, 90.0


def fmt(a, b):
    return " ".join(f"{100 * (x - y) / y:7.3f}" for x, y in zip(a, b, strict=True))


if __name__ == "__main__":
    optics = scenes.rayleigh_optics(WAVELENGTHS)
    c0 = np.cos(np.radians(SZA))
    rays = scenes.limb_rays(SZA, RELAZ)
    geometries = [scenes.limb_geometry(SZA, RELAZ, t) for t in scenes.TAN]
    single, _ = scenes.run_engine(optics, c0, rays, "none")

    def tangent_ray(w, n_core, max_step):
        col = scenes.column(optics[w])
        solution = [
            cc.CurvedColumnSolver(col, n_core=n_core, max_step=max_step).solve(c0)
        ]
        return np.array(
            [
                scenes.los_ms_radiance(col, solution, np.array([c0]), *g)
                for g in geometries
            ]
        )

    base = [tangent_ray(w, 32, 500.0) for w in range(len(WAVELENGTHS))]
    print(
        "% difference of the multiple-scatter limb radiance at tangent 10/20/30/40/50 km"
    )
    print("relative to the tangent-ray solver with n_core=32 and 500 m steps")
    for w, wavelength in enumerate(WAVELENGTHS):
        print(
            f" {wavelength:.0f} nm  tangent-ray n_core=16, 2 km steps: {fmt(tangent_ray(w, 16, 2000.0), base[w])}"
        )
        print(
            f" {wavelength:.0f} nm  tangent-ray n_core=8,  2 km steps: {fmt(tangent_ray(w, 8, 2000.0), base[w])}"
        )
    for label, num_directions, reduced in (
        ("SO 110 directions (default)", 110, True),
        ("SO 110 directions, plain Lebedev", 110, False),
        ("SO 302 directions", 302, True),
        ("SO 590 directions", 590, True),
        ("SO 1202 directions", 1202, True),
    ):
        total, seconds = scenes.run_engine(
            optics,
            c0,
            rays,
            "so",
            num_sza=1,
            num_directions=num_directions,
            reduced_horizon=reduced,
        )
        print(f" {label} ({seconds:.1f} s for {len(WAVELENGTHS)} wavelengths)")
        for w, wavelength in enumerate(WAVELENGTHS):
            print(f"   {wavelength:.0f} nm: {fmt(total[w] - single[w], base[w])}")
