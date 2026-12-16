"""Gate 3: limb multiple-scatter radiance in spherical geometry vs coupled successive orders.

Run:  python tools/curved_column/gate_limb.py SCENE SZA RELAZ NUM_DIRECTIONS NUM_SZA [NUM_COLUMNS]
      SCENE is rayleigh or aerosol; the reference is successive orders with
      NUM_DIRECTIONS incoming/outgoing directions and NUM_SZA coupled columns.

All numbers are % of the multiple-scatter radiance (total minus single scatter)
of the reference at tangent altitudes 10/20/30/40/50 km.  The reference itself
is only converged to about 0.4 % with 590 directions and 0.15 % with 1202.
"""

from __future__ import annotations

import sys

import curved_column as cc
import ladder
import numpy as np
import scenes

WAVELENGTHS = [450.0, 750.0]


def fmt(values):
    return " ".join(f"{v:7.3f}" for v in values)


def run(scene, sza, relaz, num_directions, num_sza, num_columns=9):
    optics = scenes.rayleigh_optics(WAVELENGTHS)
    if scene == "aerosol":
        optics = scenes.add_aerosol(optics)
    c0 = np.cos(np.radians(sza))
    rays = scenes.limb_rays(sza, relaz)
    single, _ = scenes.run_engine(optics, c0, rays, "none")
    reference, seconds = scenes.run_engine(
        optics, c0, rays, "so", num_sza=num_sza, num_directions=num_directions
    )
    so_one, _ = scenes.run_engine(
        optics, c0, rays, "so", num_sza=1, num_directions=num_directions
    )
    do_five, _ = scenes.run_engine(optics, c0, rays, "do", num_sza=5)
    geometries = [scenes.limb_geometry(sza, relaz, t) for t in scenes.TAN]
    grid = scenes.sza_grid_for(geometries, num_columns)
    print(
        f"{scene}, SZA {sza:.0f}, relative azimuth {relaz:.0f}; reference SO {num_directions} directions, "
        f"num_sza={num_sza} ({seconds:.0f} s); {num_columns} curved columns over SZA "
        f"{np.degrees(np.arccos(grid[-1])):.1f}-{np.degrees(np.arccos(grid[0])):.1f}"
    )
    results = {}
    for w, wavelength in enumerate(WAVELENGTHS):
        col = scenes.column(optics[w])
        solver = cc.CurvedColumnSolver(col, n_core=16)
        ms_reference = reference[w] - single[w]

        def error(solutions, col=col, ms_reference=ms_reference):
            ms = np.array(
                [scenes.los_ms_radiance(col, solutions, grid, *g) for g in geometries]
            )
            return 100 * (ms - ms_reference) / ms_reference

        independent = error([solver.solve(c) for c in grid])
        history = ladder.solve_columns(solver, grid, orders=1)
        rows = {
            "MS / total radiance (fraction)": ms_reference / reference[w],
            "independent columns, exact-angle forcing": independent,
            "independent columns, column forcing": error(history[0]),
            "column forcing + first-order ladder": error(history[1]),
            "SO, num_sza=1": 100
            * (so_one[w] - single[w] - ms_reference)
            / ms_reference,
            "DO, num_sza=5": 100
            * (do_five[w] - single[w] - ms_reference)
            / ms_reference,
        }
        results[wavelength] = rows
        print(f"  {wavelength:.0f} nm")
        for label, values in rows.items():
            print(f"    {label:42s}: {fmt(values)}")
    return results


if __name__ == "__main__":
    args = sys.argv[1:]
    run(
        args[0],
        float(args[1]),
        float(args[2]),
        int(args[3]),
        int(args[4]),
        int(args[5]) if len(args) > 5 else 9,
    )
