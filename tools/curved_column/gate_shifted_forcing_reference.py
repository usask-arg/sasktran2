"""Forcing order: the C++ polynomials against the exact rotation of the Python solver.

Run:  python tools/curved_column/gate_shifted_forcing_reference.py SCENE SZA RELAZ [NUM_COLUMNS]
      SCENE is rayleigh or aerosol.

Limb multiple-scatter radiance at tangent altitudes 10/20/30/40/50 km.  Each
row is a change relative to the model's own frozen forcing (forcing order 0),
in % of its multiple-scatter radiance:

  python exact   the forcing at every emitter's own solar zenith angle
                 (shifted_forcing.py), the target of
  C++ order n    Config.curved_column_forcing_order.

The diffuse solve is the same independent-column solve in every row, so this
isolates the forcing.  The two models place their columns differently, which matters
with few of them (the default is 9).  See docs/specs/2026-12-16-curved-column-shifted-forcing-design.md.
"""

from __future__ import annotations

import sys

import curved_column as cc
import numpy as np
import scenes
import shifted_forcing as sf

WAVELENGTHS = [450.0, 750.0]
VARIANTS = ["frozen", "exact"]
ORDERS = [1, 2, 3, 4]


def fmt(values):
    return " ".join(f"{v:7.3f}" for v in values)


def run(scene, sza, relaz, num_columns=9):
    optics = scenes.rayleigh_optics(WAVELENGTHS)
    if scene == "aerosol":
        optics = scenes.add_aerosol(optics)
    c0 = np.cos(np.radians(sza))
    rays = scenes.limb_rays(sza, relaz)
    geometries = [scenes.limb_geometry(sza, relaz, t) for t in scenes.TAN]
    grid = scenes.sza_grid_for(geometries, num_columns)
    single, _ = scenes.run_engine(optics, c0, rays, "none")
    engine = {
        order: scenes.run_engine(
            optics, c0, rays, "cc", num_sza=num_columns, forcing_order=order
        )[0]
        for order in (0, *ORDERS)
    }
    theta = np.arccos(grid)
    print(
        f"{scene}, SZA {sza:.0f}, relative azimuth {relaz:.0f}; {num_columns} columns over SZA "
        f"{np.degrees(theta.min()):.1f}-{np.degrees(theta.max()):.1f}; % of each model's "
        "multiple scatter, change from its forcing order 0"
    )
    for w, wavelength in enumerate(WAVELENGTHS):
        col = scenes.column(optics[w])
        solver = cc.CurvedColumnSolver(col, n_core=16)
        table = sf.TransmissionTable(
            col, theta.min() - np.radians(20.0), theta.max() + np.radians(20.0)
        )
        solutions = {name: [] for name in VARIANTS}
        for cos_sza in grid:
            forcing = sf.first_order(solver, cos_sza, VARIANTS, table)
            for name in VARIANTS:
                first, b_direct = forcing[name]
                solutions[name].append(solver.solve_forcing(cos_sza, first, b_direct))
        ms = {
            name: np.array(
                [scenes.los_ms_radiance(col, sols, grid, *g) for g in geometries]
            )
            for name, sols in solutions.items()
        }
        print(f"  {wavelength:.0f} nm")
        exact = 100 * (ms["exact"] - ms["frozen"]) / ms["frozen"]
        print(f"    python exact  {fmt(exact)}")
        engine_ms0 = engine[0][w] - single[w]
        for order in ORDERS:
            change = 100 * (engine[order][w] - engine[0][w]) / engine_ms0
            print(f"    C++ order {order}   {fmt(change)}")


if __name__ == "__main__":
    args = sys.argv[1:]
    run(args[0], float(args[1]), float(args[2]), *(int(a) for a in args[3:]))
