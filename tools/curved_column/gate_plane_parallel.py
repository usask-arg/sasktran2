"""Gate 2: plane-parallel limit (radius x 1e4) vs sasktran2 discrete ordinates in plane-parallel geometry.

Checks the anisotropic phase function, every azimuthal mode, the surface and
the azimuth convention.  Run:  python tools/curved_column/gate_plane_parallel.py [rayleigh|aerosol]
Pass: |difference| < 0.2 % in the "phi = pi - relaz" column (the other
mapping is off by 6-25 % and is printed only to show the test discriminates).
"""

from __future__ import annotations

import sys

import curved_column as cc
import numpy as np
import sasktran2 as sk
import scenes


def differences(
    scene="rayleigh", wavelength_nm=350.0, cos_sza=0.5, relaz_deg=(0.0, 60.0, 180.0)
):
    """Rows of (mu_view, relaz_deg, engine, solver with phi = pi - relaz, solver with phi = relaz)."""
    optics = scenes.rayleigh_optics([wavelength_nm])
    if scene == "aerosol":
        optics = scenes.add_aerosol(optics)
    solver = cc.CurvedColumnSolver(
        scenes.column(optics[0], radius=scenes.RG * 1.0e4), n_core=16
    )
    sol = solver.solve(cos_sza)
    rays = solver.rays
    top = len(scenes.ALT) - 1
    nodes = [
        n
        for n in range(rays.n_nodes)
        if rays.node_level[n] == top and rays.node_mu[n] > 0.15
    ]
    nodes = sorted(nodes, key=lambda n: rays.node_mu[n])[::3]
    rows = []
    for relaz in relaz_deg:
        views = [
            sk.GroundViewingSolar(
                cos_sza, np.radians(relaz), float(rays.node_mu[n]), 200000
            )
            for n in nodes
        ]
        total, _ = scenes.run_engine(
            optics, cos_sza, views, "do", geometry_type=sk.GeometryType.PlaneParallel
        )
        for i, n in enumerate(nodes):
            values = []
            for phi in (np.pi - np.radians(relaz), np.radians(relaz)):
                values.append(
                    sum(
                        sol.node_radiance[m][n] * np.cos(m * phi)
                        for m in range(solver.num_modes)
                    )
                )
            rows.append(
                (
                    float(rays.node_mu[n]),
                    relaz,
                    float(total[0, i]),
                    values[0],
                    values[1],
                )
            )
    return rows


if __name__ == "__main__":
    scene = sys.argv[1] if len(sys.argv) > 1 else "rayleigh"
    print(
        f"{scene}: TOA radiance, engine DO plane parallel vs tangent-ray solver at radius x 1e4"
    )
    print(
        " mu_view  relaz    engine       solver     diff % [phi = pi - relaz]   diff % [phi = relaz]"
    )
    for mu, relaz, ref, good, bad in differences(scene):
        print(
            f"  {mu:.4f}  {relaz:5.0f}  {ref:.6e}  {good:.6e}   {100 * (good - ref) / ref:8.3f}             {100 * (bad - ref) / ref:8.3f}"
        )
