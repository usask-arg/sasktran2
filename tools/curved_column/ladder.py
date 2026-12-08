"""First-order horizontal (ladder-operator) correction to independent curved columns.

Exact streaming operator = column operator + B, with

    B = sqrt(1 - mu^2) / r * [ -cos(phi) d/dTheta + sin(phi) cot(Theta) d/dphi ].

B maps azimuthal mode m to m +- 1.  It is treated as a streaming source
E = -B I, integrated along the same tangent rays and solved with the same
column operator, so one correction costs one extra sweep and one extra solve
per column.  PROTOTYPE: see the design spec for what is and is not verified.
"""

from __future__ import annotations

import copy

import numpy as np


def ladder_source(solver, theta, radiance):
    """E[k, m, node] = -(B I)^m for node radiances radiance[k, m, node] on the SZA grid theta[k] (radians)."""
    rays, col = solver.rays, solver.col
    num_modes = radiance.shape[1]
    d = np.gradient(radiance, theta, axis=0)
    cot = (np.cos(theta) / np.sin(theta))[:, None]
    source = np.zeros_like(radiance)
    for m in range(num_modes):
        if m == 0:
            if num_modes > 1:
                source[:, 0] = 0.5 * (d[:, 1] + cot * radiance[:, 1])
            continue
        lower = d[:, m - 1] - (m - 1) * cot * radiance[:, m - 1]
        source[:, m] = (1.0 if m == 1 else 0.5) * lower
        if m + 1 < num_modes:
            source[:, m] += 0.5 * (d[:, m + 1] + (m + 1) * cot * radiance[:, m + 1])
    return source * (np.sqrt(1.0 - rays.node_mu**2) / col.radii[rays.node_level])


def sweep(solver, source):
    """Integrate a streaming source given at the nodes along every ray."""
    rays = solver.rays
    out = np.zeros_like(source)
    for s in range(len(rays.seg_from)):
        a, b = rays.seg_from[s], rays.seg_to[s]
        out[..., b] = (
            rays.seg_trans[s] * out[..., a]
            + rays.seg_wa[s] * source[..., a]
            + rays.seg_wb[s] * source[..., b]
        )
    return out


def solve_columns(solver, cos_grid, orders=1):
    """Independent columns (column forcing) followed by `orders` ladder corrections.

    Returns a list with one entry per order 0..orders; each entry is a list of
    ColumnSolution, one per entry of cos_grid.
    """
    theta = np.arccos(cos_grid)
    base = [solver.solve(c, column_forcing=True) for c in cos_grid]
    num_modes = solver.num_modes
    zeroth = np.array([[s.node_radiance[m] for m in range(num_modes)] for s in base])
    history = [base]
    current = zeroth
    for _ in range(orders):
        forcing = sweep(solver, ladder_source(solver, theta, current))
        solutions = []
        updated = np.empty_like(zeroth)
        for k, c in enumerate(cos_grid):
            delta = solver.solve_forcing(
                c, [forcing[k, m] for m in range(num_modes)], 0.0
            )
            sol = copy.copy(base[k])
            sol.psi = [base[k].psi[m] + delta.psi[m] for m in range(num_modes)]
            sol.ground_radiance = base[k].ground_radiance + delta.ground_radiance
            solutions.append(sol)
            for m in range(num_modes):
                updated[k, m] = zeroth[k, m] + delta.node_radiance[m]
        history.append(solutions)
        current = updated
    return history
