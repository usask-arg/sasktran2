"""Second-order rotation of the diffuse field for the Python curved-column solver.

A diffuse emitter that a ray leaves an angle d (alpha = asin(mu)) before the
receiving node has its own solar zenith angle and azimuth.  Expanded in d about
the column, the transport operator is K = K_0 + K_1 + K_2 with

    K_n u = (1 / n!) G^n [path integral of d^n times the sources of u],
    G = cos(phi) d/dTheta - cot(Theta) sin(phi) d/dphi,

and the correction to the independent column u_0 is

    R (K_1 u_0 + K_2 u_0),   R = (I - K_0)^-1.

correction() returns it from the solutions of five columns evenly spaced in
Theta, so that each of the two applications of G in K_2 is a separate central
difference, on every azimuthal mode including those that do not scatter.  It
checks Config.curved_column_diffuse_rotation, which uses three columns and
closed forms.  (R K_1 R K_1 u_0, also of second order, is left out by both.)

See docs/specs/2026-12-16-curved-column-shifted-forcing-design.md.
"""

from __future__ import annotations

import curved_column as cc
import numpy as np


def generator(theta, modes):
    """G applied to cosine series modes[k, m, node] at three evenly spaced theta.

    Returns the same layout with one more azimuthal mode; the theta derivative
    is second order at all three.
    """
    h = theta[1] - theta[0]
    difference = np.array([[-3.0, 4.0, -1.0], [-1.0, 0.0, 1.0], [1.0, -4.0, 3.0]])
    derivative = np.einsum("ij,jmn->imn", difference / (2 * h), modes)
    m = np.arange(modes.shape[1])[None, :, None]
    turned = m * modes / np.tan(theta)[:, None, None]
    out = np.zeros((3, modes.shape[1] + 1, modes.shape[2]))
    out[:, 1] = derivative[:, 0]
    out[:, 2:] += 0.5 * (derivative - turned)[:, 1:]
    out[:, :-2] += 0.5 * (derivative + turned)[:, 1:]
    return out


def displaced_radiance(solver, solution):
    """[n - 1, m, node], n = 1, 2: the node radiance of the solution's diffuse sources
    (scattering and diffusely lit ground) with every contribution times d^n."""
    rays = solver.rays
    alpha = np.arcsin(rays.node_mu)
    sub_alpha = np.arcsin(rays.sub_mu)
    first = rays.seg_ptr[:-1]
    out = np.zeros((2, solver.num_modes, rays.n_nodes))
    for m in range(solver.num_modes):
        source = solution.source_coefficients(solver.col, m)  # [N, L - m]
        # path integrals of alpha^n times the sources, n = 0, 1, 2
        local = np.zeros((3, len(first)))
        for li in range(source.shape[1]):
            weight = rays.sub_c * cc.pbar(m + li, m, rays.sub_mu)
            for n in range(3):
                w = weight * sub_alpha**n
                local[n] += (
                    np.add.reduceat(w * (1 - rays.sub_frac), first)
                    * source[rays.seg_layer, li]
                    + np.add.reduceat(w * rays.sub_frac, first)
                    * source[rays.seg_layer + 1, li]
                )
        path = np.zeros((3, rays.n_nodes))
        if m == 0:
            for a in rays.ground_out:
                path[:, a] = solution.ground_radiance_diffuse * alpha[a] ** np.arange(3)
        for s, (a, b) in enumerate(zip(rays.seg_from, rays.seg_to, strict=True)):
            path[:, b] = rays.seg_trans[s] * path[:, a] + local[:, s]
        # d = alpha(node) - alpha(emitter)
        out[0, m] = alpha * path[0] - path[1]
        out[1, m] = alpha**2 * path[0] - 2 * alpha * path[1] + path[2]
    return out


def correction(solver, solutions, theta):
    """The correction to solutions[2] from the solutions at five evenly spaced theta."""
    moments = np.stack(
        [displaced_radiance(solver, s) for s in solutions]
    )  # [5, n, m, node]
    modes = solver.num_modes
    first = generator(theta[1:4], moments[1:4, 0])[1, :modes]
    once = np.stack(
        [
            generator(theta[k - 1 : k + 2], moments[k - 1 : k + 2, 1])[1]
            for k in (1, 2, 3)
        ]
    )
    second = 0.5 * generator(theta[1:4], once)[1, :modes]
    return solver.solve_forcing(np.cos(theta[2]), list(first + second), 0.0)
