"""First-order forcing of the Python curved-column solver with the emitter's own solar zenith angle.

The exact-angle forcing (CurvedColumnSolver.first_order) gives every emitter on a
ray its column's solar transmission T(r, Theta).  Along a straight ray the
emitter a upstream of the receiving node b sits d = alpha(b) - alpha(a) further
round the planet (alpha = asin(mu)), so its true solar zenith angle is

    cos(Theta_a) = cos(Theta) cos(d) - sin(Theta) cos(phi) sin(d)

with phi the propagation azimuth from the sunward horizontal at b.  The
scattering angle is unchanged.  first_order() below evaluates T(r, Theta_a) from
a fine table ("exact") and projects the forcing onto the azimuthal modes by
quadrature in phi, so it checks both the polynomial in cos(Theta_a) and the mode
coupling of Config.curved_column_forcing_order independently.  The direct beam
reflected by the Lambertian surface is treated the same way.
See docs/specs/2026-12-16-curved-column-shifted-forcing-design.md.
"""

from __future__ import annotations

import curved_column as cc
import numpy as np


class TransmissionTable:
    """T(level, Theta) on a fine grid of solar zenith angle, linear in between."""

    def __init__(self, col, theta_lo, theta_hi, spacing=np.radians(0.025)):
        theta_lo = max(theta_lo, 0.0)
        n = int(np.ceil((theta_hi - theta_lo) / spacing)) + 2
        self.theta0 = theta_lo
        self.spacing = spacing
        self.theta = theta_lo + spacing * np.arange(n)
        self.table = np.stack(
            [cc.solar_transmission(col, np.cos(t)) for t in self.theta], axis=1
        )

    def __call__(self, level, theta):
        x = (np.abs(theta) - self.theta0) / self.spacing
        if np.any(x < 0) or np.any(x > len(self.theta) - 1):
            msg = "TransmissionTable: solar zenith angle outside the table"
            raise ValueError(msg)
        i0 = np.minimum(np.floor(x).astype(int), len(self.theta) - 2)
        u = x - i0
        return (1 - u) * self.table[level, i0] + u * self.table[level, i0 + 1]


def _ray_ranges(rays):
    starts = [0] + [
        s
        for s in range(1, len(rays.seg_from))
        if rays.seg_from[s] != rays.seg_to[s - 1]
    ]
    ends = [*starts[1:], len(rays.seg_from)]
    return list(zip(starts, ends, strict=True))


def first_order(solver, cos_sza, variants, table=None, num_phi=64):
    """First-order node radiance per mode for each variant.

    variants: names among "frozen" (the column's transmission for every
    emitter) and "exact" (needs table).  Returns {name: (first, b_direct)} as
    CurvedColumnSolver.first_order does.
    """
    col, rays = solver.col, solver.rays
    num_legendre = col.legendre.shape[1]
    num_modes = solver.num_modes
    theta = np.arccos(cos_sza)
    x0, sin_t = cos_sza, np.sin(theta)
    phi, w_phi = np.polynomial.legendre.leggauss(num_phi)
    phi = 0.5 * np.pi * (phi + 1.0)
    w_phi = 0.5 * np.pi * w_phi
    cos_phi = np.cos(phi)
    # projection onto mode m: (2 - delta_m0) / pi int_0^pi I cos(m phi) dphi
    project = np.stack(
        [(2.0 - (m == 0)) / np.pi * w_phi * np.cos(m * phi) for m in range(num_modes)]
    )
    harmonics = np.stack([np.cos(m * phi) for m in range(num_modes)])  # [M, P]

    t0 = cc.solar_transmission(col, cos_sza)
    g0 = max(x0, 0.0) * t0[0]

    def upstream_theta(d):
        cos_a = x0 * np.cos(d)[:, None] - sin_t * cos_phi[None, :] * np.sin(d)[:, None]
        return np.arccos(np.clip(cos_a, -1.0, 1.0))

    def transmission(name, level, d):
        """[q, phi] transmission at the level of each source point."""
        if name == "exact":
            return table(level[:, None], upstream_theta(d))
        return np.broadcast_to(t0[level][:, None], (len(d), num_phi))

    def ground(name, d):
        """[phi] mu0 T(0) at the surface point d before the node."""
        d = np.atleast_1d(d)
        if name == "exact":
            th = upstream_theta(d)
            return (np.maximum(np.cos(th), 0.0) * table(np.zeros_like(th, int), th))[0]
        return np.full(num_phi, g0)

    # phase factors a[m][node, l]: I1^m = sum_l a W_l at the frozen T
    node_mu = rays.node_mu
    phase = []
    for m in range(num_modes):
        a = np.zeros((rays.n_nodes, num_legendre))
        for l in range(m, num_legendre):
            a[:, l] = (
                (2.0 - (m == 0))
                / (4.0 * np.pi)
                * (-1.0) ** l
                * cc.pbar(l, m, node_mu)
                * cc.pbar(l, m, cos_sza)
            )
        phase.append(a)
    sb = col.ssa[:, None] * col.legendre  # [N, L]
    ground_out = set(int(g) for g in rays.ground_out)
    first = {
        name: [np.zeros(rays.n_nodes) for _ in range(num_modes)] for name in variants
    }

    for s0, s1 in _ray_ranges(rays):
        p = np.sqrt(max(rays.seg_p2[s0], 0.0))
        q0, q1 = rays.seg_ptr[s0], rays.seg_ptr[s1]
        seg_of_q = np.repeat(np.arange(s1 - s0), np.diff(rays.seg_ptr[s0 : s1 + 1]))
        alpha_q = np.arctan2(rays.sub_t[q0:q1], p)
        c_q = rays.sub_c[q0:q1]
        f_q = rays.sub_frac[q0:q1]
        j_q = rays.seg_layer[s0:s1][seg_of_q]
        log_t = np.cumsum(np.log(np.maximum(rays.seg_trans[s0:s1], 1e-300)))
        start = int(rays.seg_from[s0])
        from_ground = start in ground_out
        alpha_g = np.arctan2(rays.seg_t_from[s0], p)
        if from_ground:
            for name in variants:
                value = ground(name, 0.0)
                radiance = col.albedo / np.pi * value
                for m in range(num_modes):
                    first[name][m][start] = project[m] @ radiance
        for k in range(s1 - s0):
            s = s0 + k
            b = int(rays.seg_to[s])
            alpha_b = np.arctan2(rays.seg_t_to[s], p)
            upto = seg_of_q <= k
            d = alpha_b - alpha_q[upto]
            w = c_q[upto] * np.exp(log_t[k] - log_t[seg_of_q[upto]])
            lo = (w * (1 - f_q[upto]))[:, None] * sb[j_q[upto]]
            hi = (w * f_q[upto])[:, None] * sb[j_q[upto] + 1]
            for name in variants:
                e = lo.T @ transmission(name, j_q[upto], d) + hi.T @ transmission(
                    name, j_q[upto] + 1, d
                )  # [L, phi]
                radiance = np.zeros(num_phi)
                for m in range(num_modes):
                    radiance += harmonics[m] * (phase[m][b] @ e)
                if from_ground:
                    radiance += (
                        np.exp(log_t[k])
                        * col.albedo
                        / np.pi
                        * ground(name, alpha_b - alpha_g)
                    )
                for m in range(num_modes):
                    first[name][m][b] = project[m] @ radiance
    b_direct = col.albedo / np.pi * g0
    return {name: (first[name], b_direct) for name in variants}
