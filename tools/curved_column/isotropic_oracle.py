"""Brute-force oracle: isotropic-scattering solar problem in a 1D spherical-shell
atmosphere, solved by decomposition into total-angular-momentum blocks L.

Independent of the tangent-ray discretisation in curved_column.py (different
rays, different quadrature), so agreement between the two is a real check.

For isotropic scattering the source function J(r, x_hat) obeys
    J = Q + omega * Lambda J
and Lambda commutes with rotations of x_hat, so each Legendre degree L of the
SZA dependence is an independent radial problem with kernel Lambda_L:
    Lambda_L[j, j'] = (1/2) int dmu int ds k e^{-tau} P_L(cos gamma) hat_j'(r(s))
where gamma is the central angle between the field point and the path point.

Used to measure
  * how strongly the operator depends on L (horizontal coupling strength),
  * the accuracy of column approximations on the solar problem,
  * iteration counts with and without a column preconditioner.
"""

import numpy as np

RE = 6371e3
H_SCALE = 7e3
DZ = 1e3
Z_TOP = 80e3
MAX_STEP = 4e3


def theta_nodes(r, R):
    """Gauss-Legendre nodes/weights in look-zenith angle, split at the horizon.

    Returns (theta, weight) with weight including sin(theta) so that
    sum(weight * f) = int f dmu over the full sphere of look directions.
    """
    deg = np.pi / 180
    theta_h = np.pi - np.arcsin(min(1.0, R / r))  # ground horizon
    edges = [(0.0, 70 * deg, 16), (70 * deg, 85 * deg, 12), (85 * deg, 90 * deg, 16)]
    if theta_h > 90 * deg + 1e-9:
        mid = 0.5 * (90 * deg + theta_h)
        edges += [(90 * deg, mid, 20), (mid, theta_h, 20)]
    lo = theta_h
    hi = min(np.pi, theta_h + 6 * deg)
    edges += [(lo, hi, 16), (hi, np.pi, 16)]
    th, wt = [], []
    for a, b, n in edges:
        if b - a < 1e-12:
            continue
        x, w = np.polynomial.legendre.leggauss(n)
        t = 0.5 * (b - a) * x + 0.5 * (a + b)
        th.append(t)
        wt.append(0.5 * (b - a) * w * np.sin(t))
    return np.concatenate(th), np.concatenate(wt)


def trace(r0, mu, R, shell_r, k0):
    """Sub-step a ray leaving radius r0 with look-zenith cosine mu.

    Returns (contribution weight, cos gamma, altitude) per sub-step and the
    ground hit (transmission, cos gamma) or None.
    """
    r_top = shell_r[-1]
    p2 = r0 * r0 * (1 - mu * mu)
    t0 = r0 * mu
    hits_ground = mu < 0 and p2 < R * R
    t_end = (
        -np.sqrt(max(R * R - p2, 0.0)) if hits_ground else np.sqrt(r_top * r_top - p2)
    )
    if t_end - t0 < 1e-6:
        return None, (1.0, 1.0) if hits_ground else None
    above = shell_r[shell_r * shell_r > p2]
    tb = np.sqrt(above * above - p2)
    cand = np.concatenate([-tb, [0.0], tb])
    cand = cand[(cand > t0 + 1e-9) & (cand < t_end - 1e-9)]
    brk = np.concatenate([[t0], np.sort(cand), [t_end]])
    seg_len = np.diff(brk)
    nsub = np.clip(np.ceil(seg_len / MAX_STEP).astype(int), 2, 60)
    idx = np.repeat(np.arange(len(seg_len)), nsub)
    first = np.repeat(np.cumsum(nsub) - nsub, nsub)
    local = np.arange(nsub.sum()) - first
    dt = seg_len[idx] / nsub[idx]
    t = brk[idx] + (local + 0.5) * dt
    r = np.sqrt(p2 + t * t)
    z = r - R
    dtau = k0 * np.exp(-z / H_SCALE) * dt
    tau_before = np.cumsum(dtau) - dtau
    contrib = np.exp(-tau_before) * (-np.expm1(-dtau))
    cosg = (r0 + (t - t0) * mu) / r
    ground = None
    if hits_ground:
        s_g = t_end - t0
        ground = (np.exp(-dtau.sum()), (r0 + s_g * mu) / R)
    return (contrib, np.clip(cosg, -1, 1), z), ground


def build_lambda(R, k0, L_max, verbose=False):
    """Return array Lam[L, i, j] on unknowns [J(z_0..z_{N-1}), B_ground].

    Row i < N: mean intensity at level i.  Row N: (1/pi) * downward flux at
    the ground, i.e. the ground-leaving radiance per unit albedo.
    """
    z_lev = np.arange(0.0, Z_TOP + 0.5 * DZ, DZ)
    n = len(z_lev)
    shell_r = R + z_lev
    lam = np.zeros((L_max + 1, n + 1, n + 1))
    for i in range(n + 1):
        ground_row = i == n
        r0 = R + (0.0 if ground_row else z_lev[i])
        th, wt = theta_nodes(r0, R)
        if ground_row:
            keep = th < np.pi / 2
            th, wt = th[keep], wt[keep]
            wt = 2.0 * wt * np.cos(th)  # (1/pi) * 2 pi * int I mu dmu
        else:
            wt = 0.5 * wt
        cw, cg, ci, cf = [], [], [], []
        gw, gg = [], []
        for theta, w in zip(th, wt):
            body, ground = trace(r0, np.cos(theta), R, shell_r, k0)
            if body is not None:
                contrib, cosg, z = body
                zi = np.clip(z / DZ, 0, n - 1 - 1e-12)
                i0 = np.floor(zi).astype(int)
                cw.append(w * contrib)
                cg.append(cosg)
                ci.append(i0)
                cf.append(zi - i0)
            if ground is not None:
                gw.append(w * ground[0])
                gg.append(ground[1])
        cw, cg, ci, cf = map(np.concatenate, (cw, cg, ci, cf))
        gw, gg = np.array(gw), np.array(gg)
        w_lo, w_hi = cw * (1 - cf), cw * cf
        # Legendre recurrence over L on all sub-steps of this row
        p_prev, p_cur = np.ones_like(cg), cg.copy()
        q_prev, q_cur = np.ones_like(gg), gg.copy()
        for L in range(L_max + 1):
            if L == 0:
                p, q = p_prev, q_prev
            elif L == 1:
                p, q = p_cur, q_cur
            else:
                p = ((2 * L - 1) * cg * p_cur - (L - 1) * p_prev) / L
                q = ((2 * L - 1) * gg * q_cur - (L - 1) * q_prev) / L
                p_prev, p_cur = p_cur, p
                q_prev, q_cur = q_cur, q
            lam[L, i, :n] = (
                np.bincount(ci, w_lo * p, n) + np.bincount(ci + 1, w_hi * p, n + 1)[:n]
            )
            lam[L, i, n] = np.sum(gw * q)
        if verbose and i % 20 == 0:
            print(f"   row {i}/{n}", flush=True)
    return z_lev, lam


def solar_transmission(R, k0, z_lev, cos_sza):
    """T(z, SZA): transmission of the direct beam, 0 in the planet's shadow."""
    shell_r = R + z_lev
    out = np.zeros((len(z_lev), len(cos_sza)))
    for i, zz in enumerate(z_lev):
        for j, c in enumerate(cos_sza):
            body, ground = trace(R + zz, c, R, shell_r, k0)
            if ground is not None:
                out[i, j] = 0.0
            elif body is None:
                out[i, j] = 1.0
            else:
                out[i, j] = 1.0 - body[0].sum()
    return out
