"""Reference solver for the curved-column multiple-scatter problem.

One solar-zenith-angle column of a 1D spherical-shell atmosphere, scalar
radiance, Lambertian surface.  For each azimuthal Fourier mode m the diffuse
radiance obeys the plane-parallel equation plus one curvature term,

    mu dI/dr + (1 - mu^2)/r dI/dmu = -k (I - J),

whose characteristics are straight rays of constant impact parameter
p = r sqrt(1 - mu^2).  The radiance is carried along those rays; no angular
interpolation is needed because a ray meets every level exactly at one of the
level's quadrature directions.

Conventions
-----------
* mu is the cosine of the PROPAGATION direction's local zenith angle
  (mu > 0 travels upward); phi is the propagation azimuth measured from the
  horizontal direction that points toward the sun.
* Phase function  P(cos g) = sum_l beta_l P_l(cos g),  beta_0 = 1.
* pbar(l, m, mu) = sqrt((l-m)!/(l+m)!) P_l^m(mu).
* Radiance moments  psi_l^m(r) = 1/2 int pbar(l, m, mu) I^m(r, mu) dmu.
* Multiple-scatter source
      J_ms(r, mu, phi) = sum_m cos(m phi) sum_l ssa beta_l psi_l^m pbar(l, m, mu).
* Solar irradiance F0 is normal to the beam; radiance is returned per unit F0.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import factorial

import numpy as np
from scipy.special import lpmv


def pbar(l: int, m: int, mu):
    """Normalised associated Legendre function sqrt((l-m)!/(l+m)!) P_l^m(mu)."""
    return np.sqrt(factorial(l - m) / factorial(l + m)) * lpmv(
        m, l, np.asarray(mu, dtype=float)
    )


@dataclass
class Column:
    """Optical description of a 1D spherical-shell atmosphere."""

    radius_ground: float  # m
    altitudes: np.ndarray  # [N] level altitudes above the ground, altitudes[0] == 0
    extinction: np.ndarray  # [N] 1/m at the levels, linear in altitude between them
    ssa: np.ndarray  # [N] single scatter albedo at the levels
    legendre: np.ndarray  # [N, L] beta_l at the levels, legendre[:, 0] == 1
    albedo: float  # Lambertian surface albedo
    extinction_fn: object = None  # optional callable k(z) overriding the linear profile

    def k(self, z):
        if self.extinction_fn is not None:
            return self.extinction_fn(z)
        return np.interp(z, self.altitudes, self.extinction)

    @property
    def radii(self):
        return self.radius_ground + self.altitudes


def _substeps(t_a, t_b, p2, col, max_step, max_dtau=0.2):
    """Midpoint sub-steps of the path t_a -> t_b (t = signed distance from the tangent point)."""
    length = t_b - t_a
    r_mid = np.sqrt(p2 + (0.5 * (t_a + t_b)) ** 2)
    tau_est = float(col.k(r_mid - col.radius_ground)) * length
    n = int(
        np.clip(max(np.ceil(length / max_step), np.ceil(tau_est / max_dtau)), 2, 64)
    )
    dt = length / n
    t = t_a + (np.arange(n) + 0.5) * dt
    r = np.sqrt(p2 + t * t)
    z = r - col.radius_ground
    dtau = col.k(z) * dt
    tau_after = dtau[::-1].cumsum()[::-1] - dtau
    c = np.exp(-tau_after) * (-np.expm1(-dtau))
    # path-integral weight int exp(-tau) ds over the sub-step, split linearly between the end nodes
    escape = np.where(dtau > 1e-12, -np.expm1(-dtau) / np.maximum(dtau, 1e-300), 1.0)
    w_path = np.exp(-tau_after) * escape * dt
    f_path = (t - t_a) / length
    return (
        t / r,
        z,
        c,
        float(np.exp(-dtau.sum())),
        float(np.sum(w_path * (1.0 - f_path))),
        float(np.sum(w_path * f_path)),
        t,
    )


@dataclass
class RaySet:
    """Tangent-ray discretisation of one column (geometry + optical depths)."""

    col: Column
    core_mu: np.ndarray  # [n_core] Gauss nodes on (0, 1): zenith cosine at the ground
    core_w: np.ndarray
    node_level: np.ndarray  # [n_nodes]
    node_mu: np.ndarray  # [n_nodes] propagation zenith cosine at the node
    node_weight: (
        np.ndarray
    )  # [n_nodes] weight of the node in int_{-1}^{1} dmu at its level
    ground_in: np.ndarray  # [n_core] node index where core ray c reaches the ground
    ground_out: np.ndarray  # [n_core] node index where core ray c leaves the ground
    seg_from: np.ndarray  # [n_seg]
    seg_to: np.ndarray
    seg_layer: np.ndarray  # lower level index of the layer containing the segment
    seg_trans: np.ndarray  # transmission of the whole segment
    seg_wa: (
        np.ndarray
    )  # int exp(-tau to seg_to) ds weights of a source linear in path length,
    seg_wb: np.ndarray  # attached to the seg_from (wa) and seg_to (wb) nodes
    seg_ptr: np.ndarray  # [n_seg + 1] offsets into the sub-step arrays
    sub_mu: np.ndarray  # propagation zenith cosine at each sub-step
    sub_frac: np.ndarray  # fractional position in the layer (0 at the lower level)
    sub_c: np.ndarray  # contribution weight exp(-tau_after) (1 - exp(-dtau))
    sub_t: np.ndarray = None  # signed distance from the tangent point of each sub-step
    seg_t_from: np.ndarray = None  # signed distance from the tangent point at the ends
    seg_t_to: np.ndarray = None
    seg_p2: np.ndarray = None  # impact parameter squared of the segment's ray

    @property
    def n_nodes(self):
        return len(self.node_level)


def build_rays(col: Column, n_core: int = 16, max_step: float = 2.0e3) -> RaySet:
    r = col.radii
    rg = col.radius_ground
    n = len(r)
    x, w = np.polynomial.legendre.leggauss(n_core)
    core_mu, core_w = 0.5 * (x + 1.0), 0.5 * w

    node_level, node_mu, node_ray_kind = [], [], []
    seg_from, seg_to, seg_layer, seg_trans, seg_ptr = [], [], [], [], [0]
    seg_wa, seg_wb = [], []
    sub_mu, sub_frac, sub_c = [], [], []
    sub_t, seg_t_from, seg_t_to, seg_p2 = [], [], [], []
    ground_in, ground_out = [], []
    tangent_nodes_at_level = [[] for _ in range(n)]
    core_nodes_at_level = [[] for _ in range(n)]

    def add_node(level, mu):
        node_level.append(level)
        node_mu.append(mu)
        return len(node_level) - 1

    def add_segment(a, b, t_a, t_b, p2):
        mu_q, z_q, c_q, trans, w_a, w_b, t_q = _substeps(t_a, t_b, p2, col, max_step)
        sub_t.append(t_q)
        seg_t_from.append(t_a)
        seg_t_to.append(t_b)
        seg_p2.append(p2)
        seg_wa.append(w_a)
        seg_wb.append(w_b)
        j0 = int(
            np.clip(
                np.searchsorted(col.altitudes, 0.5 * (z_q[0] + z_q[-1])) - 1, 0, n - 2
            )
        )
        frac = (z_q - col.altitudes[j0]) / (col.altitudes[j0 + 1] - col.altitudes[j0])
        seg_from.append(a)
        seg_to.append(b)
        seg_layer.append(j0)
        seg_trans.append(trans)
        sub_mu.append(mu_q)
        sub_frac.append(np.clip(frac, 0.0, 1.0))
        sub_c.append(c_q)
        seg_ptr.append(seg_ptr[-1] + len(c_q))

    # Tangent rays: one per level radius, tangent point exactly on that level.
    for i in range(n):
        p2 = r[i] ** 2
        t_of = lambda j: np.sqrt(max(r[j] ** 2 - p2, 0.0))  # noqa: E731
        prev, t_prev = None, None
        for j in range(n - 1, i, -1):  # inbound
            node = add_node(j, -t_of(j) / r[j])
            tangent_nodes_at_level[j].append(node)
            if prev is not None:
                add_segment(prev, node, t_prev, -t_of(j), p2)
            prev, t_prev = node, -t_of(j)
        node = add_node(i, 0.0)  # tangent point
        tangent_nodes_at_level[i].append(node)
        if prev is not None:
            add_segment(prev, node, t_prev, 0.0, p2)
        prev, t_prev = node, 0.0
        for j in range(i + 1, n):  # outbound
            node = add_node(j, t_of(j) / r[j])
            tangent_nodes_at_level[j].append(node)
            add_segment(prev, node, t_prev, t_of(j), p2)
            prev, t_prev = node, t_of(j)

    # Core rays: reach the ground, restart upward with the ground-leaving radiance.
    for c, mu_c in enumerate(core_mu):
        p2 = rg**2 * (1.0 - mu_c**2)
        t_of = lambda j: np.sqrt(r[j] ** 2 - p2)  # noqa: E731
        prev, t_prev = None, None
        for j in range(n - 1, -1, -1):  # inbound
            node = add_node(j, -t_of(j) / r[j])
            core_nodes_at_level[j].append((node, c))
            if prev is not None:
                add_segment(prev, node, t_prev, -t_of(j), p2)
            prev, t_prev = node, -t_of(j)
        ground_in.append(prev)
        prev = add_node(0, t_of(0) / r[0])  # ground-leaving node, no segment into it
        core_nodes_at_level[0].append((prev, c))
        ground_out.append(prev)
        t_prev = t_of(0)
        for j in range(1, n):  # outbound
            node = add_node(j, t_of(j) / r[j])
            core_nodes_at_level[j].append((node, c))
            add_segment(prev, node, t_prev, t_of(j), p2)
            prev, t_prev = node, t_of(j)

    node_mu = np.array(node_mu)
    weight = np.zeros(len(node_mu))
    for j in range(n):
        for node, c in core_nodes_at_level[j]:
            weight[node] = (
                core_w[c] * (rg / r[j]) ** 2 * core_mu[c] / abs(node_mu[node])
            )
        nodes = np.array(tangent_nodes_at_level[j])
        order = nodes[np.argsort(node_mu[nodes])]
        mu_sorted = node_mu[order]
        if len(order) > 1:
            trap = np.zeros(len(order))
            trap[1:] += 0.5 * np.diff(mu_sorted)
            trap[:-1] += 0.5 * np.diff(mu_sorted)
            weight[order] = trap

    return RaySet(
        col=col,
        core_mu=core_mu,
        core_w=core_w,
        node_level=np.array(node_level),
        node_mu=node_mu,
        node_weight=weight,
        ground_in=np.array(ground_in),
        ground_out=np.array(ground_out),
        seg_from=np.array(seg_from),
        seg_to=np.array(seg_to),
        seg_layer=np.array(seg_layer),
        seg_trans=np.array(seg_trans),
        seg_wa=np.array(seg_wa),
        seg_wb=np.array(seg_wb),
        seg_ptr=np.array(seg_ptr),
        sub_mu=np.concatenate(sub_mu),
        sub_frac=np.concatenate(sub_frac),
        sub_c=np.concatenate(sub_c),
        sub_t=np.concatenate(sub_t),
        seg_t_from=np.array(seg_t_from),
        seg_t_to=np.array(seg_t_to),
        seg_p2=np.array(seg_p2),
    )


def node_response(rays: RaySet, m: int, num_legendre: int):
    """Radiance at every node per unit source coefficient.

    Returns (G, GB): G[node, level, l - m] is the mode-m radiance at the node
    caused by a unit source coefficient s_l at that level (source
    S(r, mu) = sum_l s_l(r) pbar(l, m, mu), s_l linear between levels), and
    GB[node] is the transmission from the ground-leaving radiance.
    """
    n = len(rays.col.altitudes)
    ls = np.arange(m, num_legendre)
    P = np.stack([pbar(l, m, rays.sub_mu) for l in ls], axis=1)  # [n_sub, Lm]
    lo = (rays.sub_c * (1.0 - rays.sub_frac))[:, None] * P
    hi = (rays.sub_c * rays.sub_frac)[:, None] * P
    lo = np.add.reduceat(lo, rays.seg_ptr[:-1], axis=0)
    hi = np.add.reduceat(hi, rays.seg_ptr[:-1], axis=0)
    G = np.zeros((rays.n_nodes, n, len(ls)))
    GB = np.zeros(rays.n_nodes)
    GB[rays.ground_out] = 1.0
    for s in range(len(rays.seg_from)):
        a, b, j0 = rays.seg_from[s], rays.seg_to[s], rays.seg_layer[s]
        G[b] = rays.seg_trans[s] * G[a]
        G[b, j0] += lo[s]
        G[b, j0 + 1] += hi[s]
        GB[b] = rays.seg_trans[s] * GB[a]
    return G, GB


def solar_transmission(col: Column, cos_sza: float, max_step: float = 2.0e3):
    """Direct-beam transmission to every level; zero inside the planet's shadow."""
    r = col.radii
    out = np.zeros(len(r))
    for j, rj in enumerate(r):
        p2 = rj**2 * (1.0 - cos_sza**2)
        if cos_sza < 0 and p2 < col.radius_ground**2:
            continue
        t_a, t_b = rj * cos_sza, np.sqrt(r[-1] ** 2 - p2)
        if t_b - t_a < 1e-6:
            out[j] = 1.0
            continue
        n = int(np.clip(np.ceil((t_b - t_a) / max_step), 4, 4000))
        t = t_a + (np.arange(n) + 0.5) * (t_b - t_a) / n
        tau = np.sum(col.k(np.sqrt(p2 + t * t) - col.radius_ground)) * (t_b - t_a) / n
        out[j] = np.exp(-tau)
    return out


@dataclass
class ColumnSolution:
    """Diffuse field of one column: psi[m][level, l - m] and the ground radiance."""

    cos_sza: float
    psi: list  # psi[m] has shape [N, L - m]
    ground_radiance: (
        float  # Lambertian ground-leaving radiance (direct + diffuse illumination)
    )
    ground_radiance_diffuse: float  # part caused by diffuse illumination only
    node_radiance: (
        list  # node_radiance[m][node]: total diffuse mode-m radiance at the ray nodes
    )

    def source_coefficients(self, col: Column, m: int):
        """ssa * beta_l * psi_l^m at the levels, shape [N, L - m]."""
        return col.ssa[:, None] * col.legendre[:, m:] * self.psi[m]


class CurvedColumnSolver:
    """Shares the tangent-ray operator between any number of SZA columns."""

    def __init__(
        self,
        col: Column,
        n_core: int = 16,
        max_step: float = 2.0e3,
        max_modes: int | None = None,
    ):
        self.col = col
        self.rays = build_rays(col, n_core=n_core, max_step=max_step)
        self.max_step = max_step
        num_legendre = col.legendre.shape[1]
        self.num_modes = (
            num_legendre if max_modes is None else min(max_modes, num_legendre)
        )
        rays = self.rays
        n = len(col.altitudes)
        self._response = []
        self._lu = []
        for m in range(self.num_modes):
            G, GB = node_response(rays, m, num_legendre)
            ls = np.arange(m, num_legendre)
            # analysis: psi_l(level) = 1/2 sum_nodes w pbar(l, m, mu) I(node)
            A = np.zeros((n, len(ls), rays.n_nodes))
            Pn = np.stack([pbar(l, m, rays.node_mu) for l in ls], axis=0)
            A[rays.node_level, :, np.arange(rays.n_nodes)] = (
                0.5 * rays.node_weight * Pn
            ).T
            A = A.reshape(n * len(ls), rays.n_nodes)
            D = (col.ssa[:, None] * col.legendre[:, m:]).reshape(
                -1
            )  # source coefficient per unit psi
            GD = G.reshape(rays.n_nodes, -1) * D[None, :]
            size = n * len(ls) + (1 if m == 0 else 0)
            K = np.zeros((size, size))
            K[: n * len(ls), : n * len(ls)] = A @ GD
            flux_row = None
            if m == 0:
                flux_row = np.zeros(rays.n_nodes)
                flux_row[rays.ground_in] = 2.0 * col.albedo * rays.core_w * rays.core_mu
                K[: n * len(ls), -1] = A @ GB
                K[-1, : n * len(ls)] = flux_row @ GD
            self._response.append((G, GB, A, GD, flux_row))
            self._lu.append(np.linalg.inv(np.eye(size) - K))

    def first_order(self, cos_sza: float, transmission=None):
        """First-order (singly scattered + ground-reflected direct) radiance at the nodes.

        The scattering angle is constant along a straight ray, so the phase
        function is evaluated with the direction at the receiving node.
        """
        col, rays = self.col, self.rays
        T = (
            solar_transmission(col, cos_sza, self.max_step)
            if transmission is None
            else transmission
        )
        H = self._response[0][0][:, :, 0]  # isotropic unit-source response
        GB = self._response[0][1]
        b_direct = col.albedo / np.pi * max(cos_sza, 0.0) * T[0]
        num_legendre = col.legendre.shape[1]
        out = []
        for m in range(self.num_modes):
            radiance = np.zeros(rays.n_nodes)
            for l in range(m, num_legendre):
                W = H @ (col.ssa * col.legendre[:, l] * T)
                radiance += (
                    (-1.0) ** l * pbar(l, m, rays.node_mu) * pbar(l, m, cos_sza) * W
                )
            radiance *= (2.0 - (m == 0)) / (4.0 * np.pi)
            if m == 0:
                radiance += GB * b_direct
            out.append(radiance)
        return out, b_direct

    def first_order_column(self, cos_sza: float, transmission=None):
        """First-order radiance of the column equation itself.

        The single-scatter source is expanded exactly like the multiple-scatter
        source (direction-dependent along the ray, fixed column SZA and azimuth).
        This is the zeroth-order problem of the horizontal perturbation series.
        """
        col = self.col
        T = (
            solar_transmission(col, cos_sza, self.max_step)
            if transmission is None
            else transmission
        )
        b_direct = col.albedo / np.pi * max(cos_sza, 0.0) * T[0]
        num_legendre = col.legendre.shape[1]
        out = []
        for m in range(self.num_modes):
            G, GB = self._response[m][0], self._response[m][1]
            ls = np.arange(m, num_legendre)
            coef = np.stack(
                [
                    (-1.0) ** l * col.ssa * col.legendre[:, l] * T * pbar(l, m, cos_sza)
                    for l in ls
                ],
                axis=1,
            )
            radiance = (
                np.einsum("njl,jl->n", G, coef) * (2.0 - (m == 0)) / (4.0 * np.pi)
            )
            if m == 0:
                radiance = radiance + GB * b_direct
            out.append(radiance)
        return out, b_direct

    def solve(
        self, cos_sza: float, transmission=None, column_forcing: bool = False
    ) -> ColumnSolution:
        forcing = self.first_order_column if column_forcing else self.first_order
        first, b_direct = forcing(cos_sza, transmission)
        return self.solve_forcing(cos_sza, first, b_direct)

    def solve_forcing(self, cos_sza: float, first, b_direct: float) -> ColumnSolution:
        """Solve one column for a prescribed first-order node radiance per mode."""
        col, rays = self.col, self.rays
        n = len(col.altitudes)
        psi, node_radiance = [], []
        b_diffuse = 0.0
        for m in range(self.num_modes):
            G, GB, A, GD, flux_row = self._response[m]
            rhs = A @ first[m]
            if m == 0:
                rhs = np.concatenate([rhs, [flux_row @ first[m]]])
            u = self._lu[m] @ rhs
            psi_m = u[: A.shape[0]]
            radiance = first[m] + GD @ psi_m
            if m == 0:
                b_diffuse = u[-1]
                radiance = radiance + GB * b_diffuse
            psi.append(psi_m.reshape(n, -1))
            node_radiance.append(radiance)
        return ColumnSolution(
            cos_sza, psi, b_direct + b_diffuse, b_diffuse, node_radiance
        )
