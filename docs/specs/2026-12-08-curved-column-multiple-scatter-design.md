# Curved-Column Multiple Scattering for 1D Spherical Atmospheres — Theory and Design

Date: 2026-12-08. Status: theory derived, Python reference solver verified, stage 1 C++ source implemented and measured (section 6), then sped up by pruning and capping the moments that scatter (section 6.1). Delta-M supported (section 6.2). Polarisation (`num_stokes` = 3) supported (section 6.3). Derivatives (JVP, VJP and the `wf_*` Jacobian) supported (`docs/specs/2026-12-08-curved-column-polarisation-derivatives-design.md` §5.9). Matrix-free iterative solve, faster kernels, 10 km sub-steps and every second tangent ray: 3-5× faster than successive orders for scalar and 5× for vector (same document, §5.10). Derivative sweeps on tables: Jacobian 4-6× and JVP/VJP about 4× faster than first measured (same document, §5.11).
Companion plan: `docs/plans/2026-12-08-curved-column-source.md`.
Next: delta-M, polarisation and derivatives are designed in
`docs/specs/2026-12-08-curved-column-polarisation-derivatives-design.md`.
Reference code: `tools/curved_column/` (see section 10).

This document is the authoritative description of the method. The plan tells an
implementer what to type; this document tells them why, and what is and is not
known to work. Where the two disagree, this document wins.

---

## 1. Summary

**Question.** In plane-parallel geometry the multiple-scatter problem is cheap
because the field separates into azimuthal Fourier modes, each a small
one-dimensional problem. Is there an equivalent structure in a spherical-shell
(1D) atmosphere?

**Answer.** Yes, but it is not the full rotation-group decomposition. The
useful structure is this:

1. Written in local coordinates (radius, local zenith cosine, azimuth from the
   sun, solar zenith angle), the streaming operator splits *exactly* into a
   **column operator** that never differentiates with respect to solar zenith
   angle (SZA), plus a small **ladder operator** `B` that couples neighbouring
   SZAs and neighbouring azimuthal modes `m → m ± 1`.
2. The column operator is the plane-parallel operator plus one curvature term.
   Its characteristics are **straight rays of constant impact parameter**
   ("tangent rays"). On those rays the problem separates into azimuthal modes
   exactly as in plane-parallel geometry.
3. The column operator **does not depend on the SZA or on the sun at all**.
   One operator per wavelength serves every SZA column, so adding SZA columns
   costs a back-substitution, not a new solve.
4. `B` is small (ratio of scale height to planet radius, times the logarithmic
   SZA gradient of the field). Dropping it gives "independent curved columns".
   Restoring it perturbatively gives a series that we have observed to converge
   toward the fully coupled solution.

**What this buys, measured with the Python reference solver** (scalar,
Lambertian surface; errors are percent of the multiple-scatter part of the limb
radiance; the references are described in section 5):

| Scene | Discrete ordinates, `num_sza=5` | Independent curved columns | + ladder correction |
|---|---|---|---|
| Rayleigh, SZA 60 | 3–19 | ≤ 0.1 below 30 km (reference-limited above) | not needed |
| Rayleigh, SZA 80 | 4–28 | 0.1–0.3 at 750 nm, ≤ 1.4 at 450 nm (reference-limited) | not needed |
| Aerosol g = 0.7, SZA 60 | 4–22 | ≤ 0.8, one point at 2.0 | ≤ 1.0 (1st order) |
| Aerosol g = 0.7, SZA 80 | 4–41 | ≤ 2.2 | ≤ 0.9 (2nd order) |

Successive orders with its default 110 directions carries a 1–3 % quadrature
error on the same quantity (section 5.4), so the curved-column solver with about
100 rays per level is more accurate than the default successive-orders
configuration, not only than discrete ordinates.

**What is not known yet.** Stage 1 C++ exists and its cost is measured
(sections 6 and 6.1). Polarisation, BRDF surfaces, derivatives, refraction of
the internal rays, and SZA beyond about 85° are untested. Phase functions with
many Legendre moments are handled by capping the orders that scatter more than
once (`num_streams`): a cap of 8 is within 0.03 % of the multiple-scatter
signal of no cap for a forward-peaked aerosol with 16 or 32 moments (section
6.1). The two-level iteration of section 4.6 is not implemented; it is no
longer needed for these cases.

---

## 2. What the engine does today

Both existing multiple-scatter sources are kept; the new source is a third
option.

**Discrete ordinates** (`MultipleScatterSource::discrete_ordinates`,
`cpp/lib/sktran_disco/`). One complete plane-parallel solve per SZA
(`cpp/lib/sktran_disco/source_term/do_source.cpp`, the loop that builds an
`OpticalLayerArray` and an `RTESolver` per SZA); nothing is shared between SZAs
and the cost is exactly linear in `num_sza`. The source is interpolated in
cos(SZA) and integrated along the spherical line of sight, but the diffuse field
itself is plane parallel. Measured: 2.4 ms per wavelength per SZA (scalar, 66
levels, 16 streams, one thread); limb radiance 0.5–6 % of the *total* radiance
too high relative to successive orders, growing with altitude and SZA.

**Successive orders** (`MultipleScatterSource::successive_orders`,
`cpp/lib/successive_orders/`). Source points on an altitude × cos(SZA) grid,
110 incoming and outgoing directions per point by default, every incoming ray
traced, sparse transport, fixed point `x = S(b + T x)` with Anderson
acceleration. Fully spherical and fully coupled between SZAs. Measured: 9 / 82 /
154 ms per wavelength for `num_sza` = 1 / 5 / 9 and 0.3 / 2.1 / 3.9 s of
geometry construction (scalar, one thread). Its accuracy is limited by the
angular quadrature: see section 5.4.

---

## 3. Theory

### 3.1 Coordinates and the streaming operator

Describe a point by its radius `r` and its solar zenith angle `Θ` (the angle
between the local vertical `û` and the direction to the sun `ŝ`). In a 1D
atmosphere lit by the sun nothing depends on the position's azimuth around the
sun axis. Describe a *propagation* direction `Ω` by

```
Ω = μ û + sqrt(1 − μ²) ( cos φ ê_s + sin φ ê_3 )
```

where `μ` is the local zenith cosine (`μ > 0` travels upward), `ê_s` is the
horizontal unit vector pointing toward the sub-solar point, and
`ê_3 = û × ê_s`. So `φ` is the propagation azimuth measured from the sunward
horizontal.

In these coordinates the streaming operator is

```
Ω·∇ = μ ∂/∂r + (1 − μ²)/r ∂/∂μ + sqrt(1 − μ²)/r · [ −cos φ ∂/∂Θ + sin φ cot Θ ∂/∂φ ]
      \_______________________/   \_______________________________________________/
          column operator D                     ladder operator B
```

This was checked numerically against finite differences of random smooth
fields (agreement 7e-9). The first two terms are the plane-parallel term and
the familiar spherical curvature term. The bracket is the only place where the
SZA appears.

### 3.2 What the rotation group gives, and why it is not the speed-up

The whole problem is invariant under rotations of space (rotating the sun and
the field together). Expanding the joint dependence on `Θ` and `φ` in
`P_L^n(cos Θ) e^{inφ}`, the total degree `L` is conserved by the transport
operator, the bracket maps `n → n ± 1` only, and scattering is diagonal in `n`.
For homogeneous shells the plane-parallel eigen-solutions carry over with
`exp(κ z)` replaced by modified spherical Bessel functions `i_l(κ r)` and
`(−1)^l k_l(κ r)`; these solve the spherical moment equations for every
azimuthal order (checked, residual ≤ 1e-10).

This is exact and elegant, and it is **not** the route to take:

* The solar beam is not an eigenfunction. The terminator spreads the forcing
  over hundreds of degrees `L`.
* Every `L` block still couples all azimuthal orders `n ≤ L`.
* The Bessel basis is expected to be badly conditioned in the thin upper shells
  (untested).

The decomposition is still useful as a measuring stick: in an isotropic toy
problem the solution operator of block `L` differs from that of block 0 only
when the horizontal wavelength approaches the photon's horizontal reach. That
is the statement, in operator form, that horizontal coupling is weak.

### 3.3 The split that is useful

Write the equation for the diffuse radiance `I(r, μ, φ; Θ)` as

```
(D + B) I = −k ( I − J[I] − J₁ )
```

with `k` the extinction, `J[I]` the multiple-scatter source and `J₁` the
single-scatter source of the direct beam. Use the cosine series
`I = Σ_{m≥0} I^m(r, μ; Θ) cos mφ` (the scalar field is symmetric about the solar
plane). With `s = sqrt(1 − μ²)` the ladder operator acts as

```
(B I)^0 = −(s / 2r) ( ∂_Θ + cot Θ ) I^1
(B I)^1 = −(s / r) [ ∂_Θ I^0 + ½ ( ∂_Θ + 2 cot Θ ) I^2 ]
(B I)^m = −(s / 2r) [ ( ∂_Θ − (m−1) cot Θ ) I^{m−1} + ( ∂_Θ + (m+1) cot Θ ) I^{m+1} ],   m ≥ 2
```

`D` acts on the scale of the scale height or the mean free path. `B` acts on
the scale `r` times the SZA scale of the field. Their ratio is of order
`(H/R) · ∂ ln I / ∂Θ`: about 1e-3 per unit logarithmic SZA gradient, growing
toward the terminator where the solar transmission changes quickly with SZA.

Two consequences decide the design:

* **Rayleigh scattering is nearly immune to `B` at first order.** `B` feeds
  mode `m ± 1` from mode `m`, and the leading effect is the horizontal flux
  moment `(l, m) = (1, 1)`. Rayleigh has `β₁ = 0`, so that moment does not
  scatter. Phase functions with a non-zero asymmetry parameter do scatter it.
  This is why independent columns are accurate to the noise of the reference for
  Rayleigh and show 1–2 % errors for the aerosol test (section 5.3).
* **`B` is a source term, not an operator change.** It can be evaluated on the
  same rays from quantities already available and fed back through the same
  factorised column operator (section 3.7).

### 3.4 Curved columns: the zeroth-order problem

Drop `B`. For each SZA column `Θ_k` and each azimuthal mode `m`:

```
μ ∂I^m/∂r + (1 − μ²)/r ∂I^m/∂μ = −k ( I^m − J^m − J₁^m )
```

The characteristics of the left side satisfy `dr/dt = μ`, `dμ/dt = (1 − μ²)/r`,
so `p = r sqrt(1 − μ²)` is constant: they are straight lines with impact
parameter `p`. With `t` the signed distance from the tangent point,

```
r(t) = sqrt(p² + t²),      μ(t) = t / r(t),      dI^m/dt = −k ( I^m − J^m − J₁^m )
```

Physically: radiance is carried along true straight rays, with the correct
change of zenith angle and the correct path lengths through every shell, but
the atmosphere met along the ray is assumed to have the source function of this
column, with its azimuth carried along unchanged.

Three properties make this the object to discretise:

1. The left side contains no `Θ` and no `φ`: **the same operator for every SZA
   column and every azimuthal mode `m` uses the same rays.**
2. It contains nothing about the sun. Build it once per wavelength.
3. Modes decouple; mode `m` only involves Legendre orders `l ≥ m`.

### 3.5 Expansion conventions

These are the conventions of the reference code and must be kept identical in
any port.

```
phase function            P(cos ξ) = Σ_l β_l P_l(cos ξ),          β_0 = 1
                          (β_l includes the factor 2l+1; Rayleigh is β = [1, 0, ≈0.5])
normalised Legendre       pbar(l, m, μ) = sqrt( (l−m)! / (l+m)! ) P_l^m(μ)
radiance moments          ψ_l^m(r) = ½ ∫_{−1}^{1} pbar(l, m, μ) I^m(r, μ) dμ
multiple-scatter source   J^m(r, μ) = ω(r) Σ_{l≥m} β_l(r) ψ_l^m(r) pbar(l, m, μ)
                          J(r, μ, φ) = Σ_m cos(mφ) J^m(r, μ)
solar irradiance          F₀ = 1 on a plane normal to the beam (radiance per unit F₀)
```

`β_l` matches the engine storage `atmosphere.storage().leg_coeff(l, level, wavel)`
(first Stokes block). The moment `ψ` is of the *whole diffuse radiance*
(first order and higher), so `J` is the source of scattering orders two and up;
the engine's single-scatter source supplies order one along the line of sight.

### 3.6 First-order forcing

The diffuse field is driven by the singly scattered radiance `I₁` and by the
direct beam reflected from the surface. Two variants exist and both are in the
reference code.

**Exact-angle forcing (default, `solve(cos_sza)`).** Along a straight ray the
scattering angle between the solar beam and the ray is constant. So the phase
function can be taken out of the path integral and evaluated with the direction
at the receiving node:

```
I₁^m(node) = (1/4π) (2 − δ_{m0}) Σ_{l≥m} (−1)^l pbar(l, m, μ_node) pbar(l, m, cos Θ) W_l(node)
             + δ_{m0} GB(node) B_direct

W_l(node)  = ∫ along the ray up to the node of  ω β_l T(r', Θ) k e^{−τ} dt
B_direct   = (A/π) cos Θ T(r_ground, Θ)                      (Lambertian albedo A)
```

`GB(node)` is the transmission from the surface to the node along a ray that
left the surface (zero on rays that have not touched it). The approximation is
only in the solar transmission: `T(r', Θ)` of the column is used at every point
of the ray instead of the transmission at that point's true SZA, and the
reflected beam uses the column's SZA for every surface point.

**Column forcing (`solve(cos_sza, column_forcing=True)`).** Treat `J₁` like any
other source of the column equation, with coefficients

```
s_{1,l}^m(r) = (1/4π) (2 − δ_{m0}) (−1)^l ω(r) β_l(r) T(r, Θ) pbar(l, m, cos Θ)
```

so the scattering angle varies along the ray as the frozen `(Θ, φ)` dictate.
This is less accurate by itself (section 5.3) but it is the *exact* zeroth-order
problem of the perturbation series in `B`, which is what the ladder correction
needs as its starting point.

### 3.7 Ladder correction (first-order horizontal coupling)

Let `I⁽⁰⁾` be the column solution with column forcing. The correction `δI`
satisfies the same column equation with a streaming source `E = −B I⁽⁰⁾`:

```
D δI^m = −k ( δI^m − J^m[δI] ) + E^m ,      δI = 0 entering at the top,  Lambertian surface acting on δI
```

Everything needed is already on the ray nodes:

1. `E^m(node)` from the formulas of section 3.3, with `∂/∂Θ` taken by finite
   differences across the SZA columns (the node set is identical in every
   column) and `s/r` from the node.
2. Integrate along each ray: `δI₁(b) = t_ab δI₁(a) + w_a E(a) + w_b E(b)`, with
   `t_ab` the segment transmission and `w_a, w_b` the path integrals of
   `e^{−τ}` against a source linear in path length.
3. Solve the same per-mode system (section 4.5) with `δI₁` as the first-order
   radiance. One extra sweep and one extra back-substitution per column.

Iterating (`I⁽ⁿ⁺¹⁾ = I⁽⁰⁾ + C[I⁽ⁿ⁾]`, with `C` the three steps above) gives the
higher orders. Measured convergence is in section 5.3. The prototype is
`tools/curved_column/ladder.py`.

For the isotropic toy problem the first-order term vanishes by symmetry and the
leading correction is second order: `−G₂ ∇²_Θ q` with `G₂ = (G₁ − G₀)/2` and
`∇²_Θ` the Laplace–Beltrami operator on the sphere. That special case reduced
the error at SZA 85° from 0.2–0.7 % to below 0.05 %, an earlier sign that the
series behaves.

---

## 4. Discretisation: tangent rays

Reference implementation: `tools/curved_column/curved_column.py` (about 400 lines).
Function names below refer to that file.

### 4.1 Rays and nodes (`build_rays`)

Levels `r_0 < r_1 < … < r_{N−1}`, `r_0` the surface. Two families of rays:

* **Tangent rays**, one per level `i`, impact parameter `p = r_i`. Each carries
  an inbound node at every level `j > i` (`μ = −sqrt(1 − (r_i/r_j)²)`), a
  tangent node at level `i` (`μ = 0`), and an outbound node at every level
  `j > i` (`μ = +sqrt(…)`).
* **Core rays**, `n_core` of them. `μ_c` are Gauss–Legendre nodes on (0, 1)
  and denote the zenith cosine *at the surface*; `p = r_0 sqrt(1 − μ_c²)`.
  Each carries an inbound node at every level down to the surface
  (`ground_in`), then restarts from a separate surface node (`ground_out`) with
  the Lambertian surface radiance and carries an outbound node at every level.
  No segment joins `ground_in` to `ground_out`.

A ray meets every level exactly at one of that level's quadrature directions,
so **no angular interpolation is ever needed**. Node count is
`N² + 2 N n_core` (6468 for 66 levels and 16 core rays).

### 4.2 Angular quadrature at a level

For `∫_{−1}^{1} f(μ) dμ` at level `j`, with horizon cosine
`μ_h = sqrt(1 − (r_0/r_j)²)`:

* directions with `|μ| > μ_h` come from core nodes; changing variables from the
  surface cosine gives the weight `w_c (r_0/r_j)² μ_c / |μ_node|`;
* directions with `|μ| ≤ μ_h` come from the `2j + 1` tangent nodes, with
  trapezoid weights in `μ` over the sorted nodes.

With 81 levels and 16 core rays the quadrature errors are 1.7e-4 for `∫ 1`,
2.2e-6 for `∫ μ²` and round-off for `∫ |μ|`.

### 4.3 Segments (`_substeps`)

A segment joins consecutive nodes of a ray and crosses one layer. It is split
into `n = clip(max(ceil(length / max_step), ceil(τ_estimate / 0.2)), 2, 64)`
midpoint sub-steps (`max_step` = 2 km). Per sub-step `dτ = k(z) dt` with the
extinction linear in altitude, and the contribution weight is
`c = exp(−τ_after) (1 − exp(−dτ))` where `τ_after` is the optical depth from
the sub-step to the end of the segment. Source coefficients are linear in
altitude between the two bounding levels (`sub_frac`).

Segments next to a tangent point are long (113 km for a 1 km layer), which is
why they get many sub-steps: about 50 000 sub-steps in total for 66 levels.

### 4.4 Node response (`node_response`)

For mode `m`, `G[node, level, l − m]` is the radiance at the node caused by a
unit source coefficient at that level, and `GB[node]` the transmission from the
surface radiance. One sweep along each ray:

```
G[b]            = t_s · G[a]
G[b, j0,   :]  += Σ_substeps c (1 − frac) pbar(l, m, μ_substep)
G[b, j0+1, :]  += Σ_substeps c frac       pbar(l, m, μ_substep)
GB[b]           = t_s · GB[a],            GB[ground_out] = 1
```

`j0` is the lower level of the layer containing segment `s`. The isotropic
response `H = G^{m=0}[:, :, l=0]` is reused for the forcing integrals `W_l`.

### 4.5 The per-mode linear system (`CurvedColumnSolver`)

Unknowns for mode `m`: the moments `ψ_l^m` at every level (`N (L − m)` numbers)
and, for `m = 0` only, the diffuse part of the surface radiance `b`.

```
A[(j, l), node]   = ½ w_node pbar(l, m, μ_node)        for nodes on level j      (analysis)
D[(j, l)]         = ω_j β_{l,j}                                                  (source per unit ψ)
f[ground_in c]    = 2 A_lambert w_c μ_c                                          (surface flux row, m = 0)

K = [ A G D     A GB ]          u = [ ψ ]          u₁ = [ A I₁ ]
    [ fᵀ G D     0   ]              [ b ]               [ fᵀ I₁ ]

( I − K ) u = u₁
```

`K` contains no solar geometry. The reference inverts `I − K` once per mode and
applies the inverse to every SZA column's `u₁`. Node radiances, if wanted, are
`I = I₁ + G D ψ + GB b`.

**Active and inactive moments (C++ only).** A moment whose `D` entry is zero
(`|ω_j β_{l,j}| ≤ 1e-12`: no aerosol at that level, `β_1 = 0` for Rayleigh, a
non-scattering level) or whose order is at or above the cap `num_streams` is
*inactive*: it is not a source, so its column of `K` is zero. With `a` the active
and `b` the inactive unknowns (the surface unknown is always active),

```
(I − K_aa) u_a = u₁_a,        u_b = u₁_b + K_ba u_a.
```

Only `I − K_aa` is factorised. For zero `D` entries this is exact; for the cap
it is the approximation that orders at or above the cap scatter only once more,
towards the observer, through `u_b` (they still enter `u₁`). `u_b` is always
returned, because derivatives need it (section 6.1).

### 4.6 Solving: dense now, two-level iteration later

The dense solve is exact and is what has been verified. Its cost is set by the
number of Legendre moments `L` actually present:

```
assembly   ≈ nodes · N · Σ_m (L − m)²  flops
LU         ≈ (N³/3) · Σ_m (L − m)³     flops
```

For Rayleigh (`L = 3`, 66 levels) that is about 6e6 + 3e6 flops per wavelength:
a few milliseconds, nearly independent of the number of SZA columns. For
`L = 16` it is about 0.6e9 + 1.8e9 flops: fine as a reference, too slow for
production. Measured (66 levels, one thread, section 6): for `L = 3` about 6 ms
per build plus 0.3 ms per added SZA column; for `L = 16` about 300 ms per build
plus 4.5 ms per column. After the changes of section 6.1: about 2.7 ms per build
for `L = 3`, 163 ms for `L = 16` with every moment active, and much less when
moments are inactive or capped. With inactive moments, replace `N (L − m)` in
the LU estimate by the number of active unknowns of mode `m`, and one factor
`N (L − m)` in the assembly estimate likewise.

**The effective `L` must be detected per wavelength.** The engine stores
`num_singlescatter_moments` orders (16 by default) even for pure Rayleigh; use
the highest order with a non-negligible coefficient at any level.

The proposed production algorithm for many moments is a matrix-free two-level
iteration: one source-iteration sweep `x ← K x + q` (cost about
`3 · nodes · Σ_m (L − m)` flops per column), followed by an exact solve
restricted to the low orders `l ≤ l_c` and the surface unknown (a small dense
system, assembled by the same code as the full `K`). Higher orders converge by
themselves because their scattering eigenvalue `ω β_l / (2l+1)` is small.
Measured spectral radii of the error-propagation matrix for `m = 0`
(`tools/curved_column/gate_rates.py`):

| Column | plain sweep | exact `l ≤ 1` | exact `l ≤ 2` | exact `l ≤ 3` |
|---|---|---|---|---|
| Rayleigh, optical depth 0.63 | 0.59 | 0.05 | 0 | 0 |
| Rayleigh + haze, optical depth 1.5, g = 0.7 | 0.76 | 0.27 | 0.14 | 0.11 |
| Cloud-like layer, optical depth 8, albedo 0.8, g = 0.85 | 0.96 | 0.67 | 0.55 | 0.47 |

Modes `m ≥ 4` converge at 0.05–0.14 per plain sweep in the haze case. So three
to five iterations with `l_c = 2` for clear and hazy atmospheres; thick cloud
needs Krylov acceleration or a larger coarse space. **This iteration has not
been implemented**, only its spectral radius measured from the dense matrices.

Related measurement from the isotropic toy: using the *plane-parallel* column
as a preconditioner for the curved column contracts the error by about 0.01 per
iteration for optical depths 0.1–3 and albedo 0–0.9. That is an alternative
coarse solver if a plane-parallel solver that accepts a general source becomes
available.

### 4.7 Using the solution along a line of sight

Store the source coefficients `c_l^m(level, column) = ω β_l ψ_l^m`. At a point
on the line of sight with altitude `z`, local SZA `Θ`, and propagation
direction `(μ, φ)` in the local frame:

```
J(z, μ, φ) = Σ_m cos(mφ) Σ_{l≥m} c_l^m(z, Θ) pbar(l, m, μ)
```

with `c` linear in altitude between levels and linear in cos(SZA) between
columns. A line of sight that ends on the surface adds the diffuse surface
radiance `b(Θ_surface)`; the reflected direct beam belongs to the single-scatter
source.

**Azimuth convention.** The engine's relative azimuth of a viewing ray is 0 for
forward scattering. The propagation azimuth of this document is
`φ = π − relative azimuth`. The plane-parallel gate distinguishes the two
mappings at the 6–25 % level, so it cannot be got wrong silently.

**Columns must follow the line of sight.** A single column at the tangent point
is wrong by 2.8 % at SZA 60° and 11 % at SZA 80° (10 km tangent, 450 nm,
azimuth 0) because the SZA changes by several degrees along a limb path. Five
to nine columns spanning the SZA range of the rays remove this; they cost one
back-substitution each.

---

## 5. Evidence

All numbers are from the scripts in `tools/curved_column/` or their
predecessors, run against the build of 2026-10-06. Scalar radiance, Lambertian
albedo 0.3, US76 atmosphere on a 1 km grid to 65 km unless stated.

### 5.1 The solver is correct

| Check | Script | Result |
|---|---|---|
| Isotropic scattering vs an independent brute-force oracle; optical depth 0.1–1, albedo 0–0.9, SZA 0–85° | `gate_oracle.py` | multiple-scatter source within 0.063 % over 0–50 km; surface radiance within 0.009 % |
| Plane-parallel limit (radius × 1e4) vs discrete ordinates in plane-parallel geometry, Rayleigh, 350 nm, three azimuths, four view angles | `gate_plane_parallel.py rayleigh` | −0.015 … +0.088 % |
| Same with a 16-moment aerosol | `gate_plane_parallel.py aerosol` | −0.067 … +0.068 % |
| Resolution: 16 core rays and 2 km steps vs 32 core rays and 500 m steps | `gate_so_convergence.py` | ≤ 0.007 % (8 core rays: ≤ 0.095 %) |

### 5.2 Independent columns vs coupled successive orders, Rayleigh

Limb, tangent 10 / 20 / 30 / 40 / 50 km; percent of the multiple-scatter
radiance; reference successive orders with 590 directions and coupled columns
(converged to about 0.4 %, see 5.4).

| Case | Wavelength | Independent curved columns | One curved column | Discrete ordinates `num_sza=5` |
|---|---|---|---|---|
| SZA 60, azimuth 0 | 450 nm | −0.06 −0.06 −0.02 0.22 0.47 | 2.80 0.76 0.22 0.34 0.55 | 3.3 5.5 9.5 13.8 17.5 |
| SZA 60, azimuth 0 | 750 nm | 0.03 0.06 0.06 0.03 −0.02 | 0.78 0.26 0.14 0.09 0.03 | 6.1 10.0 13.7 16.8 19.3 |
| SZA 60, azimuth 180 | 450 nm | 0.02 −0.03 −0.01 0.22 0.47 | −2.48 −0.69 −0.11 0.26 0.53 | 3.3 5.4 9.4 13.8 17.5 |
| SZA 80, azimuth 0 | 450 nm | 0.16 0.19 0.31 0.83 1.42 | 11.6 3.4 1.5 1.7 2.1 | 4.1 6.6 12.0 18.2 23.5 |
| SZA 80, azimuth 0 | 750 nm | 0.13 0.23 0.27 0.24 0.17 | 2.0 0.7 0.4 0.3 0.2 | 7.8 13.9 19.8 24.6 28.2 |

The 0.2–0.5 % entries at 40–50 km and 450 nm appear with the same sign in every
azimuth and in the one-column run; they are the reference's quadrature error.
"One curved column" agrees with successive orders at `num_sza=1` to about
0.1 % below 30 km (for example 2.80 against 2.85 and 11.6 against 11.4 at
10 km), which shows the two methods make the same single-column approximation
there; above 30 km they differ by the reference's quadrature error.

Nadir views (earlier test): one column at the local SZA is within 0.07 % of
coupled successive orders up to SZA 80° and 0.3 % at 85°; discrete ordinates is
off by 0.7–2.4 %.

Isotropic toy problem, multiple-scatter source at 20 / 40 km: plane-parallel
column 3.9 / 10.2 % (SZA 60), 4.6 / 12.8 (80), 5.2 / 15.2 (85); curved column
below 0.05 (60), 0.07 / 0.22 (80), 0.22 / 0.71 (85).

### 5.3 Forward-peaked aerosol, and the ladder correction

Rayleigh plus a conservative Henyey–Greenstein aerosol, g = 0.7, 16 moments:
a layer at 20 km (peak 1e-6 /m, width 3 km) and a boundary layer; aerosol
optical depth 0.085. Same units as above.

| Case (reference) | Wavelength | Independent, exact-angle forcing | Independent, column forcing | + ladder, 1st order | + ladder, 2nd order |
|---|---|---|---|---|---|
| SZA 60, az 90 (1202 dir, 1 column) | 450 nm | 0.17 0.06 0.00 0.20 0.13 | 0.28 0.19 0.18 0.41 0.37 | 0.17 0.06 −0.02 0.18 0.11 | 0.17 0.05 −0.03 0.16 0.09 |
| | 750 nm | 0.61 0.07 0.17 0.50 0.28 | 1.07 0.54 0.87 1.30 1.15 | 0.52 −0.04 0.00 0.30 0.04 | 0.54 −0.02 0.05 0.36 0.12 |
| SZA 60, az 180 (1202 dir, 5 columns) | 450 nm | 0.34 0.72 0.09 0.34 0.27 | 0.43 0.77 0.34 0.64 0.61 | 0.26 0.49 0.07 0.32 0.23 | 0.25 0.47 0.06 0.30 0.21 |
| | 750 nm | 0.80 2.03 0.44 0.76 0.51 | 1.24 2.21 1.42 1.90 1.75 | 0.34 0.97 0.17 0.47 0.18 | 0.36 0.97 0.26 0.58 0.31 |
| SZA 80, az 0 (1202 dir, 9 columns) | 450 nm | −0.91 −1.22 −0.30 0.63 0.46 | −0.46 −0.19 0.42 1.54 1.53 | 0.42 0.59 0.31 1.34 1.25 | 0.12 0.23 −0.11 0.72 0.43 |
| | 750 nm | −1.71 −2.22 −1.79 0.19 −0.69 | 2.07 3.39 1.90 4.18 3.79 | 1.68 1.12 0.19 2.30 1.61 | 0.45 −0.12 −0.90 0.89 −0.12 |

Reading the table:

* Independent columns with exact-angle forcing: within 0.8 % at SZA 60° except
  one point at 2.0 % (750 nm, 20 km, the centre of the aerosol layer, looking
  away from the sun), and within 2.2 % at SZA 80°.
* The ladder series converges toward the coupled reference: at SZA 80° and
  750 nm the worst error goes 4.2 → 2.3 → 0.9 %.
* Multiple scattering is 6–48 % of the total radiance in these cases, so the
  errors in total radiance are two to seventeen times smaller than the entries.
* Discrete ordinates with `num_sza=5` on the same cases: 4–25 % (450 nm) and
  9–41 % (750 nm).

The successive-orders reference with 1202 directions is converged to about
0.15 % for Rayleigh (5.4); its convergence for this aerosol has not been
measured, so residuals below about 0.5 % in this table should not be
interpreted.

### 5.4 Successive orders is limited by its direction count

Rayleigh, SZA 60, azimuth 90, one column, maximum over three wavelengths and
five tangent altitudes of the difference from the tangent-ray solver
(`gate_so_convergence.py`):

| Successive-orders directions | Max difference | Wall time, 3 wavelengths, 8 threads |
|---|---|---|
| 110, default reduced-horizon rings | 3.3 % | 0.3 s |
| 110, plain Lebedev | 7.4 % | 0.3 s |
| 302 | 0.9 % | 1.2 s |
| 590 | 0.4 % | 3.7 s |
| 1202 | 0.15 % | 13.2 s |

Successive orders converges *toward* the tangent-ray result as directions are
added. **Do not use default successive orders as truth below about 1 % of the
multiple-scatter signal.** Use the oracle, plane-parallel discrete ordinates, or
successive orders with at least 590 directions.

### 5.5 Not verified

* Polarisation. The build used here gave inconsistent Q/I between vector
  successive orders and discrete ordinates even in plane-parallel geometry, so
  no polarised reference was available.
* BRDF surfaces, emission sources, refraction of the internal rays.
* SZA above 85°, and any case with the tangent point in darkness.
* Derivatives.
* Any timing of a compiled implementation.

---

## 6. Cost model

Measured in NumPy (66 levels, 16 core rays, 6468 nodes, multithreaded BLAS):
0.23 s to build all modes for 3 moments, 1.2 s for 16 moments. The 3-moment
figure is dominated by Python loops, not arithmetic.

Measured with the stage 1 C++ source (`tools/curved_column/benchmark_engine.py`;
Apple M4 Pro, dev build with Apple Accelerate, single thread, no OpenMP; limb
rays, SZA 60 deg, relative azimuth 0, 66 levels). Time is per wavelength after
engine construction; error is the largest relative difference of the
multiple-scatter radiance from successive orders with 590 directions, over the
limb rays.

Rayleigh (20 wavelengths, 3 moments); 590-direction reference 525 ms:

| Source | ms / wavelength | max error, % of MS |
|---|---|---|
| Discrete ordinates, 16 streams, `num_sza=1` | 2.37 | 19.56 |
| Discrete ordinates, 16 streams, `num_sza=5` | 9.96 | 19.50 |
| Successive orders, default (110 directions), `num_sza=5` | 75.83 | 3.32 |
| Curved column, `num_sza=1` | 6.23 | 5.45 |
| Curved column, `num_sza=5` | 7.30 | 0.46 |
| Curved column, `num_sza=9` | 8.36 | 0.47 |

Rayleigh + aerosol (4 wavelengths, 16 moments); 590-direction reference 742 ms:

| Source | ms / wavelength | max error, % of MS |
|---|---|---|
| Discrete ordinates, 16 streams, `num_sza=1` | 8.37 | 22.38 |
| Discrete ordinates, 16 streams, `num_sza=5` | 38.39 | 22.41 |
| Successive orders, default (110 directions), `num_sza=5` | 104.11 | 2.99 |
| Curved column, `num_sza=1` | 300.44 | 2.17 |
| Curved column, `num_sza=5` | 320.16 | 0.86 |
| Curved column, `num_sza=9` | 337.65 | 0.87 |

Engine construction is 0.00-0.01 s for discrete ordinates and curved column
and 2.12 s for successive orders.

Reading the table: for Rayleigh the curved column source costs 7.3 ms at five
SZA columns, against 10.0 ms for discrete ordinates and 75.8 ms for default
successive orders, and its cost is nearly independent of the number of columns
(6.2 ms at one, 8.4 ms at nine; each added column costs about 0.3 ms). With 16
moments it costs 320 ms, about 8 times discrete ordinates at five SZA, which is
the "reference-grade only" regime of the estimate made before stage 1. The
0.2-0.5 s estimate for 16 moments held; the Rayleigh estimate of a few ms held
(measured 6.2-8.4 ms for 1 to 9 columns).
Curved column at `num_sza=1` is 5.45 % (Rayleigh) and 2.17 % (aerosol) from the
reference on this azimuth-0 geometry, so `num_sza ≥ 5` is needed for the
quoted accuracy.

Further measurements, from reviewers' scratch builds and runs on the same
machine (single thread, 66 levels); where they overlap with the table above
they agree with it:

- `ColumnOperator` alone (scratch -O3 build): build 6.1 ms and 0.28 ms per SZA
  column solve for N=66, L=3; build 303 ms and 4.5 ms per solve for N=66,
  L=16 (LU about 150 ms, peak RSS 76 MB; the LU figure is wrong, see section
  6.1: the LU takes about 77 ms of the build); N=101, L=16 about 1.0 s per build and
  about 122 MB of LU storage per thread. The per-column solve is not negligible
  for Rayleigh (9 columns add about 40 % to the build) because `solve`
  multiplies the dense node response by the weights and re-evaluates `pbar` per
  node. Tabulating node `pbar` in `build` and batching the columns into one
  multi-right-hand-side solve are the obvious fixes; neither is done.
- Engine, per wavelength, 5 SZA columns: about 8 ms for Rayleigh, 319 ms for 16
  moments, 1.1 s for 24 moments (discrete ordinates with 16 streams: 43 ms).
  Cost grows roughly as L^4 in the number of Legendre moments. Memory of the
  dense per-mode LU grows as N^2 * sum over m of (L-m)^2, about 3 GB per thread
  at L=64 and 66 levels. Stage 1 has no cap on the number of moments; a cap or
  the two-level iteration is required before many-moment phase functions are
  usable, because an allocation failure inside the OpenMP wavelength loop would
  abort the process.

The two-level iteration estimate has not been measured (it is not implemented):
about 6e7 flops for 16 moments and 5 columns, 20-40 ms.
**That figure is an estimate.**

### 6.1 Speed-ups after stage 1

**Where the stage 1 time went.** Scratch timing harness linked against the C++
test build (OpenBLAS, one thread; 66 levels, 16 core rays, 6468 nodes;
g = 0.7 moments). Each part was measured by removing it and timing the rest:

| Part of `build()` | L = 3 | L = 16 |
|---|---|---|
| Rank-1 updates of `K`, one per node | 4.7 ms | 195 ms |
| LU (Eigen `PartialPivLU`) | 0.3 ms | 81 ms |
| Sweep: sub-step Legendre recurrences and attenuation | 1.1 ms | 27 ms |
| Whole build | 6.2 ms | 295 ms |

The LU of the 16 mode matrices alone takes 73-77 ms in Eigen, 75 ms in
OpenBLAS `dgetrf` and 25 ms in Apple Accelerate `dgetrf` (one thread; the
earlier "LU about 150 ms" in section 6 was wrong).

**Changes, in order.**

1. Each node's scaled response is stored by level, and each level's rows of
   `K` are one matrix product (node `pbar` rows times node responses) instead
   of one rank-1 update per node. `pbar` at the nodes depends on the geometry
   only and is tabulated once. `solve()` takes all SZA columns and
   back-substitutes them together. The responses are gathered a block of
   consecutive sweep visits at a time, at most 16 MiB per block
   (`set_assembly_bytes`), so the scratch memory does not grow with the grid;
   build time was the same for blocks of 1 to 64 MiB at 66 levels. The
   isotropic response `H` of the first-order forcing is its own path integral
   in the sweep, so it does not depend on which moments are sources.
2. Inactive moments (section 4.5): zero `ω β` entries are not columns of `K`,
   only `I − K_aa` is factorised, and the sweep carries only the active
   moments, evaluating the Legendre recurrence (precomputed coefficients) only
   up to the highest active order of the layer.
3. `num_streams` caps the orders that are sources (section 4.5).

Operator only, same harness, build time (ms), and the solve of 5 SZA columns:

| Case | Stage 1 | After 1 | After 2 |
|---|---|---|---|
| Rayleigh, L = 3 (`β_1 = 0`) | 6.1 | 3.6 | 2.7 |
| L = 16, aerosol at every level | 288 | 172 | 163 |
| L = 16, aerosol on the lowest 20 levels, Rayleigh above | 285 | 168 | 28 |
| L = 16, aerosol on the lowest 10 levels | not measured | not measured | 14 |
| Solve, 5 columns, L = 3 / L = 16 | 1.3 / 20 | 0.6 / 7.9 | 0.6 / 7.2 |

Results agree with stage 1 to rounding (the C++ and Python tests are
unchanged and pass).

**Memory** (same harness, peak RSS of the process, one thread, 16 moments, 201
levels, 46833 nodes): with aerosol on the lowest 20 levels, 260 MB after the
build and 340 MB after solving 5 columns; with aerosol at every level, 763 MB
and 792 MB. The second is mostly the LU factors of the 16 modes, `N² Σ (L−m)²`
doubles, about 480 MB. Before the block assembly (change 1 as first committed)
the node-response buffer alone was nodes × (`N L + 1`) doubles, 1.2 GB at this
size.

Engine (`benchmark_engine.py`, same machine and settings as the tables in
section 6, default `num_streams` = 16, i.e. no cap for these scenes). The
errors are unchanged:

| Source | Rayleigh, ms / wavelength | 16-moment aerosol, ms / wavelength |
|---|---|---|
| Discrete ordinates, `num_sza=5` | 10.31 | 38.72 |
| Successive orders, default, `num_sza=5` | 78.29 | 105.38 |
| Curved column, `num_sza=1` | 2.93 (was 6.23) | 146.55 (was 300.44) |
| Curved column, `num_sza=5` | 3.28 (was 7.30) | 152.06 (was 320.16) |
| Curved column, `num_sza=9` | 3.84 (was 8.36) | 151.26 (was 337.65) |

The aerosol of `scenes.add_aerosol` has Gaussian and exponential tails, so it
is present at almost every level and pruning saves little there; it pays off
for aerosol confined to some levels (the operator table above).

**The cap** (`gate_cap.py`; limb rays, SZA 60, 4 wavelengths 450-750 nm, 5
SZA columns, one thread, dev build with Accelerate). Difference of capped from
uncapped multiple-scatter radiance, largest over the limb rays at relative
azimuth 0 and 90, in percent of the multiple-scatter signal:

| Cap | 16 moments: ms / wavelength | difference from no cap | 32 moments: ms / wavelength | difference from no cap |
|---|---|---|---|---|
| 2 | 9 | 3.0 | | |
| 4 | 15 | 0.46 | 34-35 | 0.46 |
| 6 | 24 | 0.086 | | |
| 8 | 38-41 | 0.028 | 73-74 | 0.027 |
| 12 | 85-87 | 0.001 | 139-140 | 0.001 |
| 16 | 152-157 | 0 | 213-225 | < 0.001 |
| 24 | | | 513-515 | < 0.001 |
| 32 | | | 1015-1030 | 0 |

Against successive orders with 590 directions the error is 0.86-0.87 % (azimuth
0) and 0.63 % (azimuth 90) for every cap of 8 or more, i.e. set by the
independent-column approximation and the reference, not by the cap. A cap of
8 brings the 16-moment aerosol to the cost of discrete ordinates at 5 SZA (38-41
against 38.7 ms) at 0.87 % instead of 22 % error. The capped cost still grows
with the stored moments, because every moment keeps its row (`u_b`) and its
first-order forcing.

**Not done.** LAPACK `dgetrf` would cut the LU about three times with Apple
Accelerate and not at all with OpenBLAS (the release wheels), and the LU is a
small part of the build once moments are capped, so the factorisation stays in
Eigen. The capped cost could be reduced further by dropping the `u_b` rows of
orders that no observer needs; that would make the last scattering truncated
too.

**Derivatives (stage 4).** Each change was checked against what a tangent
(JVP) or adjoint (VJP) solve needs:

- The factorisation of `I − K_aa` serves the tangent system (`solve`) and the
  adjoint system (`transpose().solve()` in Eigen, or `dgetrs` with `'T'`).
  Batching SZA columns applies unchanged to tangent and adjoint right-hand
  sides.
- `u_b` is returned for every inactive moment, so the derivative with respect
  to a coefficient that is zero (aerosol switched on at a level where there is
  none) has the moment it multiplies. Its column of `A G` is not assembled; an
  adjoint sweep (the transpose of the node response) gives `λᵀ A G` for every
  entry at once, so a VJP does not need it. A JVP in such a direction needs a
  sweep with that source.
- Orders at or above the cap are not sources by construction of the capped
  model, so their columns of `dK` are zero in that model and its derivatives
  are consistent with its radiances.
- The matrix-product assembly is a forward-only change.

**Later speed-ups (2026-12-22).** Of the matrix-free solver that replaced the LU
as the default (`2026-12-08-curved-column-polarisation-derivatives-design.md`):

1. The solve works on the span of the SZA columns (`span_basis`,
   `span_gmres`). Neighbouring columns are nearly dependent, so a pivoted
   Gram-Schmidt leaves a few directions, and each is solved only as accurately
   as its weight in the columns needs. The target of 1e-10 is relative to the
   column's largest right-hand side over the modes so far, so high modes take
   few applications or none.
2. Kernels work on blocks of at most 8 columns, so that 9 or more use the
   fixed-size code too (an application with 9 columns took 7.3 ms, and about 3 ms
   after).
3. Per-node arrays are stored in the order the sweeps visit the nodes, not by
   level.
4. The first-order forcing of all modes takes one pass down the rays, without a
   table of the forcing at every node.
5. `rotated_forcing` uses a low-rank form of the moments over the levels (rank 1
   to 3, to 1e-14).

ms per wavelength on one thread, one aerosol limb scene of Zawada et al. (2021),
`num_stokes` = 3:

| | 3 columns | 9 columns |
|---|---|---|
| Default | 145 → 111 | 368 → 205 |
| Forcing 4 | 201 → 133 | 477 → 239 |
| Forcing 4 + diffuse rotation | 681 → 379 | 1747 → 817 |
| JVP / VJP | 398 → 308 / 494 → 430 | |
| Full Jacobian, 80 lines of sight | 37.0 s → 25.4 s | |

Over all 81 scenes and 11 wavelengths the radiances changed by at most 1.4e-10
(5e-8 with the diffuse rotation, whose derivative solves stop at 1e-7) and the
derivatives by 1.2e-10. Not worth it: a tolerance of 1e-8 (10 % faster, but
finite-difference tests fail), an AVX2 build (nothing at 3 columns). Solving the
adjoints of all lines of sight together would save at most about a quarter of
the Jacobian's solves.

### 6.2 Delta-M

With `delta_m_scaling` of order N = `num_streams` (applied when more moments are
stored than N) the atmosphere stores the scaled extinction `(1 − ωf) k` and
single-scatter albedo `ω (1 − f) / (1 − ωf)` and divides the moments by `1 − f`,
`f = a1_N / (2N + 1)`. The curved column then subtracts `(2l + 1) f / (1 − f)`
from the moments and uses only the orders below N everywhere: in the operator,
the first-order forcing and the line-of-sight reconstruction. This is discrete
ordinates' convention. Its multiple scatter equals a run without delta-M on
hand-scaled, truncated optics, to 2e-14 for the curved column and 3e-9 for
discrete ordinates (`tests/engine/test_curved_column.py`). The single-scatter
source keeps the full phase function (TMS). There is no second-order (IMS)
correction. The source rejects `f ≥ 1`.

Measured with `gate_delta_m.py`:

- limb rays, SZA 60, 4 wavelengths 450-750 nm, 5 SZA columns, one thread;
- the error is the largest difference of the total radiance from successive
  orders with 590 directions and all moments, in percent of the multiple
  scatter, at relative azimuth 0 / 90;
- times include engine construction, so they are a little above those of the
  cap table in section 6.1.

| Aerosol | N | cap, no delta-M: ms / wavelength | error | delta-M: ms / wavelength | error |
|---|---|---|---|---|---|
| g = 0.7, 16 moments | 8 | 35 | 0.86 / 0.62 | 23 | 1.23 / 2.07 |
| g = 0.7, 32 moments | 8 | 60-62 | 0.86 / 0.63 | 24-25 | 1.25 / 2.03 |
| g = 0.7, 32 moments | 16 | 197-201 | 0.85 / 0.63 | 134-137 | 0.85 / 0.63 |
| g = 0.85, 64 moments | 8 | 140 | 1.30 / 1.29 | 24-25 | 6.72 / 10.30 |
| g = 0.85, 64 moments | 16 | 386-395 | 0.81 / 1.33 | 141-144 | 0.90 / 2.58 |

**Delta-M truncates; the cap does not.**

- At the same N, delta-M is less accurate than the cap.
- Its error grows with f: f = 0.058 for g = 0.7 at N = 8, 0.074 for g = 0.85 at
  N = 16, and 0.27 for g = 0.85 at N = 8.
- Discrete ordinates with delta-M has the same error in the plane-parallel
  limit. Against 64 streams with all moments, it is 6.5 % at N = 8 and 1.8 %
  at N = 16 for g = 0.85, and 1.2 % at N = 8 for g = 0.7. The curved column
  gives 6.7 %, 1.9 % and 1.5 % at a planet radius of 1e9 m.
- So this is the error of delta-M with TMS alone, not of the curved column.
  On the limb it is larger at azimuth 90 than at azimuth 0.

**What delta-M buys is cost with many moments.** At N = 8 it takes 23-25 ms
per wavelength, whatever the number of stored moments. The cap of 8 takes
35-140 ms, because the uncapped orders still enter the forcing.

Gate M3 (`docs/specs/2026-12-08-curved-column-polarisation-derivatives-design.md`
§3.3, 1 % everywhere) is therefore met only where f is small:

- not met at N = 8;
- not met for g = 0.85 at N = 16, azimuth 90;
- at N = 16 with g = 0.7, delta-M equals the cap.

### 6.3 Polarisation

With `num_stokes` = 3 the operator carries (I, Q) per order for m = 0 and
(I, Q, U) for m ≥ 1, coupled only through `ω B_l`
(`docs/specs/2026-12-08-curved-column-polarisation-derivatives-design.md` §4,
which also has the plane-parallel results). The conventions are discrete
ordinates'. The line of sight puts U on `−sin(m φ)`.

Measured with `gate_polarisation.py`:

- limb rays, SZA 60, 4 wavelengths 450-750 nm, 16 moments, 5 SZA columns, one
  thread;
- the error is the largest difference of the multiple-scatter I, Q and U from
  successive orders with 590 directions and `num_stokes` = 3, in percent of the
  multiple-scatter I;
- times include engine construction.

| Scene | relative azimuth | I | Q | U | ms / wavelength, scalar | ms / wavelength, vector |
|---|---|---|---|---|---|---|
| Rayleigh | 0 | 0.64 | 0.65 | 0.09 | 3.9 | 12.2 |
| Rayleigh | 90 | 0.40 | 0.23 | 0.57 | 4.3 | 14.6 |
| + HG g = 0.7 (a1 only) | 0 | 0.80 | 0.51 | 0.07 | 139 | 460 |
| + HG g = 0.7 (a1 only) | 90 | 0.58 | 0.23 | 0.51 | 140 | 474 |
| + Mie H2SO4 (all four coefficients) | 0 | 0.94 | 0.74 | 0.09 | 116 | 1804 |
| + Mie H2SO4 (all four coefficients) | 90 | 0.86 | 0.40 | 0.52 | 120 | 1820 |

- Gate P3 (Q and U within 1 %) is met: at most 0.74 %. I is at the scalar
  level (0.46 % Rayleigh and 0.86 % aerosol in stage 1, section 8). The
  successive-orders reference carries 0.15-0.4 % error of its own on scalar
  multiple scatter (section 5.4).
- **Cost depends on which Greek coefficients are non-zero.** Pruning (section
  6.1) drops a Q or U moment where its column of `ω B_l` is zero. Rayleigh has
  a2 and b1 only up to l = 2, and the HG aerosol none at all, so their vector
  systems are little larger than the scalar ones: 3.1-3.4× the time. The Mie
  aerosol has all four coefficients at every order and level where it exists,
  so the systems are 3× the size (2× for m = 0): 15× the time.
- Peak memory for the Mie scene on one thread (66 levels, 16 moments, 5
  columns): the run adds about 100 MB scalar and 540 MB vector, most of it LU
  storage.
- Not optimised. The obvious lever is a separate, lower cap on the orders
  whose Q and U scatter again, as `num_streams` caps them for I (section 6.1),
  but it is not measured.

---

## 7. Engine integration design

Scope of the first implementation: scalar (`NSTOKES = 1`), `Geometry1D`
spherical, Lambertian surface, radiance only (no derivatives), dense solve,
independent columns with exact-angle forcing.

**Pattern.** Follow the spherical discrete-ordinates source
(`DOSourceInterpolatedPostProcessing`, `cpp/include/sasktran2/do_source.h`,
`cpp/lib/sktran_disco/source_term/do_source_interpolated_pp.cpp`): solve in
`calculate`, store a linear source table per wavelength thread, and let the
engine integrate along the line of sight through `integrated_source` and
`end_of_ray_source`, each a sparse dot product with the table. This inherits the
engine's line-of-sight tracing (including refraction of the line of sight) for
free. `start_of_ray_source` is empty; `requires_integration()` stays true.

**Pieces.**

| Piece | Responsibility | Built when |
|---|---|---|
| `RaySet` | nodes, segments, quadrature weights; geometry only | `initialize_geometry` |
| `ColumnOperator` | per-wavelength sweep, `K` per mode, factorisation, forcing, solve | `calculate`, per wavelength thread |
| `CurvedColumnSource<NSTOKES>` | SZA grid, solar geometry matrix, line-of-sight interpolators, source table, `SourceTermInterface` | engine |

**Hook points** (line numbers as of commit `269357ac`):

* Interface: `cpp/include/sasktran2/source_interface.h` — `initialize_config`
  (104), `initialize_geometry` (113), `initialize_atmosphere` (132),
  `calculate` (147), `integrated_source` (189), `end_of_ray_source` (240),
  `start_of_ray_source` (261), `supports_linearization` (279).
* Construction: `cpp/lib/engine/engine.cpp`, `construct_source_terms` (113);
  the successive-orders branch (381–386) is the model for the new branch.
* Enum: `cpp/include/sasktran2/config.h` (67–73). Mirrors:
  `rust/sasktran2-rs/src/bindings/config.rs` (7–13; the getter at 276–291 uses
  `transmute`, so every value must exist on the Rust side),
  `rust/sasktran2-py-ext/src/config.rs` (7–13, 114–152),
  `src/sasktran2/config.py` (10, 260–290), `src/sasktran2/__init__.py` (32).
  The C API passes the enum as an int. Validation:
  `cpp/lib/config/config.cpp` (109–160).
* SZA grid: copy the logic of `DOSource::generate_sza_grid`
  (`cpp/lib/sktran_disco/source_term/do_source.cpp`, 61–92): `num_sza` columns
  linear in cos(SZA) between the extremes met by the traced rays.
* Line-of-sight interpolation: `DOSourceDiffuseStorage::geometry_interpolator`
  (`cpp/lib/sktran_disco/source_term/do_source_diffuse_storage.cpp`, 84–210)
  shows how each traced layer yields a mean altitude, a mean propagation
  zenith cosine (`−` the look-away cosine), a mean azimuth
  (`layer.saz_entrance`, `layer.saz_exit`) and a mean cos(SZA).
* Solar transmission at (level, column) points:
  `SolarTransmissionExact::generate_geometry_matrix`
  (`cpp/include/sasktran2/solartransmission.h`, 437–455) gives a matrix that
  maps extinction to optical depth plus a shadow flag, built once per geometry.
* Optical properties: `atmosphere.storage().total_extinction(level, wavel)`,
  `.ssa(level, wavel)`, `.leg_coeff(l, level, wavel)`
  (`cpp/include/sasktran2/atmosphere/grid_storage.h`); surface through
  `atmosphere.surface()`.

**Rules the implementation must enforce.**

* Reject `NSTOKES = 3`, non-spherical geometry and `Geometry2D` with a clear
  error at construction.
* Reject derivative requests (`atmosphere.num_deriv() > 0`) with an error that
  tells the user to construct the atmosphere with
  `calculate_derivatives=False`. Silently returning radiance derivatives that
  omit multiple scattering is not acceptable.
* Detect the effective number of Legendre moments per wavelength (4.6).
* Delta-M scaling: the engine may hand over scaled optical properties
  (`storage().f`). The first version must either run unscaled or be tested
  explicitly with scaling on; do not assume.

---

## 8. Roadmap and gates

Each stage is its own plan. Later stages depend on measurements from earlier
ones and should not be planned in detail before those exist.

| Stage | Content | Gate |
|---|---|---|
| 0 | Theory, reference solver, gates (this document, `tools/curved_column/`) | done |
| 1 | Scalar C++ source, dense solve, independent columns, exact-angle forcing | done (`docs/plans/2026-12-08-curved-column-source.md`). Original gate: port equals reference to 1e-8 on the unit case (holds; measured about 1e-15); within 0.2 % of plane-parallel discrete ordinates (holds for the reference solver, section 5.1: -0.015 to +0.088 % Rayleigh, -0.067 to +0.068 % aerosol; not applicable to the engine source, which rejects plane-parallel geometry); within 0.5 % of the reference solver on limb rays (holds: at most 0.12 % Rayleigh over 3 azimuths, 0.31 % aerosol over 2 azimuths, 0.23 % on a non-uniform altitude grid, all with `num_sza=9`, enforced in `tests/engine/test_curved_column.py` at rtol 5e-3); ms per wavelength reported (section 6). Against successive orders with 590 directions on limb rays: 0.46 % of the multiple-scatter signal for Rayleigh and 0.86 % with the 16-moment aerosol at `num_sza=5` (5.45 % and 2.17 % at `num_sza=1`); 590-direction successive orders carries its own error of about 0.15-0.4 % of the multiple-scatter signal (sections 5.2, 5.4). 7.3 ms and 320 ms per wavelength on one thread, against 10.0 ms and 38.4 ms for discrete ordinates at 5 SZA |
| 2 | Two-level iteration for many moments; delta-M | superseded for now by pruning and the `num_streams` cap (section 6.1): within 0.03 % of no cap at a cap of 8, 16-moment aerosol 38-41 ms per wavelength against 38.7 ms for discrete ordinates at 5 SZA. The iteration remains the option if a cap of 8-16 proves too coarse (thick cloud, strongly peaked phase functions); delta-M was not needed. Delta-M has since been implemented anyway, for consistency with the other sources (section 6.2). With many moments it is cheaper than the cap, but less accurate at the same N |
| 3 | Ladder correction in C++ | prototype done (`curved_column_ladder_orders`, scalar, no derivatives; `docs/specs/2026-12-09-curved-column-2d-ladder-design.md`): reproduces section 5.3 (order 2 moves order 1 by -1.1 % at SZA 80, against -1.2 %), converges in two orders, at 750 nm takes the worst error against 590-direction successive orders from 1.80 to 1.10 % (SZA 60) and 4.68 to 3.88 % (SZA 80). A better aerosol reference (≥ 1202 directions or Monte Carlo) is still needed to attribute the rest |
| 4 | Derivatives | the dense inverse is already held, so adjoint solves are back-substitutions; design after stage 1 fixes the storage layout |
| 5 | Polarisation and BRDF | polarisation done (section 6.3; `docs/plans/2026-12-08-curved-column-polarisation.md`): within 0.15 % of discrete ordinates for Q and U in the plane-parallel limit, within 0.74 % of successive orders on the limb. BRDF done (`docs/specs/2026-12-09-curved-column-brdf-design.md`): every engine BRDF, with derivatives; bounded kernels within 0.3 % of discrete ordinates in the plane-parallel limit. The ray's meridian plane is invariant along a straight ray (it contains the planet centre), so no Stokes rotation is needed *along* a ray |
| 2D | Horizontally varying atmospheres (`Geometry2D`) | prototype done (`docs/specs/2026-12-09-curved-column-2d-ladder-design.md`): local columns along the plane, with the ladder for horizontal transport. Within 0.1 % of MS of 302-direction successive orders on a 2D aerosol front, sun in the plane, at 0.5 GB against 11 GB. Derivatives without the ladder done (`docs/specs/2026-12-10-curved-column-2d-derivatives-design.md`), also in `OrbitalPlaneEngine` |
| 6 | Twilight | beyond about 85° fall back to coupled successive orders, or use curved columns as its starting guess |

Cheap side experiment, independent of the stages: a switch that makes
successive-orders incoming rays read only their own SZA column
(`AltitudeSZASourceLocationInterpolator`, call site
`cpp/lib/successive_orders/geometry.cpp` near line 939). That is the
independent-column approximation inside the existing code and would remove most
of the `num_sza` cost of successive orders. Not prototyped.

---

## 9. Risks and open questions

1. **Cost of the two-level iteration is unmeasured.** The dense solver is
   measured (section 6); the iteration is an estimate.
2. **Many-moment phase functions.** The cost and memory are now set by the
   `num_streams` cap rather than the moments stored (section 6.1); accuracy of
   the cap is measured only for one forward-peaked aerosol (g = 0.7) on limb
   rays, not for cloud or strongly peaked phase functions. Memory still grows
   with the stored moments through the rows of `u_b` (`N (L − m)` by the active
   count per mode).
3. **Aerosol accuracy without the ladder correction** is 1–2 % of the
   multiple-scatter signal in the worst geometries. Whether that is acceptable
   depends on the application; in total radiance it is 0.1–0.9 %.
4. **The ladder correction differentiates across SZA columns.** Near the
   terminator the solar transmission is not smooth in SZA and finite
   differences on a coarse column grid will degrade. Tested only to a column
   grid reaching 89.5°.
5. **Line-of-sight quadrature.** The reference integrates with 500 m steps.
   The engine evaluates one source value per traced layer, and the layer next
   to the tangent point is over 100 km long. Expect about 0.1 %; measure it.
6. **Linear source interpolation in altitude across sharp layers** (the 2 %
   point in 5.3 sits at the centre of the aerosol layer). Not separated from
   the horizontal-coupling error.
7. **Reference quality.** Below 0.5 % nothing here is independently verified
   for aerosols.
8. **Memory.** The per-mode matrices take about 0.5 MB per thread for Rayleigh
   and, measured for 16 moments at 66 levels, about 76 MB peak RSS per thread; at
   101 levels about 122 MB of LU storage per thread (section 6). At 201 levels
   and 16 moments the peak is 340 MB per thread with aerosol on 20 levels and
   about 790 MB with aerosol at every level, most of it LU storage (section
   6.1); the cap is what keeps this bounded for more moments. With
   polarisation and an aerosol that has all four Greek coefficients it is about
   5× the scalar memory (section 6.3).
9. **Plane-parallel residual grows with optical depth.** Against
   plane-parallel discrete ordinates at a planet radius of 1e9 m, the scalar
   multiple-scatter I is off by 0.11-0.25 % for the HG aerosol and 0.32 % for a
   Mie aerosol, both with aerosol optical depth 0.085, mostly in a 1.5 km
   scale-height boundary layer. Scaling the Mie extinction up gives 1.3 % at
   optical depth 0.26 and 6.3 % at 2.2 (ground-viewing rays, 450 nm). Discrete ordinates is converged in streams there, and the curved
   column in `num_sza`.
   **Diagnosed 2026-12-16** (`pp_residual.py`, `pp_forcing_interp.py` and
   `pp_tau_interp.py` in `tools/curved_column/`; the sub-step scans needed a
   patched build and are not kept; reference `do_full`, 32 streams, 25 m
   layers in the boundary layer). Discrete
   ordinates is within 0.07–0.08 % of the reference at 1 km layers; the curved
   column is the model in error, from two effects of opposite sign:
   - the multiple-scatter source linear in *altitude* between 1 km levels
     under the 1.5 km boundary layer: −5.4 % mean (6.2 % max) at τ = 2.2,
     falling roughly quadratically with level spacing (0.33 % at 250 m);
     interpolating linearly in vertical optical depth instead cuts the 1 km
     error about fivefold in the Python reference;
   - 16 core rays: +0.2–0.5 % independent of τ (32 and 64 agree to 0.05 %).
   At the original τ = 0.085 the two partly cancelled. Sub-step length,
   sub-step optical depth, tangent stride and line-of-sight sampling change
   the result by at most 0.003 % (0.2 % for line-of-sight sampling).
   Remedies: 250 m levels below 6 km through `curved_column_altitude_grid_m`
   (0.3 % at τ = 2.2, ~20 % more time), optical-depth interpolation in the
   sub-step weights (derivative tables need the extinction dependence of the
   fraction), and 32 core rays (to be re-checked on the limb gates).

   **Changed 2026-12-17:** the sub-step source fraction is now linear in
   vertical optical depth, f = τ(z_j → z) / τ(z_j → z_j+1) with the extinction
   linear in altitude (`ColumnOperator::build_substeps`; a layer without
   extinction keeps the altitude fraction). Its extinction dependence
   d f / d k is in the derivative tables and both direct sweeps. Engine,
   multiple scatter against discrete ordinates, 1 km levels:

   | Aerosol τ | Altitude fraction | Optical-depth fraction |
   |---|---|---|
   | 0.085 | 0.31 % max (−0.18 % mean) | 0.24 % (−0.10 %) |
   | 0.26 | 1.33 % (−0.77 %) | 1.06 % (−0.48 %) |
   | 2.2 | 6.34 % (−5.63 %) | 1.66 % (−1.45 %) |

   At τ = 2.2 it converges as before, −0.37 % at 500 m and +0.02 to +0.30 %
   at 250 m levels (altitude: −1.8 % and −0.2 %): 1 km in optical depth is
   about 500 m in altitude. Forward cost is unchanged. On the limb (aerosol
   and Rayleigh, SZA 60/80, against SO with 1202 directions) it moves the
   multiple scatter by 0 to +0.4 % of itself, within the reference's
   accuracy: slightly further from SO where the error was already positive
   (SZA 60, +0.1 pp), closer at SZA 80 relative azimuth 0. 32 core rays
   did not help: they shift the plane-parallel vector scenes (aerosol
   optical depth ≤ 0.26) by −0.15 to −0.4 %, from −0.3 to +0.16 % to −0.07
   to −0.5 % against discrete ordinates, so 16 core rays' positive bias
   offsets another negative error not yet identified; the count stays 16.

Problems found and fixed (or noted) while implementing stage 1:

- The plan's code interpolated the source on altitude with
  `gridspacing::constant`, which is wrong on non-uniform grids (errors of
  3-16 % measured); fixed to `variable`.
  `cpp/lib/solar/solartransmissiontable.cpp:551` uses the same pattern for its
  own altitude grid (pre-existing, not verified to cause errors).
- The surface check in the plan threw inside the OpenMP wavelength loop
  (process abort in OpenMP builds); moved to `initialize_atmosphere`.
- A layer azimuth computed as the arithmetic mean of `saz_entrance` and
  `saz_exit` flips the odd azimuthal modes at relative azimuth exactly pi when
  `solar_azimuth != 0` (multiple-scatter errors up to 130 % on a ground-viewing
  ray); fixed with a circular mean. The discrete-ordinates source has the same
  defect (`cpp/lib/sktran_disco/source_term/do_source_diffuse_storage.cpp:126`,
  +136 % in the same geometry) and returns NaN for a lone nadir ray with
  `num_sza > 1`; both are pre-existing and not fixed here.

---

## 10. Reference code

All under `tools/curved_column/`; run with the project Python from the
repository root, for example `pixi run python tools/curved_column/gate_oracle.py`.

| File | Content |
|---|---|
| `curved_column.py` | reference solver: `Column`, `build_rays`, `node_response`, `solar_transmission`, `CurvedColumnSolver` (`solve`, `solve_forcing`, `first_order`, `first_order_column`) |
| `ladder.py` | ladder-correction prototype: `ladder_source`, `sweep`, `solve_columns` |
| `isotropic_oracle.py` | independent brute-force solver for isotropic scattering |
| `scenes.py` | optical properties, engine runner that writes them straight into the storage, limb geometry, line-of-sight integration |
| `gate_oracle.py` | section 5.1, first row |
| `gate_plane_parallel.py` | section 5.1, rows two and three |
| `gate_limb.py` | sections 5.2 and 5.3 |
| `gate_so_convergence.py` | section 5.4 |
| `gate_rates.py` | section 4.6 |
| `gate_cap.py` | section 6.1, the `num_streams` cap (engine) |
| `gate_delta_m.py` | section 6.2, delta-M and the cap against successive orders (engine) |
| `gate_polarisation.py` | section 6.3, `num_stokes` = 3 against successive orders, and the vector cost (engine) |
| `benchmark_engine.py` | sections 6 and 6.1, engine timing and accuracy |
| `make_cpp_reference.py` | numbers for the C++ unit tests |

The 1202-direction references with coupled columns need about 10 GB of memory
and 2–4 minutes each.

---

## 11. Literature

A short search only; this is not a survey.

* VLIDORT-QS (Spurr et al., 2022) integrates pseudo-spherical multiple-scatter
  sources along the spherical line of sight, which is what the existing
  discrete-ordinates source does. <https://mdsoar.org/items/4e6baa01-c75f-4f3f-a36e-275e9c00dbd3>
* Rays of constant impact parameter are the standard discretisation of
  spherically symmetric stellar atmospheres (Hummer and Rybicki, 1971, and the
  later variable-Eddington-factor methods); see for example
  <https://arxiv.org/pdf/0906.2926>. Those problems have no external beam, so
  they have a single azimuthal mode and a single "column".
* No reference was found for the split into a sun-independent column operator
  plus a ladder operator in SZA for a sunlit shell. It may exist under another
  name.
