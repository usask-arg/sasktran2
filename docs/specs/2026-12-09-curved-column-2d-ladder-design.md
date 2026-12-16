# Curved-Column Multiple Scattering: 2D Atmospheres and the Ladder Correction — Design

Date: 2026-12-09. Status: prototype implemented; results in section 8.
Builds on `docs/specs/2026-12-08-curved-column-multiple-scatter-design.md` (the
"main spec", cited as "main §n"), whose section 3.7 introduces the ladder
correction and whose table 5.3 measures it with the Python prototype
(`tools/curved_column/ladder.py`).

## 1. Goal and scope

1. **Local columns.** Run the curved-column source (CC) in `Geometry2D`
   (atmosphere and Lambertian albedo varying along one great circle, the
   "plane"). Radiance, scalar and vector.
2. **Ladder correction.** The first and higher orders of the horizontal
   streaming term `B` (main §3.3), in 1D and in 2D, scalar.
3. **Measure** both against successive orders (SO) in 2D. SO is the only 2D
   multiple-scatter source today and its memory grows with the square of the
   direction count (section 2).

Out of scope for this stage: derivatives in 2D or with the ladder (rejected
with a clear message; 2D derivatives without the ladder followed in
`docs/specs/2026-12-10-curved-column-2d-derivatives-design.md`), the ladder for `num_stokes = 3`, and diffuse-ray
refraction. `OrbitalPlaneEngine` composes `Geometry2D` engines, so it followed
once the engine accepted CC (section 8.6).

## 2. Why: successive orders in 2D

One wavelength, 66 levels (0–65 km), 15 horizontal columns, four limb rays, a
Rayleigh + aerosol scene with a horizontal front (section 6):

| SO directions | Peak RSS | Wall time (4 threads) |
|---|---|---|
| 110 | 4.1 GB | 38 s |
| 302 | 11.1 GB | 156 s |
| 590 | about 40 GB (extrapolated) | not run |

In 1D, SO needs 590 directions to reach 0.4 % of the multiple-scatter signal
(main §5.4). In 2D that is out of reach on a workstation. CC's memory does not
depend on a direction count: it is one operator (tens of MB) per thread.

## 3. Local columns

### 3.1 The approximation

SO in 2D keeps its diffuse field at points of the plane: altitude ×
horizontal angle α, with `num_sza` horizontal columns (or
`successive_orders_horizontal_angle_grid_radians`). A line of sight off the
plane takes the value at its projection. CC does the same:

- **Columns** sit at in-plane points α_k, `num_sza` of them, evenly spaced over
  the horizontal angles of the traced line-of-sight layers and ground points.
  In 1D the columns are an SZA grid; in 2D they are positions.
- **Each column** is an independent 1D curved-column problem with:
  - the optics at α_k (extinction, ssa, Legendre/Greek moments, delta-M f),
    interpolated linearly in α from the `Geometry2D` grid;
  - the SZA Θ_k of the in-plane point;
  - the solar transmission traced from the column's level points through the
    2D atmosphere (`RustRayTracer2D::trace_ray_optical_depth`, a sparse matrix
    in 2D);
  - the local surface: the Lambertian albedo at α_k for a spatial surface,
    otherwise the uniform BRDF.
- **One operator build per column and wavelength.** In 1D one build serves
  every column. The 2D cost is therefore about `num_sza` builds per
  wavelength. The operator geometry (`RaySet`) is shared.
- **Lines of sight** interpolate the source coefficients linearly in altitude
  and in α (from `Geometry2D::horizontal_angle_at` of the layer midpoint).
  A line of sight that ends on the surface reflects with the BRDF at its own
  ground point, using the downwelling radiance interpolated in α.

### 3.2 What it neglects

Photons that scatter in one column and are scattered again in another
(horizontal transport). In 1D that is the SZA-gradient effect that the ladder
correction addresses (main §5.3: 1–2 % of the multiple-scatter signal for a
forward-peaked aerosol at SZA 80°, near nothing for Rayleigh). A horizontal
gradient of the atmosphere adds to it in the same way. The ladder correction
(section 4) handles both.

## 4. Ladder correction

### 4.1 The streaming term in a horizontally varying field

Describe the field at a point by its local solar frame as in main §3.1:
propagation cosine μ and azimuth φ from the sunward horizontal ê_s, with
ê_3 = û × ê_s. For any horizontally varying field F,

```
B F = (s / r) [ (ê_h · ∇_S F)|_φ + sin φ cot Θ ∂F/∂φ ],      s = sqrt(1 − μ²),
ê_h = cos φ ê_s + sin φ ê_3
```

where `∇_S F` is the surface gradient (per radian) at fixed local (μ, φ), and the
second term is the rotation of ê_s relative to parallel transport, which
depends only on the solar geometry. In 1D, ∇_S F = −∂_Θ F ê_s and this is main
§3.3.

Write the gradient by two directional derivatives along orthogonal horizontal
unit vectors d with sun-frame azimuths β_d:

```
B F = (s / r) [ Σ_d cos(φ − β_d) D_d F + sin φ cot Θ ∂_φ F ]
```

- 1D: one direction, d = ê_s (β = 0), D = −∂_Θ F, from two extra solve columns
  at Θ ∓ δ (same operator; transmission at those SZAs).
- 2D: d = ê_α (along the plane, increasing α) with D_α from the neighbouring
  columns (centred differences, one-sided at the ends), and d = n̂ (the plane
  normal) with D_n from two extra solve columns of the *same* operator at the
  points rotated off the plane by ±ν. The atmosphere does not vary along n̂
  (the 2D assumption), only the solar geometry and the transmission path do,
  so the operator is the same. With the sun in the plane, D_n = 0 by symmetry.

As implemented, every column has three sub-columns at offsets −1, 0, +1 times
the step (Θ ± δ in 1D, ±ν off the plane in 2D), solved with the column's
operator. Each order computes E at all three, so the next order's derivatives
of the correction exist too. The stencil derivative is the three-point formula
(centred in the middle, second-order one-sided at ±1). With the ladder on, 2D
uses at least three columns spanning at least ±1°: a line of sight that crosses
the plane sees a single α, and one column has no D_α.

In 1D, a column within δ of the subsolar point has a sub-column past it
(Θ − δ < 0). That sub-column is the column at |Θ − δ| turned by π, so it is
kept in its column's frame: mode m times (−1)^m, and cot of the signed angle.
At Θ = 0 the rotation term cot Θ ∂_φF is replaced by its limit ∂_Θ ∂_φF
(a stencil derivative), since ∂_φF vanishes there. Without this, the
sub-column took cot = cos/10⁻⁶ and the ladder changed the limb by up to 0.9 %
with the subsolar point on the lines of sight (section 8.6).

### 4.2 Modes

Cosine modes C_m (the zeroth-order field) produce cosine and sine modes:
cos(φ − β) = cos β cos φ + sin β sin φ, and products with cos φ and sin φ move
m to m ± 1 (with cos(−φ) = cos φ, sin(−φ) = −sin φ folding at m = 0). A
gradient that is not along the solar direction, as in a sun-synchronous orbit
where the sun is far out of the plane, therefore drives sine modes S_m of I.

For `num_stokes = 1` the sine-mode system of mode m ≥ 1 is the cosine-mode
system, so the sine right-hand sides become extra solve columns of the same
operator. Along a line of sight, J = Σ_m [cos(m φ_true) c_m + sin(m φ_true) s_m],
with φ_true = saz − π (the source's `sample.phi = π − saz`, so the sine terms
carry a minus sign, as U already does).

### 4.3 One order

For each column, from the node radiance F^m(node) of the current field:

1. E = −B F at every node (section 4.1), cosine and sine parts per mode.
2. Sweep E along every ray, linear in path between nodes:
   δI₁(b) = t_ab δI₁(a) + w_a E(a) + w_b E(b). E is not multiplied by the
   extinction (dI/dt = −k(I − J) + E), so w_a, w_b are ∫e^{−τ}(1 − x) dt and
   ∫e^{−τ} x dt, summed over sub-steps as c_q dt / dτ_q (c_q the operator's
   attenuation weight; e^{−τ_after} dt when dτ_q → 0).
3. Project onto the moments and the surface rows, and solve (I − K_m) δu = rhs.
   That is one solve with the cosine and sine columns side by side.
4. Add D δψ to the line-of-sight coefficients, and δg to the surface radiance.
5. For the next order, F ← F⁰ + δF, where δF is the sweep of E + D δψ with
   the surface boundary R δg.

The node radiance of the zeroth order is the sweep of the first-order source,
plus D ψ (orders below the cap), with the surface boundary R g + S.

### 4.4 Zeroth order: column forcing

The ladder series starts from **column forcing** (main §3.6). The first-order
source is a moment source s₁,l^m(r) ∝ ω β_l T(r, Θ) pbar(l, m, cos Θ), swept
like the multiple-scatter source. This is the exact zeroth-order problem of
the series in B. Exact-angle forcing (the current default) already contains
part of the first-order horizontal effect and would double-count it.

Main table 5.3 (Python prototype, 1D): column forcing + 1 order is about as
good as exact-angle forcing; + 2 orders is better at SZA 80° (worst error
4.2 → 0.9 % at 750 nm).

### 4.5 Configuration

`Config.curved_column_ladder_orders` (int, default 0). 0 is today's source
(exact-angle forcing, no correction). n > 0 uses column forcing + n ladder
orders. It requires `num_stokes = 1` and no derivatives; both are rejected in
`initialize_atmosphere` with a clear message. Finite-difference step: δ = ν =
1° (on the order of the column spacing's error, well above the GMRES tolerance).

## 5. Engine changes

- `engine.cpp`: `Geometry2D` accepts `curved_column` and constructs the source
  with the 2D ray tracer and geometry. `engine.py` gets the same change.
- `source.cpp`: a column description built in `initialize_geometry` holds
  each column's points (transmission rows), cos(SZA), optics weights (2D) and
  the derivative directions (ladder). `calculate()` builds one operator per
  column group: all columns in 1D, one column (plus its ± offsets) in 2D. In
  2D the ladder rebuilds each column's operator for every order instead of
  keeping them (memory over time: section 8.4).
- `column_ladder.cpp`: `solve_column_forcing()`, `solve_node_source()` and
  `slot_streaming()` on `ColumnOperator`.
- Config: the new option in C++, the C API, both Rust layers and Python.

## 6. Gates

The SO reference in 2D is limited to about 110–302 directions (section 2), so
its own direction error (≈ 1–3 % at 110 in 1D) does not cancel. Gates on the
2D effect are therefore *paired*: the same SO resolution on the 2D scene and on
horizontally uniform scenes.

| Gate | What | Pass |
|---|---|---|
| T1 | 2D with a horizontally uniform atmosphere, sun in the plane, in-plane limb and ground-viewing rays, against 1D CC | multiple scatter within 0.2 % (columns in α vs cos Θ) |
| T2 | Uniform spatial Lambertian albedo against `LambertianSurface`, both 2D | 1e-10 |
| T3 | Front scene (aerosol amplitude ×(1 ± 0.8) across α = 0, width 3°), limb rays across the front, sun in and out of the plane, against SO 2D at 110 and 302 directions | report; the 2D change (front minus uniform at the tangent-point profile) within 10 % of SO's change |
| T4 | Ladder in 1D (aerosol, SZA 60/80°) against SO 1D at 590 and 1202 directions | reproduce main table 5.3 trends: column + 2 orders ≤ exact-angle error |
| T5 | Ladder 2D consistency: horizontally uniform atmosphere in `Geometry2D` with the sun out of the plane, against ladder 1D | within 0.1 % of the multiple-scatter signal (checks β, D_n, sine modes) |
| T6 | Cost and memory against SO 2D on the T3 scene | report |

## 7. Risks

1. **Column spacing vs the front.** Local columns resolve a front only as
   finely as `num_sza` allows; linear interpolation across a sharp front
   smears it. T3 varies `num_sza`.
2. **Finite differences** across α columns at the ends of the range, and near
   the terminator (main §9 item 4).
3. **Operator memory with the ladder in 2D**: one kept operator per column.
4. **Off-plane lines of sight** take in-plane values, as in SO.
5. **Sign conventions** of β, n̂ and the sine modes; T5 is the check.

## 8. Results

Scene for T1, T3, T5 and T6: 66 levels (0–65 km), horizontal grid ±0.35 rad
at 0.5°, Rayleigh at 450 nm plus a Henyey–Greenstein aerosol (g = 0.7, ω =
0.95, 16 moments; a layer at 20 km and a boundary layer) whose amount is
×(1 + 0.8 tanh(α / 0.05)), albedo 0.3, cos SZA 0.6, four limb rays (tangents
10–40 km) in the plane. Scratch scripts, not in the repository. All numbers
are % of the multiple-scatter radiance (MS) unless stated.

### 8.1 Local columns (T1, T2)

- **T1** (uniform atmosphere, 2D against 1D): total radiance within 0.09 %,
  MS within 0.14 % (cos SZA 0.6 and 0.2, sun in and out of the plane, 5 or
  15 columns). With one column at the same SZA in both, MS still differs by
  about 0.1 %, and the 2D and 1D single scatter differ by up to 0.1 %. So the
  gap is in the engine's 2D ray tracing, not the columns. For scale, SO 2D
  against SO 1D on the same uniform scene (50 directions) differs by
  0.26–0.42 %. Pass.
- **T2** (C++ `test_source_2d.cpp`; a spatial albedo reaches the engine only
  through C++ or `OrbitalPlaneEngine`): a uniform spatial albedo matches the
  Lambertian surface to 1e-10. A ramp gives radiances between the two
  uniform ends. Pass.

### 8.2 The front scene against SO 2D (T3)

SO 2D converges slowly with directions. On the uniform scene CC's MS is 0.8–2.5 %
below SO at 110 directions and within 0.8 % of SO at 302. So the comparison
is paired: the **2D effect** is (front − uniform) / uniform in MS, and the
error is (CC effect − SO effect) / MS.

| Sun | Tangent [km] | 10 | 20 | 30 | 40 |
|---|---|---|---|---|---|
| in plane | 2D effect, SO 110 | −1.65 | −0.21 | 0.39 | 0.35 |
| | 2D effect, SO 302 | −1.67 | −0.06 | 0.12 | 0.16 |
| | local columns: effect / error vs SO 302 | −1.99 / −0.32 | −0.62 / −0.55 | −0.08 / −0.20 | −0.07 / −0.23 |
| | + ladder, 1 order | −1.78 / −0.11 | −0.04 / 0.02 | 0.24 / 0.13 | 0.30 / 0.14 |
| | + ladder, 2 orders | −1.74 / −0.07 | −0.09 / −0.02 | 0.22 / 0.10 | 0.26 / 0.10 |
| perpendicular | 2D effect, SO 110 | 0.95 | 0.13 | −0.03 | −0.02 |
| | 2D effect, SO 302 | 0.95 | 0.15 | 0.01 | 0.00 |
| | local columns: effect / error vs SO 302 | 0.72 / −0.23 | 0.32 / 0.17 | 0.00 / −0.01 | 0.00 / 0.00 |
| | + ladder, 2 orders | 0.67 / −0.28 | 0.22 / 0.06 | 0.00 / −0.02 | −0.01 / −0.01 |

- Local columns capture the 2D effect at 10 km (the largest) to within 0.3 %
  of MS. They miss horizontal transport at 20–40 km with the sun in the plane
  (0.2–0.55 %).
- The ladder (2 orders) brings every in-plane error to ≤ 0.1 % of MS against
  SO 302. That is at the level of SO 302's own change from 110 directions.
- With the sun perpendicular to the plane, the correction lives in sine modes.
  It is small and does not close the 0.23 % gap at 10 km. The sign of the
  sine terms was checked by hand (radiance propagating toward the brighter
  side is reduced) and against the ray tracer's azimuth convention. The rest
  is beyond first order in B, or SO's own horizontal resolution (15 columns,
  as CC).
- Total radiance, CC (ladder 2) against SO 302: within 0.26 % in plane, 0.33 %
  perpendicular. MS against SO 302: within 0.9 %.
- The T3 criterion "2D change within 10 % of SO's change" is not meaningful
  where SO's change is ≲ 0.2 % (20–40 km). Read the paired errors instead.
  At 10 km: local columns 19 %, ladder 4 % (in plane); 24–30 % perpendicular.

### 8.3 The ladder in 1D (T4) and its 2D consistency (T5)

**T4**: Aerosol scene of main §5.3, against SO 1D at 590 directions (1202
needs more than 12 GB with nine SO columns), % of MS at tangents 10–50 km:

| Case | | Exact-angle (no ladder) | Column forcing + 1 | + 2 | + 3 |
|---|---|---|---|---|---|
| SZA 60, az 90, 1 column | 450 nm | 0.16 −0.12 −0.19 −0.11 0.41 | 0.16 −0.13 −0.20 −0.13 0.38 | 0.16 −0.13 −0.21 −0.15 0.35 | = |
| | 750 nm | 0.62 −0.12 −0.47 −0.20 0.50 | 0.54 −0.22 −0.64 −0.40 0.26 | 0.56 −0.21 −0.59 −0.34 0.33 | = |
| SZA 60, az 180, 5 columns | 450 nm | 0.52 0.43 −0.19 −0.09 0.50 | 0.44 0.19 −0.21 −0.12 0.46 | 0.43 0.18 −0.22 −0.14 0.44 | = |
| | 750 nm | 1.55 1.80 −0.33 −0.10 0.73 | 1.09 0.74 −0.59 −0.38 0.40 | 1.10 0.73 −0.52 −0.27 0.53 | = |
| SZA 80, az 0, 9 columns | 450 nm | −0.49 −0.35 −1.07 −0.77 0.89 | 0.82 1.44 −0.48 −0.10 1.67 | 0.53 1.09 −0.88 −0.69 0.87 | = |
| | 750 nm | −2.39 −1.77 −4.68 −2.05 0.57 | 0.70 1.34 −2.95 −0.18 2.67 | −0.40 0.21 −3.88 −1.39 1.15 | = |

("=": order 3 changes order 2 by at most 0.02.) The series converges by two
orders. At 750 nm the worst errors go 1.80 → 1.10 (SZA 60) and 4.68 → 3.88
(SZA 80). Order 2 changes order 1 by about −1.1 % at SZA 80, as in the
prototype (main table 5.3: −1.2 %). The SZA 80 point at 30 km keeps −3.9 %.
SO 590 is converged only to about 0.4 % (main §5.4), so this residual is not
attributed. Gate (two orders no worse than exact-angle in the worst point):
pass, except SZA 80 at 450 nm, where it is level (1.09 against 1.07).

**Plane-parallel check** (planet radius 1e9 m, where B vanishes and column
forcing equals exact-angle forcing): ladder against no ladder within 2e-5 of
MS. This checks `solve_column_forcing()`.

**T5** (uniform atmosphere, `Geometry2D` against `Geometry1D`, ladder 2,
lines of sight in the plane, sun azimuth 0–90° in 15° steps, cos SZA 0.6 and
0.2): the ladder corrections agree to ≤ 0.006 % of MS. The correction itself
is up to 0.9 % of MS. Pass. This checks β, D_n and the cancellation of the
sine modes. It cannot check the sign of the sine terms on the line of sight
(a uniform atmosphere has none); see 8.2. Lines of sight across the plane
differ by up to 0.13 %. There the off-plane points take their projection's
values whatever their true SZA (risk 4, shared with SO 2D).

### 8.4 Cost and memory (T6)

One wavelength, the T3 scene, 4 threads, wall time including engine
construction:

| Source | Peak RSS | Time |
|---|---|---|
| SO 2D, 110 directions, 15 columns | 4.2 GB | 40 s |
| SO 2D, 302 directions, 15 columns | 11.1 GB | 2–2.5 min |
| CC 2D, local columns, 15 columns | 0.24 GB | 0.23 s |
| CC 2D, ladder 1 order | 0.52 GB | 1.4 s |
| CC 2D, ladder 2 orders | 0.51 GB | 2.1 s |

In 1D the ladder costs 3–10× the plain source (three sub-columns, a sweep of
the full field per mode and order): 0.15 s against 0.04 s (1 column), 1.3 s
against 0.14 s (9 columns), for two wavelengths. The 2D ladder rebuilds each
column's operator once per order. Keeping them would save about a third of
the time at roughly 30 MB per column and thread.

### 8.5 What is not done

- Ladder with `num_stokes = 3`, derivatives with the ladder (rejected with a
  message). Derivatives in 2D without the ladder, also with
  `OrbitalPlaneEngine`, are in
  `docs/specs/2026-12-10-curved-column-2d-derivatives-design.md`.
- SO 2D at 590 directions (about 40 GB) was not run, so no 2D reference is
  converged to better than about 0.2 % of MS.

### 8.6 `OrbitalPlaneEngine`

The orbital engine builds one `Geometry2D` engine per time group, each with its
own plane, local radius and sun vector, so it needed only its source check
opened. Derivatives came later (2D derivatives spec); with the ladder,
derivative-enabled `calculate_radiance` and `linearize` raise
`NotImplementedError` and `calculate_radiance(..., derivatives=False)` works.
`LambertianSurface2D` reaches the source through the group's spatial albedo.

Scene: track in the x-z plane at 0.5°, the levels of 8.1, limb rays from
700 km at tangents 10–40 km looking along the track, the optics of 8.1 with
the front at track angle 0, albedo 0.3, 15 columns per group.

- **Uniform atmosphere, two groups, against `Geometry1D`** at each tangent
  point's SZA and relative azimuth (`tests/engine/test_curved_column_2d.py`):
  total within 0.065 %, MS within 0.12 %, the level of 8.1. Same with two
  ladder orders, also with the subsolar point on one group's lines of sight
  (SZA 5.7° at its tangent point): agreement to 0.001 % in the ladder
  correction there. With the subsolar point exactly at the tangent point
  the 2D ladder differs from 1D by 0.01 % of total radiance (2D columns on
  both sides of it have frames turned by π; their differences are not
  rotated). This test found the 1D subsolar error described in section 4 (0.9 %).
- **Front, one group, against orbital SO at 110 directions** (paired 2D
  effect, % of MS, tangents 10–40 km):

| Sun | Look | SO 110 effect | CC local columns: error | CC ladder 2: error |
|---|---|---|---|---|
| in plane | along +track | −1.73 −0.24 0.40 0.35 | −0.26 −0.37 −0.48 −0.42 | −0.01 0.16 −0.19 −0.09 |
| in plane | back | 1.47 0.75 0.41 0.35 | −0.02 −0.21 −0.48 −0.42 | 0.05 −0.08 −0.20 −0.10 |
| perpendicular | along +track | −1.25 −0.38 −0.13 −0.08 | 0.54 0.09 0.13 0.08 | 0.57 0.17 0.13 0.08 |
| perpendicular | back | 1.15 0.16 −0.06 −0.07 | −0.42 0.16 0.07 0.07 | −0.47 0.05 0.06 0.06 |

  In the plane this repeats 8.2 at 110 directions. CC's 2D effect is the
  same as in plain `Geometry2D` (−2.00 against −1.99, 0.73 against 0.72 at
  10 km), but SO's perpendicular effect at 10 km is 1.15–1.25 here against
  0.95 in plain `Geometry2D` for the same scene. Putting SO's 15 columns on
  CC's span (1.07° apart instead of the group grid's 2.5°) changed it by
  0.01, so the cause is elsewhere in SO and the perpendicular SO reference
  is uncertain to about that amount.
- **Cost** (4 threads, one wavelength, whole process): SO 110, one group,
  4.1–4.4 GB and 24–26 s. CC, one group: 0.24 GB and 0.17 s per call (local
  columns), 0.50 GB and 1.9 s (ladder 2). CC, ten groups (40 lines of
  sight): 0.47 GB and 0.5 s, or 1.16 GB and 6.3 s. The groups' engines are
  resident, so SO's memory grows with the number of groups; ten groups at
  110 directions would need about 40 GB (estimated, not run).
