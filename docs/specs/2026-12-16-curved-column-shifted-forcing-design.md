# Curved-Column Multiple Scattering: Finite Rotation of the Emitters — Design

Date: 2026-12-16, rewritten 2026-12-22. Status: experimental options
implemented (1D; the forcing with derivatives, the diffuse rotation radiance
only); results in section 5. Builds on
`docs/specs/2026-12-08-curved-column-multiple-scatter-design.md` (the "main
spec": the operator and the exact-angle forcing, §3.6) and
`docs/specs/2026-12-09-curved-column-2d-ladder-design.md` (the ladder).

## 1. Goal

A curved column gives every emitter on a ray the solar zenith angle (SZA) and
azimuth of the receiving node, although an emitter upstream sits further round
the planet. It does so in two places, and one option corrects each:

| Option | Corrects | Cost (section 5.4) |
|---|---|---|
| `curved_column_forcing_order` 1–4, default 0 | the direct sunlight that emitters scatter or the surface reflects (first-order forcing) | 1.5× |
| `curved_column_diffuse_rotation`, default off; needs the first | the diffuse field that emitters scatter or the surface reflects | 4.6× |

Both keep the independent columns and azimuthal modes, the diffuse operator
and its solve, and the tangent-ray geometry.

The first version of this option (2026-12-16) expanded the transmission in the
angle to order 1 or 2 with derivatives at SZA ± 0.25°. It left up to 0.6 % of
the multiple scatter at SZA 85 and is replaced by the polynomial below, which
costs about the same.

## 2. Theory

### 2.1 Geometry

Along a straight ray with impact parameter p, let α = asin μ = atan2(t, p), μ
the zenith cosine of the propagation direction and t the signed distance from
the tangent point. An emitter a upstream of the receiving node b sits
d = α(b) − α(a) ≥ 0 further round the planet. With Θ the SZA at b,
X = cos Θ, Y = sin Θ and φ the propagation azimuth from the sunward
horizontal, the emitter sees

```
cos Θ_a             = X cos d − Y sin d cos φ
sin Θ_a cos φ_a     = X sin d + Y cos d cos φ
sin Θ_a sin φ_a     = Y sin φ
```

(checked against unit vectors to 9e-16). The angle between the ray and the sun
is the same at a and b, so single scattering keeps its exact angle.

### 2.2 Forcing

The transmission T(r, Θ_a) of the emitters is replaced, about each column, by a
polynomial of degree N in x = cos Θ_a. Then

```
x_a^i = (X cos d − Y sin d cos φ)^i
      = Σ_k,p C(i, k, p; Θ) {cos k d, p even; sin k d, p odd} cos p φ
```

is exact for any d, so the only approximation is the fit. The path integrals
needed are those of T's coefficients weighted by exp(i k d), k ≤ N; moving the
receiver on by h multiplies them by exp(i k h). cos p φ then couples mode k of
the phase function to modes k ± p; modes at or above the Legendre count do not
scatter and are dropped.

The fit is a weighted least squares in x over transmissions on a 1° grid of
SZA shared by the columns, pinned to the column's own value, with weights
(1 − (δ/w)²)⁶, δ the distance in SZA. Its half width is
w = (0.5 + 1.5 N)(1 + 1.5 X²) degrees: 6.5° for N = 4 near the terminator,
where T is steep, and 16° (the longest flight) under an overhead sun. Without
the widening the polynomial was extrapolated there, x being stationary in Θ,
and left a 0.1 % jump at SZA 0.

### 2.3 Direct beam reflected by the surface

μ₀ T(0, Θ_a) times the BRDF's azimuthal modes, all functions of x_a, get the
same fit per surface mode and core ray. The product with cos k φ_a is
projected onto the modes at the node by the trapezoidal rule in φ. Holding
`brdf_solar` at the column's value instead (as the first version did) made a
MODIS surface worse than no correction at all.

### 2.4 Diffuse field

Expanded in d about the column, the transport operator is K = K₀ + K₁ + K₂,

```
K_n u = (1/n!) Gⁿ M_n[u],   G = cos φ ∂_Θ − cot Θ sin φ ∂_φ,
```

M_n the node radiance of u's sources with every contribution times dⁿ. The
correction to the independent column u₀ is R (K₁ u₀ + K₂ u₀) with
R = (I − K₀)⁻¹, that is, two more terms on the right-hand side of the solve.
G takes mode k to k ± 1 and commutes with the reflection symmetry, so it acts
on I, Q (cosine) and U (sine) with the same coefficients; G² passes through
modes that do not themselves scatter. R K₁ R K₁ u₀, also of second order, is at
most 0.03 % in the Python reference and is left out.

K₁ and K₂ must be applied together. They partly cancel, and at SZA 85,
azimuth 90, K₁ alone was worse than no diffuse correction (750 nm: 0.49 %
against 0.17 % rms, and 0.10 % with both; Python reference).

### 2.5 Derivatives of the forcing

The forcing radiance is linear in the levels' ssa a1_l and ssa b1_l, in the
polynomial's coefficients and in the reflected beam's. The extinction enters
through each segment's weights (transmission and level weights, times cos and
sin of k d) and the transmission from the surface to the node; the angles d are
geometry. The derivatives of a segment's weights along the two or more
extinctions of its layer follow from the same running sums as those of the
isotropic weights. The tangent carries the state and its derivative along each
ray. The adjoint stores the state before every segment of one ray, then
runs the transposed recurrence back.

The polynomial's coefficients are bilinear in the beams (the transmissions at
the columns and at the fit's nodes) and the BRDF there. The fit itself is
geometry, so the chain to the extinction is that of the columns' transmissions.

## 3. Implementation

- `ColumnOperator` (`cpp/lib/curved_column/column_shift.cpp`):
  `build_shift_weights` (per segment, the angle it turns and its weights times
  cos and sin of k d), `rotated_forcing` (2.2 and 2.3), `add_diffuse_rotation`
  (2.4) and `solve_shifted`, which replaces `solve` when an option is on.
  `build_tables` adds the angular tables weighted by d and d² for
  `displaced_sweep`.
- Derivatives: `rotated_forcing` also gives its tangent and
  `rotated_forcing_adjoint` its transpose, both through
  `segment_shift_derivatives`. `solve_shifted_tangent` and
  `solve_shifted_adjoint` share their implementation with `solve_tangent` and
  `solve_adjoint` (`column_derivatives.cpp`), which differ only in the forcing
  and the direct beam. In the source, the nodes of the fits are further
  beams after the columns in the solar geometry, and `forcing_shift` and
  `forcing_shift_adjoint` go from beams to polynomials and back.
- `CurvedColumnSource`: the solar geometry on the 1° grid and the fits
  (`fit_forcing`), once per geometry. For the diffuse option every column is
  also solved at Θ and Θ ± 1°, in one block, with a forcing of degree at most
  2 and a tolerance of 1e-7; the first and second Θ derivatives are central
  differences of those. The centre stays 2° from an overhead sun, where the azimuth is undefined.
- Plumbing: C++ `Config`, C API, Rust, Python property, and the
  `OrbitalPlaneEngine` structural signature.

Rejected with an error: derivatives with the diffuse rotation
(`NotImplementedError` in Python before the native call), `Geometry2D` and
`OrbitalPlaneEngine` (`NotImplementedError` when the engine is constructed),
and combination with `curved_column_ladder_orders`, which contains both rotations through its
own stencil and would count them twice. `num_stokes` 1 and 3 are supported.

## 4. Ladder: intermediate azimuthal modes

`ColumnOperator::build()` keeps the Legendre orders up to the highest non-zero
one, which is also the number of azimuthal modes. The ladder's streaming
source moves mode m to m ± 1, so order n of the ladder passes through modes up
to n/2 above the highest that scatters. For an isotropic phase function and a
Lambertian surface only m = 0 was kept and the second-order term (0 → 1 → 0)
vanished: a 1e-6 first Legendre moment, physically the same atmosphere,
changed the correction from 0 to −0.1…−1.3 % (SZA 80–89°). `calculate_ladder`
now pads the moments with `ladder_orders / 2` zero orders above the highest
active one; the two atmospheres agree (`tests/engine/test_curved_column_forcing.py`).

## 5. Results

Scene throughout: US76 Rayleigh plus a Henyey-Greenstein aerosol (g = 0.7,
`scenes.add_aerosol`), limb views at tangent altitudes 10/20/30/40/50 km,
percent of the multiple scatter.

### 5.1 Against the Python solver

The Python solver evaluates the forcing at every emitter's own SZA with the
azimuth by quadrature (`shifted_forcing.py`), and K₁ and K₂ by nested
differences over five columns (`diffuse_rotation.py`), so neither the
polynomial nor the closed-form mode coupling is shared. With 33 columns and
SZA 80 and 85, azimuth 0 and 90, 450 and 750 nm:

- degree 4 is within 0.17 percentage points of the exact rotation, which is up
  to 7.7 %; degree 2 is within 0.7;
- the diffuse correction, up to 1.3 %, agrees within 0.03.

On coarser levels the two models differ more because they interpolate the
source within a layer differently (optical depth, altitude): the diffuse
correction at SZA 80, azimuth 60 by up to 0.040 on 2 km levels and 0.019 on
1 km levels.

Towards the terminator, one column at azimuth 0, 750 nm: change from the frozen
forcing at 10/20/30/40/50 km, %:

| SZA | exact | degree 2 | degree 4 |
|---|---|---|---|
| 85 | 4.4 5.5 4.0 4.1 4.5 | 4.1 5.1 3.7 3.7 3.9 | 4.3 5.3 3.9 4.0 4.2 |
| 87 | 8.2 9.9 8.0 8.3 9.1 | 7.6 9.1 7.1 7.2 7.5 | 8.0 9.7 7.6 7.9 8.6 |
| 88 | 12.0 14.3 12.0 12.8 14.1 | 11.0 13.0 10.5 10.9 11.6 | 12.1 14.4 12.0 13.1 14.9 |
| 89 | 18.4 21.4 18.9 20.6 23.0 | 17.2 20.0 17.4 18.9 20.9 | 19.5 23.1 20.8 24.0 28.3 |
| 90 | 28.5 32.5 30.3 33.9 38.4 | 29.0 33.7 31.9 37.2 43.8 | 29.2 33.7 30.7 34.5 38.9 |

Degree 4 stays within 0.5 points at 10–40 km up to SZA 88 (0.8 at 50 km). At 89
it overshoots by 1–5: the planet's shadow enters the flights and no low-degree
polynomial follows its edge. The diffuse expansion was not checked above 85.

### 5.2 The successive-orders reference

Successive orders (SO) with its default grids cannot judge corrections of this
size. `tools/curved_column/gate_rotation.py` builds a reference as the product
of a run with many directions and ratios of cheaper runs, one per grid:

| Grid | Error it removes | Residual |
|---|---|---|
| SZA range of the columns: guard rays at ±16° | without them the diffuse field is constant beyond the lines of sight's SZA; at azimuth 90 it does not rotate at all. Up to 0.23 % | ±20° against ±16°: ≤ 0.05 % |
| SZA spacing: 33 → 65 columns, extrapolated | 33 columns: up to 0.14 % | – |
| Levels: 250 m instead of 1 km | up to 1.4 % (always low) | 500 m to 250 m: ≤ 0.3 % |
| Directions: 2030 (azimuth 0), 3470 (azimuth 90) | 1202: up to 1.4 % at 40–50 km | see below |

The ratios depend on the number of directions they are taken at by at most
0.1 % (194 against 302 and 434). The number of directions itself limits the
reference: from 2702 to 3470 it moves by up to 0.3 % at 10–40 km and 0.8 % at
50 km (azimuth 90); from 1454 to 2030 by up to 1.1 % and 2.6 % (azimuth 0,
SZA 85, 750 nm; at most 0.5 % at 10 and 20 km). **Differences below about 0.3 %
at azimuth 90, or 0.5 % at azimuth 0, should not be interpreted**, nor any at
50 km and azimuth 0.

### 5.3 Against successive orders

`tools/curved_column/gate_rotation.py`, 250 m levels, 17 columns (azimuth 0) or
2 (azimuth 90); rms error at 10–40 km, %:

| SZA, azimuth | λ | default | ladder 2 | forcing 2 | forcing 4 | forcing 4 + diffuse |
|---|---|---|---|---|---|---|
| 80, 0 | 450 | 0.83 | 0.08 | 0.22 | 0.22 | 0.10 |
| | 750 | 1.64 | 0.23 | 0.17 | 0.18 | 0.08 |
| 80, 90 | 450 | 0.07 | 0.07 | 0.12 | 0.12 | 0.08 |
| | 750 | 0.43 | 0.16 | 0.20 | 0.21 | 0.12 |
| 85, 0 | 450 | 2.22 | 0.08 | 0.46 | 0.41 | 0.20 |
| | 750 | 6.42 | 0.62 | 1.16 | 0.79 | 0.21 |
| 85, 90 | 450 | 0.20 | 0.13 | 0.18 | 0.17 | 0.13 |
| | 750 | 2.40 | 0.31 | 0.26 | 0.18 | 0.10 |

- The forcing removes most of the default's error, up to 8.3 % at 10 km.
- With the diffuse rotation every case is within what the reference resolves.
- The ladder with two orders does as well except at SZA 85, 750 nm, where it
  is up to 0.7 % low at 10–40 km; it costs about three times as much as forcing 4 + diffuse.
- At 50 km and azimuth 0, forcing 4 + diffuse is 0.3–1.0 % low. SO is not
  converged there: at azimuth 90, 2030 directions are 0.1–0.7 % high at
  50 km relative to 3470.
- The default at SZA 80, azimuth 90 is right through a cancellation: the forcing
  and the diffuse rotation have opposite signs there.

### 5.4 Cost

ms per wavelength, one thread, 1 km levels, 16 moments, five limb views; best of
6 with all options interleaved, engine construction not included (relative to
the default in the same row), measured on 2026-12-23 after the speed-ups of
section 6.1 of `2026-12-08-curved-column-multiple-scatter-design.md`:

| Columns | | default | forcing 2 | forcing 4 | forcing 4 + diffuse | ladder 2 |
|---|---|---|---|---|---|---|
| 1 | radiance | 12 | 14 (1.2×) | 16 (1.3×) | 41 (3.5×) | 136 (12×) |
| | Jacobian | 115 | 154 (1.3×) | 176 (1.5×) | – | – |
| 9 | radiance | 32 | 43 (1.4×) | 48 (1.5×) | 145 (4.6×) | 667 (21×) |
| | Jacobian | 413 | 548 (1.3×) | 693 (1.7×) | – | – |

With 5 columns (`tools/curved_column/benchmark_derivatives.py`) and forcing 4, a
JVP costs 1.3× and a VJP 1.5× that of the default; with `num_stokes = 3` the
radiance, JVP and VJP are 1.2–1.3× and the Jacobian 1.7×. With `num_streams = 8`
instead of 16 the diffuse solve is cheaper but the forcing is not, and the ratios
are 1.3–2.2×.

The errors of 5.3 are for 250 m levels. At azimuth 0 with 9 columns, rms error at
10–40 km (%, 450 / 750 nm) and the time of forcing 4 + diffuse:

| Levels | SZA | default | forcing 4 | forcing 4 + diffuse | ladder 2 | relative time |
|---|---|---|---|---|---|---|
| 1 km | 80 | 0.90 / 2.36 | 0.28 / 0.79 | 0.06 / 0.74 | 0.06 / 0.96 | 1 |
| 500 m | 80 | 0.91 / 1.86 | 0.26 / 0.28 | 0.04 / 0.21 | 0.05 / 0.43 | 3.4 |
| 1 km | 85 | 2.22 / 7.13 | 0.42 / 1.59 | 0.21 / 0.86 | 0.08 / 1.45 | 1 |
| 500 m | 85 | 2.35 / 6.86 | 0.50 / 1.17 | 0.08 / 0.37 | 0.10 / 0.98 | 3.0 |

On 1 km levels the interpolation within a layer is therefore the largest
remaining error at 750 nm. SO with its default 110 directions, 1 km levels and 9
columns has 4.0 / 5.1 % at SZA 80.

### 5.5 Other checks

- Vector (Rayleigh, SZA 85, azimuth 90, 450 nm): the diffuse rotation changes U
  by 0.05–0.19 % in SO and 0.06–0.20 % here. With only a1, `num_stokes = 3`
  gives the scalar I to 3e-15.
- Plane-parallel limit (radius 1e9 m): the options change the result by 3e-5.
- An isotropic BRDF gives the Lambertian result to 1e-8, and the options' effect
  goes smoothly to below 0.1 % towards an overhead sun
  (`tests/engine/test_curved_column_forcing.py`).
- MODIS (0.3, 0.1, 0.05): the diffuse rotation at azimuth 90, 750 nm, 40 km is
  −0.56 % in SO and −0.66 % here.

### 5.6 Derivatives

- Operator: tangents against central differences to 1e-6 of each mode, and
  the adjoint identity to 1e-12, for degrees 1–4, one and three Stokes
  components, surfaces with zero, one and three azimuthal modes, and extinction
  altitudes off the levels
  (`cpp/lib/tests/curved_column/test_column_derivatives.cpp`).
- Engine: JVP against central differences to 2e-6 and against VJP and Jacobian
  to 1e-9, with and without delta-M, on coarse levels, at SZA 88 (nodes in the
  planet's shadow), and for the albedo and the MODIS kernels
  (`tests/engine/test_curved_column_derivatives.py`).

## 6. Limitations and next steps

- **SZA above 85°.** The forcing alone follows the exact rotation to SZA 88 and
  not beyond (5.1); a sampled finite rotation would be needed at the
  terminator. The source logs a warning when the forcing is used and the lowest
  point of a line of sight is past 88°. Only a rough comparison with SO was made
  there (azimuth 90, 194 directions, themselves good to about 5 %; 750 nm): at
  SZA 90 the default is up to about 30 % low and forcing 4 within about 10 %; at
  SZA 94 forcing 4 gives negative multiple scatter.
- **Solar refraction.** Ignored by this source. In SO it raises the limb multiple
  scatter at azimuth 90 (450 / 750 nm) by 0.2 / 0.3 % at SZA 80, 0.5 / 0.9 % at 85 and
  1.2 / 2.4 % at 88, which from SZA 85 on is more than the error forcing 4 +
  diffuse leaves.
- **Non-Lambertian surface at azimuth 90: forcing not settled.** SO's result with a
  MODIS surface varies by several percent with the number of directions and
  drops by about 14 % at 2030 (750 nm), so it cannot serve as a reference. That
  looks like a separate problem in SO's BRDF handling and was not investigated.
- **Derivatives of the diffuse rotation.** Not implemented. It is linear in the
  fields of the auxiliary columns, so tangent and adjoint follow, but the
  adjoint has to go through the auxiliary solves.
- **Rounding.** The polynomial is stored in powers of cos Θ but fitted over a
  narrow range of it, so its coefficients are large and cancel. The radiance
  then has noise of 4e-14 (relative) at SZA 85, 2e-12 at 57, 4e-11 at 30 and up
  to 1e-7 under an overhead sun for degree 4; for degree 2 at most 2e-11. That
  does not matter for the radiance or its analytic derivatives, but finite
  differences need steps large enough for it.
- **Columns.** Near SZA 85 at azimuth 0, 9 columns are not enough for this accuracy
  (up to 0.7 %). 1 km levels cost up to 0.9 % (750 nm).
- **2D.** In `Geometry2D` the transmission also varies along the plane; the
  rotation needs its gradient there too.
