# Curved-Column Delta-M, Polarisation and Derivatives — Design

Date: 2026-12-08. Status: design agreed. Steps 0 (rebase), 1 (scalar delta-M) and 2 (polarisation) are implemented. Gate M3 is not met as written (§3.3). P2's I gate is not met as written for the Mie scene: the scalar residual (§4.4). P1, P3 and P4 are met. Step 3 (derivatives) is implemented and gates D1-D3 are met; D1's delta-M case is covered at the engine level (§5.9). The full Jacobian costs 4.5-15× a radiance run, well above the estimate of §5.6 (§5.9).
Builds on: `docs/specs/2026-12-08-curved-column-multiple-scatter-design.md`
(the "main spec"; its sections are cited as "main §n").

## 1. Goal, scope and order

Add to the `CurvedColumn` multiple-scatter source, before any further speed
work:

1. **Delta-M scaling** (`Config.delta_m_scaling`).
2. **Polarisation**, `num_stokes` = 3 (I, Q, U). The engine supports only 1
   and 3 (`config.cpp:41`, `engine.cpp:1109-1110`).
3. **Derivatives**: native JVP and VJP (`Engine.linearize`) and the full
   `wf_*` Jacobian (`Engine.calculate_radiance(derivatives=True)`), for 1 and
   3 Stokes components, with and without delta-M.

The point of doing these first is to settle the operator's final structure;
speed is measured but not optimised here.

**Out of scope:** BRDF surfaces, emission, refraction of the internal rays
(the line of sight may still be refracted), derivatives through the geometry
(the SZA grid and ray set are fixed for a given viewing geometry).

**Order of work.** Each step ends with green C++ and Python suites.

| Step | Content | Starts when |
|---|---|---|
| 0 | Rebase onto `upstream/main` | now |
| 1 | Delta-M, scalar (section 3) | step 0 done |
| 2 | Polarisation forward model, including delta-M for Q/U (section 4) | step 1 done |
| 3 | Derivatives for 1 and 3 Stokes components (section 5) | gate P2 (plane-parallel limit against DO) passes for the vector source |

Derivatives come last so that the tangent and reverse sweeps are written once,
for the Stokes-blocked operator.

## 2. Step 0: rebase onto `upstream/main`

The branch was cut at `269357ac` (2026-10-01). `upstream/main`
(`usask-arg/sasktran2`, `85147f2e`, Release 2026.11.0) is 13 commits ahead,
including:

- `922f3156` (#310) **signed Stokes basis rotations**: sources deliver Stokes
  vectors in the observer frame, whose Q reference lies in the plane of the
  observer position and the look vector; output rotates from there to the
  requested basis (`geometry.cpp` `stokes_rotation`, `output.cpp`).
- `8e233005` (#309) frame-aligned successive-orders grids (the vector
  reference in gate P3 uses successive orders).
- #305, #311 solar refraction and per-layer phase geometry in the
  single-scatter source.

Files changed on both sides: `cpp/include/sasktran2/config.h`,
`cpp/include/sasktran2/output.h`, `cpp/lib/tests/CMakeLists.txt`,
`rust/sasktran2-py-ext/src/config.rs`, `rust/sasktran2-rs/src/bindings/config.rs`,
`src/sasktran2/config.py`, `src/sasktran2/engine.py`, `src/sasktran2/orbital.py`.
The branch is not pushed, so it is rebased rather than merged. After the
rebase the curved-column timings of main §6.1 are re-measured once to check
that nothing moved.

## 3. Delta-M

### 3.1 What the engine already does

`Atmosphere::apply_delta_m_scaling(order)` (`cpp/lib/atmosphere/atmosphere.cpp:69-213`),
called from Python with `order = num_streams` (`src/sasktran2/atmosphere.py:911-920`)
whenever more moments are stored than `num_streams`, overwrites the storage
with a "half" delta-M scaling:

- `f = a1_N / (2N + 1)` per level and wavelength, N = `num_streams`, and its
  derivative `d_f` per scattering group;
- extinction `k* = (1 − ω f) k` and single-scatter albedo
  `ω* = ω (1 − f) / (1 − ω f)`;
- every stored Greek coefficient (a1, a2, a3, b1) divided by `1 − f`, which
  completes the single-scatter (TMS) correction;
- the derivative mappings re-expressed for `k*` and `ω*`.

`applied_f_order` stays −1 when no scaling was applied
(`grid_storage.h:97-98`).

Multiple-scatter sources then subtract `(2l + 1) f / (1 − f)` from a1, a2 and
a3 (not b1): discrete ordinates at intake (`sktran_do_layerarray.cpp:396-418`),
successive orders in its scattering assembler
(`scattering_assembler.cpp:135-158`, with derivative
`(2l + 1) d_f / (1 − f)²`).

### 3.2 Curved column with delta-M

When `storage.applied_f_order = N > 0`:

- extinction and single-scatter albedo are the stored `k*` and `ω*` (as now:
  the source reads the storage), so the solar transmission and the ray sweep
  use `k*`;
- the moments are `β*_l = β_stored,l − (2l + 1) f / (1 − f)` for the a1, a2
  and a3 rows, `β*_l = β_stored,l` for b1;
- **only orders l < N are used anywhere** in the source: the operator, the
  first-order forcing and the line-of-sight reconstruction. This is the
  delta-M truncation: the forward peak is carried by the direct beam, and the
  single-scatter source evaluates the full phase function (TMS).

So with delta-M, `num_streams` truncates the phase function for the diffuse
field; without delta-M it keeps its present meaning, a cap on the orders that
scatter again while higher orders still enter the first and last scattering
(main §4.5). Both behaviours are documented in `Config.multiple_scatter_source`
and `Config.delta_m_scaling`.

`Config` stops rejecting `delta_m_scaling` for curved column
(`config.cpp:142-153`). If no scaling is applied (too few stored moments; the
atmosphere logs this), the source behaves as without delta-M.

### 3.3 Gates

- **M1 (no-op):** a phase function with `a1_N = 0` at every level gives
  `f = 0`; delta-M on and off then agree to rounding (C++ and engine).
- **M2 (convention):** in the plane-parallel limit (gate P2's set-up), curved
  column with delta-M against discrete ordinates with delta-M at the same
  `num_streams`, within 0.2 % of the multiple-scatter I, scalar and (after
  step 2) vector.
- **M3 (accuracy):** limb rays, total radiance (single-scatter TMS plus curved
  column) against successive orders with 590 directions and all moments,
  without delta-M:
  - the g = 0.7 aerosol of main §6.1 (`tools/curved_column/scenes.py`
    `add_aerosol`, Henyey-Greenstein) with 16 and 32 moments at N = 8 and 16;
  - `add_aerosol(g=0.85, nmom=64)` at N = 16.

  Each within 1 % of the multiple-scatter signal. The table in the spec
  reports these next to the capped results without delta-M.

**Results (scalar, step 1).** The tests named are in
`tests/engine/test_curved_column.py`.

- **M1:** met. `test_delta_m_changes_nothing_when_f_is_zero` agrees to 1e-12.
  It is an engine test only: the column operator does not change with delta-M.
- **M2:** met.
  - `test_matches_discrete_ordinates_in_the_plane_parallel_limit` with delta-M
    (g = 0.85, 64 moments, N = 16, f = 0.074) is within 0.13 %.
  - The convention is pinned more tightly by
    `test_delta_m_uses_the_scaled_truncated_phase_function`. Curved column and
    discrete ordinates both equal a run on hand-scaled, truncated optics, to
    2e-14 and 3e-9.
  - Without delta-M, the curved column is 0.11-0.25 % below plane-parallel
    discrete ordinates, whatever `num_sza`. Sixteen streams are within 0.006 %
    of 64, so this gap is the stage-1 discretisation's, not delta-M's. That
    test case uses rtol 3e-3.
- **M3:** not met as written. The table is in main §6.2.
  - Within 1 %: N = 16 for g = 0.7 (0.85 %, equal to the cap), and g = 0.85 at
    N = 16, azimuth 0 (0.90 %).
  - Outside 1 %:
    - g = 0.85, N = 16, azimuth 90: 2.58 %;
    - g = 0.7, N = 8: 1.2-2.1 %;
    - g = 0.85, N = 8 (outside the gate's set): 6.7-10.3 %.
  - Discrete ordinates has the same truncation error in the plane-parallel
    limit: 6.5 % and 1.8 % for g = 0.85 at N = 8 and 16. So it is the error of
    delta-M with TMS alone. The 1 % threshold was the wrong expectation; the
    implementation is not at fault.
  - Open: whether delta-M should get a second-order (IMS-type) correction.
    Also open: whether the vector delta-M gates in step 2 should be stated
    against discrete ordinates' delta-M error rather than as a fixed 1 %.
- **Found in review:** `AtmosphereGridStorageFull::set_zero` did not reset
  `applied_f_order`. An `Atmosphere` built from constituents, run with delta-M
  and then without it, kept the old order with `f = 0`. Discrete ordinates and
  successive orders were unaffected, but the curved column truncated the first
  and last scattering (0.6 % on limb rays). Fixed by resetting `applied_f_order`
  in `set_zero`, and tested by `test_reused_atmosphere_forgets_delta_m`.

## 4. Polarisation (`num_stokes` = 3)

### 4.1 Expansion and conventions

The conventions are those of the discrete-ordinates source, so that both
sources agree in the plane-parallel limit:

- Greek coefficients a1, a2, a3, b1 are stored interleaved in `leg_coeff`
  with stride 4 (`grid_storage.h:114-120`), de Rooij/Hovenier normalisation
  (a1_0 = 1).
- Generalised spherical functions as in `LegendrePhaseContainer<3>::fill`
  (`sktran_do_polarization_types.h:90-119`): `P = d^l_{m,0}`,
  `R = −½ (d^l_{m,2} + d^l_{m,−2})`, `T = −½ (d^l_{m,2} − d^l_{m,−2})`.
- With `Π^m_l(μ) = [[P, 0, 0], [0, R, −T], [0, −T, R]]` (symmetric) and
  `B_l = [[a1, b1, 0], [b1, a2, 0], [0, 0, a3]]` (stored b1), the mode-m phase
  matrix is `Σ_l Π^m_l(μ) B_l Π^m_l(μ')`. This reproduces
  `lp_triple_product` (`sktran_do_lpproduct.h:22-79`) after the b1 negation
  discrete ordinates applies at intake.
- I and Q expand in `cos(mφ)`, U in `sin(mφ)`.
- `P = d^l_{m,0}` should equal the existing `pbar(l, m, μ)` (Condon–Shortley
  phase); a unit test checks this.

A recurrence for `d^l_{m,±2}` with precomputed coefficients is added next to
`PbarRecurrence` (`legendre.h`) and tested against `WignerDCalculator`.

### 4.2 Operator

Per mode m, the unknowns are Stokes vectors of moments per level and order:
I and Q for m = 0 (T vanishes for m = 0 and U carries `sin 0`, so U is
identically zero), I, Q and U for m ≥ 1, plus the surface radiance for m = 0.
System sizes are `2 N L + 1` (m = 0) and `3 N L` (m ≥ 1).

`K = A G D` keeps its form (main §4.5):

- **A** (projection, `½ w Π^m_l(μ_node)`) and **G** (ray sweep) are
  block-diagonal: an I block using P, and a QU block using R and T. The QU
  sweep needs two path integrals per source (of R and of T), so the sweep
  costs about 3× the scalar one.
- **D** is `ω B_l` per level and order, the only coupling between I and Q.
- Attenuation is scalar (unpolarised extinction), so transmissions are
  shared by all components.
- Pruning (main §4.5) applies per level, order and Stokes component, using the
  entries of `ω B_l`; the `num_streams` cap (or the delta-M truncation)
  applies per order.
- The Lambertian surface depolarises: its row and column couple to I only.

### 4.3 First-order forcing and the line of sight

- The sun is unpolarised. The first-order source per level and order is
  `ω T Π^m_l(μ0) B_l e_I`, i.e. two channels, `ω a1 T` and `ω b1 T`, in place
  of the scalar `ω β T`. The forcing integrals `H` (main §3.6) are applied to
  both.
- The scattering angle and the rotation between the scattering plane and the
  ray's plane are both constant along a straight ray, so the forcing keeps the
  "exact angle at the node" form of main §3.6.
- On the line of sight the source is reconstructed in the local meridian
  plane. The local meridian plane of a straight line of sight in a spherical
  atmosphere is the observer's plane (and a refracted ray stays in it), which
  is the frame #310 asks sources to deliver in; no rotation is applied, as in
  discrete ordinates.
- The curved-column source uses `φ = π − saz` where discrete ordinates uses
  `saz`; `cos(m(π − saz)) = (−1)^m cos(m saz)` and
  `sin(m(π − saz)) = −(−1)^m sin(m saz)`, so U needs one extra sign relative to
  the scalar convention. Gates P2 and P4 pin it.

### 4.4 Gates

- **P1 (scalar consistency):** with only a1 non-zero, the vector operator
  reproduces the scalar operator's I to 1e-12 and gives Q = U = 0 (C++).
- **P2 (plane-parallel limit):** the engine with curved column at an Earth
  radius of 1e9 m against discrete ordinates in plane-parallel geometry,
  `num_stokes` = 3: Rayleigh with albedo 0 and 0.3; Rayleigh plus the g = 0.7
  Henyey-Greenstein aerosol (a1 only, so Q and U come from Rayleigh); Rayleigh
  plus a Mie aerosol computed with sasktran2's own Mie code (all four Greek
  coefficients non-zero); ground-viewing rays at relative azimuths 0, 45, 90
  and 180°. Multiple-scatter
  I, Q and U within 0.2 % of the multiple-scatter I. This also checks the sign
  of Q and U against the single-scatter source, since the comparison is of
  total radiance.
- **P3 (limb):** against successive orders with `num_stokes` = 3 and 590
  directions, Rayleigh and the two aerosols of P2, 5 SZA columns: Q and U within
  1 % of the multiple-scatter I (scalar I is at 0.46-0.87 %, main §6.1).
- **P4 (scene rotation):** the rotated-scene check of
  `tests/engine/test_stokes_basis.py` (arrives with the rebase) passes with
  curved column as the multiple-scatter source.

The Python reference solver stays scalar: a second implementation of the same
derivation would not be independent; discrete ordinates and successive orders
are.

**Results (step 2).** C++ tests are in `cpp/lib/tests/curved_column/`, engine
tests in `tests/engine/test_curved_column.py` unless named otherwise.

- **Conventions:** `test_legendre.cpp` checks that P equals `pbar` (1e-14), that
  R and T match `WignerDCalculator` (1e-12), and that `Π B Π` equals
  `lp_triple_product` with discrete ordinates' negated b1 (1e-12). The Rayleigh
  mode sum gives `I = ¾ (1 + cos²Θ) / 4π` and a degree of polarisation
  `sin²Θ / (1 + cos²Θ)` (1e-12).
- **P1:** met. With only a1 non-zero the vector operator's I equals the scalar
  operator's to 1e-12, and Q = U = 0 exactly (`test_column_operator.cpp`).
  Negating b1 negates Q and U and leaves I unchanged.
- **Sign of U** (§4.3): the line of sight puts U on `−sin(m φ)`. The modes'
  azimuth is `saz − π`, so `φ = π − saz` runs the other way; I and Q cannot
  tell the difference, but U can. With `+sin(m φ)`, U had the wrong sign off
  the principal plane (errors of 7.6-84 % of I at 45° and 90°); with `−sin(m φ)`
  it matches discrete ordinates to 1.5e-3 of I.
- **P2:** met for Q and U; the I gate is not met as written. With
  `test_vector_matches_discrete_ordinates_in_the_plane_parallel_limit`, 450 nm,
  cos_sza 0.6 and ground-viewing rays, the largest difference from discrete
  ordinates, as a fraction of the multiple-scatter I, is:

  | Scene | I | Q | U | polarisation correction to I |
  |---|---|---|---|---|
  | Rayleigh, albedo 0 | 1.3e-3 | 5.8e-4 | 4.1e-4 | 3.4e-4 |
  | Rayleigh, albedo 0.3 | 1.1e-3 | 3.5e-4 | 1.4e-4 | 9e-5 |
  | + HG aerosol (g = 0.7, a1 only) | 3.0e-3 | 9.6e-4 | 1.5e-3 | 8.7e-4 |
  | + Mie H2SO4 aerosol (all four coefficients) | 3.6e-3 | 6.6e-4 | 2.8e-4 | 6.1e-4 |
  | + HG g = 0.85, 64 moments, delta-M of order 16 | 1.7e-3 | 9.8e-4 | 1.4e-3 | 8.4e-4 |

  - Both aerosols have optical depth 0.085 at 450 nm. The Mie aerosol is
    lognormal, median radius 80 nm and width 1.6.
  - The last column is the curved column's change in I from `num_stokes` = 1 to
    3, minus discrete ordinates' change. Polarisation changes the
    multiple-scatter I by 5-21 % in these scenes.
  - The 0.2 % of the original gate holds for Q and U. For I it holds in the
    Rayleigh and delta-M scenes, but not in the two 16-moment aerosol scenes.
    The plan's 3e-3 holds except for the Mie scene. There the scalar residual
    alone is 3.2e-3, so the test allows 4e-3 for it.
  - **The scalar residual grows with the aerosol optical depth.** In the Mie
    scene it is 0.32 % at an optical depth of 0.085, 1.3 % at 0.26 and 6.3 % at
    2.2. Discrete ordinates is converged there (16 and 32 streams agree to
    2e-5), and so is `num_sza` (5 and 9 agree). With `num_stokes` = 3 the
    curved-column I residual changes by at most 0.07 % of I. This is a
    scalar-source limitation, not a polarisation one; it is followed up
    separately.
  - **Gate M2, vector:** met (the delta-M row).
    `test_delta_m_uses_the_scaled_truncated_phase_function` with
    `num_stokes` = 3 pins the convention: a2 and a3 are truncated like a1, and
    b1 is only divided by `1 − f`. The curved column matches the hand-scaled
    optics to 1e-8. Discrete ordinates matches to 1.5e-7 of I, against 3e-9
    for scalar: its own precision.
- **P3:** met. Q and U are within 0.74 % of the multiple-scatter I of
  successive orders (590 directions) on limb rays for Rayleigh, Rayleigh + HG
  and Rayleigh + Mie at azimuth 0 and 90 (`tools/curved_column/gate_polarisation.py`,
  table in main §6.3). I is at 0.40-0.94 %, as for the scalar source.
- **P4:** met. `tests/engine/test_stokes_basis.py::test_stokes_basis_rotated_scene`
  passes with the curved column for all three Stokes bases.
- **Risk 2 (sign of b1):** with production optics (us76 Rayleigh, Mie), the
  curved column agrees with discrete ordinates (P2) and successive orders (P3)
  on the sign of Q and U. So the three multiple-scatter sources agree with
  each other; their agreement with the single-scatter source was not checked
  separately.
- **Found in review:** the R and T starting values,
  `(2 l0)! / (|m−n|! |m+n|!)`, were built as a running product. That
  overflowed from m ≈ 135, so a vector run with 136 or more stored moments
  returned NaN everywhere, whatever `num_streams`. They are now computed with
  `lgamma`. `test_legendre.cpp` checks the normalisation of `d^l_{m,±2}` by
  quadrature up to m = 250.
- **Cost (§4.5):** 3.1-3.4× the scalar time where only Rayleigh polarises
  (pruning drops the zero Q and U moments of the HG aerosol), 15× with the Mie
  aerosol: 1.8 s per wavelength on one thread at 66 levels and 16 moments,
  about 540 MB. Main §6.3.

### 4.5 Cost

The LU per mode grows up to 27× and its memory up to 9× (fewer with pruning).
Measured and recorded in the main spec; not optimised in this work.

## 5. Derivatives

### 5.1 Parameters

The engine's native vector per wavelength (`atmosphere.h:143-177`): extinction
and single-scatter albedo per level (the delta-M scaled `k*` and `ω*` when
delta-M is applied; the mappings carry the chain rule), one coefficient per
scattering group per level whose effect on the stored moments is
`d_leg_coeff(:, level, wavelength, group)` (all Greek rows when vector) and,
with delta-M, `d_f`, and the surface derivative entries (Lambertian albedo
through `d_brdf`). Emission entries are untouched.

With delta-M the moment tangent of a group is
`d_leg_coeff − (2l + 1) d_f / (1 − f)²` on the a1, a2, a3 rows (as successive
orders, `scattering_assembler.cpp:145-153`).

### 5.2 What is differentiated

The model exactly as computed, pruning and cap included:
`(I − K) u = r`, the table `c = ω B u` per SZA column, mode, level and order,
then on each line-of-sight layer `(1 − e^{−od}) J(c)` and at a surface end
point the interpolated diffuse ground radiance. Orders at or above the cap
have `D = 0` in the model and therefore no `dD`; orders removed by the delta-M
truncation do not exist in the model.

### 5.3 Building blocks

1. **Tangent sweep.** The ray sweep run on given sources without assembling a
   matrix: for each SZA column the source `D u`, and its tangent from
   extinction (segment transmissions and sub-step weights, both from the
   linear-in-altitude extinction of main §4.3) and from `D`. Output: `δK u`
   and, with the forcing sources `ω a1 T` and `ω b1 T` and
   `δT = −T (M δk)` through the solar matrix `M`, the tangent of the
   first-order forcing.
2. **Reverse sweep.** The transpose of (1): from node cotangents `Aᵀ λ` to
   source cotangents and extinction gradients, recomputing the forward state
   ray by ray.
3. **Solves with the stored factorisation.** Forward for tangents,
   `transpose().solve()` for adjoints. Inactive moments use the coupling rows:
   `u_b = r_b + K_ba u_a` forward, and its transpose for adjoints.

### 5.4 JVP

- `calculate_jvp` (the engine calls only this, not `calculate`): forward build
  and solve, then the tangent sweeps, the right-hand side `δr + δK u`, one
  solve, and the tangent of the table.
- `integrated_source_jvp`: `e^{−od} δod J + (1 − e^{−od}) δJ`, with `δod`
  from the layer's `shell_od.derivative_iterator()` contracted with the
  tangent.
- `end_of_ray_source_jvp`: tangent of the ground term.

Cost: about one sweep and one back-substitution per mode and wavelength on top
of the forward solve.

### 5.5 VJP

- `calculate_vjp`: forward build and solve; zero the per-thread cotangent
  buffers of the table and the ground values.
- `integrated_source_vjp` and `end_of_ray_source_vjp`: add the layer's own
  optical-depth term to the gradient, accumulate the table and ground
  cotangents in the ray thread's buffer, leave the radiance cotangent
  unchanged (additive source). `integrated_source` must accept a value-only
  dual (`deriv` of size 0), as the engine re-runs it in the reverse pass.
- `finalize_vjp`: sum the thread buffers of this wavelength (the
  successive-orders pattern, `successive_orders/source.cpp:555-576`), form
  `ψ̄`, solve the transposed system, then reverse sweeps for the gradients
  with respect to extinction (through G, the forcing and T), single-scatter
  albedo, the scattering groups (and `d_f`) and the albedo.

Cost: as the JVP.

### 5.6 Jacobian (`wf_*`)

One adjoint per line of sight and Stokes component, as successive orders does
(`successive_orders/source.cpp:1007-1029`):

- In Jacobian mode `integrated_source` adds the derivative of its own
  `(1 − e^{−od})` factor (as the single-scatter source,
  `singlescattersource.cpp:1208-1220`) and records, in the ray thread's
  storage, each layer's optical depth and sample.
- `start_of_ray_source` forms the line of sight's cotangent on the table,
  attenuating each layer by the optical depth between it and the observer
  (from the recorded values) and including the ground term, runs one adjoint
  per Stokes component, and adds the gradient rows to the derivatives.
- The integrator applies no attenuation after `start_of_ray_source`
  (`sourceintegrator.cpp` `integrate_ray` attenuates per layer, from the far
  end towards the observer, before each layer's `integrated_source`); the
  implementation confirms this with a test against finite differences before
  relying on it.

Cost: lines of sight × Stokes components adjoints per wavelength, estimated at
0.1-1 s per wavelength at 66 levels. Batching the adjoints across rays is a
later speed-up.

### 5.7 Engine wiring

- `supports_linearization` returns true for the Jacobian, JVP and VJP modes.
- The derivative rejections go: `Engine.calculate_radiance`
  (`engine.py:233-242`) and the C++ engine (`engine.cpp:720-730`).
- `tests/engine/test_curved_column.py` tests that assert the rejection are
  replaced by the tests below.
- Memory: the per-thread forward state (factorisations, `u`) already exists;
  new are the per-thread table and ground cotangent buffers and, in Jacobian
  mode, the per-ray layer record.

### 5.8 Gates

- **D1 (C++, operator):** the tangent of the solve against central finite
  differences for extinction, single-scatter albedo, moments (including a
  moment that is zero, i.e. inactive) and albedo, for 1 and 3 Stokes
  components, with pruning, the cap and delta-M; the adjoint identity
  `⟨J t, c⟩ = ⟨t, Jᵀ c⟩` to 1e-12 relative; the tangent sweep against finite
  differences.
- **D2 (engine, products):** following `tests/engine/test_successive_orders_cpp.py:318-450`:
  native backends reported; adjoint identity; JVP and VJP equal to
  `lin.jacobian`; JVP against central finite differences on rebuilt
  atmospheres; with threads; with and without delta-M; 1 and 3 Stokes
  components.
- **D3 (engine, Jacobian):** `calculate_radiance(derivatives=True)` passes
  `validate_wf` (`src/sasktran2/test_util/wf.py`) for `wf_extinction`,
  `wf_ssa`, `wf_leg_coeff_*` and `wf_albedo` via constituents, as
  `tests/weightingfunctions/test_lowlevel.py:318-480` does for other sources.

### 5.9 Results

Implemented in `cpp/lib/curved_column/column_derivatives.cpp` (tangent and
reverse sweeps, `ColumnOperator::solve_tangent` and `solve_adjoint`) and
`cpp/lib/curved_column/source.cpp` (the engine hooks). The derivative
rejections are gone from `engine.py`, `orbital.py` and `engine.cpp`.

- **D1 (`cpp/lib/tests/curved_column/test_column_derivatives.cpp`):** met. The
  tangent of the solve matches central differences for extinction,
  single-scatter albedo, moments (including a moment that is zero), albedo,
  the solar transmission and all of them at once, for 1 and 3 Stokes
  components, with the cap off and at 2. The adjoint identity holds to 1e-12
  relative, and a zero direction gives an exactly zero tangent. The operator
  test runs without delta-M. Delta-M enters only through the moments and the
  chain rule in `source.cpp`, which D2 and D3 check with delta-M on.
- **D2 (`tests/engine/test_curved_column_derivatives.py`):** met. The native
  backends are reported. For 1 and 3 Stokes components, with and without
  delta-M:
  - the adjoint identity holds to 1e-10;
  - JVP and VJP equal the Jacobian to 1e-9;
  - the JVP matches central differences on rebuilt atmospheres.

  Two threads, under both threading models, match one thread to 1e-12.
- **D3 (same file):** met. With 1 and 3 Stokes components, `validate_wf` holds
  against finite differences for `wf_extinction`, `wf_ssa`, `wf_leg_coeff_*`
  (including vector rows and a zero moment) and `wf_albedo`. With and without
  delta-M it also holds for a constituent's `wf_aerosol_extinction`. The
  integrator applies no attenuation after `start_of_ray_source`, as §5.6
  assumed.
  - Where a constituent's extinction is exactly zero, its weighting function
    has a kink that every source shows, so the test keeps the aerosol
    positive.
- **Moments that are zero.** With derivatives on, the operator keeps every
  order that has a non-zero `d_leg_coeff`, even when its moment is zero, so
  that order's derivative exists.
- **Cost:** `tools/curved_column/benchmark_derivatives.py`. Five limb rays,
  SZA 60°, 66 levels, Rayleigh plus an HG aerosol with 16 moments, one thread;
  ms per wavelength.

  | Source | Stokes | Streams | Radiance | Jacobian | JVP | VJP |
  |---|---|---|---|---|---|---|
  | CC | 1 | 16 | 509 | 2288 | 623 | 799 |
  | CC | 1 | 8 | 132 | 896 | 195 | 262 |
  | DO (`num_sza` = 1) | 1 | 16 | 23 | 1887 | | |
  | CC | 3 | 16 | 1428 | 21902 | 2467 | 2793 |
  | CC | 3 | 8 | 459 | 7795 | 799 | 938 |

  - The JVP and VJP cost 1.2-2.0× a radiance run.
  - The Jacobian costs 4.5-15× a radiance run. It runs one adjoint per line of
    sight and Stokes component, and each costs about one forward solve, so it
    grows with the number of lines of sight. This is well above the
    0.1-1 s per wavelength estimated in §5.6. Batching the adjoints across rays
    (§5.6) is the speed-up to make.
  - The radiance column uses an atmosphere built with
    `calculate_derivatives=False`. With `calculate_derivatives=True` the
    engine computes the full Jacobian even for `derivatives=False`, which only
    drops the `wf_*` output.
  - Memory: the curved column peaks at 0.4 GB with or without derivatives.
    Discrete ordinates is not run for 3 Stokes components or `num_sza` = 5:
    with derivatives on, its scalar run needs 1.7 GB per solar angle at 16
    streams, and an earlier run that included those configurations used
    about 48 GB.

### 5.10 Speed

The radiance path was reworked after §5.9 so that the curved column is
clearly faster than successive orders. Derivative paths are unchanged apart
from sharing the new solver.

- **Iterative solve** (`cpp/lib/curved_column/column_iterative.cpp`). Each mode
  solves (I − K_m) u = r without assembling K_m.
  - K_m = P S D is applied matrix-free from per-segment angular tables.
  - The tables are W_lo and W_hi for P, and also for R and T when
    `num_stokes` = 3.
  - The solver is restarted GMRES over the SZA columns: restart 40, at most
    400 applications, relative residual 1e-10. It typically needs 4-9
    applications per mode. (Since 2026-12-22 over the span of the columns;
    section 6.1 of the main design.)
  - The transposed solves use the same kernels, transposed.
  - The dense LU stays available as `ColumnOperator::Solver::dense` and is
    the reference in the C++ tests. The two solves agree to about 1e-10 of
    the largest moment.
- **Kernels.**
  - The sweep and projection are fused and templated on the Stokes and column
    counts.
  - The table build steps the Legendre and d^l_{m,±2} recurrences of all modes
    together and accumulates each segment contiguously over the modes. That
    is 2.7× faster for scalar and 1.8× for vector.
  - Per-segment orders follow the levels' highest scattering order, so pruned
    orders also skip sweep work.
- **Sub-step length** (`kMaxSubstep` in `source.cpp`). The limit is 10 km
  instead of 2 km; the optical-depth limit stays at 0.2. Limb multiple
  scatter changes by at most 0.005 % of itself (Rayleigh and Rayleigh plus
  aerosol, relative azimuth 0 and 90). The table build is 2-4× faster.
- **Tangent-ray stride** (`kTangentStride` in `source.cpp`,
  `RaySet(..., tangent_stride)`). The engine keeps every second tangent ray,
  plus the topmost.
  - Levels that no kept ray is tangent to have no μ = 0 node. Their
    trapezoid spans the gap between the closest ± nodes.
  - Difference from all tangent rays, as % of the limb multiple scatter:

    | Stride | Rayleigh | Rayleigh + aerosol |
    |---|---|---|
    | 2 | 0.08-0.09 | 0.09-0.13 |
    | 3 | 0.21-0.22 | 0.20-0.22 |
    | 4 | 0.40-0.42 | 0.26-0.31 |

    For comparison, the curved column with all rays is self-converged to
    under 0.01 %, SO-590 is off by about 0.4 % and SO-1202 by about 0.15 %.
    Stride 2 makes each application about a third cheaper.
- **Engine cost** after these changes. Same scene as §5.9, radiance only, one
  thread, ms per wavelength. The machine was loaded, and the two runs
  disagree by up to 2× for DO and the scalar curved column.

  | Source | Stokes | Streams | `num_sza` | ms |
  |---|---|---|---|---|
  | SO | 1 | 16 | 5 | 182-186 |
  | DO | 1 | 16 | 5 | 105-205 |
  | CC | 1 | 16 | 5 | 37-62 |
  | CC | 1 | 8 | 5 | 23-36 |
  | SO | 3 | 16 | 5 | 581-582 |
  | DO | 3 | 16 | 5 | 952-1003 |
  | CC | 3 | 16 | 5 | 112-116 |
  | CC | 3 | 8 | 5 | 63-64 |

  So the curved column is 3-5× faster than successive orders for scalar and
  5× for vector. Before this work, under similar load, the scalar curved
  column took 124 ms against 288 ms for successive orders.

### 5.11 Derivative speed

- **Derivative tables** (`ColumnOperator::set_derivatives`, which the engine
  turns on when the atmosphere has derivatives). Each sub-step weight's
  derivative is linear in the extinction at the two bounding levels,
  d c_q = α_q dk_lo + β_q dk_hi. So the tangent and adjoint sweeps run on
  per-segment tables, as the forward kernels do, instead of evaluating the
  angular functions at every sub-step. Per sweep that is 2-3.5× faster.
  - Two extra tables per mode hold α and β times the angular functions.
  - With derivatives, the tables keep every order below the cap, because a
    pruned zero moment can have a non-zero derivative.
  - The table path agrees with the per-sub-step sweeps to rounding, about
    1e-16. The C++ tests check this to 1e-12, and run finite differences and
    the adjoint identity on both paths.
- **GMRES.** Only unconverged columns are passed to the operator, so a
  Jacobian adjoint that touches two of the five SZA columns works on two
  columns. A solve also returns as soon as every column's tracked residual
  meets the tolerance, instead of applying the operator once more to
  recompute it. A forward solve takes 80 applications instead of 96, with
  the same accuracy against the dense solve.
- **Shared adjoint work** (`ColumnOperator::prepare_adjoint`). Everything an
  adjoint needs from the solutions alone is computed once per wavelength:
  - the solar forcing and its isotropic sweep;
  - the scattered sources;
  - the forward table sweeps, and the radiance for the surface term.

  The source prepares it lazily, under a lock, when the first line of sight
  of a wavelength needs it. Every later line of sight reuses it.
- **Batched Stokes rows.** The NSTOKES rows of one line of sight are solved in
  one multi-set `solve_adjoint`. The transposed GMRES, the reverse sweeps and
  the forcing transpose then work on NSTOKES × columns at once. The
  tables-side dot products are summed per set. Cotangent columns that are
  exactly zero are dropped, because a line of sight reaches only the solar
  columns it interpolates between. The forcing cotangent stays row-major from
  `forcing_radiance_transpose` through `isotropic_sweep_transpose`.
  - The C++ tests check the multi-set adjoint, with zeroed columns, against
    one set at a time to 1e-12.
  - Per line of sight in the operator harness (66 levels, 16 streams, two of
    five columns reached): the vector adjoint fell from 755 ms to 246 ms, and
    scalar from 77 ms to 46 ms.
- **Cost:** `tools/curved_column/benchmark_derivatives.py`, as §5.9, on a
  heavily loaded machine (load average 25-40). Repeat runs vary by about 10 %.
  Peak memory is about 0.4 GB for the vector Jacobian.

  | Source | Stokes | Streams | Radiance | Jacobian | JVP | VJP |
  |---|---|---|---|---|---|---|
  | CC | 1 | 16 | 79 | 548 | 162 | 187 |
  | CC | 1 | 8 | 46 | 312 | 82 | 99 |
  | DO (`num_sza` = 1) | 1 | 16 | 47 | 2718 | | |
  | CC | 3 | 16 | 221 | 2631 | 582 | 614 |
  | CC | 3 | 8 | 122 | 1813 | 255 | 292 |

  - At 16 streams, against §5.9, the Jacobian is 4.2× faster for scalar and
    8.3× for vector. The JVP and VJP are 3.8-4.5× faster.
  - Of the 2.6 s vector Jacobian, the engine without a multiple-scatter
    source takes 0.12 s, and the forward build and solve with derivatives take
    0.27 s. Almost all the rest is the five per-line-of-sight adjoints. On
    these limb rays each reaches most of the five solar columns, so each
    adjoint carries about fifteen columns.
  - Batching the lines of sight as well would need the adjoints solved in
    `calculate()` rather than per ray. The kernels already run near their
    per-column minimum at fifteen columns, so the gain would be about 1.3× at
    most.

## 6. Risks and open points

1. **Sign of U.** Section 4.3; settled by gates P2 and P4, not by derivation.
   Settled: U on `−sin(m φ)` (§4.4 results).
2. **Sign of b1.** Production Rayleigh stores `b1_2 = +√6 (1 − δ)/(2 + δ)`;
   the discrete-ordinates test harness stores the negative
   (`cpp/lib/tests/sktran_disco/test_util.cpp:89-90`), and no existing test
   was found confirming that discrete ordinates, single scatter and successive
   orders agree on the sign of Q with production optics. Gate P2 compares
   total radiance with production optics, so it checks curved column against
   whatever the engine does; if P2 exposes a disagreement between the other
   sources, that is reported separately, not fixed here.
3. **Vector reference quality.** Successive orders with 590 directions has
   0.15-0.4 % error on scalar multiple scatter (main §5.4); for Q and U it is
   not measured. Gate P3 is set at 1 % for that reason.
4. **Jacobian cost** (section 5.6). Measured at 4.5-15× a radiance run with
   five lines of sight (§5.9), and at 7-15× after §5.11 sped up radiance and
   derivatives. It still grows with the number of lines of sight.
5. **Unscaled derivatives in `start_of_ray_source`** (section 5.6), confirmed
   by D3 before it is relied on. Settled: D3 is met (§5.9).
6. **Vector cost and memory** (section 4.5).

## 7. Files expected to change

- `cpp/lib/curved_column/column_operator.{h,cpp}`: Stokes blocks, delta-M
  moments, tangent and reverse sweeps, transposed solves.
- `cpp/lib/curved_column/legendre.h`: `d^l_{m,±2}` recurrence.
- `cpp/lib/curved_column/source.cpp`: vector line of sight, delta-M, the JVP,
  VJP and Jacobian hooks.
- Possibly a new `cpp/lib/curved_column/derivatives.{h,cpp}` if
  `column_operator.cpp` grows past about 1000 lines.
- `cpp/lib/config/config.cpp`, `cpp/include/sasktran2/config.h`: remove the
  `num_stokes` and delta-M rejections; comments.
- `src/sasktran2/engine.py`, `src/sasktran2/config.py`: remove the derivative
  rejection; docstrings.
- Tests: `cpp/lib/tests/curved_column/`, `tests/engine/test_curved_column.py`,
  and new engine-level test files for the gates.
- `docs/specs/2026-12-08-curved-column-multiple-scatter-design.md`: status,
  results of the gates, roadmap rows for stages 2, 4 and 5.
