# Curved-Column Multiple Scattering: Derivatives in 2D — Design

Date: 2026-12-10. Status: implemented; results in section 6.
Builds on `docs/specs/2026-12-09-curved-column-2d-ladder-design.md` (the "2D
spec") and on the 1D derivatives of
`docs/specs/2026-12-08-curved-column-polarisation-derivatives-design.md`.

## 1. Goal and scope

Derivatives of the curved-column source (CC) in `Geometry2D` without the
ladder: JVP, VJP and the Jacobian, scalar and vector, for extinction, single
scatter albedo, scattering groups (with and without delta-M) and surface
parameters, including the spatial Lambertian albedo of a 2D atmosphere.
`OrbitalPlaneEngine` then gets derivatives (eager Jacobian and `linearize`)
because it runs `Geometry2D` engines.

Out of scope: derivatives with the ladder correction (still rejected).

## 2. The model being differentiated

Column `k` has horizontal weights `w_h` (2D spec §3.1). At level `j`, with
`e_h`, `s_h` the extinction and single scatter albedo at location
`p = (j, h)` and `L_h(l)` its truncated moment
(`leg(l, p) - (2l + 1) f_p / (1 - f_p)` for a1, a2, a3; b1 untruncated):

    E = sum w_h e_h,   S = sum w_h e_h s_h,   ssa = S / E   (E = 0: sum w_h s_h)
    A(l) = sum a_h L_h(l),   a_h = w_h e_h s_h / S          (S = 0: a_h = w_h)

A scattering group `g` moves `L_h(l)` by
`d_leg(l, p, g) - (2l + 1) d_f(p, g) / (1 - f_p)^2` (a1, a2, a3) or
`d_leg(l, p, g)` (b1). Extinction, ssa and moments at locations outside the
column's weights do not enter it, except through the solar transmission
`T = exp(-M ext)`, whose matrix `M` reaches every location the path to the sun
crosses.

The column's surface is `brdf(..., w)` and its derivative along surface
parameter `d` is `d_brdf(..., d, w)`. For a spatial Lambertian albedo only the
nodes in the column's weights are non-zero. The ground radiance of a line of
sight uses the BRDF at its own ground point (`los`), so its surface derivative
also has a direct term `d_los . ground`, without any solve.

Delta-M, pruning and the operator's order count follow 1D: with derivatives,
every column keeps at least the orders whose derivatives are non-zero anywhere
in the 2D atmosphere (`derivative_orders` over all locations).

## 3. The three modes

No column operator stays resident; each mode rebuilds a column's operator when
it needs it, which keeps the memory of the radiance calculation.

- **JVP.** One pass over the columns: build with derivative tables, solve,
  tangent of the optics (chain rule of section 2) and of the transmission,
  `solve_tangent`, tangent of the tables and of the ground radiance.
- **VJP.** The forward pass is the radiance pass, or none if the tables of
  the same atmosphere state are still there (section 7). `finalize_vjp` sums
  the ray threads' table cotangents, then per column rebuilds the operator
  with derivative tables, runs `solve_adjoint` on the stored solution and
  pulls the optics cotangents back through section 2.
- **Jacobian.** The engine asks for each line of sight's derivatives at its
  start (`start_of_ray_source`), but in 2D a per-ray adjoint would need every
  column's operator. Instead the first line of sight of a wavelength computes
  all of them at once (under a lock): the layer attenuation factors of every
  line of sight come from the integrator's own optical depth matrices
  (`construct_od_matrix`, rebuilt here), the cotangents of each column are
  gathered for every (line of sight, Stokes) pair that reaches it, and one
  operator build per column serves all of them in chunks through the
  multi-set `solve_adjoint`. The result is a dense
  `[num_deriv, num_los * NSTOKES]` gradient per wavelength thread, from which
  each line of sight takes its columns.

The forward build of the VJP and Jacobian modes has no derivative tables; the
adjoint's rebuild has them. Both keep the same orders (derivative tables only
add zero moments to the tables), so the stored solution belongs to the rebuilt
operator.

## 4. Engine and Python changes

- `initialize_atmosphere`: drop the 2D rejection; keep the ladder rejection.
- `OrbitalPlaneEngine`: replace `_reject_curved_column_derivatives` by a
  rejection of the ladder with derivatives (the native message does not reach
  Python through the group engines).

## 5. Gates

- D1: native JVP and VJP products agree with the Jacobian (rtol 1e-9) and with
  each other (adjoint identity, rtol 1e-10), scalar and vector, with and
  without delta-M.
- D2: the JVP agrees with central differences on rebuilt atmospheres (atol
  2e-6 of the largest difference) for a horizontally varying atmosphere:
  extinction, ssa, a1 moments including a truncation order, and the surface.
- D3: a spatial Lambertian albedo node, by central differences.
- D4: for a horizontally uniform 2D atmosphere, the Jacobian summed over the
  horizontal direction is close to the 1D Jacobian.
- D5: `OrbitalPlaneEngine` eager Jacobian against `linearize` products, and
  JVP/VJP adjointness.

## 6. Results

Tests: `tests/engine/test_curved_column_2d_derivatives.py` (plain
`Geometry2D`, 11 levels by 6 horizontal positions, extinction, ssa and
asymmetry varying along the plane, three lines of sight),
`tests/engine/test_curved_column_2d.py` (orbital) and
`cpp/lib/tests/curved_column/test_source_2d.cpp`.

- **D1** holds. JVP and VJP satisfy the adjoint identity to 1e-10, scalar and
  vector, with and without delta-M. JVP and Jacobian differ by at most 2e-10
  of each Stokes component's largest value: the JVP comes from tangent solves,
  the Jacobian from adjoint solves, both converged to the operator's 1e-10
  residual. The test compares them at rtol 1e-9 with an absolute tolerance of
  1e-10 of the product, not 1e-14 as in 1D. With three threads, both threading
  models give the one-thread Jacobian.
- **D2** holds at 2e-6 of the largest difference for the four combinations,
  with a tangent on extinction, ssa, a1 of order 2, the zero order 3 (scalar)
  or a2 of order 2 (vector), the delta-M truncation order and the albedo.
- **D3** holds. The C++ test checks the Jacobian of every node of a spatial
  albedo, plus extinction and ssa at three locations, against central
  differences (1e-6 of the radiance; 1e-5 of the largest difference). Through
  `OrbitalPlaneEngine` with `LambertianSurface2D`, the two nodes with the
  largest weighting function agree to 1e-6 of the radiance. Limb lines of
  sight reach the surface only through the columns, so only the (at most
  `2 num_sza`) nodes next to a column have a weighting function.
- **D4**: summed over the horizontal, the 2D Jacobian of a uniform atmosphere
  is within 0.03 % of the largest 1D extinction and ssa weighting function,
  and within 0.4 % in the albedo, where the columns sit at other solar zenith
  angles than the 1D ones.
- **D5** holds. The orbital eager Jacobian equals the `linearize` JVP to 1e-9,
  JVP and VJP satisfy the adjoint identity to 1e-10, and the JVP agrees with
  central differences to 1e-5.

**Cost** (the orbital scene of the 2D spec §8.6, 15 columns, 4 threads, one
wavelength, whole-process peak memory; the atmosphere carries 18 native
derivative groups: extinction, ssa and 16 moments):

| Groups (lines of sight) | Radiance | JVP | VJP | Eager Jacobian |
|---|---|---|---|---|
| 1 (4) | 0.17 s, 0.27 GB | 0.48 s, 0.31 GB | 0.60 s, 0.32 GB | 0.81 s, 0.32 GB |
| 10 (40) | 0.54 s, 0.70 GB | 1.66 s, 1.10 GB | 2.03 s, 1.18 GB | 8.7 s, 0.88 GB |

Exact single scatter alone takes 0.72 s for the ten-group eager Jacobian. Per
column, the Jacobian needs one adjoint right-hand side per line of sight that
reaches it, where the VJP needs one, so it costs more per group. The orbital
eager path also runs the groups one after another, while its JVP and VJP run
them in parallel. A group's adjoints run on one thread; spreading the columns
over threads would need one operator per thread.

**Found on the way (not changed).** `OrbitalPlaneEngine`'s eager Jacobian of a
horizontally uniform surface albedo (`LambertianSurface`, or a low-level
`atmosphere.surface.albedo`) is zero for limb lines of sight with every
multiple-scatter source, successive orders included, while its JVP and VJP are
not. `LambertianSurface2D` goes another way and is correct.

## 7. The VJP of a linearization

A retrieval (skretrieval's matrix-free path) calls `linearize` and then `vjp`
on the same atmosphere state, with `prepare_parameters` unless the caller
turns it off. In an OMPS tomography run, CurvedColumn's VJP took 1.48 s and
the linearization 0.59 s per evaluation. Three things made the pair cost more
than it should:

- The VJP repeated the radiance pass, although the linearization had just
  computed it.
- A prepared linearization computes its value as a JVP with a zero tangent,
  and in 2D that ran the whole tangent pass: builds with derivative tables,
  `solve_tangent` and the tangent tables, all of them zero.
- `OrbitalPlaneEngine` runs every group's wavelength blocks on one shared pool
  of workers and hands a block the slot of whichever worker takes it. A
  group's tables and operator therefore ended up in up to `num_threads`
  slots, and a later call found its own wavelength's tables in its slot
  about once in `num_threads`.

Changes:

- **Tables follow their wavelength.** Before computing, a worker whose slot
  does not hold the block's wavelength swaps slots with the one that does
  (`claim_storage`). Swaps and the slots' wavelength stamps (`stamp_tables`:
  -1 while computing) happen under one lock per slot. Within one
  calculation, no other block needs the wavelength of a slot in use, so no
  slot in use changes hands. A group now holds one slot per wavelength.
- **The VJP reuses current tables.** A slot records the atmosphere its
  tables are of: `instance_id()`, `revision()` and `num_deriv()`.
  `calculate_vjp` skips the radiance pass if they and the wavelength match.
  This is the successive-orders source's rule: users of the raw storage must
  call `mark_changed()` after changing it. `finalize_vjp` changes only the
  operator, so a second VJP of the same linearization reuses the tables too.
- **A zero tangent is a radiance pass.** `calculate_jvp` with an all-zero
  native tangent computes (or reuses) the tables and zeros the tangent
  tables.
- `finalize_vjp` frees the ray threads' cotangent tables once they are
  summed; `calculate_vjp` sizes them again.

Tables survive only while their wavelength has a slot of its own: with more
wavelengths than threads, slots are reused within a calculation and the VJP
computes the radiance again, as before. Without `prepare_parameters`, every
VJP that follows an orbital linearization repeats the radiance pass: an unprepared linearization computes radiance
only, which needs group atmospheres without derivative mappings (radiance on
one with mappings is the whole Jacobian). `update_group_atmosphere` therefore
replaces each group's atmosphere by one without mappings, and the VJP
replaces it again by one with them. The new instance fails the check. A
second VJP of the same linearization reuses the tables.

The OMPS processor turns preparation off with `lbfgsb`
(`prepare_linearization_parameters`), so its VJPs still repeat the radiance
pass. Its rerun after these changes: VJP 1.45 s per evaluation (was 1.48 s),
masked-stage evaluation 2.00 s (was 2.07 s), the same results bit for bit, and
peak memory 5.8 GB (was 13.1 GB). On the test scene below, on a quiet
machine, CPU per evaluation unprepared and prepared: linearization 0.84 s and
0.86 s, VJP 3.21 s and 2.41 s.

Results, on the orbital scene of section 6 with 7 columns, 10 groups (40
lines of sight), 4 threads and one wavelength. CPU seconds per call, the
median of four prepared linearizations of a changing atmosphere, each
followed by a VJP:

| | Linearization | VJP | Peak memory |
|---|---|---|---|
| Before | 3.2 s | 5.5 s | 1.3 GB |
| After | 1.5 s | 4.0 s | 0.69 GB |

The values and gradients are bit-identical. Counting operator builds with 12
threads confirms the mechanism: a prepared linearization builds each column
once without derivative tables, and each VJP adds one build with them. Peak
memory of four groups after 16 evaluations, before the change: 410 MB with
one thread, 888 MB with 12, against 262 MB and 271 MB without a
multiple-scatter source.

Tests: `test_vjp_reuses_the_radiance_only_of_its_atmosphere` in
`tests/engine/test_curved_column_2d_derivatives.py` (one and two threads) and
`test_orbital_vjp_reuses_the_radiance_only_of_its_atmosphere` in
`tests/engine/test_curved_column_2d.py` (three groups, four threads). Both run
linearizations of a changing atmosphere, the orbital one with two VJPs each,
and compare every value and gradient with those of fresh engines. With the
revision left out of the check, the orbital test and the two-thread case
fail. `test_prepared_linearization_matches_a_fresh_one` in
`tests/engine/test_curved_column_derivatives.py` covers Geometry1D.

What remains of the VJP is the adjoint itself. Measured with per-thread
timers, the rebuild with derivative tables takes about 37 % of it and
`solve_adjoint` the rest. Of `solve_adjoint`, about 56 % is the transposed
GMRES solves, 16 % `table_adjoint_rows` and 15 % `prepare_adjoint` (a
forward sweep that keeps its node radiance). Keeping each column's operator
from the radiance pass would save the rebuild, at the memory of one operator
per column: a slot (operator and tables) measured about 10 MB here.

## 8. Overhead in an OMPS-sized evaluation

After section 7, an OMPS evaluation (prepared linearization and VJP, 12
threads) took 1.82 s. To separate computation from overhead, a synthetic
orbit of the same size was measured: 25 time groups of six images with 33
tangent altitudes each (4950 lines of sight), 66 levels, 191 horizontal
positions, 16 streams, 7 columns per group, one wavelength and 12 threads.
Its linearization and VJP took 0.55 s and 1.22 s (OMPS: VJP 1.14 s, and
0.68 s for the rest of an evaluation). Per-thread CPU time came from
`/proc/self/task/*/schedstat`. A sampling profiler with one CPU timer per
thread showed where the time went (py-spy sees only Python threads, not the
rayon workers).

Three kinds of overhead:

- **Load imbalance.** The orbital engine runs one task per group and
  wavelength. 25 tasks on 12 workers give one worker three groups and the
  rest two: 26 % of the workers' time is idle during the VJP and 28 % during
  the linearization. With 24 groups every worker stays busy.
- **Source evaluation along the lines of sight**, 23 % of the CPU.
  `source_value` computed the associated Legendre functions with `pbar()`, a
  square root and a division per order, at every layer of every line of
  sight. A prepared linearization also evaluated the zero tangent tables,
  and the VJP evaluated each layer's source twice: once for its optical depth
  and again in the adjoint.
- **Memory traffic in `build_tables`**, 12 % of the CPU. It zero-filled every
  table before writing it. It also freed the derivative tables at every
  build without them (each column of a radiance pass), so each column's VJP
  rebuild allocated them again.

Changes:

- `visit_modes` computes a layer's angular functions once: `PbarRecurrence`
  (NSTOKES = 1) or `GeneralisedRecurrence`, cos(m phi) and sin(m phi) by
  rotation, and stack buffers for the usual orders. `source_value`,
  `source_values` (value and tangent) and `source_value_adjoint` (with the
  value if asked) run on it.
- A zero tangent marks its slot (`zero_tangent`), and
  `integrated_source_jvp` then evaluates the value alone.
  `integrated_source_vjp` takes the value from the adjoint's pass.
- `build_tables` writes each table entry once, the orders a segment lacks as
  zero. The derivative tables keep their memory between builds, as `m_tables`
  does. Peak memory is unchanged: each VJP had them allocated anyway.

On the synthetic orbit, wall and CPU seconds per call (median of two
prepared linearizations of a changing atmosphere, each followed by a VJP):

| | Linearization | VJP |
|---|---|---|
| Before | 0.55 s (4.73 s CPU) | 1.22 s (10.81 s CPU) |
| Angular functions once, zero tangent | 0.40 s (3.34 s) | 1.02 s (9.18 s) |
| Table entries written once | 0.37 s (3.12 s) | 0.96 s (8.40 s) |
| Derivative tables kept | 0.36 s (3.05 s) | 0.89 s (7.98 s) |

Values and gradients agree with the previous build to 3e-16. The OMPS rerun
(orbit 53608, prepared, 12 threads) took 11:35 against 14:00:

| | Before | After |
|---|---|---|
| Stage 2 (unmasked), per evaluation | 1.84 s (VJP 1.15 s) | 1.42 s (VJP 0.89 s) |
| Stage 3 (masked), per evaluation | 1.82 s (VJP 1.14 s) | 1.39 s (VJP 0.88 s) |
| Stage 3, 260 evaluations | 473 s | 361 s |
| Peak memory | 5.67 GB | 5.49 GB |

The stage 2 products agree to about 1e-11. Stage 3 stops at its iteration
limit (250) without converging. Its objective agrees to 1e-11 for 40
iterations, then the difference grows about tenfold every 20 iterations,
to 3e-4 by the end. This is L-BFGS-B amplifying rounding. The final
objectives are 9.3423 (before) and 9.3397 (after).

Where the VJP and linearization spend the workers' CPU now (synthetic
orbit):

- column operator builds, 28 %: the VJP's rebuild with derivative tables 22 %
  and the radiance pass 6 %;
- the GMRES sweeps (`sweep_project` and its transpose), 26 %;
- the adjoint's table work (`table_forward`, `table_adjoint_rows`,
  `prepare_adjoint`), 11 %;
- the line-of-sight source evaluation, 13 %;
- single scatter and the line-of-sight integration, 8 %.

What remains:

- **Load balance**, the largest remaining loss: 0.89 s against 0.68 s for the
  VJP with 24 groups instead of 25 (0.36 s against 0.31 s for the
  linearization). A caller can choose the number of groups as a multiple of
  the number of threads. In the engine, the fix is to schedule (group,
  column) tasks: a group's columns are independent in both the radiance pass
  and `finalize_vjp`. That needs per-wavelength rather than per-thread
  storage for a group's solutions, and source hooks for column tasks.
- **The GMRES tolerance is not where the time is.** With the tolerance
  loosened from 1e-10 to 1e-8, 1e-6 and 1e-4 (a temporary build), the
  operator applications fell from 76.9 k to 64.6 k, 51.3 k and 40.0 k. CPU
  for a linearization and its VJP fell only from 11.1 s to 10.9 s, 10.6 s
  and 10.3 s, while values and gradients changed by up to 2e-9, 2e-7 and
  2.5e-5. The default stays 1e-10.
- **Keeping each column's operator** from the radiance pass with derivative
  tables would save the VJP's rebuild (up to 22 % of the CPU), at one
  operator per column (section 7).

**Memory, later.** The derivative tables kept between builds (above) stayed
allocated between passes too: every group engine of an orbit held its
operators' tables, 25 groups of about 33 MB at 66 levels. The 2D source now
frees an operator's tables after each pass (`calculate_2d`, the 2D
`finalize_vjp` and `jacobian_2d` call `ColumnOperator::release_tables()`);
within a pass the columns still share them. On the synthetic orbit with 8
threads, measured back to back on the same build: peak memory 1.93 GB to
1.47 GB, `linearize` CPU 4.07 s to 4.22 s (+3 %), VJP CPU 10.9 s to 11.0 s,
wall times unchanged within the noise. 1D keeps its tables: a JVP or VJP
of the same atmosphere reuses them (`current_tables()`).
