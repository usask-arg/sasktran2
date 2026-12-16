# Curved-Column Multiple Scattering: BRDF Surfaces — Design

Date: 2026-12-09. Status: implemented (single path: Lambertian goes through the general BRDF path);
results in section 9. Sections 4 and 5 describe what was built.
Builds on `docs/specs/2026-12-08-curved-column-multiple-scatter-design.md` (the
"main spec", cited as "main §n") and
`docs/specs/2026-12-08-curved-column-polarisation-derivatives-design.md` (cited
as "P §n"). This is the BRDF half of the main spec's stage 5.

## 1. Goal and scope

The curved-column source (CC) accepts only a horizontally uniform Lambertian
surface (`initialize_atmosphere` in `cpp/lib/curved_column/source.cpp`). This
design adds every BRDF the engine has, today `Lambertian`, `MODIS` and
`SnowKokhanovsky` (`cpp/include/sasktran2/atmosphere/surface.h`), with:

- radiance, scalar and vector;
- the JVP, VJP and Jacobian, including derivatives with respect to the BRDF
  arguments (`Surface::d_brdf`);
- little cost when the surface is Lambertian (measured in section 9).

Out of scope here, listed in section 8: horizontally varying surfaces, flux
observers, emission.

Like successive orders (`cpp/lib/successive_orders/scattering_assembler.cpp`),
CC uses only the I→I element `brdf(0, 0)`. Every BRDF in the engine has only
that element, so reflected light is unpolarised. The single-scatter source
keeps the reflected direct beam along the line of sight (main §4.7).

## 2. Current state

Per mode m the operator's unknowns are the moments ψ^m and, for m = 0 only, one
scalar b: the diffuse radiance leaving a Lambertian surface (main §4.5):

```
f[ground_in c] = 2 A w_c μ_c,      b = fᵀ (I₁ + G D ψ) ,      boundary of every upward core ray = b + (A/π) μ0 T(0)
```

`GB[slot]` carries the surface radiance up each core ray. A line of sight that
ends on the surface adds `b(Θ)`, interpolated in SZA (`end_of_ray_source`).

**The geometry already fits a BRDF.** Core ray c reaches the surface going down
with surface cosine μ_c (`ground_in`), and a separate upward ray leaves the
surface with the same μ_c (`ground_out`) (`ray_set.h`). So the incoming and
outgoing directions at the surface are the same num_core Gauss nodes, and a BRDF
becomes a num_core × num_core matrix per azimuth mode.

## 3. Theory

The operator expands azimuth as I = Σ_m cos(mφ) I^m (U on −sin(mφ)), with φ the
propagation azimuth: φ = π is the solar forward direction (main §4.7). The BRDF
interface gives ρ(μ_in, μ_out, Δφ), with Δφ = |φ_out − φ_in| of the propagation
directions; Δφ = 0 is forward reflection. Its cosine series is

```
ρ(μ_in, μ_out, Δφ) = Σ_m ρ_m(μ_in, μ_out) cos(mΔφ),
ρ_m = (2 − δ_m0)/π ∫_0^π ρ cos(mΔφ) dΔφ
```

For the diffuse field, the radiance leaving the surface in mode m along core ray
c is

```
b_m[c] = Σ_c' R_m[c, c'] I_m^I(ground_in c') + S_m[c, k]
R_m[c, c']   = π (1 + δ_m0) w_c' μ_c' ρ_m(μ_c', μ_c)
S_m[c, k]    = (−1)^m ρ_m(μ0_k, μ_c) μ0_k T(0, k)
```

- The (1 + δ_m0) comes from ∫ cos(m(φ−φ')) cos(n φ') dφ' = π(1 + δ_m0) δ_mn cos(mφ).
- The (−1)^m comes from the sun's propagation azimuth being π.
- For a Lambertian surface (ρ_0 = A/π, ρ_m>0 = 0), R_0[c, c'] = 2A w_c' μ_c' and
  S_0 = (A/π) μ0 T(0), which is today's row (section 2).

A line of sight that reaches the surface with upward cosine μ_v and propagation
azimuth φ_v adds

```
I_refl = Σ_m cos(m φ_v) Σ_c' π (1 + δ_m0) w_c' μ_c' ρ_m(μ_c', μ_v) I_m^I(ground_in c')
```

so the column solution must keep the downwelling I at the surface per mode and
core ray, not only b. The implementation makes that downwelling radiance the
unknown (section 4); b_m = R_m g_m + S_m follows from it.

## 4. Operator changes (`ColumnOperator`)

1. **Surface input.** `ColumnOptics::albedo` is replaced by
   `std::vector<Eigen::MatrixXd> brdf` and `brdf_solar`:
   brdf[m](c_out, c_in) = ρ_m(μ_c_in, μ_c_out) and
   brdf_solar[m](c_out, k) = ρ_m(μ0_k, μ_c_out) for the solve's columns k. A
   single `brdf_solar` column applies to every column. `set_lambertian()` fills
   both for an albedo A (one mode, every entry A/π). An empty `brdf` is a black
   surface. The operator keeps min(brdf.size(), num_legendre) surface modes:
   the diffuse field has no higher modes, so the truncation is exact.
2. **Unknowns.** Every surface mode has num_core surface unknowns g_m[c], the
   downwelling I at `ground_in` c, in place of today's single m = 0 scalar b.
   The rows of K for them select I at the `ground_in` slots; the boundary of
   upward ray c is (R_m g_m + S_m)[c]. For a Lambertian surface the cost is
   num_core − 1 more GMRES rows in mode 0.
3. **Boundary per core ray.** Every sweep that starts a ray at a `ground_out`
   node takes its own ray's boundary (a `RowMatrix` [core ray, column]): the
   forward kernels, `table_sweep`, `table_forward`, `table_adjoint_rows`, the
   per-sub-step fallbacks and the dense assembly. `m_ground_out_core[node]`
   replaces the boolean `m_is_ground_out`, and `m_slot_ground_core[slot]` maps
   table slots to core rays.
4. **ColumnSolution.** `ground_radiance_direct` and `ground_radiance_diffuse`
   are replaced by `ground[m]` (num_core): g_m. `reflection(m)` returns R_m.
5. **Derivatives.** Tangents and gradients carry `brdf` and `brdf_solar` in
   place of the albedo. The tangent sweeps d_boundary = dR_m g_m + dS_m (with
   d T(0, k) in S_m). The adjoint takes the cotangent of the boundary per core
   ray and accumulates brdf (R_m's outer product with g), brdf_solar and
   T(0, k).

## 5. Source changes (`source.cpp`)

- `initialize_atmosphere` accepts any BRDF. It still rejects a spatially varying
  surface (section 8).
- `initialize_geometry` stores, for each line of sight that ends on the
  surface, its upward cosine μ_v and its propagation azimuth φ_v = π − saz at
  the surface, from the first traced layer (from the observer and look
  direction for a ray that starts on the surface). This is the convention of
  the layer samples and of `ground_scattering_geometry` in the single-scatter
  source.
- Per wavelength, `calculate()` expands the BRDF (`expand_surface`):
  - min(max_azimuthal_order, stored Legendre orders) modes;
  - Gauss–Legendre in Δφ on (0, π) with max(128, 2·modes + 16) nodes; one
    sample when `max_azimuthal_order() == 1`;
  - on core × core, core × SZA column (μ0 clamped at 1e-6 below the horizon,
    where the direct beam is zero) and core × each ground-hitting line of
    sight. The last one is kept as los[m](i, c) = π(1 + δ_m0) w_c μ_c
    ρ_m(μ_c, μ_v).

  With derivatives it does the same for `d_brdf`, once per surface parameter.
- The reflected diffuse radiance of each ground-hitting line of sight and
  column, ground(i, k) = Σ_m cos(mφ_i) los[m].row(i) · g_m, is formed after
  the solve. `end_of_ray_source` interpolates it in SZA as before.
- JVP: d ground = los · dg + d los · g. VJP and Jacobian: the cotangent of
  ground(i, k) becomes the cotangent of g_m. Only the (i, k) a line of sight
  reaches are visited, so the per-line-of-sight Jacobian adjoint does not scale
  with the number of lines of sight. The BRDF-parameter gradient is
  ⟨gradient.brdf, d brdf⟩ + ⟨gradient.brdf_solar, d brdf_solar⟩ + the
  d los term.

## 6. Gates

| Gate | What | Pass |
|---|---|---|
| B1 | Lambertian through the general path equals the current Lambertian results: an operator test with a constant BRDF given with all modes, and an engine test with `MODIS(iso=A, vol=0, geo=0)` against `LambertianSurface(A)` | 1e-10 relative, scalar and vector, both solvers |
| B2 | MODIS and Kokhanovsky against discrete ordinates in the plane-parallel limit (planet radius 1e9 m), ground-viewing and oblique rays, SZA 30–75°, several azimuths | multiple-scatter I within 0.3 % of DO, and no worse than Lambertian in the same geometry + 0.1 %; Q and U within 0.15 % of I |
| B3 | MODIS against successive orders on limb and ground-hitting rays | within the Lambertian CC–SO difference (P §4.4) + 0.2 % of the multiple-scatter signal |
| B4 | Derivatives: finite differences on the operator with respect to ρ_m and ρ_solar; the adjoint identity; engine JVP, VJP and Jacobian against finite differences for the MODIS arguments | 1e-6 operator, 1e-4 engine relative |
| B5 | Cost | Lambertian radiance and Jacobian within 5 % of today; MODIS cost reported |

## 7. Risks

1. **Azimuth conventions.** The (−1)^m solar sign and φ = π − relative azimuth
   are both easy to get wrong silently. B2 with several azimuths and a strongly
   non-isotropic BRDF (MODIS with a large geometric kernel) is the check.
2. **Non-reciprocal BRDFs.** MODIS is not exactly reciprocal, so ρ_m(μ_in,
   μ_out) is used with the arguments in the order the interface defines, never
   symmetrised.
3. **Mode truncation.** A BRDF with a sharp hot spot needs more modes than the
   phase function. CC stops at num_legendre modes, as DO stops at its stream
   count. B2 shows whether that is enough for MODIS.
4. **Ground-viewing accuracy.** Ground-viewing rays already show the largest
   plane-parallel residual (main §9 item 9); BRDF gates on those rays are
   relative to the Lambertian residual for that reason.
5. **Unbounded kernels (found).** The Li-sparse kernel has −(1/μ_in + 1/μ_out)
   terms, so the direct beam reflected toward the horizon is unbounded. Every
   method's answer then depends on its angular quadrature (section 9).
6. **The reference (found).** The discrete-ordinates *engine source* reflects
   only mode 0 correctly into a line of sight: `create_ground_source_interpolator`
   (`do_source_diffuse_storage.cpp`) carries "TODO: Fix for non-lambertian
   BRDF". B2 therefore uses discrete ordinates for the single scatter too
   (its own line-of-sight post-processing), with the exact single scatter
   subtracted.

## 8. Other feature-parity gaps (not in this design)

| Gap | Now | Note |
|---|---|---|
| Horizontally varying surface (`has_spatial_lambertian_albedo`, spatial BRDF arguments) | rejected | A column model assumes a uniform surface. The local surface could be used at the line of sight's ground point only; needs its own design |
| Flux observers | rejected | b and the per-level moments give fluxes directly; small, separate change |
| Thermal emission in multiple scatter | not handled (only DO scatters emission) | a new source term in the forcing; separate design |
| Wavelength blocks > 1 | block size 1 | performance only |

## 9. Results

Tests: `test_column_operator.cpp` and `test_column_derivatives.cpp` (operator,
with a three-mode, non-reciprocal synthetic BRDF), `test_curved_column.py` (B1,
B2) and `test_curved_column_derivatives.py` (B4).

| Gate | Result |
|---|---|
| B1 | `MODIS(0.3, 0, 0)` against `LambertianSurface(0.3)`: 2e-12 relative, scalar and vector, ground-viewing and limb (the golden operator values are unchanged to 1e-10) |
| B2 | Against discrete ordinates with its own post-processing (converged: 32 and 64 streams agree to 0.05 %), ground-viewing, μ_v 0.5 and 0.9, relative azimuth 0–180°: Lambertian within 0.40 %, isotropic + Ross-thick (0.1, 0.3, 0) within 0.30 %, (0.2, 0.15, 0) within 0.34 %, scalar and vector equal. With Li-sparse (0.1, 0.3, 0.1): 1.6 %, and the curved column itself moves by 1.1 % from 16 to 32 core rays (Lambertian 0.2 %): risk 5 |
| B3 | Limb (tangent 5, 15, 30 km; azimuth 0, 90, 180°) against successive orders at its default resolution: the BRDF moves the CC–SO difference by at most 0.4 % (Ross-thick) and 1.0 % (Ross-thick and Li-sparse 0.05) against the Lambertian difference (0.5–2.5 %, SO's own resolution). SO itself differs from discrete ordinates by up to 7 % on ground-viewing MODIS rays, so it is not a BRDF reference there |
| B4 | Operator: finite differences per surface mode and the adjoint identity (1e-6); engine: MODIS weighting functions for all three kernels against central differences to 1e-10 (the radiance is linear in them), aerosol extinction to 1e-5, the adjoint identity of the native JVP and VJP to 1e-10, and the JVP against the Jacobian to 1e-9 |
| B5 | 40 wavelengths, 28 lines of sight (20 ground-viewing), 8 threads. Lambertian radiance 0.598 s before and after; Lambertian with derivatives 16.7 s before, 17.2–17.6 s after (+3 to 5 %, the gate's edge: mode 0 now has num_core surface unknowns). MODIS (0.15, 0.1, 0.02) 0.70 s radiance (+19 %, mostly the BRDF expansion), 18.0 s with derivatives (+4 %). Full discrete ordinates with MODIS at 32 streams takes 14 s for one wavelength and 8 lines of sight, mostly its 512-node azimuth quadrature per call |
