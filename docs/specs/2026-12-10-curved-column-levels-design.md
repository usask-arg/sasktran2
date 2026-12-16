# Curved-Column Multiple Scattering: Source Levels of Its Own — Design

Date: 2026-12-10. Status: implemented; results in section 7.
Builds on `docs/specs/2026-12-08-curved-column-multiple-scatter-design.md`
(the operator), `docs/specs/2026-12-09-curved-column-2d-ladder-design.md`
(2D columns, the ladder) and
`docs/specs/2026-12-10-curved-column-2d-derivatives-design.md` (2D
derivatives).

## 1. Goal

The curved-column source (CC) solves the diffuse field at the atmosphere's
altitudes. Its cost grows faster than the number of levels: every column has a
ray per level and angle, and each ray crosses a number of layers that grows
with the levels. Successive orders (SO) has
`successive_orders_altitude_grid_m` for its source points; OMPS runs SO at 20
source points (about 3.25 km apart). `Config.curved_column_altitude_grid_m`
gives CC the same: levels of its own, in 1D, 2D and `OrbitalPlaneEngine`,
with full derivatives.

## 2. Why the optical depth stays on the atmosphere's grid

The levels used to be both the source nodes and the transport grid: the
extinction was linear in altitude between levels. Running CC on a coarse
level grid alone (the atmosphere sampled at the levels) is lossy, because a
1.5 km boundary layer or a 3 km aerosol layer is then transported through a
straight line between levels several kilometres apart. Measured on the 1D
aerosol scene of section 7, max |dI/I| against 1 km levels:

| Level spacing | Extinction linear between levels | Log-linear | Atmosphere's extinction |
|---|---|---|---|
| 2.0 km | 0.37 % | 0.18 % | 0.13 % |
| 2.5 km | 0.63 % | 0.30 % | 0.20 % |
| 3.0 km | 0.78 % | 0.28 % | 0.18 % |
| 5.0 km | 2.4 % | 1.0 % | 0.73 % |

So the levels carry the source (the diffuse field, linear in altitude between
levels, as before) and the optical depth comes from the extinction on its own
grid, the atmosphere's. What remains is the source's linear interpolation
across a coarse level interval, a bias of +0.05 to 0.1 % over 5 to 27 km in
that scene. A cubic interpolation of the source along the lines of sight took
only 0.03 to 0.04 percentage points off it and was not kept.

Nor were sub-steps cut at the extinction altitudes a segment crosses (so
that no sub-step straddles a kink of the extinction profile when a level
interval holds several atmosphere layers). Against 1 km levels they moved
the coarse levels further away (aerosol, max / rms: 0.196 / 0.070 % to
0.221 / 0.084 % at 27 levels, 0.73 / 0.30 % to 0.82 / 0.35 % at 14; Rayleigh
within 0.01 percentage points), left thin aerosol layers as they were (σ =
700 and 500 m on 23 levels: 0.73 and 2.6 % of I before, 0.79 and 2.4 %
after) and cost 5 to 7 % of
the CPU of a `linearize` at 27 levels. The quadrature across a kink is not
what limits coarse levels; the source's linear interpolation is.

## 3. The operator with an extinction grid

`ColumnOperator::set_extinction_altitudes(x)` sets the extinction altitudes
`x_0 < ... < x_{E-1}` (relative to the ground, spanning the levels);
`ColumnOptics::extinction` then has `E` values, linear in altitude between
them. By default `x` is the levels.

Rays are cut into segments at level crossings and each segment into `n`
midpoint sub-steps of length `dt` (2 to 64 of them, at most 2 km or 0.2 in
optical depth each), as before. Sub-step `q` at altitude `z` has

- the source fraction `f_q` of its level interval `[z_j, z_{j+1}]`: the
  source there is `(1 - f) J_j + f J_{j+1}`;
- the extinction interval `t_q` and fraction `e_q`: layer `j` touches the
  extinction altitudes `a_j .. a_j + count_j - 1` that bracket it, and
  `dtau_q = ((1 - e) k_{a+t} + e k_{a+t+1}) dt`.

`sets = max_j count_j` is 2 when the extinction altitudes are the levels.
With `x` equal to the levels `t_q = 0` and `e_q = f_q`, and the operator is
the old one bit for bit.

The sub-step weights are unchanged:
`c_q = exp(-tau_after_q)(1 - exp(-dtau_q))` and
`dc_q = exp(-tau_after_q - dtau_q)`.

## 4. Derivative tables

A segment's derivative tables are the derivatives of what it gathers,
`sum_q c_q w_q v_q` (`w_q` the source fraction weight, `v_q` the node
value), with respect to each extinction value it touches. Before, there were
two (`k_lo`, `k_hi`); now there are `sets` of them. Since
`d c_q' / d dtau_q` is `dc_q` for `q' = q`, `-c_q'` for `q' < q` and 0
otherwise, and `d dtau_q / d k_{a+t} = g_{q,t} dt` with `g = 1 - e` for
`t = t_q`, `e` for `t = t_q + 1`:

    sum_q (dc_q / dk_t) w_q v_q
        = dt sum_q g_{q,t} (dc_q w_q v_q - sum_{q' < q} c_q' w_q' v_q')

The inner sum is the value table before sub-step `q`, which the build keeps
as a running sum. Each sub-step adds to two sets only, so building the tables
costs the same whatever `sets` is; they take `(1 + sets)` blocks per segment
instead of 3. The isotropic tables, the per-segment gradient factors
(`m_seg_g`, now `[segment * sets + t]`) and the adjoint's `along` rows follow
the same layout. The sweeps (tangent and adjoint) use `t_q`, `e_q` directly.

## 5. Levels and the atmosphere

`CurvedColumnSource` maps each level to atmosphere locations: linear weights
`v_{j,a}` in altitude between the atmosphere's altitudes, times the column's
horizontal weights `w_h` in 2D. The level's optics are scattering-weighted
over those locations, as the 2D horizontal weights already were (2D
derivatives spec, section 2):

    E = sum v w e,   S = sum v w e s,   ssa = S / E
    A(l) = sum (v w e s / S) L(l)

A level on an atmosphere altitude in 1D is one location of weight 1, and
takes the old code path (copying the location's optics), so the default is
unchanged bit for bit. The column's extinction is the atmosphere's at each of
its altitudes (times `w_h` in 2D), handed to the operator on the
atmosphere's altitude grid.

The derivatives go back through the same weights: the extinction tangent and
cotangent on the atmosphere's altitude grid, ssa and moments through the
scattering weights. The solar transmission is still computed at the levels,
traced through the atmosphere's extinction; the ladder uses the operator's
sub-steps and needs nothing new.

## 6. Configuration

`Config.curved_column_altitude_grid_m` (Python property; C API
`sk_config_{get_num_curved_column_altitudes, get,set_curved_column_altitude_grid_m}`;
Rust `with_curved_column_altitude_grid_m`). `None` (the default) is the
atmosphere's altitude grid. Explicit levels must be one-dimensional, finite
and strictly increasing, with at least two (Python raises `ValueError`), and
run from the atmosphere's lowest altitude to its highest within 1 mm (they are
snapped to them); otherwise engine construction fails with the reason
logged. `OrbitalPlaneEngine` treats the grid as structural: changing it after
construction raises `ValueError`.

## 7. Results

Gates:

- C++ (`[curved_column]`, 40 cases): finite differences and the adjoint
  identity with extinction altitudes finer than the levels and offset from
  them; extinction altitudes equal to the levels give the old operator
  exactly, and extinction linear between levels sampled finer gives it to
  1e-11; invalid extinction grids are rejected.
- Python `tests/engine/test_curved_column_levels.py`: levels equal to the
  atmosphere's altitudes reproduce the default exactly (1D, 2D, with and
  without the ladder, `OrbitalPlaneEngine`); 3 km levels stay within
  0.23 % (the nadir view; 0.16 % in the limb) and keep the ladder correction
  to 5e-5; invalid grids are rejected.
- The 1D and 2D derivative tests (JVP, VJP and Jacobian against each other
  and finite differences) run with coarse levels as well.

Accuracy, 1D, 745 nm, tangents 5.5 to 37.5 km, SZA/SAA 40/30, 70/90 and
85/150 degrees, against 1 km levels (multiple scatter is 7 to 40 % of the
radiance with aerosol, 6 to 34 % Rayleigh only):

| Levels | Spacing | Aerosol max / rms | Rayleigh max / rms |
|---|---|---|---|
| 34 | 1.97 km | 0.125 / 0.046 % | 0.065 / 0.032 % |
| 27 | 2.50 km | 0.196 / 0.070 % | 0.104 / 0.051 % |
| 23 | 2.95 km | 0.177 / 0.080 % | 0.129 / 0.065 % |
| 20 | 3.42 km | 0.374 / 0.132 % | 0.183 / 0.095 % |
| 14 | 5.00 km | 0.732 / 0.302 % | 0.324 / 0.173 % |

For comparison, SO with 590 directions and 65 source points differs from
1 km CC by 0.21 % and 0.25 % at SZA 40 and 70.

Speed: `OrbitalPlaneEngine`, 25 time groups, 4950 limb lines of sight,
745 nm aerosol, 7 columns per group, 16 streams, 8 threads; `linearize` and
one VJP for extinction, ssa and moments, median of 3 (a shared machine, about
15 of 24 cores busy with other work):

| Levels | `linearize` wall / CPU | VJP wall / CPU | Peak memory |
|---|---|---|---|
| 66 (1 km) | 0.49 s / 3.10 s | 1.27 s / 8.48 s | 1.93 GB |
| 27 (2.5 km) | 0.25 s / 1.44 s | 0.58 s / 4.02 s | 1.39 GB |
| 23 (2.95 km) | 0.23 s / 1.35 s | 0.54 s / 3.61 s | 1.36 GB |

Since then the 2D source frees each operator's tables after every pass
(`ColumnOperator::release_tables()`; section 8 of the 2D derivatives spec).
Measured back to back on the same build: peak memory 1.93 to 1.47 GB at 66
levels, at 3 % more CPU for a `linearize` and within 1 % for a VJP; 1.17 GB
at 27 levels.

The 1D radiance runs of the accuracy table (48 lines of sight) take 70 ms at
66 levels, 24 ms at 27 and 21 ms at 23. Single scatter and the integration
along the lines of sight do not depend on the levels, so the source's own
time falls faster than these totals.
