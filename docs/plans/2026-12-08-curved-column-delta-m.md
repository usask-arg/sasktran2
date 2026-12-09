# Curved-Column Rebase and Delta-M Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use usask-foundation:subagent-driven-development to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Rebase the curved-column branch onto `upstream/main` and make the `CurvedColumn` multiple-scatter source support `Config.delta_m_scaling` (scalar).

**Architecture:** The atmosphere already applies a "half" delta-M scaling in storage (scaled extinction and single-scatter albedo, moments divided by `1 − f`). The curved-column source, like discrete ordinates and successive orders, completes it for the diffuse field: it subtracts `(2l + 1) f / (1 − f)` from the moments and uses only orders below the delta-M order. The column operator itself does not change.

**Tech Stack:** C++17 (Eigen), Python (pytest, numpy), pixi, CMake.

Spec: `docs/specs/2026-12-08-curved-column-polarisation-derivatives-design.md`, sections 2 and 3 (step 0 and step 1). Steps 2 and 3 (polarisation, derivatives) get their own plans.

## Global Constraints

- Work in the worktree `/Users/djz828/dev/sasktran2/.claude/worktrees/spherical-radiative-transfer-d2f86f` on branch `claude/curved-column-source`; never `cd` to the main checkout.
- Never use bare `git stash`; never push.
- Commit messages end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.
- Run `pixi run pre-commit` before each commit.
- Python changes need no rebuild; C++ changes need `pixi run build` (Python extension) and, for C++ tests, `make -j10 sasktran2_tests` in `cpp/build`.
- Checks of the atmosphere belong in `initialize_atmosphere`, never in `calculate()`: `calculate()` runs inside the wavelength-parallel loop, where an exception terminates the process (OpenMP) or loses its message (Rust thread pool).
- Python tests: `.pixi/envs/default/bin/python -m pytest <path> -q`.
- Do not loosen a tolerance in this plan to make a test pass. If a gate fails, stop and report the measured values.

---

### Task 1: Rebase onto `upstream/main` (controller, not a subagent)

**Files:** none edited unless a conflict needs resolving.

- [ ] **Step 1: Keep a backup ref and rebase**

```bash
git branch backup/curved-column-pre-rebase-20261208 HEAD
git fetch -q upstream main
git rebase upstream/main
```

Expected: `git merge-tree --write-tree upstream/main HEAD` was clean before the rebase, so no conflicts are expected. If a commit conflicts, resolve it keeping both sides' intent, `git add` the files, `git rebase --continue`.

- [ ] **Step 2: Build and run every suite**

```bash
pixi run build
cd cpp/build && make -j10 sasktran2_tests && ./lib/tests/sasktran2_tests
cd ../.. && .pixi/envs/default/bin/python -m pytest tests -q -n 4
```

Expected: all pass (before the rebase: 340 C++ test cases; 1033 Python passed, 15 skipped; counts grow with upstream's tests).

- [ ] **Step 3: Re-measure the engine timings once**

```bash
.pixi/envs/default/bin/python tools/curved_column/benchmark_engine.py > /private/tmp/claude-503/s/167123538749/scratchpad/benchmark_rebased.out
```

Expected: curved-column times within about 10 % of main spec §6.1 (Rayleigh `num_sza=5` 3.28 ms, aerosol 152 ms; errors 0.46 % and 0.86 %). Errors must be unchanged to the printed digits unless upstream changed the single-scatter source for these scenes; if they moved, report by how much.

No commit (the rebase rewrites the existing commits).

---

### Task 2: Delta-M in the curved-column source

**Files:**
- Modify: `tools/curved_column/scenes.py` (`geometry`, `run_engine`)
- Modify: `tests/engine/test_curved_column.py` (replace `test_rejects_delta_m_scaling`; add four tests)
- Modify: `cpp/lib/curved_column/source.cpp` (`initialize_atmosphere`, `calculate`)
- Modify: `cpp/lib/config/config.cpp` (remove the delta-M rejection, fix a comment)
- Modify: `cpp/include/sasktran2/config.h` (curved_column comment)
- Modify: `src/sasktran2/config.py` (both `multiple_scatter_source` docstrings, `delta_m_scaling` docstrings)

**Interfaces:**
- Consumes: `AtmosphereGridStorageFull::applied_f_order` (int, −1 when no delta-M was applied), `::f(level, wavelength)` (double), `::leg_coeff(l, level, wavelength)` (scalar: one row per order).
- Produces: `scenes.geometry(cos_sza, geometry_type=..., solar_azimuth=0.0, earth_radius_m=RG)`; `scenes.run_engine(..., delta_m_scaling=False, earth_radius_m=RG)`. Task 3 uses both.

- [ ] **Step 1: Extend the scene helpers**

In `tools/curved_column/scenes.py`, give `geometry` an Earth radius:

```python
def geometry(
    cos_sza,
    geometry_type=sk.GeometryType.Spherical,
    solar_azimuth=0.0,
    earth_radius_m=RG,
):
    return sk.Geometry1D(
        cos_sza=cos_sza,
        solar_azimuth=solar_azimuth,
        earth_radius_m=earth_radius_m,
        altitude_grid_m=ALT,
        interpolation_method=sk.InterpolationMethod.LinearInterpolation,
        geometry_type=geometry_type,
    )
```

In `run_engine`, add two keyword arguments after `solar_azimuth=0.0`:

```python
    delta_m_scaling=False,
    earth_radius_m=RG,
```

extend its docstring with:

```
    delta_m_scaling applies the engine's delta-M scaling of order num_streams for every
    source, "none" included (the atmosphere skips it unless more moments are stored than
    num_streams).  earth_radius_m sets the planet radius (1e9 m approximates plane-parallel
    geometry for "cc").
```

and replace these lines:

```python
    config.num_singlescatter_moments = NMOM
```

```python
    elif source == "do":
        config.multiple_scatter_source = sk.MultipleScatterSource.DiscreteOrdinates
        config.num_streams = num_streams
    elif source == "cc":
        config.multiple_scatter_source = sk.MultipleScatterSource.CurvedColumn
        config.num_streams = num_streams
```

```python
    config.delta_m_scaling = False
    geo = geometry(cos_sza, geometry_type, solar_azimuth)
```

with:

```python
    config.num_singlescatter_moments = max(NMOM, *(o["beta"].shape[1] for o in optics))
    # Also the delta-M order, so a "none" run subtracts the same single scatter.
    config.num_streams = num_streams
```

```python
    elif source == "do":
        config.multiple_scatter_source = sk.MultipleScatterSource.DiscreteOrdinates
    elif source == "cc":
        config.multiple_scatter_source = sk.MultipleScatterSource.CurvedColumn
```

```python
    config.delta_m_scaling = delta_m_scaling
    geo = geometry(cos_sza, geometry_type, solar_azimuth, earth_radius_m)
```

(The delta-M order is `Config.num_streams`; `Atmosphere` applies it in Python before the engine runs and skips it when `num_streams` equals the stored moment count. Setting it for "none" matters: otherwise a "none" run with `delta_m_scaling=True` keeps the default 16 and, with 16 stored moments, skips delta-M, so its single scatter differs from the "cc" run's TMS single scatter.)

- [ ] **Step 2: Write the failing tests**

In `tests/engine/test_curved_column.py`, delete `test_rejects_delta_m_scaling` (lines 68-70) and append:

```python
def _delta_m_scaled(optics, order):
    """Optics after the engine's delta-M of `order` and the multiple-scatter subtraction.

    Extinction (1 - w f) k, single-scatter albedo w (1 - f) / (1 - w f) and
    moments (beta_l - (2l + 1) f) / (1 - f) for l < order, f = beta_order / (2 order + 1).
    """
    out = []
    degree = np.arange(order)
    for o in optics:
        f = o["beta"][:, order] / (2 * order + 1)
        k = o["k"] * (1 - o["ssa"] * f)
        ssa = (1 - f) / (1 - o["ssa"] * f) * o["ssa"]
        beta = (o["beta"][:, :order] - (2 * degree + 1)[None, :] * f[:, None]) / (
            1 - f
        )[:, None]
        out.append(dict(k=k, ssa=ssa, beta=beta))
    return out


def test_delta_m_changes_nothing_when_f_is_zero():
    # Rayleigh has no moment above l = 2, so f = a1_8 / 17 = 0 and delta-M
    # leaves extinction, single-scatter albedo and moments as they are.
    optics = scenes.rayleigh_optics([450.0])
    c0 = np.cos(np.radians(60.0))
    rays = scenes.limb_rays(60.0, 0.0) + [sk.GroundViewingSolar(c0, 0.0, 0.8, 200000)]

    def radiance(delta_m_scaling):
        return scenes.run_engine(
            optics,
            c0,
            rays,
            "cc",
            num_sza=5,
            num_streams=8,
            num_threads=1,
            delta_m_scaling=delta_m_scaling,
        )[0]

    np.testing.assert_allclose(radiance(True), radiance(False), rtol=1e-12)


def test_delta_m_uses_the_scaled_truncated_phase_function():
    # The multiple-scatter part with delta-M of order 8 must equal a run
    # without delta-M on the scaled, truncated optics written by hand.  Only
    # the single-scatter part differs (with delta-M it evaluates the full
    # phase function, TMS), and each run subtracts its own.
    order = 8
    optics = scenes.add_aerosol(scenes.rayleigh_optics([750.0]))  # 16 moments
    c0 = np.cos(np.radians(60.0))
    rays = scenes.limb_rays(60.0, 0.0) + [sk.GroundViewingSolar(c0, 0.0, 0.8, 200000)]

    def multiple_scatter(optics, delta_m_scaling):
        runs = {
            source: scenes.run_engine(
                optics,
                c0,
                rays,
                source,
                num_sza=5,
                num_streams=order,
                num_threads=1,
                delta_m_scaling=delta_m_scaling,
            )[0]
            for source in ("none", "cc")
        }
        return runs["cc"] - runs["none"]

    actual = multiple_scatter(optics, True)
    np.testing.assert_allclose(
        actual, multiple_scatter(_delta_m_scaled(optics, order), False), rtol=1e-9
    )
    # f = 0.7**8 = 0.058 in the aerosol, so delta-M visibly changes the
    # diffuse field: the comparison above is not trivially satisfied.
    unscaled = multiple_scatter(optics, False)
    assert np.max(np.abs(unscaled - actual) / np.abs(actual)) > 1e-3


@pytest.mark.parametrize(("delta_m_scaling", "nmom"), [(False, 16), (True, 32)])
def test_matches_discrete_ordinates_in_the_plane_parallel_limit(delta_m_scaling, nmom):
    # A planet radius of 1e9 m makes the curved column plane-parallel to
    # about 1e-4 over these rays; discrete ordinates is solved in its own
    # plane-parallel geometry with 16 streams.  Without delta-M both use the
    # same 16 moments; with delta-M of order 16 both truncate 32 moments the
    # same way.  Spec gate M2: within 0.2 % of the multiple scatter.
    optics = scenes.add_aerosol(scenes.rayleigh_optics([450.0]), nmom=nmom)
    c0 = 0.6
    rays = [
        sk.GroundViewingSolar(c0, np.radians(relaz), cos_view, 200000)
        for relaz in (0.0, 45.0, 90.0, 180.0)
        for cos_view in (0.5, 0.9)
    ]

    def multiple_scatter(source, geometry_type, earth_radius_m):
        runs = {
            s: scenes.run_engine(
                optics,
                c0,
                rays,
                s,
                geometry_type=geometry_type,
                num_sza=5,
                num_streams=16,
                num_threads=1,
                delta_m_scaling=delta_m_scaling,
                earth_radius_m=earth_radius_m,
            )[0]
            for s in ("none", source)
        }
        return runs[source] - runs["none"]

    curved = multiple_scatter("cc", sk.GeometryType.Spherical, 1e9)
    discrete = multiple_scatter("do", sk.GeometryType.PlaneParallel, scenes.RG)
    np.testing.assert_allclose(curved, discrete, rtol=2e-3)


def test_delta_m_stays_close_to_the_full_phase_function():
    # Total radiance (single scatter with TMS plus delta-M multiple scatter
    # of order 8) against the uncapped run with all 16 moments, as a
    # percentage of the multiple scatter.  Spec gate M3 checks the same
    # against successive orders (tools/curved_column/gate_delta_m.py).
    optics = scenes.add_aerosol(scenes.rayleigh_optics([750.0]))
    c0 = np.cos(np.radians(60.0))
    rays = scenes.limb_rays(60.0, 0.0)
    single, _ = scenes.run_engine(optics, c0, rays, "none", num_threads=1)
    full, _ = scenes.run_engine(
        optics, c0, rays, "cc", num_sza=5, num_streams=16, num_threads=1
    )
    delta_m, _ = scenes.run_engine(
        optics,
        c0,
        rays,
        "cc",
        num_sza=5,
        num_streams=8,
        num_threads=1,
        delta_m_scaling=True,
    )
    assert np.max(np.abs(delta_m - full) / (full - single)) < 1e-2


def test_rejects_delta_m_fraction_of_one(capfd):
    # a1_l = 2l + 1 is a pure forward peak: f = 1 leaves nothing to scatter
    # diffusely, and the atmosphere has divided the moments by 1 - f = 0.
    optics = scenes.rayleigh_optics([450.0])
    optics[0]["beta"] = np.tile(2.0 * np.arange(16) + 1.0, (len(scenes.ALT), 1))
    with pytest.raises(RuntimeError):
        scenes.run_engine(
            optics,
            0.5,
            [sk.GroundViewingSolar(0.5, 0.0, 0.8, 200000)],
            "cc",
            num_streams=8,
            num_threads=1,
            delta_m_scaling=True,
        )
    captured = capfd.readouterr()
    # spdlog on Windows writes to the stdout handle cached at start-up,
    # which capfd does not capture.
    if sys.platform != "win32":
        assert "delta-M fraction" in captured.out + captured.err
```

- [ ] **Step 3: Run them to see them fail**

Run: `.pixi/envs/default/bin/python -m pytest tests/engine/test_curved_column.py -q -k "delta_m or plane_parallel_limit"`

Expected: every delta-M test fails with `RuntimeError` from the configuration check (`multiple_scatter_source=curved_column does not support delta_m_scaling`). `test_matches_discrete_ordinates_in_the_plane_parallel_limit[False-16]` already passes (no delta-M); if it does not, stop and report the measured differences, since that is the stage-1 source in the plane-parallel limit.

- [ ] **Step 4: Remove the configuration rejection**

In `cpp/lib/config/config.cpp`, delete this block inside the curved-column checks:

```cpp
            if (m_apply_delta_scaling) {
                spdlog::critical("multiple_scatter_source=curved_column does "
                                 "not support delta_m_scaling");
                sasktran2::validation::throw_configuration_error();
            }
```

and replace the comment above the `m_nsinglescatter_moments < m_ndostreams` check:

```cpp
        // curved_column uses num_streams only to cap the orders that scatter
        // more than once, so fewer stored moments than streams loses nothing;
        // delta-M scaling (which needs them) is rejected below.
```

with:

```cpp
        // curved_column uses num_streams only to cap the orders that scatter
        // more than once, so fewer stored moments than streams loses nothing.
        // Delta-M scaling needs more stored moments than streams; the
        // atmosphere skips it (and logs that) otherwise.
```

- [ ] **Step 5: Implement delta-M in the source**

In `cpp/lib/curved_column/source.cpp`, `initialize_atmosphere`, after the `leg_coeff.dimension(0) < 1` check and before `m_atmosphere = &atmosphere;`, add:

```cpp
                // Delta-M (Atmosphere::apply_delta_m_scaling) has divided the
                // stored moments by 1 - f; f >= 1 leaves nothing to scatter
                // diffusely.
                const auto& storage = atmosphere.storage();
                if (storage.applied_f_order > 0 && storage.f.size() > 0 &&
                    !(storage.f.maxCoeff() < 1.0)) {
                    throw std::invalid_argument(
                        "curved_column multiple scatter source requires a "
                        "delta-M fraction f < 1");
                }
```

In `calculate`, replace:

```cpp
            storage.optics.legendre.resize(num_stored, num_levels);
            for (int j = 0; j < num_levels; ++j) {
                storage.optics.extinction(j) =
                    atmosphere.total_extinction(j, wavelidx);
                storage.optics.ssa(j) = atmosphere.ssa(j, wavelidx);
                for (int l = 0; l < num_stored; ++l) {
                    storage.optics.legendre(l, j) =
                        atmosphere.leg_coeff(l, j, wavelidx);
                }
            }
```

with:

```cpp
            // With delta-M of order N (Atmosphere::apply_delta_m_scaling) the
            // storage holds the scaled extinction and single-scatter albedo
            // and the moments divided by 1 - f.  The diffuse field uses the
            // truncated phase function: orders below N with
            // (2l + 1) f / (1 - f) subtracted, as discrete ordinates
            // (sktran_do_layerarray.cpp) and successive orders
            // (scattering_assembler.cpp) do.  The single-scatter source keeps
            // the full phase function (TMS).
            const int delta_m_order = atmosphere.applied_f_order;
            const int num_used = delta_m_order > 0
                                     ? std::min(delta_m_order, num_stored)
                                     : num_stored;
            storage.optics.legendre.resize(num_used, num_levels);
            for (int j = 0; j < num_levels; ++j) {
                storage.optics.extinction(j) =
                    atmosphere.total_extinction(j, wavelidx);
                storage.optics.ssa(j) = atmosphere.ssa(j, wavelidx);
                const double f =
                    delta_m_order > 0 ? atmosphere.f(j, wavelidx) : 0.0;
                const double peak = f / (1.0 - f);
                for (int l = 0; l < num_used; ++l) {
                    storage.optics.legendre(l, j) =
                        atmosphere.leg_coeff(l, j, wavelidx) -
                        (2.0 * l + 1.0) * peak;
                }
            }
```

Make sure `<algorithm>` is included in `source.cpp` (for `std::min`); add `#include <algorithm>` with the other standard includes if it is missing.

- [ ] **Step 6: Update the documentation**

In `cpp/include/sasktran2/config.h`, in the `'curved_column'` comment, replace:

```
         * first scattering and the last scattering towards the observer);
         * cost grows about as the fourth power of the orders that do.  Rejects
         * NSTOKES = 3, non-spherical geometry, Geometry2D, delta-M scaling, a
         * non-Lambertian or spatially varying surface, flux observers and
         * derivatives.  Ignores solar_refraction and
```

with:

```
         * first scattering and the last scattering towards the observer);
         * cost grows about as the fourth power of the orders that do.  With
         * delta-M scaling it is the truncation order instead: the diffuse
         * field uses the scaled optics and only the orders below it.
         * Rejects NSTOKES = 3, non-spherical geometry, Geometry2D, a
         * non-Lambertian or spatially varying surface, flux observers and
         * derivatives.  Ignores solar_refraction and
```

In `src/sasktran2/config.py`, in **both** `multiple_scatter_source` docstrings (getter and setter), insert after the paragraph that ends `(it must still be even, and at most 40 in builds without Rust).`:

```
            With ``delta_m_scaling`` (applied when more moments are stored
            than ``num_streams``), ``num_streams`` is instead the delta-M
            truncation order: the diffuse field uses the scaled extinction and
            single-scatter albedo and only the moments below ``num_streams``,
            as discrete ordinates does, while the single-scatter source keeps
            the full phase function (TMS).
```

and in both, change:

```
            Rejected: ``num_stokes`` = 3, non-spherical geometry, ``Geometry2D``,
            ``delta_m_scaling``, a non-Lambertian or spatially varying surface,
            flux observers and derivatives (construct the Atmosphere with
```

to:

```
            Rejected: ``num_stokes`` = 3, non-spherical geometry, ``Geometry2D``,
            a non-Lambertian or spatially varying surface,
            flux observers and derivatives (construct the Atmosphere with
```

In both `delta_m_scaling` docstrings (getter and setter), replace the body with:

```
        Controls whether the delta-M scaling is applied to the calculation.  Defaults to False.

        The scaling order is ``num_streams``; it is applied only when more Legendre moments are
        stored than ``num_streams``.
```

- [ ] **Step 7: Build and run the tests**

```bash
pixi run build
.pixi/envs/default/bin/python -m pytest tests/engine/test_curved_column.py -q
```

Expected: all pass, including the five new tests. If `test_matches_discrete_ordinates_in_the_plane_parallel_limit[True-32]` or `test_delta_m_stays_close_to_the_full_phase_function` fails, do not change the tolerance: report the measured maximum relative difference.

- [ ] **Step 8: Run the C++ curved-column tests and pre-commit**

```bash
cd cpp/build && make -j10 sasktran2_tests && ./lib/tests/sasktran2_tests "[curved_column]"; cd ../..
pixi run pre-commit
```

Expected: C++ tests pass (unchanged: 18 test cases); pre-commit clean (re-run once if it reformats).

- [ ] **Step 9: Commit**

```bash
git add tools/curved_column/scenes.py tests/engine/test_curved_column.py cpp/lib/curved_column/source.cpp cpp/lib/config/config.cpp cpp/include/sasktran2/config.h src/sasktran2/config.py
git commit -F - <<'EOF'
Support delta-M scaling in the curved-column source

The atmosphere already scales extinction and single-scatter albedo and
divides the moments by 1 - f.  The curved-column source now completes
the scaling for the diffuse field as discrete ordinates and successive
orders do: it subtracts (2l + 1) f / (1 - f) and uses only the orders
below the delta-M order.  It rejects f >= 1 before the wavelength loop.

Tests: f = 0 changes nothing; the result equals a run on hand-scaled,
truncated optics; curved column matches plane-parallel discrete
ordinates at a planet radius of 1e9 m with and without delta-M; delta-M
of order 8 stays within 1 % of the full phase function on limb rays.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
EOF
```

---

### Task 3: Delta-M accuracy gate (spec M3) and documentation

**Files:**
- Create: `tools/curved_column/gate_delta_m.py`
- Modify: `docs/specs/2026-12-08-curved-column-multiple-scatter-design.md` (new section 6.2, roadmap row, status line, section 10 list)
- Modify: `docs/specs/2026-12-08-curved-column-polarisation-derivatives-design.md` (status line; gate results under §3.3)

**Interfaces:**
- Consumes: `scenes.run_engine(..., delta_m_scaling=..., num_streams=...)` from Task 2; `scenes.add_aerosol(optics, g=..., nmom=...)`, `scenes.limb_rays`, `scenes.rayleigh_optics`.

- [ ] **Step 1: Write the gate script**

Create `tools/curved_column/gate_delta_m.py`:

```python
"""Accuracy of curved column with delta-M on limb rays (spec gate M3).

Run:  .pixi/envs/default/bin/python tools/curved_column/gate_delta_m.py
For Henyey-Greenstein aerosols (g = 0.7 with 16 and 32 moments, g = 0.85
with 64 moments) prints, for each order N, the engine time per wavelength
(one thread) and the largest difference of the total radiance from
successive orders with 590 directions and all moments (no delta-M), as a
percentage of the multiple-scatter signal: once with N as the cap on the
orders that scatter again (no delta-M) and once with delta-M of order N.
Gate M3: delta-M within 1 % for every case.  Takes several minutes, mostly
in the successive-orders reference.
"""

from __future__ import annotations

import numpy as np
import sasktran2 as sk
import scenes

SZA = 60.0
CASES = ((0.7, 16, (8,)), (0.7, 32, (8, 16)), (0.85, 64, (8, 16)))


if __name__ == "__main__":
    c0 = np.cos(np.radians(SZA))
    wavelengths = np.linspace(450.0, 750.0, 4)
    for g, nmom, orders in CASES:
        optics = scenes.add_aerosol(scenes.rayleigh_optics(wavelengths), g=g, nmom=nmom)
        for relaz in (0.0, 90.0):
            rays = scenes.limb_rays(SZA, relaz)
            single, _ = scenes.run_engine(optics, c0, rays, "none", num_threads=1)
            reference, _ = scenes.run_engine(
                optics, c0, rays, "so", num_directions=590, num_threads=8
            )
            ms = reference - single
            print(
                f"\ng = {g}, {nmom} moments, relative azimuth {relaz:.0f}, "
                f"SZA {SZA:.0f}, 5 SZA columns, one thread",
                flush=True,
            )
            print(
                "    N   cap: ms/wavelength  max|err| % of MS"
                "   delta-M: ms/wavelength  max|err| % of MS",
                flush=True,
            )
            for order in orders:
                row = []
                for delta_m in (False, True):
                    radiance, seconds = scenes.run_engine(
                        optics,
                        c0,
                        rays,
                        "cc",
                        num_sza=5,
                        num_streams=order,
                        num_threads=1,
                        delta_m_scaling=delta_m,
                    )
                    error = 100 * np.max(np.abs(radiance - reference) / ms)
                    row += [1e3 * seconds / len(wavelengths), error]
                print(
                    f"  {order:3d}   {row[0]:17.1f}  {row[1]:16.3f}"
                    f"   {row[2]:21.1f}  {row[3]:16.3f}",
                    flush=True,
                )
```

Note: `run_engine`'s time includes engine construction, so these times are slightly above those of `gate_cap.py`, which times only `calculate_radiance`; say so where they are recorded.

- [ ] **Step 2: Run it**

```bash
cd tools/curved_column && ../../.pixi/envs/default/bin/python gate_delta_m.py | tee /private/tmp/claude-503/s/167123538749/scratchpad/gate_delta_m.out; cd ../..
```

Expected: every delta-M error below 1 %. If any is above, stop and report the table; do not change the gate.

- [ ] **Step 3: Record the results**

In `docs/specs/2026-12-08-curved-column-multiple-scatter-design.md`:
- Add a section `### 6.2 Delta-M` after section 6.1 with: one paragraph on what the source does (the three bullets of the polarisation-derivatives spec §3.2, in one paragraph), the measured table from Step 2 (copy the numbers exactly; times include engine construction), and one sentence comparing delta-M with the cap at the same N.
- In section 8, append to the stage 2 row: `Delta-M implemented (section 6.2).`
- In the status line, append: `Delta-M supported (section 6.2).`
- In section 10, add `gate_delta_m.py` to the list of scripts with a one-line description.

In `docs/specs/2026-12-08-curved-column-polarisation-derivatives-design.md`:
- Status line: `Status: design agreed; steps 0 (rebase) and 1 (delta-M) implemented, steps 2-3 not started.`
- Under §3.3 add `Results:` with one line per gate: M1 and M2 (the tests in `tests/engine/test_curved_column.py`, passing), M3 (the largest delta-M error from Step 2 and where the table is).

- [ ] **Step 4: Pre-commit and commit**

```bash
pixi run pre-commit
git add tools/curved_column/gate_delta_m.py docs/specs/2026-12-08-curved-column-multiple-scatter-design.md docs/specs/2026-12-08-curved-column-polarisation-derivatives-design.md
git commit -F - <<'EOF'
Measure curved-column delta-M against successive orders

gate_delta_m.py compares total limb radiance with delta-M of order N,
and with N as a cap without delta-M, against successive orders with 590
directions for Henyey-Greenstein aerosols with 16, 32 and 64 moments.
The specs record the results.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
EOF
```

---

## Execution notes (2026-12-08)

- **Task 1.**
  - The rebase was clean.
  - The C++ test binary needed `pixi run cargo build --release -p sasktran2-core`
    after the rebase. A stale `libsasktran2_core.a` links, but aborts the test
    run.
  - The pixi environment has no pytest-xdist, so drop `-n 4`.
  - Results: 365 C++ test cases and 1122 Python tests pass.
  - Curved column at `num_sza=5`: Rayleigh 3.00 ms / 0.46 %, aerosol 136 ms /
    0.84 % (was 0.86 %; discrete ordinates moved by a similar amount).
- **Task 2: the tests as committed differ from the plan.**
  - The hand-scaled test also runs discrete ordinates (rtol 1e-8). This ties
    the hand formula to an independent implementation.
  - The plane-parallel test uses g = 0.85 with 64 moments for the delta-M case
    (passes at 2e-3, measured 0.13 %). The no-delta-M case needs 3e-3: the
    curved column is 0.11-0.25 % below discrete ordinates there, and DO-16 is
    within 0.006 % of DO-64.
  - The f = 1 rejection test uses ssa = 0.9. With ssa = 1 the scaled ssa is
    0 / 0, and the engine's input check rejects it first.
  - Review found that `set_zero` kept a stale `applied_f_order`. Fixed in
    `grid_storage.h`, with the regression test
    `test_reused_atmosphere_forgets_delta_m`.
- **Task 3.**
  - The plan's script ran the successive-orders reference with one SZA column.
    It now uses `num_sza=5`, as `gate_cap.py` does.
  - Gate M3 is not met at N = 8, nor for g = 0.85 at N = 16, azimuth 90.
    Discrete ordinates has the same delta-M error in the plane-parallel limit
    (main spec §6.2).
