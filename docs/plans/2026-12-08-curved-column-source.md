# Curved-Column Multiple-Scatter Source Implementation Plan

Historical record of the stage 1 plan as executed. Where its code differs from the code on the branch, the branch and the list of problems found while implementing stage 1 in spec section 9 are authoritative.

> **For agentic workers:** REQUIRED SUB-SKILL: Use usask-foundation:subagent-driven-development to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add a scalar multiple-scatter source, `MultipleScatterSource.CurvedColumn`, that solves the diffuse field of a 1D spherical atmosphere on tangent rays with one operator shared by every solar-zenith-angle column, and matches the verified Python reference solver.

**Architecture:** A geometry-only `RaySet` (nodes, segments, quadrature weights) is built once. Per wavelength a `ColumnOperator` sweeps the rays, assembles one dense system per azimuthal mode, factorises it, and back-substitutes once per SZA column. A `SourceTermInterface` implementation stores the resulting source coefficients and hands them to the engine's own line-of-sight integrator through `integrated_source` and `end_of_ray_source`, the same pattern the spherical discrete-ordinates source uses.

**Tech Stack:** C++17 with Eigen (kernel and engine source), Catch2 (C++ tests), Rust/PyO3 (enum mirrors only), Python with NumPy/SciPy/pytest (reference solver and engine tests).

**Read first:** `docs/specs/2026-12-08-curved-column-multiple-scatter-design.md`. It is authoritative for the theory, the conventions and the evidence. This plan is stage 1 of its roadmap (section 8).

## Global Constraints

- **Scope:** `num_stokes = 1`, `Geometry1D` with `GeometryType.Spherical`, Lambertian surface, radiance only, dense solve, independent columns with exact-angle forcing. Out of scope and not to be started: derivatives, polarisation, BRDF surfaces, the two-level iteration, the ladder correction, delta-M scaling, `Geometry2D`, a public Sphinx page.
- **The Python reference is normative.** `tools/curved_column/curved_column.py` defines the algorithm. The C++ kernel must reproduce it to 1e-8 relative on the unit case of Task 3. Do not change the discretisation (sub-step rule, quadrature weights, interpolation) to "improve" it; a different discretisation invalidates the evidence in the spec.
- **Constants:** 16 core rays, `max_step` = 2000 m, `max_dtau` = 0.2, sub-steps per segment clamped to 2..64.
- **Conventions (spec section 3.5):** `pbar(l, m, mu) = sqrt((l-m)!/(l+m)!) P_l^m(mu)` **with** the Condon–Shortley phase, so `pbar(1, 1, 0.6) = -0.565685424949238`; moments `psi_l^m = 1/2 ∫ pbar I^m dmu`; source `J = Σ_m cos(m phi) Σ_l ssa beta_l psi_l^m pbar(l, m, mu)`; `phi` is the propagation azimuth from the sunward horizontal, `phi = pi - relative azimuth`.
- **Unsupported configurations must fail loudly:** `num_stokes = 3`, non-spherical geometry, delta-M scaling on, a non-Lambertian surface, or a request for derivatives each raise an error. Never return radiance derivatives that silently omit multiple scattering.
- **Truth sources for accuracy tests:** the Python reference, plane-parallel discrete ordinates, or successive orders with at least 590 directions. Default successive orders (110 directions) is wrong by 1–3 % of the multiple-scatter signal and must not be used as truth.
- **Environment:** a fresh worktree has no `pixi.lock` and no `.pixi`. Copy `pixi.lock` from the main checkout, run `pixi install`, then `pixi run build` (first build about 10 minutes, incremental C++ rebuild about 50 seconds). Never install this worktree into another checkout's environment.
- **Commands:**
  - Rebuild the Python extension: `pixi run build`
  - Python tests: `pixi run python -m pytest <path> -q -p no:cacheprovider`
  - Run a script: `.pixi/envs/default/bin/python tools/curved_column/<script>.py`
  - Configure C++ tests once: `cd cpp && pixi run cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON`
  - The C++ test binary links `target/release/libsasktran2_core.a`; in a fresh worktree build it once with `pixi run cargo build --release -p sasktran2-core` (about 10 s)
  - Build C++ tests: `cd cpp && pixi run cmake --build build --target sasktran2_tests -j 8`
  - Run the new C++ tests: `cd cpp/build/lib/tests && ./sasktran2_tests "[curved_column]"`
- **Before every commit:** `pixi run pre-commit` must pass (it may reformat new files on the first run; re-stage and run again). When Rust changed, also `cargo clippy --all-targets --all-features`.
- **Commit messages** end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.
- **C++ in this plan was written against the headers but has not been compiled.** Treat compile errors as yours to fix without changing behaviour; the tests are the arbiter.

## File Map

| File | Status | Responsibility |
|---|---|---|
| `docs/specs/2026-12-08-curved-column-multiple-scatter-design.md` | exists, uncommitted | theory, evidence, roadmap |
| `tools/curved_column/*.py` | exist, uncommitted | reference solver, oracle, ladder prototype, gates |
| `tests/engine/test_curved_column_reference.py` | exists, uncommitted | pins the reference solver |
| `cpp/lib/curved_column/legendre.h` | create | `pbar` recurrence, Gauss–Legendre nodes on (0, 1) |
| `cpp/lib/curved_column/ray_set.h`, `ray_set.cpp` | create | geometry of the tangent-ray discretisation |
| `cpp/lib/curved_column/column_operator.h`, `column_operator.cpp` | create | per-wavelength sweep, per-mode system, solve |
| `cpp/lib/curved_column/factory.h` | create | `make_curved_column_source<NSTOKES>` declaration |
| `cpp/lib/curved_column/source.cpp` | create | `SourceTermInterface` implementation |
| `cpp/lib/tests/curved_column/test_ray_set.cpp`, `test_column_operator.cpp` | create | kernel unit tests |
| `cpp/lib/CMakeLists.txt`, `cpp/lib/tests/CMakeLists.txt` | modify | register new sources and tests |
| `cpp/include/sasktran2/config.h` | modify | enum value `curved_column = 5` |
| `cpp/lib/config/config.cpp` | modify | validation |
| `cpp/lib/engine/engine.cpp` | modify | construct the source |
| `src/sasktran2/engine.py` | modify | reject derivative requests for this source |
| `rust/sasktran2-rs/src/bindings/config.rs`, `rust/sasktran2-py-ext/src/config.rs` | modify | enum mirrors |
| `src/sasktran2/config.py` | modify | docstring of `multiple_scatter_source` |
| `tests/engine/test_curved_column.py` | create | engine tests |
| `tools/curved_column/benchmark_engine.py` | create | timing report |

---

### Task 1: Baseline — build, verify and commit the reference

**Files:**
- Commit (already present): `docs/specs/2026-12-08-curved-column-multiple-scatter-design.md`, `docs/plans/2026-12-08-curved-column-source.md`, `tools/curved_column/*.py`, `tests/engine/test_curved_column_reference.py`

**Interfaces:**
- Consumes: nothing.
- Produces (used by Tasks 3 and 6), all in `tools/curved_column/`:
  - `curved_column.Column(radius_ground, altitudes, extinction, ssa, legendre, albedo)` with `legendre` shaped `[N, L]`
  - `curved_column.CurvedColumnSolver(col, n_core=16, max_step=2000.0)` with `.solve(cos_sza, transmission=None) -> ColumnSolution` (`.psi[m]` shaped `[N, L-m]`, `.ground_radiance`, `.ground_radiance_diffuse`, `.source_coefficients(col, m)`) and attribute `.rays`
  - `scenes.rayleigh_optics(wavelengths_nm) -> list[dict(k, ssa, beta)]`, `scenes.add_aerosol(optics)`, `scenes.column(optics_w)`, `scenes.limb_rays(sza_deg, relaz_deg)`, `scenes.limb_geometry(sza_deg, relaz_deg, tangent_alt)`, `scenes.los_ms_radiance(col, solutions, cos_grid, z, cos_loc, mu, phi, ds)`, `scenes.sza_grid_for(geometries, num_columns)`, `scenes.run_engine(optics, cos_sza, rays, source, num_sza=1, num_directions=None, num_threads=8) -> (radiance[wavel, ray], seconds)` where `source` is `"none"`, `"do"`, `"so"` or `"cc"`; constants `scenes.ALT`, `scenes.RG`, `scenes.ALBEDO`, `scenes.TAN`, `scenes.NMOM`

- [ ] **Step 1: Build the worktree**

```bash
# pixi.lock is not tracked; take it from the main checkout (first worktree listed)
test -f pixi.lock || cp "$(git worktree list --porcelain | head -1 | cut -d' ' -f2-)/pixi.lock" .
pixi install
pixi run build
```

Expected: the build ends with `Successfully installed sasktran2-…`.

- [ ] **Step 2: Run the reference tests**

Run: `pixi run python -m pytest tests/engine/test_curved_column_reference.py -q -p no:cacheprovider`
Expected: `4 passed`.

- [ ] **Step 3: Run the fast gates and compare with the spec**

```bash
.pixi/envs/default/bin/python tools/curved_column/gate_oracle.py
.pixi/envs/default/bin/python tools/curved_column/gate_plane_parallel.py rayleigh
.pixi/envs/default/bin/python tools/curved_column/gate_plane_parallel.py aerosol
```

Expected: every `MS source max error` below 0.07 %; every entry of the `phi = pi - relaz` column within ±0.1 %; every entry of the `phi = relaz` column larger than 5 % in magnitude. If the plane-parallel gate differs, stop: the engine build disagrees with the one the evidence was produced on, and that must be understood before anything is built on top.

- [ ] **Step 4: Run one limb gate**

Run: `.pixi/envs/default/bin/python tools/curved_column/gate_limb.py rayleigh 60 0 590 5` (about 2 minutes)
Expected, row `independent columns, exact-angle forcing`: about `-0.06 -0.06 -0.02 0.22 0.47` at 450 nm and `0.03 0.06 0.06 0.03 -0.02` at 750 nm (spec section 5.2). Agreement to ±0.05 is a pass.

- [ ] **Step 5: Commit**

Skip the `git add` and `git commit` if `git status --short` shows these files are already committed.

```bash
pixi run pre-commit
git add docs/specs/2026-12-08-curved-column-multiple-scatter-design.md docs/plans/2026-12-08-curved-column-source.md tools/curved_column tests/engine/test_curved_column_reference.py
git commit -m "Add curved-column theory, reference solver and gates

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 2: C++ ray geometry (`RaySet`)

**Files:**
- Create: `cpp/lib/curved_column/legendre.h`, `cpp/lib/curved_column/ray_set.h`, `cpp/lib/curved_column/ray_set.cpp`
- Create: `cpp/lib/tests/curved_column/test_ray_set.cpp`
- Modify: `cpp/lib/CMakeLists.txt` (source list, next to the `successive_orders/*.cpp` entries), `cpp/lib/tests/CMakeLists.txt` (test list, next to the `successive_orders/test_*.cpp` entries)

**Interfaces:**
- Consumes: nothing from earlier tasks. The algorithm is `build_rays` in `tools/curved_column/curved_column.py`, without the optical parts.
- Produces:
  - `void sasktran2::curved_column::pbar(int num_legendre, int m, double mu, Eigen::Ref<Eigen::VectorXd> out)` — `out(l - m)` for `l = m .. num_legendre-1`
  - `void sasktran2::curved_column::gauss_legendre_unit(int n, Eigen::VectorXd& nodes, Eigen::VectorXd& weights)` — ascending nodes on (0, 1)
  - `class sasktran2::curved_column::RaySet` with constructor `RaySet(double radius_ground, const Eigen::VectorXd& altitudes, int num_core)` and the accessors in Step 3

- [ ] **Step 1: Write the failing test**

`cpp/lib/tests/curved_column/test_ray_set.cpp`:

```cpp
#include "../../curved_column/legendre.h"
#include "../../curved_column/ray_set.h"

#include <sasktran2/test_helper.h>

#include <cmath>
#include <vector>

using sasktran2::curved_column::RaySet;

namespace {
    Eigen::VectorXd small_altitudes() {
        Eigen::VectorXd altitudes(5);
        altitudes << 0.0, 10e3, 20e3, 30e3, 40e3;
        return altitudes;
    }
} // namespace

TEST_CASE("curved column pbar matches the reference convention",
          "[curved_column]") {
    Eigen::VectorXd values(3);
    sasktran2::curved_column::pbar(3, 0, 0.6, values);
    REQUIRE(std::abs(values(0) - 1.0) < 1e-14);
    REQUIRE(std::abs(values(1) - 0.6) < 1e-14);
    REQUIRE(std::abs(values(2) - 0.5 * (3.0 * 0.36 - 1.0)) < 1e-14);

    // Condon-Shortley phase included: pbar(1, 1, mu) = -sqrt((1 - mu^2) / 2)
    Eigen::VectorXd first(2);
    sasktran2::curved_column::pbar(3, 1, 0.6, first);
    REQUIRE(std::abs(first(0) + 0.565685424949238) < 1e-14);
    // pbar(2, 1, mu) = -sqrt(3 / 2) mu sqrt(1 - mu^2)
    REQUIRE(std::abs(first(1) + std::sqrt(1.5) * 0.6 * 0.8) < 1e-14);
}

TEST_CASE("curved column Gauss-Legendre nodes on the unit interval",
          "[curved_column]") {
    Eigen::VectorXd nodes, weights;
    sasktran2::curved_column::gauss_legendre_unit(4, nodes, weights);
    const std::vector<double> expected_nodes = {
        0.0694318442029737, 0.3300094782075719, 0.6699905217924281,
        0.9305681557970263};
    const std::vector<double> expected_weights = {
        0.1739274225687269, 0.3260725774312731, 0.3260725774312731,
        0.1739274225687269};
    for (int i = 0; i < 4; ++i) {
        REQUIRE(std::abs(nodes(i) - expected_nodes[i]) < 1e-14);
        REQUIRE(std::abs(weights(i) - expected_weights[i]) < 1e-14);
    }
}

TEST_CASE("curved column ray set matches the reference layout",
          "[curved_column]") {
    const RaySet rays(6372000.0, small_altitudes(), 4);

    // N^2 tangent nodes + 2 N n_core core nodes; one segment per layer crossing
    REQUIRE(rays.num_levels() == 5);
    REQUIRE(rays.num_nodes() == 65);
    REQUIRE(rays.num_segments() == 52);

    // numbers from tools/curved_column/make_cpp_reference.py
    const std::vector<double> sum_w = {
        1.999999999999997e+00, 2.019636874058763e+00, 2.009758701961861e+00,
        2.004096431682917e+00, 2.000864905737992e+00};
    const std::vector<double> sum_w_mu2 = {
        6.666666666666665e-01, 6.667620694655919e-01, 6.667881715031487e-01,
        6.667999867697668e-01, 6.668042483125634e-01};
    for (int level = 0; level < 5; ++level) {
        double w = 0.0, w_mu2 = 0.0, w_abs_mu = 0.0;
        for (int node : rays.nodes_on_level()[level]) {
            const double mu = rays.node_mu()[node];
            w += rays.node_weight()[node];
            w_mu2 += rays.node_weight()[node] * mu * mu;
            w_abs_mu += rays.node_weight()[node] * std::abs(mu);
        }
        REQUIRE(std::abs(w - sum_w[level]) < 1e-12);
        REQUIRE(std::abs(w_mu2 - sum_w_mu2[level]) < 1e-12);
        REQUIRE(std::abs(w_abs_mu - 1.0) < 1e-12);
    }
}

TEST_CASE("curved column segments join adjacent levels in sweep order",
          "[curved_column]") {
    const RaySet rays(6372000.0, small_altitudes(), 4);
    std::vector<char> reached(rays.num_nodes(), 0);
    for (int s = 0; s < rays.num_segments(); ++s) {
        const int a = rays.seg_from()[s];
        const int b = rays.seg_to()[s];
        const int level_a = rays.node_level()[a];
        const int level_b = rays.node_level()[b];
        REQUIRE(std::abs(level_a - level_b) == 1);
        REQUIRE(rays.seg_layer()[s] == std::min(level_a, level_b));
        REQUIRE(rays.seg_t_to()[s] > rays.seg_t_from()[s]);
        REQUIRE(!reached[b]);
        reached[b] = 1;
    }
    // ground-in and ground-out nodes sit on the surface with opposite cosines
    for (int c = 0; c < rays.num_core(); ++c) {
        const int in = rays.ground_in()[c];
        const int out = rays.ground_out()[c];
        REQUIRE(rays.node_level()[in] == 0);
        REQUIRE(rays.node_level()[out] == 0);
        REQUIRE(std::abs(rays.node_mu()[in] + rays.core_mu()(c)) < 1e-12);
        REQUIRE(std::abs(rays.node_mu()[out] - rays.core_mu()(c)) < 1e-12);
        REQUIRE(reached[in]);
        REQUIRE(!reached[out]);
    }
}
```

Add `curved_column/test_ray_set.cpp` to the `add_executable(sasktran2_tests …)` list in `cpp/lib/tests/CMakeLists.txt` and `curved_column/ray_set.cpp` to the library source list in `cpp/lib/CMakeLists.txt`.

- [ ] **Step 2: Run the test to verify it fails**

Run: `cd cpp && pixi run cmake --build build --target sasktran2_tests -j 8`
Expected: FAIL to compile, `curved_column/legendre.h: No such file or directory`.

- [ ] **Step 3: Write the headers**

`cpp/lib/curved_column/legendre.h`:

```cpp
#pragma once

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>

namespace sasktran2::curved_column {
    /** Normalised associated Legendre functions
     *  pbar(l, m, mu) = sqrt((l-m)!/(l+m)!) P_l^m(mu), l = m .. num_legendre-1,
     *  with the Condon-Shortley phase (scipy.special.lpmv convention).
     *  out(l - m) receives pbar(l, m, mu); out must hold num_legendre - m
     *  values.
     */
    inline void pbar(int num_legendre, int m, double mu,
                     Eigen::Ref<Eigen::VectorXd> out) {
        const double s = std::sqrt(std::max(0.0, 1.0 - mu * mu));
        double pmm = 1.0;
        for (int k = 1; k <= m; ++k) {
            pmm *= -std::sqrt((2.0 * k - 1.0) / (2.0 * k)) * s;
        }
        out(0) = pmm;
        if (num_legendre - m > 1) {
            out(1) = mu * std::sqrt(2.0 * m + 1.0) * pmm;
        }
        for (int l = m + 2; l < num_legendre; ++l) {
            out(l - m) =
                ((2.0 * l - 1.0) * mu * out(l - m - 1) -
                 std::sqrt(static_cast<double>((l + m - 1) * (l - m - 1))) *
                     out(l - m - 2)) /
                std::sqrt(static_cast<double>((l - m) * (l + m)));
        }
    }

    /** Gauss-Legendre nodes and weights on (0, 1), nodes ascending. */
    inline void gauss_legendre_unit(int n, Eigen::VectorXd& nodes,
                                    Eigen::VectorXd& weights) {
        const double pi = 3.14159265358979323846;
        nodes.resize(n);
        weights.resize(n);
        for (int i = 0; i < (n + 1) / 2; ++i) {
            double x = std::cos(pi * (i + 0.75) / (n + 0.5));
            double derivative = 1.0;
            for (int iteration = 0; iteration < 100; ++iteration) {
                double p_previous = 1.0;
                double p = x;
                for (int k = 2; k <= n; ++k) {
                    const double p_next =
                        ((2.0 * k - 1.0) * x * p - (k - 1.0) * p_previous) / k;
                    p_previous = p;
                    p = p_next;
                }
                derivative = n * (x * p - p_previous) / (x * x - 1.0);
                const double step = p / derivative;
                x -= step;
                if (std::abs(step) < 1e-15) {
                    break;
                }
            }
            const double weight =
                2.0 / ((1.0 - x * x) * derivative * derivative);
            nodes(n - 1 - i) = 0.5 * (1.0 + x);
            weights(n - 1 - i) = 0.5 * weight;
            nodes(i) = 0.5 * (1.0 - x);
            weights(i) = 0.5 * weight;
        }
    }
} // namespace sasktran2::curved_column
```

`cpp/lib/curved_column/ray_set.h`:

```cpp
#pragma once

#include <Eigen/Dense>

#include <vector>

namespace sasktran2::curved_column {
    /** Geometry of the tangent-ray discretisation of one spherical column.
     *
     *  Port of build_rays() in tools/curved_column/curved_column.py without
     *  the optical parts.  Two ray families:
     *   - tangent ray i has impact parameter radii(i): inbound nodes at every
     *     level above i, a tangent node (mu = 0) on level i, outbound nodes at
     *     every level above i;
     *   - core ray c reaches the surface with zenith cosine core_mu(c):
     *     inbound nodes on every level down to the surface (ground_in), then a
     *     separate surface node (ground_out, no segment into it) and outbound
     *     nodes on every level.
     *  Segments are stored in sweep order: within a ray, seg_from()[s] equals
     *  seg_to()[s-1]; a segment whose seg_from differs starts a new ray.
     *  mu is the zenith cosine of the PROPAGATION direction.
     */
    class RaySet {
      public:
        RaySet(double radius_ground, const Eigen::VectorXd& altitudes,
               int num_core);

        int num_levels() const { return static_cast<int>(m_radii.size()); }
        int num_nodes() const { return static_cast<int>(m_node_level.size()); }
        int num_segments() const { return static_cast<int>(m_seg_from.size()); }
        int num_core() const { return static_cast<int>(m_core_mu.size()); }

        double radius_ground() const { return m_radius_ground; }
        /** Level altitudes above the surface, altitudes()(0) == 0. */
        const Eigen::VectorXd& altitudes() const { return m_altitudes; }
        const Eigen::VectorXd& radii() const { return m_radii; }

        /** Gauss-Legendre nodes/weights on (0, 1): surface zenith cosines. */
        const Eigen::VectorXd& core_mu() const { return m_core_mu; }
        const Eigen::VectorXd& core_weight() const { return m_core_weight; }

        const std::vector<int>& node_level() const { return m_node_level; }
        const std::vector<double>& node_mu() const { return m_node_mu; }
        /** Weight of the node in int_{-1}^{1} dmu at its level. */
        const std::vector<double>& node_weight() const {
            return m_node_weight;
        }
        const std::vector<std::vector<int>>& nodes_on_level() const {
            return m_nodes_on_level;
        }
        const std::vector<int>& ground_in() const { return m_ground_in; }
        const std::vector<int>& ground_out() const { return m_ground_out; }

        const std::vector<int>& seg_from() const { return m_seg_from; }
        const std::vector<int>& seg_to() const { return m_seg_to; }
        /** Lower level index of the layer the segment crosses. */
        const std::vector<int>& seg_layer() const { return m_seg_layer; }
        /** Signed distance from the tangent point at the two end nodes. */
        const std::vector<double>& seg_t_from() const { return m_seg_t_from; }
        const std::vector<double>& seg_t_to() const { return m_seg_t_to; }
        /** Impact parameter squared of the ray the segment belongs to. */
        const std::vector<double>& seg_p2() const { return m_seg_p2; }

      private:
        double m_radius_ground;
        Eigen::VectorXd m_altitudes;
        Eigen::VectorXd m_radii;
        Eigen::VectorXd m_core_mu;
        Eigen::VectorXd m_core_weight;
        std::vector<int> m_node_level;
        std::vector<double> m_node_mu;
        std::vector<double> m_node_weight;
        std::vector<std::vector<int>> m_nodes_on_level;
        std::vector<int> m_ground_in;
        std::vector<int> m_ground_out;
        std::vector<int> m_seg_from;
        std::vector<int> m_seg_to;
        std::vector<int> m_seg_layer;
        std::vector<double> m_seg_t_from;
        std::vector<double> m_seg_t_to;
        std::vector<double> m_seg_p2;
    };
} // namespace sasktran2::curved_column
```

- [ ] **Step 4: Write the implementation**

`cpp/lib/curved_column/ray_set.cpp`:

```cpp
#include "ray_set.h"

#include "legendre.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace sasktran2::curved_column {
    RaySet::RaySet(double radius_ground, const Eigen::VectorXd& altitudes,
                   int num_core)
        : m_radius_ground(radius_ground), m_altitudes(altitudes) {
        const int n = static_cast<int>(altitudes.size());
        if (n < 2 || altitudes(0) != 0.0 || num_core < 1) {
            throw std::invalid_argument(
                "RaySet needs at least two levels, altitudes(0) == 0 and at "
                "least one core ray");
        }
        m_radii = altitudes.array() + radius_ground;
        gauss_legendre_unit(num_core, m_core_mu, m_core_weight);
        m_nodes_on_level.resize(n);

        std::vector<std::vector<int>> tangent_nodes(n);
        std::vector<std::vector<std::pair<int, int>>> core_nodes(n);

        auto add_node = [&](int level, double mu) {
            m_node_level.push_back(level);
            m_node_mu.push_back(mu);
            const int index = static_cast<int>(m_node_level.size()) - 1;
            m_nodes_on_level[level].push_back(index);
            return index;
        };
        auto add_segment = [&](int from, int to, double t_from, double t_to,
                               double p2) {
            m_seg_from.push_back(from);
            m_seg_to.push_back(to);
            m_seg_layer.push_back(
                std::min(m_node_level[from], m_node_level[to]));
            m_seg_t_from.push_back(t_from);
            m_seg_t_to.push_back(t_to);
            m_seg_p2.push_back(p2);
        };

        // Tangent rays: tangent point exactly on level i.
        for (int i = 0; i < n; ++i) {
            const double p2 = m_radii(i) * m_radii(i);
            auto t_of = [&](int j) {
                return std::sqrt(std::max(m_radii(j) * m_radii(j) - p2, 0.0));
            };
            int previous = -1;
            double t_previous = 0.0;
            for (int j = n - 1; j > i; --j) { // inbound
                const double t = -t_of(j);
                const int node = add_node(j, t / m_radii(j));
                tangent_nodes[j].push_back(node);
                if (previous >= 0) {
                    add_segment(previous, node, t_previous, t, p2);
                }
                previous = node;
                t_previous = t;
            }
            const int tangent = add_node(i, 0.0);
            tangent_nodes[i].push_back(tangent);
            if (previous >= 0) {
                add_segment(previous, tangent, t_previous, 0.0, p2);
            }
            previous = tangent;
            t_previous = 0.0;
            for (int j = i + 1; j < n; ++j) { // outbound
                const double t = t_of(j);
                const int node = add_node(j, t / m_radii(j));
                tangent_nodes[j].push_back(node);
                add_segment(previous, node, t_previous, t, p2);
                previous = node;
                t_previous = t;
            }
        }

        // Core rays: reach the surface, restart upward from a separate node.
        for (int c = 0; c < num_core; ++c) {
            const double p2 = radius_ground * radius_ground *
                              (1.0 - m_core_mu(c) * m_core_mu(c));
            auto t_of = [&](int j) {
                return std::sqrt(m_radii(j) * m_radii(j) - p2);
            };
            int previous = -1;
            double t_previous = 0.0;
            for (int j = n - 1; j >= 0; --j) { // inbound
                const double t = -t_of(j);
                const int node = add_node(j, t / m_radii(j));
                core_nodes[j].emplace_back(node, c);
                if (previous >= 0) {
                    add_segment(previous, node, t_previous, t, p2);
                }
                previous = node;
                t_previous = t;
            }
            m_ground_in.push_back(previous);
            previous = add_node(0, t_of(0) / m_radii(0));
            core_nodes[0].emplace_back(previous, c);
            m_ground_out.push_back(previous);
            t_previous = t_of(0);
            for (int j = 1; j < n; ++j) { // outbound
                const double t = t_of(j);
                const int node = add_node(j, t / m_radii(j));
                core_nodes[j].emplace_back(node, c);
                add_segment(previous, node, t_previous, t, p2);
                previous = node;
                t_previous = t;
            }
        }

        // Quadrature weights in mu at each level.
        m_node_weight.assign(m_node_level.size(), 0.0);
        for (int j = 0; j < n; ++j) {
            const double ratio = radius_ground / m_radii(j);
            for (const auto& [node, c] : core_nodes[j]) {
                m_node_weight[node] = m_core_weight(c) * ratio * ratio *
                                      m_core_mu(c) / std::abs(m_node_mu[node]);
            }
            std::vector<int> order = tangent_nodes[j];
            std::sort(order.begin(), order.end(), [&](int a, int b) {
                return m_node_mu[a] < m_node_mu[b];
            });
            for (size_t q = 0; q + 1 < order.size(); ++q) {
                const double half =
                    0.5 * (m_node_mu[order[q + 1]] - m_node_mu[order[q]]);
                m_node_weight[order[q]] += half;
                m_node_weight[order[q + 1]] += half;
            }
        }
    }
} // namespace sasktran2::curved_column
```

- [ ] **Step 5: Run the tests to verify they pass**

Run: `cd cpp && pixi run cmake --build build --target sasktran2_tests -j 8 && cd build/lib/tests && ./sasktran2_tests "[curved_column]"`
Expected: `All tests passed (… assertions in 4 test cases)`.

- [ ] **Step 6: Commit**

```bash
pixi run pre-commit
git add cpp/lib/curved_column/legendre.h cpp/lib/curved_column/ray_set.h cpp/lib/curved_column/ray_set.cpp cpp/lib/tests/curved_column/test_ray_set.cpp cpp/lib/CMakeLists.txt cpp/lib/tests/CMakeLists.txt
git commit -m "Add curved-column tangent-ray geometry

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 3: C++ column operator (`ColumnOperator`)

**Files:**
- Create: `cpp/lib/curved_column/column_operator.h`, `cpp/lib/curved_column/column_operator.cpp`
- Create: `cpp/lib/tests/curved_column/test_column_operator.cpp`
- Modify: `cpp/lib/CMakeLists.txt`, `cpp/lib/tests/CMakeLists.txt`

**Interfaces:**
- Consumes: `RaySet` and `pbar` from Task 2. The algorithm is `_substeps`, `node_response`, `CurvedColumnSolver.__init__`, `first_order` and `solve_forcing` in `tools/curved_column/curved_column.py`.
- Produces:
  - `struct ColumnOptics { Eigen::VectorXd extinction; Eigen::VectorXd ssa; Eigen::MatrixXd legendre; double albedo; }` with `legendre(l, level)` (note: `[L, N]`, the transpose of the Python layout, to match the engine storage)
  - `struct ColumnSolution { std::vector<Eigen::MatrixXd> psi; double ground_radiance_direct; double ground_radiance_diffuse; }` with `psi[m](level, l - m)`
  - `class ColumnOperator` with `ColumnOperator(const RaySet& rays, double max_step = 2000.0, double max_dtau = 0.2)`, `void build(const ColumnOptics&)`, `int num_legendre() const`, `void solve(double cos_sza, const Eigen::Ref<const Eigen::VectorXd>& transmission, ColumnSolution&) const`, `const std::vector<double>& segment_transmission() const`

- [ ] **Step 1: Write the failing test**

`cpp/lib/tests/curved_column/test_column_operator.cpp` (all numbers printed by `tools/curved_column/make_cpp_reference.py`):

```cpp
#include "../../curved_column/column_operator.h"
#include "../../curved_column/ray_set.h"

#include <sasktran2/test_helper.h>

#include <cmath>
#include <vector>

using sasktran2::curved_column::ColumnOperator;
using sasktran2::curved_column::ColumnOptics;
using sasktran2::curved_column::ColumnSolution;
using sasktran2::curved_column::RaySet;

namespace {
    const std::vector<double> kExtinction = {
        2.000000000000000e-05, 5.730095937203802e-06, 1.641699972477976e-06,
        4.703549171201822e-07, 1.347589399817093e-07};
    const std::vector<double> kTransmission = {
        7.426174615759608e-01, 9.195692648602145e-01, 9.776722746250853e-01,
        9.949757259457823e-01, 1.000000000000000e+00};

    Eigen::VectorXd small_altitudes() {
        Eigen::VectorXd altitudes(5);
        altitudes << 0.0, 10e3, 20e3, 30e3, 40e3;
        return altitudes;
    }

    ColumnOptics small_optics(int num_stored_moments) {
        ColumnOptics optics;
        optics.extinction =
            Eigen::Map<const Eigen::VectorXd>(kExtinction.data(), 5);
        optics.ssa.resize(5);
        optics.ssa << 0.90, 0.92, 0.94, 0.96, 0.98;
        optics.legendre.setZero(num_stored_moments, 5);
        optics.legendre.row(0).setConstant(1.0);
        optics.legendre.row(1).setConstant(0.3);
        optics.legendre.row(2).setConstant(0.5);
        optics.albedo = 0.4;
        return optics;
    }

    void require_close(const Eigen::VectorXd& actual,
                       const std::vector<double>& expected) {
        REQUIRE(actual.size() == static_cast<Eigen::Index>(expected.size()));
        for (Eigen::Index i = 0; i < actual.size(); ++i) {
            REQUIRE(std::abs(actual(i) - expected[i]) <
                    1e-8 * std::abs(expected[i]));
        }
    }
} // namespace

TEST_CASE("curved column segment transmissions match the reference",
          "[curved_column]") {
    const RaySet rays(6372000.0, small_altitudes(), 4);
    ColumnOperator op(rays);
    op.build(small_optics(3));

    const std::vector<double> first4 = {
        9.709869525665533e-01, 8.847922126857807e-01, 5.693650053089175e-01,
        4.324777320011675e-03};
    double sum = 0.0;
    for (double value : op.segment_transmission()) {
        sum += value;
    }
    for (int s = 0; s < 4; ++s) {
        REQUIRE(std::abs(op.segment_transmission()[s] - first4[s]) <
                1e-10 * first4[s]);
    }
    REQUIRE(std::abs(sum - 4.157861081483346e+01) < 1e-9);
}

TEST_CASE("curved column solution matches the reference solver",
          "[curved_column]") {
    const RaySet rays(6372000.0, small_altitudes(), 4);
    ColumnOperator op(rays);
    op.build(small_optics(3));
    REQUIRE(op.num_legendre() == 3);

    ColumnSolution solution;
    op.solve(0.6, Eigen::Map<const Eigen::VectorXd>(kTransmission.data(), 5),
             solution);

    REQUIRE(solution.psi.size() == 3);
    require_close(solution.psi[0].col(0),
                  {5.660486497882565e-02, 5.107178887366311e-02,
                   4.477123818337168e-02, 4.143119302795718e-02,
                   3.929594747944669e-02});
    require_close(solution.psi[0].col(1),
                  {9.580777526915909e-03, 1.644926728356500e-02,
                   1.887883613007746e-02, 1.958331949864875e-02,
                   1.973939889286914e-02});
    require_close(solution.psi[0].col(2),
                  {-4.501072093942063e-03, -4.649269380973230e-03,
                   -2.599185106456865e-03, -1.268339651027519e-03,
                   -3.010324132913619e-04});
    require_close(solution.psi[1].col(0),
                  {2.984517452072316e-03, 1.900668844371037e-03,
                   9.022390265973623e-04, 4.448409224650829e-04,
                   2.046217699628772e-04});
    require_close(solution.psi[1].col(1),
                  {-1.765700859579220e-03, -8.191680818109250e-04,
                   -4.045239910128982e-04, -2.720524037304539e-04,
                   -2.392614077462528e-04});
    require_close(solution.psi[2].col(0),
                  {1.281486544557373e-03, 1.891457112378439e-03,
                   1.590026836722371e-03, 1.369789519869765e-03,
                   1.205996862376940e-03});
    REQUIRE(std::abs(solution.ground_radiance_direct - 5.673179512136151e-02) <
            1e-12);
    REQUIRE(std::abs(solution.ground_radiance_diffuse -
                     1.227245667579857e-02) < 1e-10);
}

TEST_CASE("curved column ignores stored moments that are zero",
          "[curved_column]") {
    const RaySet rays(6372000.0, small_altitudes(), 4);
    ColumnOperator op(rays);
    // 16 stored orders, only the first three non-zero: must behave as 3
    op.build(small_optics(16));
    REQUIRE(op.num_legendre() == 3);

    ColumnSolution solution;
    op.solve(0.6, Eigen::Map<const Eigen::VectorXd>(kTransmission.data(), 5),
             solution);
    REQUIRE(solution.psi.size() == 3);
    require_close(solution.psi[1].col(0),
                  {2.984517452072316e-03, 1.900668844371037e-03,
                   9.022390265973623e-04, 4.448409224650829e-04,
                   2.046217699628772e-04});
}

TEST_CASE("curved column surface reflection only adds radiance",
          "[curved_column]") {
    const RaySet rays(6372000.0, small_altitudes(), 4);
    const Eigen::Map<const Eigen::VectorXd> transmission(kTransmission.data(),
                                                         5);

    ColumnOptics black = small_optics(3);
    black.albedo = 0.0;
    ColumnOperator op_black(rays);
    op_black.build(black);
    ColumnSolution dark;
    op_black.solve(0.6, transmission, dark);
    REQUIRE(dark.ground_radiance_direct == 0.0);
    REQUIRE(std::abs(dark.ground_radiance_diffuse) < 1e-15);

    ColumnOperator op_bright(rays);
    op_bright.build(small_optics(3));
    ColumnSolution bright;
    op_bright.solve(0.6, transmission, bright);
    for (Eigen::Index j = 0; j < 5; ++j) {
        REQUIRE(dark.psi[0](j, 0) > 0.0);
        REQUIRE(bright.psi[0](j, 0) > dark.psi[0](j, 0));
    }
}
```

Register `curved_column/test_column_operator.cpp` and `curved_column/column_operator.cpp` in the two CMake lists.

- [ ] **Step 2: Run the test to verify it fails**

Run: `cd cpp && pixi run cmake --build build --target sasktran2_tests -j 8`
Expected: FAIL to compile, `curved_column/column_operator.h: No such file or directory`.

- [ ] **Step 3: Write the header**

`cpp/lib/curved_column/column_operator.h`:

```cpp
#pragma once

#include "ray_set.h"

#include <Eigen/Dense>

#include <vector>

namespace sasktran2::curved_column {
    /** Optical properties of one column at one wavelength, at the levels. */
    struct ColumnOptics {
        Eigen::VectorXd extinction; /**< [N] 1/m, linear in altitude */
        Eigen::VectorXd ssa;        /**< [N] */
        Eigen::MatrixXd legendre;   /**< [L, N] beta_l, row 0 is 1 */
        double albedo = 0.0;        /**< Lambertian */
    };

    /** Diffuse field of one SZA column. */
    struct ColumnSolution {
        /** psi[m](level, l - m): moments of the diffuse radiance. */
        std::vector<Eigen::MatrixXd> psi;
        /** Surface radiance from the reflected direct beam. */
        double ground_radiance_direct = 0.0;
        /** Surface radiance from diffuse illumination. */
        double ground_radiance_diffuse = 0.0;
    };

    /** Curved-column operator of one wavelength.
     *
     *  build() sweeps the rays, assembles (I - K) for every azimuthal mode and
     *  factorises it.  solve() forms the first-order forcing of one SZA column
     *  (exact scattering angle, column solar transmission) and
     *  back-substitutes.  Nothing in build() depends on the sun.
     *
     *  Port of _substeps, node_response, CurvedColumnSolver.__init__,
     *  first_order and solve_forcing in tools/curved_column/curved_column.py.
     */
    class ColumnOperator {
      public:
        explicit ColumnOperator(const RaySet& rays, double max_step = 2000.0,
                                double max_dtau = 0.2);

        void build(const ColumnOptics& optics);

        /** Number of Legendre orders in use: one more than the highest order
         *  with a coefficient above 1e-12 at any level.  Also the number of
         *  azimuthal modes. */
        int num_legendre() const { return m_num_legendre; }

        /** transmission(j): direct-beam transmission to level j, 0 in shadow.
         */
        void solve(double cos_sza,
                   const Eigen::Ref<const Eigen::VectorXd>& transmission,
                   ColumnSolution& solution) const;

        const std::vector<double>& segment_transmission() const {
            return m_seg_trans;
        }

      private:
        void build_substeps(const ColumnOptics& optics);

        const RaySet& m_rays;
        double m_max_step;
        double m_max_dtau;
        std::vector<char> m_is_ground_out; /**< [node] */
        std::vector<int> m_ground_in_core; /**< [node] core index or -1 */

        int m_num_legendre = 0;
        double m_albedo = 0.0;
        Eigen::VectorXd m_ssa;
        Eigen::MatrixXd m_legendre; /**< [num_legendre, N] */

        std::vector<int> m_seg_ptr;      /**< [segments + 1] */
        std::vector<double> m_seg_trans; /**< [segments] */
        std::vector<double> m_sub_mu;    /**< propagation cosine per sub-step */
        std::vector<double> m_sub_lo;    /**< weight on the lower level */
        std::vector<double> m_sub_hi;    /**< weight on the upper level */

        Eigen::MatrixXd m_response; /**< [node, level] isotropic response H */
        std::vector<double> m_ground_response; /**< [node] GB */
        std::vector<Eigen::PartialPivLU<Eigen::MatrixXd>> m_lu; /**< per m */
    };
} // namespace sasktran2::curved_column
```

- [ ] **Step 4: Write the implementation**

`cpp/lib/curved_column/column_operator.cpp`:

```cpp
#include "column_operator.h"

#include "legendre.h"

#include <algorithm>
#include <cmath>

namespace sasktran2::curved_column {
    namespace {
        constexpr double kPi = 3.14159265358979323846;
        using RowMatrix = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic,
                                        Eigen::RowMajor>;
    } // namespace

    ColumnOperator::ColumnOperator(const RaySet& rays, double max_step,
                                   double max_dtau)
        : m_rays(rays), m_max_step(max_step), m_max_dtau(max_dtau) {
        m_is_ground_out.assign(rays.num_nodes(), 0);
        m_ground_in_core.assign(rays.num_nodes(), -1);
        for (int c = 0; c < rays.num_core(); ++c) {
            m_is_ground_out[rays.ground_out()[c]] = 1;
            m_ground_in_core[rays.ground_in()[c]] = c;
        }
    }

    // Port of _substeps() and add_segment(): midpoint sub-steps, extinction
    // and source coefficients linear in altitude inside the layer.
    void ColumnOperator::build_substeps(const ColumnOptics& optics) {
        const Eigen::VectorXd& altitudes = m_rays.altitudes();
        const double radius_ground = m_rays.radius_ground();
        const int num_segments = m_rays.num_segments();
        m_seg_ptr.assign(1, 0);
        m_seg_trans.resize(num_segments);
        m_sub_mu.clear();
        m_sub_lo.clear();
        m_sub_hi.clear();
        std::vector<double> dtau;
        for (int s = 0; s < num_segments; ++s) {
            const int j0 = m_rays.seg_layer()[s];
            const double t_a = m_rays.seg_t_from()[s];
            const double t_b = m_rays.seg_t_to()[s];
            const double p2 = m_rays.seg_p2()[s];
            const double z0 = altitudes(j0);
            const double dz = altitudes(j0 + 1) - z0;
            const double k0 = optics.extinction(j0);
            const double dk = optics.extinction(j0 + 1) - k0;
            auto fraction = [&](double t) {
                const double z = std::sqrt(p2 + t * t) - radius_ground;
                return std::clamp((z - z0) / dz, 0.0, 1.0);
            };
            const double length = t_b - t_a;
            const double tau_estimate =
                (k0 + dk * fraction(0.5 * (t_a + t_b))) * length;
            const int n = static_cast<int>(
                std::clamp(std::max(std::ceil(length / m_max_step),
                                    std::ceil(tau_estimate / m_max_dtau)),
                           2.0, 64.0));
            const double dt = length / n;
            const size_t start = m_sub_mu.size();
            dtau.resize(n);
            double total = 0.0;
            for (int q = 0; q < n; ++q) {
                const double t = t_a + (q + 0.5) * dt;
                const double f = fraction(t);
                dtau[q] = (k0 + dk * f) * dt;
                total += dtau[q];
                m_sub_mu.push_back(t / std::sqrt(p2 + t * t));
                m_sub_lo.push_back(1.0 - f);
                m_sub_hi.push_back(f);
            }
            double tau_after = 0.0;
            for (int q = n - 1; q >= 0; --q) {
                const double c =
                    std::exp(-tau_after) * (-std::expm1(-dtau[q]));
                m_sub_lo[start + q] *= c;
                m_sub_hi[start + q] *= c;
                tau_after += dtau[q];
            }
            m_seg_trans[s] = std::exp(-total);
            m_seg_ptr.push_back(static_cast<int>(m_sub_mu.size()));
        }
    }

    void ColumnOperator::build(const ColumnOptics& optics) {
        const int n = m_rays.num_levels();
        const int num_nodes = m_rays.num_nodes();

        int num_legendre = 1;
        for (int l = 0; l < optics.legendre.rows(); ++l) {
            if (optics.legendre.row(l).cwiseAbs().maxCoeff() > 1e-12) {
                num_legendre = l + 1;
            }
        }
        m_num_legendre = num_legendre;
        m_albedo = optics.albedo;
        m_ssa = optics.ssa;
        m_legendre = optics.legendre.topRows(num_legendre);

        build_substeps(optics);

        m_response.setZero(num_nodes, n);
        m_ground_response.assign(num_nodes, 0.0);
        m_lu.clear();
        m_lu.reserve(num_legendre);

        Eigen::VectorXd pn(num_legendre);
        Eigen::VectorXd pq(num_legendre);
        for (int m = 0; m < num_legendre; ++m) {
            const int lm = num_legendre - m;
            const int core = n * lm;
            const int size = core + (m == 0 ? 1 : 0);
            Eigen::MatrixXd kernel = Eigen::MatrixXd::Zero(size, size);

            // response(level, l - m): radiance at the current node per unit
            // source coefficient; scale = ssa * beta_l (source per unit psi)
            RowMatrix response = RowMatrix::Zero(n, lm);
            RowMatrix scale(n, lm);
            RowMatrix scaled(n, lm);
            for (int j = 0; j < n; ++j) {
                for (int li = 0; li < lm; ++li) {
                    scale(j, li) = m_ssa(j) * m_legendre(m + li, j);
                }
            }
            double ground = 0.0;

            // Adds the node's row of A G D (and A GB, and the surface flux
            // row) to the kernel.
            auto deposit = [&](int node) {
                const int level = m_rays.node_level()[node];
                const double w = m_rays.node_weight()[node];
                scaled = response.cwiseProduct(scale);
                Eigen::Map<const Eigen::RowVectorXd> flat(scaled.data(), core);
                if (w != 0.0) {
                    pbar(num_legendre, m, m_rays.node_mu()[node], pn.head(lm));
                    kernel.block(level * lm, 0, lm, core).noalias() +=
                        (0.5 * w) * pn.head(lm) * flat;
                    if (m == 0) {
                        kernel.block(level * lm, core, lm, 1) +=
                            (0.5 * w * ground) * pn.head(lm);
                    }
                }
                if (m == 0) {
                    const int c = m_ground_in_core[node];
                    if (c >= 0) {
                        kernel.block(core, 0, 1, core) +=
                            (2.0 * m_albedo * m_rays.core_weight()(c) *
                             m_rays.core_mu()(c)) *
                            flat;
                    }
                    m_response.row(node) = response.col(0).transpose();
                    m_ground_response[node] = ground;
                }
            };

            int previous = -1;
            for (int s = 0; s < m_rays.num_segments(); ++s) {
                const int a = m_rays.seg_from()[s];
                const int b = m_rays.seg_to()[s];
                const int j0 = m_rays.seg_layer()[s];
                if (a != previous) { // a new ray starts at node a
                    response.setZero();
                    ground = m_is_ground_out[a] ? 1.0 : 0.0;
                    deposit(a);
                }
                response *= m_seg_trans[s];
                ground *= m_seg_trans[s];
                for (int q = m_seg_ptr[s]; q < m_seg_ptr[s + 1]; ++q) {
                    pbar(num_legendre, m, m_sub_mu[q], pq.head(lm));
                    response.row(j0) += m_sub_lo[q] * pq.head(lm).transpose();
                    response.row(j0 + 1) +=
                        m_sub_hi[q] * pq.head(lm).transpose();
                }
                deposit(b);
                previous = b;
            }

            kernel = Eigen::MatrixXd::Identity(size, size) - kernel;
            m_lu.emplace_back(kernel);
        }
    }

    void ColumnOperator::solve(
        double cos_sza, const Eigen::Ref<const Eigen::VectorXd>& transmission,
        ColumnSolution& solution) const {
        const int n = m_rays.num_levels();
        const int num_nodes = m_rays.num_nodes();
        const int num_legendre = m_num_legendre;
        const double direct =
            m_albedo / kPi * std::max(cos_sza, 0.0) * transmission(0);

        // forcing(node, l) = H (ssa * beta_l * T): path integral of the
        // singly scattered source for Legendre order l
        Eigen::MatrixXd weights(n, num_legendre);
        for (int l = 0; l < num_legendre; ++l) {
            weights.col(l) =
                (m_ssa.array() * m_legendre.row(l).transpose().array() *
                 transmission.array())
                    .matrix();
        }
        const Eigen::MatrixXd forcing = m_response * weights;

        solution.psi.resize(num_legendre);
        solution.ground_radiance_direct = direct;
        solution.ground_radiance_diffuse = 0.0;

        Eigen::VectorXd ps(num_legendre);
        Eigen::VectorXd pn(num_legendre);
        for (int m = 0; m < num_legendre; ++m) {
            const int lm = num_legendre - m;
            const int core = n * lm;
            Eigen::VectorXd rhs = Eigen::VectorXd::Zero(core + (m == 0 ? 1 : 0));
            pbar(num_legendre, m, cos_sza, ps.head(lm));
            const double norm = (m == 0 ? 1.0 : 2.0) / (4.0 * kPi);
            for (int node = 0; node < num_nodes; ++node) {
                const double w = m_rays.node_weight()[node];
                const int c = (m == 0) ? m_ground_in_core[node] : -1;
                if (w == 0.0 && c < 0) {
                    continue;
                }
                pbar(num_legendre, m, m_rays.node_mu()[node], pn.head(lm));
                double radiance = 0.0;
                for (int li = 0; li < lm; ++li) {
                    const double sign = ((m + li) % 2 == 0) ? 1.0 : -1.0;
                    radiance += sign * pn(li) * ps(li) * forcing(node, m + li);
                }
                radiance *= norm;
                if (m == 0) {
                    radiance += m_ground_response[node] * direct;
                }
                if (w != 0.0) {
                    rhs.segment(m_rays.node_level()[node] * lm, lm) +=
                        (0.5 * w * radiance) * pn.head(lm);
                }
                if (c >= 0) {
                    rhs(core) += 2.0 * m_albedo * m_rays.core_weight()(c) *
                                 m_rays.core_mu()(c) * radiance;
                }
            }
            const Eigen::VectorXd u = m_lu[m].solve(rhs);
            solution.psi[m] = Eigen::Map<const RowMatrix>(u.data(), n, lm);
            if (m == 0) {
                solution.ground_radiance_diffuse = u(core);
            }
        }
    }
} // namespace sasktran2::curved_column
```

- [ ] **Step 5: Run the tests to verify they pass**

Run: `cd cpp && pixi run cmake --build build --target sasktran2_tests -j 8 && cd build/lib/tests && ./sasktran2_tests "[curved_column]"`
Expected: `All tests passed (… assertions in 8 test cases)`.

If the solution test fails while the segment-transmission test passes, compare intermediate quantities against the reference rather than guessing: in Python, `solver._response[0][0][:, :, 0]` is `m_response`, `solver._response[0][1]` is `m_ground_response`, and `np.linalg.inv(solver._lu[m])` is the matrix handed to `m_lu[m]`.

- [ ] **Step 6: Commit**

```bash
pixi run pre-commit
git add cpp/lib/curved_column/column_operator.h cpp/lib/curved_column/column_operator.cpp cpp/lib/tests/curved_column/test_column_operator.cpp cpp/lib/CMakeLists.txt cpp/lib/tests/CMakeLists.txt
git commit -m "Add curved-column per-wavelength operator and solve

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 4: Configuration enum `CurvedColumn`

**Files:**
- Modify: `cpp/include/sasktran2/config.h:67-73` (enum and the doc comment above it)
- Modify: `cpp/lib/config/config.cpp` (`validate_config`, near line 120, and `validate_config_geometry`, near line 155)
- Modify: `rust/sasktran2-rs/src/bindings/config.rs:7-13`
- Modify: `rust/sasktran2-py-ext/src/config.rs:7-13` and the two `match` blocks at `114-152`
- Modify: `src/sasktran2/config.py:260-290` (docstring of `multiple_scatter_source`)
- Test: `tests/engine/test_curved_column.py`

**Interfaces:**
- Consumes: nothing.
- Produces: `sasktran2::Config::MultipleScatterSource::curved_column` (value 5), Rust `MultipleScatterSource::CurvedColumn = 5` in both crates, Python `sk.MultipleScatterSource.CurvedColumn`.

- [ ] **Step 1: Write the failing test**

Create `tests/engine/test_curved_column.py`:

```python
"""Engine tests for MultipleScatterSource.CurvedColumn."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest
import sasktran2 as sk

sys.path.insert(
    0, str(Path(__file__).resolve().parents[2] / "tools" / "curved_column")
)

import scenes


def _config(num_stokes=1, delta_m_scaling=False):
    config = sk.Config()
    config.num_stokes = num_stokes
    config.num_threads = 1
    config.single_scatter_source = sk.SingleScatterSource.Exact
    config.multiple_scatter_source = sk.MultipleScatterSource.CurvedColumn
    config.delta_m_scaling = delta_m_scaling
    return config


def _radiance(config, geometry_type=sk.GeometryType.Spherical, derivatives=False):
    geometry = scenes.geometry(0.5, geometry_type)
    viewing = sk.ViewingGeometry()
    # A ground-viewing ray is valid in every geometry type.  A limb ray is
    # rejected in plane-parallel geometry whatever the source, which would
    # let test_rejects_plane_parallel_geometry pass for the wrong reason.
    viewing.add_ray(sk.GroundViewingSolar(0.5, 0.0, 0.8, 200000))
    atmosphere = sk.Atmosphere(
        geometry, config, numwavel=1, calculate_derivatives=derivatives
    )
    optics = scenes.rayleigh_optics([450.0])[0]
    atmosphere.storage.total_extinction[:, 0] = optics["k"]
    atmosphere.storage.ssa[:, 0] = optics["ssa"]
    atmosphere.leg_coeff.a1[:3, :, 0] = optics["beta"].T
    atmosphere.surface.albedo[:] = scenes.ALBEDO
    return sk.Engine(config, geometry, viewing).calculate_radiance(atmosphere)


def test_enum_round_trips_through_config():
    config = sk.Config()
    config.multiple_scatter_source = sk.MultipleScatterSource.CurvedColumn
    assert config.multiple_scatter_source == sk.MultipleScatterSource.CurvedColumn


# Configuration validation logs the reason and raises RuntimeError without
# the reason in the message.  With DiscreteOrdinates in place of CurvedColumn
# all three calls below return a radiance, so the error can only come from
# the validation added in this task.
def test_rejects_vector_calculation():
    with pytest.raises(RuntimeError):
        _radiance(_config(num_stokes=3))


def test_rejects_delta_m_scaling():
    with pytest.raises(RuntimeError):
        _radiance(_config(delta_m_scaling=True))


def test_rejects_plane_parallel_geometry():
    with pytest.raises(RuntimeError):
        _radiance(_config(), geometry_type=sk.GeometryType.PlaneParallel)
```

- [ ] **Step 2: Run the test to verify it fails**

Run: `pixi run python -m pytest tests/engine/test_curved_column.py -q -p no:cacheprovider`
Expected: 4 failures with `AttributeError: … has no attribute 'CurvedColumn'`.

Lint note: `import scenes` after the `sys.path.insert` is intentional. If the pinned ruff reports E402 for it, add `# noqa: E402` to that line; do not move the import.

- [ ] **Step 3: Add the enum value in C++**

In `cpp/include/sasktran2/config.h` extend the doc comment above the enum with

```cpp
         *  'curved_column' solves the diffuse field of each solar zenith angle
         * column on straight rays of constant impact parameter, sharing one
         * operator between all columns.  Scalar, spherical Geometry1D,
         * Lambertian surface, no derivatives.
```

and the enum itself:

```cpp
        enum class MultipleScatterSource {
            discrete_ordinates = 0,
            successive_orders_legacy = 1,
            twostream = 2,
            none = 3,
            successive_orders = 4,
            curved_column = 5
        };
```

- [ ] **Step 4: Add validation**

In `cpp/lib/config/config.cpp`, inside `Config::validate_config()` directly after the twostream block (`// Special twostream options`):

```cpp
        // Special curved column options
        if (m_multiple_scatter_source == MultipleScatterSource::curved_column) {
            if (m_nstokes != 1) {
                spdlog::critical("multiple_scatter_source=curved_column "
                                 "requires num_stokes = 1, got {}",
                                 m_nstokes);
                sasktran2::validation::throw_configuration_error();
            }
            if (m_apply_delta_scaling) {
                spdlog::critical("multiple_scatter_source=curved_column does "
                                 "not support delta_m_scaling");
                sasktran2::validation::throw_configuration_error();
            }
        }
```

and inside `Config::validate_config_geometry(int geotype)` after the early return for disabled validation (the function documents `geotype` as 0 = plane parallel, 1 = pseudo-spherical, 2 = spherical, 3 = ellipsoidal):

```cpp
        if (m_multiple_scatter_source == MultipleScatterSource::curved_column &&
            geotype != 2) {
            spdlog::critical("multiple_scatter_source=curved_column requires "
                             "spherical geometry");
            sasktran2::validation::throw_configuration_error();
        }
```

`throw_configuration_error()` (`cpp/include/sasktran2/validation/validation.h`) raises `std::runtime_error("Invalid input. Check log for more information")`, which reaches Python as `RuntimeError` (possibly re-worded, e.g. `Failed to create Engine`); the reason is in the log line, which is why the tests do not match on text. The helper `_radiance` was run on the unmodified engine with `DiscreteOrdinates` in place of `CurvedColumn`: the default call, `num_stokes=3`, `delta_m_scaling=True`, plane-parallel geometry and `derivatives=True` all return a radiance, so each `RuntimeError` in these tests comes from the new validation. Run the three tests once with `-s` and read the logged reason to confirm.

- [ ] **Step 5: Mirror the enum in Rust**

`rust/sasktran2-rs/src/bindings/config.rs`, in `pub enum MultipleScatterSource` add after `SuccessiveOrders = 4,`:

```rust
    CurvedColumn = 5,
```

`rust/sasktran2-py-ext/src/config.rs`, same addition in its `MultipleScatterSource` enum, and one arm in each of the two conversion `match` blocks (lines 114–152), following the `SuccessiveOrders` arms exactly:

```rust
            config::MultipleScatterSource::CurvedColumn => {
                MultipleScatterSource::CurvedColumn
            }
```

```rust
            MultipleScatterSource::CurvedColumn => {
                config::MultipleScatterSource::CurvedColumn
            }
```

The getter in `rust/sasktran2-rs/src/bindings/config.rs` (lines 276–291) converts the integer with `transmute`; the new variant must exist there before any C++ code can return 5.

- [ ] **Step 6: Document the value in Python**

In `src/sasktran2/config.py`, in the docstring of the `multiple_scatter_source` property (lines 260–290), add after the `SuccessiveOrders` entry, matching the surrounding formatting:

```python
        `sasktran2.MultipleScatterSource.CurvedColumn`
            Solves the diffuse field of every solar zenith angle column on
            straight rays of constant impact parameter with one shared operator
            per wavelength. Fully spherical within each column. Scalar only,
            spherical ``Geometry1D``, Lambertian surface, no derivatives.
            ``num_sza`` sets the number of columns.
```

- [ ] **Step 7: Rebuild and run the tests**

```bash
pixi run build
pixi run python -m pytest tests/engine/test_curved_column.py -q -p no:cacheprovider
```

Expected: `test_enum_round_trips_through_config`, `test_rejects_vector_calculation`, `test_rejects_delta_m_scaling` and `test_rejects_plane_parallel_geometry` pass (4 passed). The engine does not construct a source for the new value yet; that is Task 5.

- [ ] **Step 8: Commit**

```bash
cargo clippy --all-targets --all-features
pixi run pre-commit
git add cpp/include/sasktran2/config.h cpp/lib/config/config.cpp rust/sasktran2-rs/src/bindings/config.rs rust/sasktran2-py-ext/src/config.rs src/sasktran2/config.py tests/engine/test_curved_column.py
git commit -m "Add CurvedColumn multiple scatter source option

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 5: Engine source

**Files:**
- Create: `cpp/lib/curved_column/factory.h`, `cpp/lib/curved_column/source.cpp`
- Modify: `cpp/lib/CMakeLists.txt` (add `curved_column/source.cpp`)
- Modify: `cpp/lib/engine/engine.cpp` (include at line 7, new branch after the successive-orders branch at lines 381–386)
- Modify: `src/sasktran2/engine.py` (`calculate_radiance`, lines 200–233: reject derivative requests)
- Test: `tests/engine/test_curved_column.py`

**Interfaces:**
- Consumes: `RaySet`, `ColumnOperator`, `ColumnOptics`, `ColumnSolution`, `pbar` (Tasks 2–3); `Config::MultipleScatterSource::curved_column` (Task 4); `scenes.run_engine(..., "cc", ...)` (Task 1).
- Produces: `template <int NSTOKES> std::unique_ptr<SourceTermInterface<NSTOKES>> sasktran2::curved_column::make_curved_column_source(const sasktran2::raytracing::RayTracerBase&, const sasktran2::Geometry1D&)`.

**Read before writing** (each is the model for one part of this task):
- `cpp/lib/sktran_disco/source_term/do_source_interpolated_pp.cpp` — `integrated_source` (lines 96–174) and `end_of_ray_source` (176–212): how a stored source is added to a layer and to the end of a ray.
- `cpp/lib/sktran_disco/source_term/do_source_diffuse_storage.cpp:84-210` — how each traced layer gives altitude, propagation cosine, azimuth and cos(SZA).
- `cpp/lib/sktran_disco/source_term/do_source.cpp:61-92` — the SZA grid.
- `cpp/lib/solar/solartransmissiontable.cpp:526-591` — tracing rays to the sun from (altitude, cos SZA) points and building the matrix that maps extinction to solar optical depth.
- `cpp/lib/solar/singlescattersource.cpp:550` — how the surface BRDF is evaluated.
- `cpp/lib/successive_orders/factory.h` — the factory pattern.

- [ ] **Step 1: Write the failing tests**

Add `import numpy as np` to the imports of `tests/engine/test_curved_column.py`, add `import curved_column as cc` directly above `import scenes`, and append:

```python
def _reference_limb_ms(optics_w, sza_deg, relaz_deg, num_columns=9):
    """Multiple-scatter limb radiance from the Python reference solver."""
    col = scenes.column(optics_w)
    solver = cc.CurvedColumnSolver(col, n_core=16)
    geometries = [scenes.limb_geometry(sza_deg, relaz_deg, t) for t in scenes.TAN]
    grid = scenes.sza_grid_for(geometries, num_columns)
    solutions = [solver.solve(c) for c in grid]
    return np.array(
        [scenes.los_ms_radiance(col, solutions, grid, *g) for g in geometries]
    )


def _engine_limb_ms(optics, sza_deg, relaz_deg, num_sza, num_threads=1):
    c0 = np.cos(np.radians(sza_deg))
    rays = scenes.limb_rays(sza_deg, relaz_deg)
    single, _ = scenes.run_engine(optics, c0, rays, "none", num_threads=num_threads)
    total, _ = scenes.run_engine(
        optics, c0, rays, "cc", num_sza=num_sza, num_threads=num_threads
    )
    return total - single


@pytest.mark.parametrize("relaz_deg", [0.0, 90.0, 180.0])
def test_rayleigh_limb_matches_reference_solver(relaz_deg):
    optics = scenes.rayleigh_optics([450.0])
    engine = _engine_limb_ms(optics, 60.0, relaz_deg, num_sza=9)[0]
    reference = _reference_limb_ms(optics[0], 60.0, relaz_deg)
    np.testing.assert_allclose(engine, reference, rtol=5e-3)


@pytest.mark.parametrize("relaz_deg", [0.0, 180.0])
def test_aerosol_limb_matches_reference_solver(relaz_deg):
    # A forward-peaked phase function makes azimuth 0 and 180 very different,
    # so this fails by several percent if the azimuth convention is wrong.
    optics = scenes.add_aerosol(scenes.rayleigh_optics([750.0]))
    engine = _engine_limb_ms(optics, 60.0, relaz_deg, num_sza=9)[0]
    reference = _reference_limb_ms(optics[0], 60.0, relaz_deg)
    np.testing.assert_allclose(engine, reference, rtol=5e-3)


def test_ground_viewing_matches_high_resolution_successive_orders():
    # Exercises end_of_ray_source: the diffuse surface radiance is a large
    # part of the multiple-scatter signal for a nadir view over albedo 0.3.
    optics = scenes.rayleigh_optics([450.0])
    c0 = 0.5
    rays = [sk.GroundViewingSolar(c0, 0.0, 0.8, 200000)]
    single, _ = scenes.run_engine(optics, c0, rays, "none")
    reference, _ = scenes.run_engine(
        optics, c0, rays, "so", num_sza=1, num_directions=590
    )
    total, _ = scenes.run_engine(optics, c0, rays, "cc", num_sza=1, num_threads=1)
    ms_reference = reference - single
    # Measured with the reference solver: -0.12 % against 1202 directions,
    # while discrete ordinates is off by 1.4 % on this ray.
    np.testing.assert_allclose(total - single, ms_reference, rtol=5e-3)


def test_result_is_independent_of_thread_count():
    optics = scenes.rayleigh_optics([350.0, 450.0, 600.0])
    one = _engine_limb_ms(optics, 60.0, 90.0, num_sza=5, num_threads=1)
    many = _engine_limb_ms(optics, 60.0, 90.0, num_sza=5, num_threads=3)
    np.testing.assert_allclose(one, many, rtol=1e-12)


def test_rejects_derivatives():
    with pytest.raises(NotImplementedError, match="calculate_derivatives"):
        _radiance(_config(), derivatives=True)
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `pixi run python -m pytest tests/engine/test_curved_column.py -q -p no:cacheprovider`
Expected: the 4 tests of Task 4 pass; the 8 new ones fail (the engine adds no multiple-scatter source for the new value, so the limb tests fail with a 100 % mismatch and `test_rejects_derivatives` fails with `DID NOT RAISE`).

- [ ] **Step 3: Write the factory header**

`cpp/lib/curved_column/factory.h`:

```cpp
#pragma once

#include <sasktran2/source_interface.h>

#include <memory>

namespace sasktran2 {
    class Geometry1D;
    namespace raytracing {
        class RayTracerBase;
    } // namespace raytracing
} // namespace sasktran2

namespace sasktran2::curved_column {
    /** Constructs the curved-column multiple-scatter source.  Throws
     *  std::invalid_argument for NSTOKES != 1 or non-spherical geometry. */
    template <int NSTOKES>
    std::unique_ptr<SourceTermInterface<NSTOKES>> make_curved_column_source(
        const sasktran2::raytracing::RayTracerBase& raytracer,
        const sasktran2::Geometry1D& geometry);

    extern template std::unique_ptr<SourceTermInterface<1>>
    make_curved_column_source<1>(const sasktran2::raytracing::RayTracerBase&,
                                 const sasktran2::Geometry1D&);
    extern template std::unique_ptr<SourceTermInterface<3>>
    make_curved_column_source<3>(const sasktran2::raytracing::RayTracerBase&,
                                 const sasktran2::Geometry1D&);
} // namespace sasktran2::curved_column
```

- [ ] **Step 4: Write the source**

`cpp/lib/curved_column/source.cpp`. The class lives in an anonymous namespace, as the successive-orders source does.

```cpp
#include "factory.h"

#include "column_operator.h"
#include "legendre.h"
#include "ray_set.h"

#include <sasktran2/atmosphere/atmosphere.h>
#include <sasktran2/config.h>
#include <sasktran2/geometry.h>
#include <sasktran2/raytracing.h>
#include <sasktran2/solartransmission.h>

#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace sasktran2::curved_column {
    namespace {
        constexpr int kNumCore = 16;
        constexpr double kPi = 3.14159265358979323846;

        /** Where one traced layer samples the source table. */
        struct LayerSample {
            std::array<int, 2> alt_index{};
            std::array<double, 2> alt_weight{};
            int num_alt = 0;
            std::array<int, 2> sza_index{};
            std::array<double, 2> sza_weight{};
            int num_sza = 0;
            double mu = 0.0;  /**< propagation zenith cosine */
            double phi = 0.0; /**< propagation azimuth from the sunward
                                   horizontal */
        };

        struct GroundSample {
            bool hit = false;
            std::array<int, 2> sza_index{};
            std::array<double, 2> sza_weight{};
            int num_sza = 0;
        };

        struct ThreadStorage {
            ColumnOptics optics;
            std::unique_ptr<ColumnOperator> op;
            ColumnSolution solution;
            Eigen::VectorXd transmission;
            /** coefficients[column][m](level, l - m) = ssa beta_l psi_l^m */
            std::vector<std::vector<Eigen::MatrixXd>> coefficients;
            Eigen::VectorXd ground; /**< [column] diffuse surface radiance */
            int num_legendre = 0;
        };

        template <int NSTOKES>
        class CurvedColumnSource final : public SourceTermInterface<NSTOKES> {
          public:
            CurvedColumnSource(
                const sasktran2::raytracing::RayTracerBase& raytracer,
                const sasktran2::Geometry1D& geometry)
                : m_raytracer(raytracer), m_geometry(geometry) {
                if (NSTOKES != 1) {
                    throw std::invalid_argument(
                        "curved_column multiple scatter source requires "
                        "num_stokes = 1");
                }
                if (geometry.coordinates().geometry_type() !=
                    sasktran2::geometrytype::spherical) {
                    throw std::invalid_argument(
                        "curved_column multiple scatter source requires "
                        "spherical geometry");
                }
            }

            void initialize_config(const sasktran2::Config& config) override {
                m_config = &config;
                m_thread_storage.resize(config.num_threads());
            }

            void initialize_geometry(
                const sasktran2::viewinggeometry::InternalViewingGeometry&
                    internal_viewing) override;

            // Derivative requests are rejected in Python
            // (Engine.calculate_radiance) and through supports_linearization;
            // an atmosphere that merely carries derivative mappings is fine
            // for a radiance-only calculation.
            void initialize_atmosphere(
                const sasktran2::atmosphere::Atmosphere<NSTOKES>& atmosphere)
                override {
                m_atmosphere = &atmosphere;
            }

            void calculate(const sasktran2::WavelengthBlock<>& block,
                           int threadidx) override;

            void integrated_source(
                const sasktran2::WavelengthBlock<>& block, int losidx,
                int layeridx, int wavel_threadidx, int threadidx,
                const sasktran2::raytracing::TracedLayer& layer,
                const sasktran2::raytracing::GridWeightStencilView&
                    entrance_weights,
                const sasktran2::raytracing::GridWeightStencilView&
                    exit_weights,
                const sasktran2::WavelengthBlockODView& shell_od,
                sasktran2::WavelengthBlockDual<NSTOKES>& block_source,
                typename SourceTermInterface<NSTOKES>::IntegrationDirection
                    direction) const override;

            void end_of_ray_source(
                const sasktran2::WavelengthBlock<>& block, int losidx,
                int wavel_threadidx, int threadidx,
                sasktran2::WavelengthBlockDual<NSTOKES>& block_source)
                const override;

            void start_of_ray_source(
                const sasktran2::WavelengthBlock<>&, int, int, int,
                sasktran2::WavelengthBlockDual<NSTOKES>&) const override {}

            bool supports_linearization(
                sasktran2::LinearizationMode) const override {
                return false;
            }

          private:
            double source_value(const ThreadStorage& storage,
                                const LayerSample& sample) const;

            const sasktran2::raytracing::RayTracerBase& m_raytracer;
            const sasktran2::Geometry1D& m_geometry;
            const sasktran2::Config* m_config = nullptr;
            const sasktran2::atmosphere::Atmosphere<NSTOKES>* m_atmosphere =
                nullptr;

            std::unique_ptr<RaySet> m_rays;
            std::unique_ptr<sasktran2::grids::Grid> m_sza_grid;
            /** Rows: level + column * num_levels.  Maps extinction on the
             *  atmosphere grid to optical depth toward the sun. */
            Eigen::MatrixXd m_solar_matrix;
            std::vector<bool> m_solar_shadow;
            std::vector<std::vector<LayerSample>> m_layer_samples;
            std::vector<GroundSample> m_ground_samples;
            std::vector<ThreadStorage> m_thread_storage;
        };

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::initialize_geometry(
            const sasktran2::viewinggeometry::InternalViewingGeometry&
                internal_viewing) {
            const auto& rays = internal_viewing.traced_rays;
            const Eigen::VectorXd altitudes =
                m_geometry.altitude_grid().grid();
            const int num_levels = static_cast<int>(altitudes.size());
            const double earth_radius =
                m_geometry.coordinates().earth_radius();

            // 1. Ray set.  RaySet wants altitudes above the surface.
            m_rays = std::make_unique<RaySet>(
                earth_radius + altitudes(0),
                (altitudes.array() - altitudes(0)).matrix(), kNumCore);

            // 2. SZA grid, as DOSource::generate_sza_grid
            //    (cpp/lib/sktran_disco/source_term/do_source.cpp:61-92).
            const std::pair<double, double> min_max_cos_sza =
                sasktran2::raytracing::min_max_cos_sza_of_all_rays(rays);
            const int num_sza = m_config->num_do_sza();
            Eigen::VectorXd cos_sza_values;
            if (num_sza == 1) {
                cos_sza_values.resize(1);
                cos_sza_values(0) =
                    m_geometry.coordinates().cos_sza_at_reference();
            } else {
                cos_sza_values = Eigen::ArrayXd::LinSpaced(
                    num_sza, min_max_cos_sza.first, min_max_cos_sza.second);
            }
            m_sza_grid = std::make_unique<sasktran2::grids::Grid>(
                Eigen::VectorXd(cos_sza_values),
                sasktran2::grids::gridspacing::constant,
                sasktran2::grids::outofbounds::extend,
                sasktran2::grids::interpolation::linear);

            // 3. Solar geometry matrix for the points (level j, column k), as
            //    SolarTransmissionTable::initialize_geometry
            //    (cpp/lib/solar/solartransmissiontable.cpp:546-590).  The
            //    rest of this class assumes row index j + k * num_levels:
            //    confirm that grid_location(i) runs altitude-fastest (print
            //    the radius and cos SZA of the first num_levels + 1 points
            //    once) and permute the rows if it does not.
            sasktran2::grids::AltitudeSZASourceLocationInterpolator locations(
                sasktran2::grids::AltitudeGrid(
                    Eigen::VectorXd(altitudes),
                    sasktran2::grids::gridspacing::constant,
                    sasktran2::grids::outofbounds::extend,
                    sasktran2::grids::interpolation::linear),
                sasktran2::grids::Grid(
                    Eigen::VectorXd(cos_sza_values),
                    sasktran2::grids::gridspacing::constant,
                    sasktran2::grids::outofbounds::extend,
                    sasktran2::grids::interpolation::linear));
            const int num_points = locations.num_interior_points();
            m_solar_matrix.setZero(num_points, m_geometry.size());
            m_solar_shadow.assign(num_points, false);
            sasktran2::viewinggeometry::ViewingRay ray_to_sun;
            ray_to_sun.look_away = m_geometry.coordinates().sun_unit();
            sasktran2::raytracing::TracedRay traced_ray;
            for (int i = 0; i < num_points; ++i) {
                ray_to_sun.observer.position =
                    locations.grid_location(m_geometry.coordinates(), i);
                // straight rays to the sun, no refraction
                m_raytracer.trace_ray(ray_to_sun, traced_ray, false);
                if (traced_ray.ground_is_hit) {
                    m_solar_shadow[i] = true;
                } else {
                    sasktran2::solartransmission::assign_dense_matrix_column(
                        i, traced_ray, m_solar_matrix);
                }
            }

            // 4. One sample per traced layer, with the same layer-mean
            //    quantities as DOSourceDiffuseStorage::geometry_interpolator
            //    (do_source_diffuse_storage.cpp:119-131).
            m_layer_samples.resize(rays.size());
            m_ground_samples.assign(rays.size(), GroundSample{});
            sasktran2::grids::AltitudeGrid altitude_grid(
                Eigen::VectorXd(altitudes),
                sasktran2::grids::gridspacing::constant,
                sasktran2::grids::outofbounds::extend,
                sasktran2::grids::interpolation::linear);
            for (size_t i = 0; i < rays.size(); ++i) {
                const auto& ray = rays[i];
                m_layer_samples[i].resize(ray.layers.size());
                for (size_t j = 0; j < ray.layers.size(); ++j) {
                    const auto& layer = ray.layers[j];
                    LayerSample& sample = m_layer_samples[i][j];
                    const double altitude =
                        (layer.entrance.radius() + layer.exit.radius()) / 2.0 -
                        earth_radius;
                    const double cos_sza =
                        (layer.cos_sza_entrance + layer.cos_sza_exit) / 2.0;
                    const double azimuth =
                        (layer.saz_entrance + layer.saz_exit) / 2.0;
                    sample.mu = -(layer.entrance.cos_zenith_angle(
                                      layer.average_look_away) +
                                  layer.exit.cos_zenith_angle(
                                      layer.average_look_away)) /
                                2.0;
                    sample.phi = kPi - azimuth;
                    altitude_grid.calculate_interpolation_weights(
                        altitude, sample.alt_index, sample.alt_weight,
                        sample.num_alt);
                    m_sza_grid->calculate_interpolation_weights(
                        cos_sza, sample.sza_index, sample.sza_weight,
                        sample.num_sza);
                }
                if (ray.ground_is_hit) {
                    GroundSample& ground = m_ground_samples[i];
                    ground.hit = true;
                    m_sza_grid->calculate_interpolation_weights(
                        ray.layers[0].cos_sza_entrance, ground.sza_index,
                        ground.sza_weight, ground.num_sza);
                }
            }

            // 5. Per-thread storage.
            const int num_columns =
                static_cast<int>(m_sza_grid->grid().size());
            for (auto& storage : m_thread_storage) {
                storage.op = std::make_unique<ColumnOperator>(*m_rays);
                storage.optics.extinction.resize(num_levels);
                storage.optics.ssa.resize(num_levels);
                storage.transmission.resize(num_levels);
                storage.coefficients.resize(num_columns);
                storage.ground.setZero(num_columns);
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::calculate(
            const sasktran2::WavelengthBlock<>& block, int threadidx) {
            const int wavelidx = block.start;
            ThreadStorage& storage = m_thread_storage[threadidx];
            const auto& atmosphere = m_atmosphere->storage();
            const int num_levels = m_rays->num_levels();
            const int num_stored =
                static_cast<int>(atmosphere.leg_coeff.dimension(0));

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
            // Lambertian albedo = pi * BRDF (Surface::brdf,
            // cpp/include/sasktran2/atmosphere/surface.h:432).
            if (m_atmosphere->surface().max_azimuthal_order() != 1) {
                throw std::invalid_argument(
                    "curved_column multiple scatter source requires a "
                    "Lambertian surface");
            }
            storage.optics.albedo =
                kPi *
                m_atmosphere->surface().brdf(wavelidx, 1.0, 1.0, 0.0)(0, 0);

            storage.op->build(storage.optics);
            storage.num_legendre = storage.op->num_legendre();

            const Eigen::VectorXd solar_od =
                m_solar_matrix * atmosphere.total_extinction.col(wavelidx);
            const int num_columns =
                static_cast<int>(m_sza_grid->grid().size());
            for (int k = 0; k < num_columns; ++k) {
                for (int j = 0; j < num_levels; ++j) {
                    const int row = j + k * num_levels;
                    storage.transmission(j) =
                        m_solar_shadow[row] ? 0.0 : std::exp(-solar_od(row));
                }
                storage.op->solve(m_sza_grid->grid()(k), storage.transmission,
                                  storage.solution);
                storage.coefficients[k].resize(storage.num_legendre);
                for (int m = 0; m < storage.num_legendre; ++m) {
                    Eigen::MatrixXd& c = storage.coefficients[k][m];
                    c = storage.solution.psi[m];
                    for (int j = 0; j < num_levels; ++j) {
                        for (int li = 0; li < c.cols(); ++li) {
                            c(j, li) *= storage.optics.ssa(j) *
                                        storage.optics.legendre(m + li, j);
                        }
                    }
                }
                storage.ground(k) = storage.solution.ground_radiance_diffuse;
            }
        }

        // J = sum_m cos(m phi) sum_l c_l^m(z, sza) pbar(l, m, mu), with c
        // linear in altitude and in cos(SZA).
        template <int NSTOKES>
        double CurvedColumnSource<NSTOKES>::source_value(
            const ThreadStorage& storage, const LayerSample& sample) const {
            const int num_legendre = storage.num_legendre;
            Eigen::VectorXd p(num_legendre);
            double value = 0.0;
            for (int m = 0; m < num_legendre; ++m) {
                const int lm = num_legendre - m;
                pbar(num_legendre, m, sample.mu, p.head(lm));
                double mode = 0.0;
                for (int ks = 0; ks < sample.num_sza; ++ks) {
                    const Eigen::MatrixXd& c =
                        storage.coefficients[sample.sza_index[ks]][m];
                    for (int ka = 0; ka < sample.num_alt; ++ka) {
                        mode += sample.sza_weight[ks] * sample.alt_weight[ka] *
                                c.row(sample.alt_index[ka]).dot(p.head(lm));
                    }
                }
                value += std::cos(m * sample.phi) * mode;
            }
            return value;
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::integrated_source(
            const sasktran2::WavelengthBlock<>&, int losidx, int layeridx,
            int wavel_threadidx, int,
            const sasktran2::raytracing::TracedLayer& layer,
            const sasktran2::raytracing::GridWeightStencilView&,
            const sasktran2::raytracing::GridWeightStencilView&,
            const sasktran2::WavelengthBlockODView& shell_od,
            sasktran2::WavelengthBlockDual<NSTOKES>& block_source,
            typename SourceTermInterface<NSTOKES>::IntegrationDirection)
            const {
            if (layer.layer_distance < MINIMUM_SHELL_SIZE_M) {
                return;
            }
            sasktran2::WavelengthBlockLaneDualView<NSTOKES> source(block_source,
                                                                   0);
            // The table already contains the single scatter albedo.
            source.value(0) +=
                (1.0 - shell_od.exp_minus_od(0)) *
                source_value(m_thread_storage[wavel_threadidx],
                             m_layer_samples[losidx][layeridx]);
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::end_of_ray_source(
            const sasktran2::WavelengthBlock<>&, int losidx,
            int wavel_threadidx, int,
            sasktran2::WavelengthBlockDual<NSTOKES>& block_source) const {
            const GroundSample& ground = m_ground_samples[losidx];
            if (!ground.hit) {
                return;
            }
            sasktran2::WavelengthBlockLaneDualView<NSTOKES> source(block_source,
                                                                   0);
            const ThreadStorage& storage = m_thread_storage[wavel_threadidx];
            for (int ks = 0; ks < ground.num_sza; ++ks) {
                source.value(0) +=
                    ground.sza_weight[ks] * storage.ground(ground.sza_index[ks]);
            }
        }
    } // namespace

    template <int NSTOKES>
    std::unique_ptr<SourceTermInterface<NSTOKES>> make_curved_column_source(
        const sasktran2::raytracing::RayTracerBase& raytracer,
        const sasktran2::Geometry1D& geometry) {
        return std::make_unique<CurvedColumnSource<NSTOKES>>(raytracer,
                                                             geometry);
    }

    template std::unique_ptr<SourceTermInterface<1>>
    make_curved_column_source<1>(const sasktran2::raytracing::RayTracerBase&,
                                 const sasktran2::Geometry1D&);
    template std::unique_ptr<SourceTermInterface<3>>
    make_curved_column_source<3>(const sasktran2::raytracing::RayTracerBase&,
                                 const sasktran2::Geometry1D&);
} // namespace sasktran2::curved_column
```

Notes for likely compile fixes:
- The integer arguments named `wavel_threadidx` and `threadidx` follow the discrete-ordinates source: `calculate` writes `m_thread_storage[threadidx]`, the line-of-sight hooks read `m_thread_storage[wavel_threadidx]`.
- `MINIMUM_SHELL_SIZE_M`, `WavelengthBlockLaneDualView` and `shell_od.exp_minus_od(0)` are used exactly as in `do_source_interpolated_pp.cpp:96-131`; include whatever that file includes.
- The level index `j` of the atmosphere storage is the altitude-grid index for `Geometry1D`.
- `layers[0]` is the far end of a traced ray and its `entrance` is the surface point for a ray that hits the surface; this is the convention `DOSourceInterpolatedPostProcessing::initialize_geometry` relies on (`do_source_interpolated_pp.cpp:62-72`).

- [ ] **Step 5: Reject derivative requests in Python**

In `src/sasktran2/engine.py`, in `calculate_radiance`, directly before the call to `self._calculate_radiance(...)`:

```python
        if (
            derivatives
            and self._config.multiple_scatter_source
            == sk.MultipleScatterSource.CurvedColumn
        ):
            msg = (
                "MultipleScatterSource.CurvedColumn does not support "
                "derivatives; construct the Atmosphere with "
                "calculate_derivatives=False or pass derivatives=False"
            )
            raise NotImplementedError(msg)
```

`Engine.linearize` needs no change: `_linearize` asks the engine for a JVP/VJP backend, `Engine::linearization_backend` (`cpp/include/sasktran2/engine.h:221-230`) returns `Unavailable` when a line-of-sight source reports `supports_linearization(mode) == false` for the mode and for the Jacobian, and Python then raises `NotImplementedError("The configured engine does not support JVP/VJP linearization")`. Call `engine.linearize(atmosphere)` once with a derivative-enabled atmosphere and confirm that is what happens.

- [ ] **Step 6: Construct the source in the engine**

`cpp/lib/engine/engine.cpp`: add `#include "../curved_column/factory.h"` next to the successive-orders include (line 7), and add a branch directly after the `successive_orders` branch (lines 381–386):

```cpp
    } else if (m_config.multiple_scatter_source() ==
               sasktran2::Config::MultipleScatterSource::curved_column) {
        m_source_terms.emplace_back(
            sasktran2::curved_column::make_curved_column_source<NSTOKES>(
                *m_raytracer, *m_geometry_1d));
        m_los_source_terms.push_back(m_source_terms.back().get());
```

Add `curved_column/source.cpp` to `cpp/lib/CMakeLists.txt`.

- [ ] **Step 7: Rebuild and run the tests**

```bash
pixi run build
pixi run python -m pytest tests/engine/test_curved_column.py -q -p no:cacheprovider
```

Expected: `12 passed`.

Diagnosing failures, in the order to check them:
1. Aerosol azimuth tests off by several percent with opposite signs at 0° and 180°: the layer azimuth uses the other convention. Replace `sample.phi = kPi - azimuth` by `sample.phi = azimuth` and rerun. Exactly one of the two passes.
2. All limb tests off by a similar factor: the solar matrix rows are in the wrong order (step 3 of `initialize_geometry`), or the storage level order is not the altitude order.
3. Limb tests off by 0.5–1.5 % with the largest error at the lowest tangent altitude: the one-sample-per-layer quadrature is too coarse next to the tangent point. Evaluate the source at the two ends of the layer instead (entrance: far end, exit: near end, using `layer.cos_sza_entrance/exit`, `layer.saz_entrance/exit`, the end radii and the end cosines) and replace the constant-source factor by the linear-in-optical-depth weights, with `x` the layer optical depth and `e = exp(-x)`: `J_exit * (1 - (1 - e) / x) + J_entrance * ((1 - e) / x - e)` (use `x / 2` and `x / 2` as the limits for `x < 1e-6`). This reduces to `(1 - e) J` for a constant source.
4. Ground-viewing test off by 20–40 %: `end_of_ray_source` is not adding the surface term.

- [ ] **Step 8: Run the C++ tests and commit**

```bash
cd cpp && pixi run cmake --build build --target sasktran2_tests -j 8 && cd build/lib/tests && ./sasktran2_tests "[curved_column]" && cd ../../../..
pixi run pre-commit
git add cpp/lib/curved_column/factory.h cpp/lib/curved_column/source.cpp cpp/lib/CMakeLists.txt cpp/lib/engine/engine.cpp src/sasktran2/engine.py tests/engine/test_curved_column.py
git commit -m "Add curved-column multiple scatter source to the engine

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 6: Measure cost and accuracy, and record them

**Files:**
- Create: `tools/curved_column/benchmark_engine.py`
- Modify: `docs/specs/2026-12-08-curved-column-multiple-scatter-design.md` (section 6: replace the estimates table with measurements; section 8: mark stage 1)

**Interfaces:**
- Consumes: `scenes.rayleigh_optics`, `scenes.add_aerosol`, `scenes.limb_rays`, `scenes.geometry`, `sk.MultipleScatterSource.CurvedColumn`.
- Produces: a printed table; no API.

- [ ] **Step 1: Write the benchmark**

`tools/curved_column/benchmark_engine.py`:

```python
"""Time the multiple-scatter sources on limb rays, one thread.

Run:  .pixi/envs/default/bin/python tools/curved_column/benchmark_engine.py
Prints engine construction time and calculation time per wavelength, and the
difference of each source from successive orders with 590 directions.
"""

from __future__ import annotations

import time

import numpy as np
import sasktran2 as sk
import scenes

SZA, RELAZ = 60.0, 0.0


def run(optics, source, num_sza, num_directions=None):
    config = sk.Config()
    config.num_threads = 1
    config.num_singlescatter_moments = scenes.NMOM
    config.num_streams = 16
    config.num_sza = num_sza
    config.delta_m_scaling = False
    config.single_scatter_source = sk.SingleScatterSource.Exact
    config.multiple_scatter_source = source
    if num_directions is not None:
        config.num_successive_orders_incoming = num_directions
        config.num_successive_orders_outgoing = num_directions
        config.num_successive_orders_iterations = 300
        config.successive_orders_relative_tolerance = 1e-9
    c0 = np.cos(np.radians(SZA))
    geometry = scenes.geometry(c0)
    viewing = sk.ViewingGeometry()
    for ray in scenes.limb_rays(SZA, RELAZ):
        viewing.add_ray(ray)
    atmosphere = sk.Atmosphere(
        geometry, config, numwavel=len(optics), calculate_derivatives=False
    )
    for w, o in enumerate(optics):
        atmosphere.storage.total_extinction[:, w] = o["k"]
        atmosphere.storage.ssa[:, w] = o["ssa"]
        atmosphere.leg_coeff.a1[:, :, w] = 0.0
        atmosphere.leg_coeff.a1[: o["beta"].shape[1], :, w] = o["beta"].T
    atmosphere.surface.albedo[:] = scenes.ALBEDO
    start = time.perf_counter()
    engine = sk.Engine(config, geometry, viewing)
    built = time.perf_counter()
    radiance = engine.calculate_radiance(atmosphere)["radiance"].to_numpy()[:, :, 0]
    done = time.perf_counter()
    return radiance, built - start, 1e3 * (done - built) / len(optics)


if __name__ == "__main__":
    cases = (
        ("DO, num_sza=1", sk.MultipleScatterSource.DiscreteOrdinates, 1, None),
        ("DO, num_sza=5", sk.MultipleScatterSource.DiscreteOrdinates, 5, None),
        ("SO default, num_sza=5", sk.MultipleScatterSource.SuccessiveOrders, 5, None),
        ("CurvedColumn, num_sza=1", sk.MultipleScatterSource.CurvedColumn, 1, None),
        ("CurvedColumn, num_sza=5", sk.MultipleScatterSource.CurvedColumn, 5, None),
        ("CurvedColumn, num_sza=9", sk.MultipleScatterSource.CurvedColumn, 9, None),
    )
    for label, optics in (
        ("Rayleigh, 20 wavelengths", scenes.rayleigh_optics(np.linspace(330.0, 700.0, 20))),
        ("Rayleigh + aerosol (16 moments), 4 wavelengths",
         scenes.add_aerosol(scenes.rayleigh_optics(np.linspace(450.0, 750.0, 4)))),
    ):
        print(f"\n{label}; limb SZA {SZA:.0f}, azimuth {RELAZ:.0f}; one thread")
        single, _, _ = run(optics, sk.MultipleScatterSource.NoSource, 1)
        reference, _, _ = run(optics, sk.MultipleScatterSource.SuccessiveOrders, 5, 590)
        ms_reference = reference - single
        print("  source                     construct s   ms / wavelength   max |error| % of MS")
        for name, source, num_sza, num_directions in cases:
            radiance, construct, per_wavelength = run(optics, source, num_sza, num_directions)
            error = 100 * np.max(np.abs(radiance - single - ms_reference) / ms_reference)
            print(f"  {name:26s} {construct:10.2f}   {per_wavelength:14.2f}   {error:12.2f}")
```

- [ ] **Step 2: Run it**

Run: `.pixi/envs/default/bin/python tools/curved_column/benchmark_engine.py` (several minutes; the 590-direction references dominate)
Expected shape of the result, from the spec's evidence and estimates: discrete ordinates errors of 3–20 % with about 2.4 ms per wavelength per SZA; default successive orders errors of 1–3 %; CurvedColumn errors below 0.5 % for Rayleigh and below about 1 % for the aerosol case at `num_sza` ≥ 5 (about 3 % at `num_sza=1` on this azimuth-0 geometry). The CurvedColumn time per wavelength is the unknown this task exists to measure: the estimate is a few milliseconds for Rayleigh, nearly independent of `num_sza`, and several hundred milliseconds for 16 moments.

- [ ] **Step 3: Record the measurements in the spec**

In `docs/specs/2026-12-08-curved-column-multiple-scatter-design.md`, section 6, replace the "Estimates for a compiled implementation" table with the measured table printed in Step 2 (both scenes, all six sources, with the machine and build described in one line, and stating that the build is single-threaded without OpenMP). Keep the sentence about the two-level iteration being an estimate. In section 8 change the gate cell of stage 1 to the measured outcome.

If the Rayleigh time per wavelength is more than about 10 ms, profile before concluding anything: the expected cost is dominated by the rank-one updates in `ColumnOperator::build` (`deposit`) and by `std::exp` in `build_substeps`.

- [ ] **Step 4: Run the whole test suite**

```bash
pixi run python -m pytest tests/engine -q -p no:cacheprovider
cd cpp/build/lib/tests && ./sasktran2_tests "[curved_column]" && cd ../../../..
```

Expected: no failures. (`pixi run test` runs everything and takes longer; run it once before opening a pull request.)

- [ ] **Step 5: Commit**

```bash
pixi run pre-commit
git add tools/curved_column/benchmark_engine.py docs/specs/2026-12-08-curved-column-multiple-scatter-design.md
git commit -m "Record curved-column engine timings and accuracy

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

## What comes after this plan

Not part of this plan; each needs its own, written against the measurements of Task 6 (spec section 8):

1. Two-level iteration for many-moment phase functions (spec section 4.6), if the 16-moment timing of Task 6 confirms the dense solve is too slow.
2. Ladder correction in C++ (spec section 3.7; prototype `tools/curved_column/ladder.py`), after a better aerosol reference exists.
3. Derivatives, polarisation, BRDF surfaces, twilight.

## Self-Review

- **Spec coverage.** Section 4 (discretisation) → Tasks 2 and 3. Section 3.6 exact-angle forcing → `ColumnOperator::solve`. Section 4.7 (line-of-sight use, azimuth convention, columns along the ray) → Task 5 and its azimuth-discriminating test. Section 7 rules (reject vector, non-spherical, delta-M, derivatives; detect effective moments) → Tasks 4 and 5 tests and `ColumnOperator::build`, with the non-Lambertian rejection specified in `calculate`. Section 6 (cost unmeasured) → Task 6. Sections 3.7 and 4.6 (ladder, iteration) are deliberately not implemented and are listed above.
- **Known soft spots, stated rather than hidden.** No C++ in this plan has been compiled. In `source.cpp` three things were read from the existing code but not exercised: the point ordering of `AltitudeSZASourceLocationInterpolator::grid_location`, the sign convention of `layer.saz_entrance/exit`, and whether one source sample per traced layer is accurate enough next to the tangent point. Each has a named test and a named fix in Task 5 Step 7. The validation tests of Task 4 assert only `RuntimeError`, because the reason goes to the log; the same calls were checked to succeed with discrete ordinates, and Step 4 says how to confirm the reason by hand.
- **Type consistency.** `legendre` is `[N, L]` in Python (`Column.legendre`) and `[L, N]` in C++ (`ColumnOptics::legendre`), stated at both definitions. `psi[m]` is `[N, L-m]` in both. `ColumnOperator::solve` takes the transmission at the levels in both tasks that use it. `scenes.run_engine` returns `(radiance, seconds)` everywhere it is called.
