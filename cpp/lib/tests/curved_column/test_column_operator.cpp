#include "../../curved_column/column_operator.h"
#include "../../curved_column/ray_set.h"

#include <sasktran2/test_helper.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <type_traits>
#include <vector>

using sasktran2::curved_column::ColumnOperator;
using sasktran2::curved_column::ColumnOptics;
using sasktran2::curved_column::ColumnSolution;
using sasktran2::curved_column::RaySet;
using sasktran2::curved_column::set_lambertian;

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
        // 4 core rays in every test here; one solar column fits all
        set_lambertian(optics, 0.4, 4, 1);
        return optics;
    }

    /** max |a - b| over the surface unknowns, relative to max |b|. */
    double ground_difference(const ColumnSolution& a, const ColumnSolution& b) {
        REQUIRE(a.ground.size() == b.ground.size());
        double scale = 0.0;
        double difference = 0.0;
        for (size_t m = 0; m < b.ground.size(); ++m) {
            REQUIRE(a.ground[m].size() == b.ground[m].size());
            scale = std::max(scale, b.ground[m].cwiseAbs().maxCoeff());
            difference = std::max(
                difference, (a.ground[m] - b.ground[m]).cwiseAbs().maxCoeff());
        }
        return scale > 0.0 ? difference / scale : difference;
    }

    void require_close(const Eigen::VectorXd& actual,
                       const std::vector<double>& expected) {
        REQUIRE(actual.size() == static_cast<Eigen::Index>(expected.size()));
        for (Eigen::Index i = 0; i < actual.size(); ++i) {
            REQUIRE(std::abs(actual(i) - expected[i]) <
                    1e-8 * std::abs(expected[i]));
        }
    }

    /** Same shapes, and every moment within tolerance of the largest of its
     *  mode. */
    void require_same(const ColumnSolution& actual,
                      const ColumnSolution& expected, double tolerance) {
        REQUIRE(actual.psi.size() == expected.psi.size());
        for (size_t m = 0; m < expected.psi.size(); ++m) {
            REQUIRE(actual.psi[m].rows() == expected.psi[m].rows());
            REQUIRE(actual.psi[m].cols() == expected.psi[m].cols());
            const double scale = expected.psi[m].cwiseAbs().maxCoeff();
            REQUIRE(scale > 0.0);
            REQUIRE((actual.psi[m] - expected.psi[m]).cwiseAbs().maxCoeff() <=
                    tolerance * scale);
        }
        REQUIRE(ground_difference(actual, expected) <= tolerance);
    }

    /** small_optics with polarising Greek coefficients at l = 2. */
    ColumnOptics small_vector_optics(int num_stored_moments) {
        ColumnOptics optics = small_optics(num_stored_moments);
        optics.a2.setZero(num_stored_moments, 5);
        optics.a3.setZero(num_stored_moments, 5);
        optics.b1.setZero(num_stored_moments, 5);
        optics.a2.row(2).setConstant(2.0);
        optics.a3.row(2).setConstant(0.3);
        optics.b1.row(2).setConstant(0.9);
        return optics;
    }

    ColumnSolution solve_fresh(const RaySet& rays, const ColumnOptics& optics,
                               int max_source_legendre = 1000,
                               int num_stokes = 1) {
        ColumnOperator op(rays, num_stokes);
        op.set_max_source_legendre(max_source_legendre);
        op.build(optics);
        ColumnSolution solution;
        op.solve(0.6,
                 Eigen::Map<const Eigen::VectorXd>(kTransmission.data(), 5),
                 solution);
        return solution;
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

    // numbers from tools/curved_column/make_cpp_reference.py
    REQUIRE(solution.psi.size() == 3);
    require_close(solution.psi[0].col(0),
                  {5.684714311233818e-02, 5.131958052294354e-02,
                   4.496526926797259e-02, 4.160860732810050e-02,
                   3.946465949017754e-02});
    require_close(solution.psi[0].col(1),
                  {9.541759379154763e-03, 1.652419923048437e-02,
                   1.895590327316399e-02, 1.966054128606103e-02,
                   1.981650658331223e-02});
    require_close(solution.psi[0].col(2),
                  {-4.540906076637684e-03, -4.696969543496103e-03,
                   -2.624133817689716e-03, -1.286106943840701e-03,
                   -3.147376263430056e-04});
    require_close(solution.psi[1].col(0),
                  {3.034465015453053e-03, 1.916605048166931e-03,
                   9.066343553570577e-04, 4.460098480713309e-04,
                   2.043599003314452e-04});
    require_close(solution.psi[1].col(1),
                  {-1.795068781650613e-03, -8.264722639246922e-04,
                   -4.093498816232884e-04, -2.766170070540355e-04,
                   -2.438675578107274e-04});
    require_close(solution.psi[2].col(0),
                  {1.305520635089289e-03, 1.921491489778413e-03,
                   1.611776071380086e-03, 1.388434124692806e-03,
                   1.223104511195452e-03});
    // the diffuse radiance leaving a Lambertian surface, the same along
    // every core ray
    REQUIRE(op.num_surface_modes() == 1);
    const Eigen::VectorXd leaving = op.reflection(0) * solution.ground[0];
    for (Eigen::Index c = 0; c < leaving.size(); ++c) {
        REQUIRE(std::abs(leaving(c) - 1.237650506982831e-02) < 1e-10);
    }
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
                  {3.034465015453053e-03, 1.916605048166931e-03,
                   9.066343553570577e-04, 4.460098480713309e-04,
                   2.043599003314452e-04});
}

TEST_CASE("curved column surface reflection only adds radiance",
          "[curved_column]") {
    const RaySet rays(6372000.0, small_altitudes(), 4);
    const Eigen::Map<const Eigen::VectorXd> transmission(kTransmission.data(),
                                                         5);

    ColumnOptics black = small_optics(3);
    set_lambertian(black, 0.0, 4, 1);
    ColumnOperator op_black(rays);
    op_black.build(black);
    ColumnSolution dark;
    op_black.solve(0.6, transmission, dark);
    REQUIRE((op_black.reflection(0) * dark.ground[0]).cwiseAbs().maxCoeff() ==
            0.0);

    ColumnOperator op_bright(rays);
    op_bright.build(small_optics(3));
    ColumnSolution bright;
    op_bright.solve(0.6, transmission, bright);
    for (Eigen::Index j = 0; j < 5; ++j) {
        REQUIRE(dark.psi[0](j, 0) > 0.0);
        REQUIRE(bright.psi[0](j, 0) > dark.psi[0](j, 0));
    }
}

// The operator keeps a reference to the RaySet: a temporary must not bind.
static_assert(std::is_constructible_v<ColumnOperator, const RaySet&>);
static_assert(!std::is_constructible_v<ColumnOperator, RaySet>);
static_assert(!std::is_constructible_v<ColumnOperator, RaySet&&>);

TEST_CASE("curved column operator rejects mismatched inputs",
          "[curved_column]") {
    const RaySet rays(6372000.0, small_altitudes(), 4);
    ColumnOperator op(rays);
    ColumnSolution unbuilt;
    REQUIRE_THROWS_AS(
        op.solve(0.6,
                 Eigen::Map<const Eigen::VectorXd>(kTransmission.data(), 5),
                 unbuilt),
        std::logic_error);

    ColumnOptics short_extinction = small_optics(3);
    short_extinction.extinction.conservativeResize(4);
    REQUIRE_THROWS_AS(op.build(short_extinction), std::invalid_argument);

    ColumnOptics short_ssa = small_optics(3);
    short_ssa.ssa.conservativeResize(4);
    REQUIRE_THROWS_AS(op.build(short_ssa), std::invalid_argument);

    ColumnOptics no_moments = small_optics(3);
    no_moments.legendre.resize(0, 5);
    REQUIRE_THROWS_AS(op.build(no_moments), std::invalid_argument);

    ColumnOptics short_legendre = small_optics(3);
    short_legendre.legendre.conservativeResize(Eigen::NoChange, 4);
    REQUIRE_THROWS_AS(op.build(short_legendre), std::invalid_argument);

    op.build(small_optics(3));
    ColumnSolution solution;
    REQUIRE_THROWS_AS(
        op.solve(0.6,
                 Eigen::Map<const Eigen::VectorXd>(kTransmission.data(), 4),
                 solution),
        std::invalid_argument);

    // inputs rejected before anything changes leave the last build in use
    REQUIRE_THROWS_AS(op.build(short_ssa), std::invalid_argument);
    op.solve(0.6, Eigen::Map<const Eigen::VectorXd>(kTransmission.data(), 5),
             solution);
    require_same(solution, solve_fresh(rays, small_optics(3)), 1e-15);
}

TEST_CASE("curved column operator rebuilds with new sources",
          "[curved_column]") {
    const RaySet rays(6372000.0, small_altitudes(), 4);
    const Eigen::Map<const Eigen::VectorXd> transmission(kTransmission.data(),
                                                         5);
    ColumnOptics five = small_optics(5);
    five.legendre.row(3).setConstant(0.2);
    five.legendre.row(4).setConstant(0.1);
    ColumnOptics sparse = five;
    sparse.legendre.bottomRows(4).rightCols(3).setZero();

    ColumnOperator op(rays);
    ColumnSolution solution;

    SECTION("more moments than any earlier build") {
        op.build(small_optics(3));
        op.build(five);
        op.solve(0.6, transmission, solution);
        require_same(solution, solve_fresh(rays, five), 1e-14);
    }
    SECTION("a cap raised between builds") {
        op.set_max_source_legendre(2);
        op.build(five);
        REQUIRE(op.num_active(2) == 0);
        op.set_max_source_legendre(1000);
        op.build(five);
        REQUIRE(op.num_active(2) == 5 * 3);
        op.solve(0.6, transmission, solution);
        require_same(solution, solve_fresh(rays, five), 1e-14);
    }
    SECTION("sources at levels that had none") {
        op.build(sparse);
        REQUIRE(op.num_active(4) == 2);
        op.build(five);
        REQUIRE(op.num_active(4) == 5);
        op.solve(0.6, transmission, solution);
        require_same(solution, solve_fresh(rays, five), 1e-14);
    }
}

TEST_CASE("curved column assembly block size does not change the solution",
          "[curved_column]") {
    const RaySet rays(6372000.0, small_altitudes(), 4);
    const Eigen::Map<const Eigen::VectorXd> transmission(kTransmission.data(),
                                                         5);
    ColumnOptics optics = small_optics(5);
    optics.legendre.row(3).setConstant(0.2);
    optics.legendre.row(4).setConstant(0.1);
    optics.legendre.bottomRows(3).rightCols(2).setZero(); // some pruning
    const ColumnSolution expected = solve_fresh(rays, optics);

    // one node per block, and blocks of a few nodes that split levels
    for (std::size_t bytes : {std::size_t{1}, std::size_t{1000}}) {
        ColumnOperator op(rays);
        op.set_max_source_legendre(1000);
        op.set_assembly_bytes(bytes);
        op.build(optics);
        ColumnSolution solution;
        op.solve(0.6, transmission, solution);
        require_same(solution, expected, 1e-13);
    }
}

TEST_CASE("curved column first-order forcing does not need an l = 0 source",
          "[curved_column]") {
    const RaySet rays(6372000.0, small_altitudes(), 4);
    // beta_0 = 0 at level 2 (not a phase function, but a valid input) keeps
    // l = 0 out of the sources there; beta_1 and beta_2 still scatter the
    // direct beam at that level
    ColumnOptics zero = small_optics(3);
    zero.legendre(0, 2) = 0.0;
    ColumnOptics tiny = zero;
    tiny.legendre(0, 2) = 1e-10;

    ColumnOperator op(rays);
    op.build(zero);
    REQUIRE(op.num_active(0) == 5 * 3 - 1 + 4);
    require_same(solve_fresh(rays, zero), solve_fresh(rays, tiny), 1e-8);
}

TEST_CASE("curved column operator can be rebuilt", "[curved_column]") {
    const RaySet rays(6372000.0, small_altitudes(), 4);
    const Eigen::Map<const Eigen::VectorXd> transmission(kTransmission.data(),
                                                         5);

    // One operator and one solution reused across builds, as the engine does
    // per thread across wavelengths.  Every input build() uses differs
    // between the two builds (moments, extinction and so the sub-step grid,
    // ssa, albedo), so stale state from the first build would show.
    ColumnOptics five = small_optics(5);
    five.legendre.row(3).setConstant(0.2);
    five.legendre.row(4).setConstant(0.1);
    five.extinction *= 3.0;
    five.ssa *= 0.9;
    set_lambertian(five, 0.1, 4, 1);
    ColumnOperator op(rays);
    ColumnSolution solution;
    op.build(five);
    REQUIRE(op.num_legendre() == 5);
    op.solve(0.6, transmission, solution);
    REQUIRE(solution.psi.size() == 5);
    op.build(small_optics(3));
    REQUIRE(op.num_legendre() == 3);
    op.solve(0.6, transmission, solution);

    ColumnOperator fresh(rays);
    fresh.build(small_optics(3));
    REQUIRE(fresh.num_legendre() == 3);
    ColumnSolution expected;
    fresh.solve(0.6, transmission, expected);

    REQUIRE(solution.psi.size() == expected.psi.size());
    for (size_t m = 0; m < expected.psi.size(); ++m) {
        REQUIRE(solution.psi[m].rows() == expected.psi[m].rows());
        REQUIRE(solution.psi[m].cols() == expected.psi[m].cols());
        REQUIRE((solution.psi[m] - expected.psi[m]).cwiseAbs().maxCoeff() <=
                1e-15);
    }
    REQUIRE(ground_difference(solution, expected) <= 1e-14);
}

TEST_CASE("curved column solves several SZA columns at once",
          "[curved_column]") {
    const RaySet rays(6372000.0, small_altitudes(), 4);
    ColumnOptics optics = small_optics(5);
    optics.legendre.row(3).setConstant(0.2);
    optics.legendre.row(4).setConstant(0.1);
    ColumnOperator op(rays);
    op.set_tolerance(1e-14); // the columns share their Krylov spaces
    op.build(optics);

    const Eigen::Map<const Eigen::VectorXd> base(kTransmission.data(), 5);
    Eigen::VectorXd cos_sza(3);
    cos_sza << 0.6, 0.2, -0.1;
    Eigen::MatrixXd transmission(5, 3);
    transmission.col(0) = base;
    transmission.col(1) = base.array().pow(3.0).matrix();
    transmission.col(2).setZero(); // sun below the horizon: lit at the top
    transmission(4, 2) = 0.5;

    std::vector<ColumnSolution> batch;
    op.solve(cos_sza, transmission, batch);
    REQUIRE(batch.size() == 3);
    for (int k = 0; k < 3; ++k) {
        ColumnSolution single;
        op.solve(cos_sza(k), transmission.col(k), single);
        REQUIRE(batch[k].psi.size() == single.psi.size());
        const double scale = single.psi[0].cwiseAbs().maxCoeff();
        for (size_t m = 0; m < single.psi.size(); ++m) {
            REQUIRE(batch[k].psi[m].rows() == single.psi[m].rows());
            REQUIRE(batch[k].psi[m].cols() == single.psi[m].cols());
            REQUIRE((batch[k].psi[m] - single.psi[m]).cwiseAbs().maxCoeff() <=
                    1e-13 * scale);
        }
        REQUIRE(ground_difference(batch[k], single) <= 1e-13);
    }
    // the columns differ, so a mix-up between them would show above
    REQUIRE(std::abs(batch[0].psi[0](0, 0) - batch[1].psi[0](0, 0)) >
            1e-3 * std::abs(batch[0].psi[0](0, 0)));

    REQUIRE_THROWS_AS(op.solve(cos_sza, transmission.leftCols(2), batch),
                      std::invalid_argument);
    REQUIRE_THROWS_AS(op.solve(cos_sza, transmission.topRows(4), batch),
                      std::invalid_argument);
}

TEST_CASE("curved column caps the moments that multiply scatter",
          "[curved_column]") {
    const RaySet rays(6372000.0, small_altitudes(), 4);
    const Eigen::Map<const Eigen::VectorXd> transmission(kTransmission.data(),
                                                         5);
    ColumnOptics optics = small_optics(5);
    optics.legendre.row(3).setConstant(0.2);
    optics.legendre.row(4).setConstant(0.1);

    ColumnOperator uncapped(rays);
    uncapped.build(optics);
    ColumnSolution expected;
    uncapped.solve(0.6, transmission, expected);

    // A cap at or above the moments in use changes nothing
    ColumnOperator loose(rays);
    loose.set_max_source_legendre(5);
    loose.build(optics);
    REQUIRE(loose.num_active(0) == uncapped.num_active(0));
    ColumnSolution same;
    loose.solve(0.6, transmission, same);
    for (size_t m = 0; m < expected.psi.size(); ++m) {
        REQUIRE((same.psi[m] - expected.psi[m]).cwiseAbs().maxCoeff() == 0.0);
    }

    // Orders 3 and 4 scatter only once: modes 3 and 4 have no sources and
    // keep their first-order moments
    ColumnOperator capped(rays);
    capped.set_max_source_legendre(3);
    capped.build(optics);
    REQUIRE(capped.num_legendre() == 5);
    REQUIRE(capped.num_active(0) == 5 * 3 + 4);
    REQUIRE(capped.num_active(2) == 5);
    REQUIRE(capped.num_active(3) == 0);
    REQUIRE(capped.num_active(4) == 0);
    ColumnSolution solution;
    capped.solve(0.6, transmission, solution);
    REQUIRE(solution.psi.size() == 5);
    for (size_t m = 0; m < 5; ++m) {
        REQUIRE(solution.psi[m].rows() == 5);
        REQUIRE(solution.psi[m].cols() == static_cast<Eigen::Index>(5 - m));
        REQUIRE(solution.psi[m].allFinite());
        REQUIRE(solution.psi[m].cwiseAbs().maxCoeff() > 0.0);
    }
    // The isotropic moment loses only the multiple scattering through orders
    // 3 and 4
    const double scale = expected.psi[0].col(0).cwiseAbs().maxCoeff();
    REQUIRE((solution.psi[0].col(0) - expected.psi[0].col(0))
                .cwiseAbs()
                .maxCoeff() < 0.05 * scale);
    REQUIRE((solution.psi[0].col(0) - expected.psi[0].col(0))
                .cwiseAbs()
                .maxCoeff() > 0.0);

    REQUIRE_THROWS_AS(capped.set_max_source_legendre(0), std::invalid_argument);
}

TEST_CASE("curved column factorises only moments that scatter",
          "[curved_column]") {
    const RaySet rays(6372000.0, small_altitudes(), 4);
    const Eigen::Map<const Eigen::VectorXd> transmission(kTransmission.data(),
                                                         5);
    // Rayleigh-like moments (beta_1 = 0) everywhere, forward-peaked moments
    // in the lowest two levels only, and no scattering at the top level.
    ColumnOptics sparse = small_optics(5);
    sparse.legendre.row(1).setZero();
    sparse.legendre(1, 0) = 0.6;
    sparse.legendre(1, 1) = 0.6;
    sparse.legendre(3, 0) = 0.3;
    sparse.legendre(3, 1) = 0.3;
    sparse.legendre(4, 0) = 0.1;
    sparse.legendre(4, 1) = 0.1;
    sparse.ssa(4) = 0.0;

    ColumnOperator op(rays);
    op.build(sparse);
    REQUIRE(op.num_legendre() == 5);
    // m = 0: l = 0 and l = 2 on four levels, l = 1, 3, 4 on two, and
    // one surface unknown per core ray
    REQUIRE(op.num_active(0) == 4 + 4 + 3 * 2 + 4);
    REQUIRE(op.num_active(1) == 4 + 3 * 2);
    REQUIRE(op.num_active(3) == 2 * 2);
    REQUIRE(op.num_active(4) == 2);
    ColumnSolution pruned;
    op.solve(0.6, transmission, pruned);

    // The same atmosphere with tiny sources in place of the missing ones
    // (every ssa * beta_l about 1e-9), which keeps every moment in the
    // factorised system.
    ColumnOptics dense = sparse;
    for (int l = 0; l < 5; ++l) {
        for (int j = 0; j < 4; ++j) {
            if (dense.legendre(l, j) == 0.0) {
                dense.legendre(l, j) = 1e-9;
            }
        }
        if (dense.legendre(l, 4) == 0.0) {
            dense.legendre(l, 4) = 1.0;
        }
    }
    dense.ssa(4) = 1e-9;
    ColumnOperator full(rays);
    full.build(dense);
    REQUIRE(full.num_active(0) == 5 * 5 + 4);
    ColumnSolution expected;
    full.solve(0.6, transmission, expected);

    REQUIRE(pruned.psi.size() == expected.psi.size());
    for (size_t m = 0; m < expected.psi.size(); ++m) {
        const double scale = expected.psi[m].cwiseAbs().maxCoeff();
        REQUIRE(scale > 0.0);
        // every moment is returned, including those that do not scatter
        REQUIRE((pruned.psi[m] - expected.psi[m]).cwiseAbs().maxCoeff() <=
                1e-7 * scale);
    }
    REQUIRE(ground_difference(pruned, expected) <= 1e-7);
}

TEST_CASE("curved column vector operator with only a1 is the scalar one",
          "[curved_column]") {
    // Spec gate P1: without a2, a3 and b1 nothing polarises, so I equals the
    // scalar solution and Q and U are zero.
    const RaySet rays(6372000.0, small_altitudes(), 4);
    ColumnOptics optics = small_optics(3);
    const ColumnSolution scalar = solve_fresh(rays, optics);
    optics.a2.setZero(3, 5);
    optics.a3.setZero(3, 5);
    optics.b1.setZero(3, 5);
    ColumnOperator op(rays, 3);
    op.build(optics);
    ColumnSolution vector;
    op.solve(0.6, Eigen::Map<const Eigen::VectorXd>(kTransmission.data(), 5),
             vector);

    REQUIRE(vector.psi.size() == scalar.psi.size());
    for (size_t m = 0; m < scalar.psi.size(); ++m) {
        const int components = op.num_components(static_cast<int>(m));
        REQUIRE(components == (m == 0 ? 2 : 3));
        REQUIRE(vector.psi[m].rows() == scalar.psi[m].rows());
        REQUIRE(vector.psi[m].cols() == components * scalar.psi[m].cols());
        const double scale = scalar.psi[m].cwiseAbs().maxCoeff();
        for (Eigen::Index j = 0; j < scalar.psi[m].rows(); ++j) {
            for (Eigen::Index li = 0; li < scalar.psi[m].cols(); ++li) {
                REQUIRE(std::abs(vector.psi[m](j, li * components) -
                                 scalar.psi[m](j, li)) <= 1e-12 * scale);
                for (int s = 1; s < components; ++s) {
                    REQUIRE(vector.psi[m](j, li * components + s) == 0.0);
                }
            }
        }
    }
    REQUIRE(ground_difference(vector, scalar) <= 1e-12);
}

TEST_CASE("curved column vector operator rejects bad inputs",
          "[curved_column]") {
    const RaySet rays(6372000.0, small_altitudes(), 4);
    REQUIRE_THROWS_AS(ColumnOperator(rays, 2), std::invalid_argument);
    REQUIRE_THROWS_AS(ColumnOperator(rays, 4), std::invalid_argument);
    ColumnOperator op(rays, 3);
    REQUIRE(op.num_stokes() == 3);
    // a2, a3 and b1 are required, with the shape of legendre
    REQUIRE_THROWS_AS(op.build(small_optics(3)), std::invalid_argument);
    ColumnOptics optics = small_vector_optics(3);
    optics.b1.setZero(2, 5);
    REQUIRE_THROWS_AS(op.build(optics), std::invalid_argument);
    optics = small_vector_optics(3);
    optics.a3.setZero(3, 4);
    REQUIRE_THROWS_AS(op.build(optics), std::invalid_argument);
    // ... and ignored by the scalar operator
    ColumnOperator scalar(rays);
    REQUIRE(scalar.num_stokes() == 1);
    REQUIRE(scalar.num_components(0) == 1);
    REQUIRE_NOTHROW(scalar.build(optics));
}

TEST_CASE("curved column vector operator polarises with a2, a3 and b1",
          "[curved_column]") {
    const RaySet rays(6372000.0, small_altitudes(), 4);
    const ColumnSolution solution =
        solve_fresh(rays, small_vector_optics(3), 1000, 3);
    REQUIRE(solution.psi.size() == 3);
    // m = 0: (I, Q) per order, m >= 1: (I, Q, U)
    REQUIRE(solution.psi[0].cols() == 3 * 2);
    REQUIRE(solution.psi[1].cols() == 2 * 3);
    REQUIRE(solution.psi[2].cols() == 1 * 3);
    // Q of order 2 in mode 0, U of order 2 in modes 1 and 2
    REQUIRE(solution.psi[0].col(2 * 2 + 1).cwiseAbs().maxCoeff() > 0.0);
    REQUIRE(solution.psi[1].col(1 * 3 + 2).cwiseAbs().maxCoeff() > 0.0);
    REQUIRE(solution.psi[2].col(0 * 3 + 2).cwiseAbs().maxCoeff() > 0.0);
    // R and T vanish below order 2, so Q and U moments do too
    for (int m = 0; m < 2; ++m) {
        const int components = m == 0 ? 2 : 3;
        for (int l = m; l < 2; ++l) {
            for (int s = 1; s < components; ++s) {
                REQUIRE(
                    solution.psi[m].col((l - m) * components + s).isZero(0.0));
            }
        }
    }
}

TEST_CASE("curved column vector solution changes sign with b1",
          "[curved_column]") {
    // diag(1, -1, -1) commutes with Pi_l and turns b1 into -b1, so negating
    // b1 negates Q and U and leaves I unchanged.
    const RaySet rays(6372000.0, small_altitudes(), 4);
    ColumnOptics optics = small_vector_optics(3);
    const ColumnSolution plus = solve_fresh(rays, optics, 1000, 3);
    optics.b1 = -optics.b1;
    const ColumnSolution minus = solve_fresh(rays, optics, 1000, 3);
    for (size_t m = 0; m < plus.psi.size(); ++m) {
        const int components = m == 0 ? 2 : 3;
        const double scale = plus.psi[m].cwiseAbs().maxCoeff();
        for (Eigen::Index c = 0; c < plus.psi[m].cols(); ++c) {
            const double sign = c % components == 0 ? 1.0 : -1.0;
            REQUIRE((minus.psi[m].col(c) - sign * plus.psi[m].col(c))
                        .cwiseAbs()
                        .maxCoeff() <= 1e-12 * scale);
        }
    }
    REQUIRE(ground_difference(minus, plus) <= 1e-12);
}

TEST_CASE("curved column vector solution does not depend on bookkeeping",
          "[curved_column]") {
    const RaySet rays(6372000.0, small_altitudes(), 4);
    const ColumnSolution reference =
        solve_fresh(rays, small_vector_optics(3), 1000, 3);
    SECTION("assembly block size") {
        ColumnOperator op(rays, 3);
        op.set_assembly_bytes(1);
        op.build(small_vector_optics(3));
        ColumnSolution solution;
        op.solve(0.6,
                 Eigen::Map<const Eigen::VectorXd>(kTransmission.data(), 5),
                 solution);
        require_same(solution, reference, 1e-12);
    }
    SECTION("stored moments that are zero") {
        require_same(solve_fresh(rays, small_vector_optics(6), 1000, 3),
                     reference, 1e-12);
    }
    SECTION("a cap at the number of moments") {
        require_same(solve_fresh(rays, small_vector_optics(3), 3, 3), reference,
                     1e-12);
    }
}
