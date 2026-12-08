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
    REQUIRE(std::abs(solution.ground_radiance_diffuse - 1.227245667579857e-02) <
            1e-10);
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
