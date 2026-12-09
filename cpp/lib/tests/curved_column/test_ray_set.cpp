#include "../../curved_column/legendre.h"
#include "../../curved_column/ray_set.h"

#include <sasktran2/test_helper.h>

#include <cmath>
#include <limits>
#include <stdexcept>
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

    // general recurrence and m >= 2 start values, from scipy lpmv
    Eigen::VectorXd a(3);
    sasktran2::curved_column::pbar(6, 3, 0.3, a);
    REQUIRE(std::abs(a(2) - 0.06098594095478584) < 1e-13);
    Eigen::VectorXd b(3);
    sasktran2::curved_column::pbar(9, 6, -0.7, b);
    REQUIRE(std::abs(b(2) - 0.2726044404004848) < 1e-13);
}

TEST_CASE("curved column precomputed pbar recurrence matches pbar",
          "[curved_column]") {
    const int max_legendre = 40;
    const sasktran2::curved_column::PbarRecurrence recurrence(max_legendre);
    REQUIRE(recurrence.max_legendre() == max_legendre);
    for (const double mu : {-1.0, -0.73, -0.1, 0.0, 0.25, 0.999, 1.0}) {
        for (const int num_legendre : {1, 2, 3, 17, max_legendre}) {
            for (int m = 0; m < num_legendre; ++m) {
                Eigen::VectorXd expected(num_legendre - m);
                sasktran2::curved_column::pbar(num_legendre, m, mu, expected);
                std::vector<double> actual(num_legendre - m, -99.0);
                recurrence.evaluate(num_legendre, m, mu, actual.data());
                for (int i = 0; i < num_legendre - m; ++i) {
                    REQUIRE(std::abs(actual[i] - expected(i)) <=
                            1e-13 * std::max(1.0, std::abs(expected(i))));
                }
            }
        }
    }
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

TEST_CASE("curved column ray set keeps every k-th tangent ray",
          "[curved_column]") {
    const RaySet full(6372000.0, small_altitudes(), 4);
    const RaySet thin(6372000.0, small_altitudes(), 4, 2);

    // tangent rays 0, 2 and 4 (the topmost is always kept): 9 + 5 + 1
    // tangent nodes and 8 + 4 segments; the core rays are unchanged
    REQUIRE(thin.num_nodes() == 15 + 2 * 5 * 4);
    REQUIRE(thin.num_segments() == 12 + 32);
    for (int level = 0; level < 5; ++level) {
        double w = 0.0;
        double w_full = 0.0;
        bool horizontal = false;
        for (int node : thin.nodes_on_level()[level]) {
            w += thin.node_weight()[node];
            horizontal = horizontal || thin.node_mu()[node] == 0.0;
        }
        for (int node : full.nodes_on_level()[level]) {
            w_full += full.node_weight()[node];
        }
        // only the levels a kept ray is tangent to have a mu = 0 node
        REQUIRE(horizontal == (level % 2 == 0));
        REQUIRE(std::abs(w - w_full) < 1e-2);
    }
    REQUIRE_THROWS_AS(RaySet(6372000.0, small_altitudes(), 4, 0),
                      std::invalid_argument);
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
        if (reached[a]) {
            REQUIRE(a == rays.seg_to()[s - 1]);
        }
        const double p2 = rays.seg_p2()[s];
        const double r_a = rays.radii()(level_a);
        const double r_b = rays.radii()(level_b);
        const double t_a = rays.seg_t_from()[s];
        const double t_b = rays.seg_t_to()[s];
        REQUIRE(std::abs(std::sqrt(p2 + t_a * t_a) - r_a) < 1e-12 * r_a);
        REQUIRE(std::abs(std::sqrt(p2 + t_b * t_b) - r_b) < 1e-12 * r_b);
        REQUIRE(std::abs(rays.node_mu()[a] - t_a / r_a) < 1e-12);
        REQUIRE(std::abs(rays.node_mu()[b] - t_b / r_b) < 1e-12);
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

TEST_CASE("curved column ray set rejects invalid grids", "[curved_column]") {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    auto make = [](std::vector<double> alt, int num_core = 4,
                   double radius = 6372000.0) {
        Eigen::VectorXd altitudes =
            Eigen::Map<Eigen::VectorXd>(alt.data(), alt.size());
        return RaySet(radius, altitudes, num_core);
    };
    REQUIRE_THROWS_AS(make({0.0}), std::invalid_argument);
    REQUIRE_THROWS_AS(make({0.0, 1e3}, 0), std::invalid_argument);
    REQUIRE_THROWS_AS(make({1.0, 1e3}), std::invalid_argument);
    REQUIRE_THROWS_AS(make({0.0, 1e3, 1e3}), std::invalid_argument);
    REQUIRE_THROWS_AS(make({0.0, 2e3, 1e3}), std::invalid_argument);
    REQUIRE_THROWS_AS(make({0.0, nan, 2e3}), std::invalid_argument);
    REQUIRE_THROWS_AS(make({0.0, 1e3}, 4, 0.0), std::invalid_argument);
    REQUIRE_THROWS_AS(make({0.0, 1e3}, 4, nan), std::invalid_argument);
}
