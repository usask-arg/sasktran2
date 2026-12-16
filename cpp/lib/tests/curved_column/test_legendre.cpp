#include "../../curved_column/legendre.h"

#include <sasktran2/math/wigner.h>
#include <sasktran2/test_helper.h>
#include <sktran_disco/sktran_do.h>
#include <sktran_disco/sktran_do_lpproduct.h>

#include <cmath>
#include <vector>

using sasktran2::curved_column::GeneralisedRecurrence;

namespace {
    constexpr double kPi = 3.14159265358979323846;
    const std::vector<double> kMu = {-0.999, -0.6, -0.1, 0.0, 0.3, 0.8, 0.9999};

    struct Functions {
        std::vector<double> p, r, t;
    };

    Functions evaluate(const GeneralisedRecurrence& recurrence,
                       int num_legendre, int m, double mu) {
        Functions f;
        f.p.assign(num_legendre - m, 0.0);
        f.r.assign(num_legendre - m, 0.0);
        f.t.assign(num_legendre - m, 0.0);
        recurrence.evaluate(num_legendre, m, mu, f.p.data(), f.r.data(),
                            f.t.data());
        return f;
    }

    /** Pi_l = [[P, 0, 0], [0, R, -T], [0, -T, R]] */
    Eigen::Matrix3d pi_matrix(const Functions& f, int li) {
        Eigen::Matrix3d pi = Eigen::Matrix3d::Zero();
        pi(0, 0) = f.p[li];
        pi(1, 1) = f.r[li];
        pi(2, 2) = f.r[li];
        pi(1, 2) = -f.t[li];
        pi(2, 1) = -f.t[li];
        return pi;
    }

    /** B_l = [[a1, b1, 0], [b1, a2, 0], [0, 0, a3]] with stored b1 */
    Eigen::Matrix3d greek_matrix(double a1, double a2, double a3, double b1) {
        Eigen::Matrix3d b = Eigen::Matrix3d::Zero();
        b(0, 0) = a1;
        b(1, 1) = a2;
        b(2, 2) = a3;
        b(0, 1) = b1;
        b(1, 0) = b1;
        return b;
    }
} // namespace

TEST_CASE("curved column P equals the normalised associated Legendre function",
          "[curved_column]") {
    const int num_legendre = 24;
    const GeneralisedRecurrence recurrence(num_legendre);
    Eigen::VectorXd expected(num_legendre);
    for (int m = 0; m < num_legendre; ++m) {
        for (double mu : kMu) {
            const Functions f = evaluate(recurrence, num_legendre, m, mu);
            sasktran2::curved_column::pbar(num_legendre, m, mu,
                                           expected.head(num_legendre - m));
            for (int li = 0; li < num_legendre - m; ++li) {
                REQUIRE(std::abs(f.p[li] - expected(li)) < 1e-14);
            }
        }
    }
}

TEST_CASE("curved column R and T match the Wigner d functions",
          "[curved_column]") {
    const int num_legendre = 24;
    const GeneralisedRecurrence recurrence(num_legendre);
    for (int m = 0; m <= 6; ++m) {
        sasktran2::math::WignerDCalculator plus(m, 2);
        sasktran2::math::WignerDCalculator minus(m, -2);
        for (double mu : kMu) {
            const Functions f = evaluate(recurrence, num_legendre, m, mu);
            const double theta = std::acos(mu);
            for (int l = m; l < num_legendre; ++l) {
                const double dp = plus.d(theta, l);
                const double dm = minus.d(theta, l);
                CAPTURE(m, l, mu);
                REQUIRE(std::abs(f.r[l - m] + 0.5 * (dp + dm)) < 1e-12);
                REQUIRE(std::abs(f.t[l - m] + 0.5 * (dp - dm)) < 1e-12);
                if (l < 2) {
                    REQUIRE(f.r[l - m] == 0.0);
                    REQUIRE(f.t[l - m] == 0.0);
                }
                if (m == 0) {
                    REQUIRE(f.t[l - m] == 0.0);
                }
            }
        }
    }
}

TEST_CASE("curved column R and T stay normalised at high orders",
          "[curved_column]") {
    // d^l_{m,+-2} = -(R +- T) are orthogonal in l with
    // int_{-1}^{1} (d^l_{m,n})^2 dmu = 2 / (2l + 1).  The square is a
    // polynomial of degree 2l, so Gauss-Legendre with num_legendre nodes is
    // exact.  Checked up to m = 250, past where the factorials in the
    // starting values overflow (m of about 135); WignerDCalculator overflows
    // there too, so it cannot be the reference.
    const int num_legendre = 300;
    const GeneralisedRecurrence recurrence(num_legendre);
    Eigen::VectorXd nodes, weights;
    sasktran2::curved_column::gauss_legendre_unit(num_legendre, nodes, weights);
    for (int m : {0, 1, 2, 7, 60, 134, 135, 136, 200, 250}) {
        const int lm = num_legendre - m;
        Eigen::VectorXd plus = Eigen::VectorXd::Zero(lm);
        Eigen::VectorXd minus = Eigen::VectorXd::Zero(lm);
        for (int side = 0; side < 2; ++side) {
            for (int q = 0; q < num_legendre; ++q) {
                // nodes on (0, 1) mapped to (-1, 0) and (0, 1)
                const double mu = side == 0 ? nodes(q) : -nodes(q);
                const Functions f = evaluate(recurrence, num_legendre, m, mu);
                for (int li = 0; li < lm; ++li) {
                    REQUIRE(std::isfinite(f.r[li]));
                    REQUIRE(std::isfinite(f.t[li]));
                    plus(li) += weights(q) * std::pow(f.r[li] + f.t[li], 2);
                    minus(li) += weights(q) * std::pow(f.r[li] - f.t[li], 2);
                }
            }
        }
        for (int l = std::max(m, 2); l < num_legendre; ++l) {
            CAPTURE(m, l);
            REQUIRE(std::abs(plus(l - m) * (2 * l + 1) / 2.0 - 1.0) < 1e-10);
            REQUIRE(std::abs(minus(l - m) * (2 * l + 1) / 2.0 - 1.0) < 1e-10);
        }
    }
}

TEST_CASE("curved column Pi B Pi is the discrete-ordinates triple product",
          "[curved_column]") {
    // Discrete ordinates stores -b1 (sktran_do_layerarray.cpp); with that
    // sign lp_triple_product equals Pi_l(mu1) B_l Pi_l(mu2) for every l, m.
    const int num_legendre = 12;
    const GeneralisedRecurrence recurrence(num_legendre);
    const double a1 = 0.9, a2 = 0.7, a3 = -0.4, b1 = 0.3;
    for (int m = 0; m < num_legendre; ++m) {
        for (double mu1 : {-0.7, 0.2, 0.95}) {
            for (double mu2 : {-0.4, 0.5}) {
                const Functions f1 = evaluate(recurrence, num_legendre, m, mu1);
                const Functions f2 = evaluate(recurrence, num_legendre, m, mu2);
                for (int l = m; l < num_legendre; ++l) {
                    const Eigen::Matrix3d ours = pi_matrix(f1, l - m) *
                                                 greek_matrix(a1, a2, a3, b1) *
                                                 pi_matrix(f2, l - m);

                    sasktran_disco::LegendreCoefficient<3> coeff;
                    coeff.a1 = a1;
                    coeff.a2 = a2;
                    coeff.a3 = a3;
                    coeff.b1 = -b1;
                    sasktran_disco::LegendrePhaseContainer<3> lp1, lp2;
                    lp1.fill(m, l, mu1);
                    lp2.fill(m, l, mu2);
                    Eigen::Matrix3d theirs = Eigen::Matrix3d::Zero();
                    sasktran_disco::lp_triple_product<3, -1, false>(
                        coeff, lp1, lp2, l, m, theirs);
                    CAPTURE(m, l, mu1, mu2);
                    REQUIRE((ours - theirs).cwiseAbs().maxCoeff() < 1e-12);
                }
            }
        }
    }
}

TEST_CASE("curved column mode sum gives Rayleigh single scattering",
          "[curved_column]") {
    // Unpolarised sunlight propagating at zenith cosine -mu0, azimuth 0,
    // scattered into (mu, phi): sum_m (2 - delta_m0) / (4 pi)
    // Pi_l(mu) B_l Pi_l(-mu0) e_I, with I and Q on cos(m phi) and U on
    // sin(m phi), is the first column of the Rayleigh phase matrix / 4 pi in
    // the meridian frame: I = 3/4 (1 + cos^2) / (4 pi), and a degree of
    // polarisation sin^2 / (1 + cos^2) whatever the frame.
    const int num_legendre = 3;
    const GeneralisedRecurrence recurrence(num_legendre);
    const std::vector<double> a1 = {1.0, 0.0, 0.5};
    const std::vector<double> a2 = {0.0, 0.0, 3.0};
    const std::vector<double> b1 = {0.0, 0.0, std::sqrt(6.0) / 2.0};
    for (double mu0 : {0.2, 0.6, 0.95}) {
        for (double mu : {-0.9, -0.3, 0.0, 0.4, 0.85}) {
            for (double phi : {0.0, 0.7, 1.9, kPi, 4.0}) {
                Eigen::Vector3d stokes = Eigen::Vector3d::Zero();
                for (int m = 0; m < num_legendre; ++m) {
                    const Functions f =
                        evaluate(recurrence, num_legendre, m, mu);
                    const Functions f0 =
                        evaluate(recurrence, num_legendre, m, -mu0);
                    Eigen::Vector3d mode = Eigen::Vector3d::Zero();
                    for (int l = m; l < num_legendre; ++l) {
                        mode += pi_matrix(f, l - m) *
                                greek_matrix(a1[l], a2[l], 0.0, b1[l]) *
                                pi_matrix(f0, l - m) * Eigen::Vector3d::UnitX();
                    }
                    const double norm = (m == 0 ? 1.0 : 2.0) / (4.0 * kPi);
                    stokes(0) += norm * std::cos(m * phi) * mode(0);
                    stokes(1) += norm * std::cos(m * phi) * mode(1);
                    stokes(2) += norm * std::sin(m * phi) * mode(2);
                }
                const double cos_scat =
                    -mu * mu0 + std::sqrt(1.0 - mu * mu) *
                                    std::sqrt(1.0 - mu0 * mu0) * std::cos(phi);
                const double c2 = cos_scat * cos_scat;
                CAPTURE(mu0, mu, phi);
                REQUIRE(std::abs(stokes(0) - 0.75 * (1.0 + c2) / (4.0 * kPi)) <
                        1e-12);
                const double dop = std::hypot(stokes(1), stokes(2)) / stokes(0);
                REQUIRE(std::abs(dop - (1.0 - c2) / (1.0 + c2)) < 1e-12);
            }
        }
    }
}
