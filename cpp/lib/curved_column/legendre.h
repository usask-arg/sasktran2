#pragma once

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <vector>

namespace sasktran2::curved_column {
    /** Normalised associated Legendre functions
     *  pbar(l, m, mu) = sqrt((l-m)!/(l+m)!) P_l^m(mu), l = m .. num_legendre-1,
     *  with the Condon-Shortley phase (scipy.special.lpmv convention).
     *  out(l - m) receives pbar(l, m, mu); out must hold num_legendre - m
     *  values.
     */
    inline void pbar(int num_legendre, int m, double mu,
                     Eigen::Ref<Eigen::VectorXd> out) {
        if (m >= num_legendre) {
            return;
        }
        eigen_assert(out.size() >= num_legendre - m);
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

    /** pbar() with the recurrence coefficients precomputed for orders below
     *  max_legendre, for repeated evaluation. */
    class PbarRecurrence {
      public:
        explicit PbarRecurrence(int max_legendre) : m_max(max_legendre) {
            m_start.resize(max_legendre);
            m_a.resize(max_legendre * max_legendre);
            m_b.resize(max_legendre * max_legendre);
            double start = 1.0;
            for (int m = 0; m < max_legendre; ++m) {
                if (m > 0) {
                    start *= -std::sqrt((2.0 * m - 1.0) / (2.0 * m));
                }
                m_start[m] = start;
                for (int l = m + 2; l < max_legendre; ++l) {
                    const double d =
                        std::sqrt(static_cast<double>((l - m) * (l + m)));
                    m_a[m * max_legendre + l] = (2.0 * l - 1.0) / d;
                    m_b[m * max_legendre + l] =
                        std::sqrt(
                            static_cast<double>((l + m - 1) * (l - m - 1))) /
                        d;
                }
            }
        }

        int max_legendre() const { return m_max; }

        /** pbar(m, m, mu) = start(m) sin^m; pbar(m + 1, m) = mu sqrt(2m + 1)
         *  pbar(m, m); pbar(l, m) = a(m, l) mu pbar(l - 1, m) - b(m, l)
         *  pbar(l - 2, m) for l >= m + 2. */
        double start(int m) const { return m_start[m]; }
        double a(int m, int l) const { return m_a[m * m_max + l]; }
        double b(int m, int l) const { return m_b[m * m_max + l]; }

        /** out[l - m] = pbar(l, m, mu) for l = m .. num_legendre - 1;
         *  requires num_legendre <= max_legendre(). */
        void evaluate(int num_legendre, int m, double mu, double* out) const {
            if (m >= num_legendre) {
                return;
            }
            const double s = std::sqrt(std::max(0.0, 1.0 - mu * mu));
            double power = 1.0;
            for (int k = 0; k < m; ++k) {
                power *= s;
            }
            evaluate_sectoral(num_legendre, m, mu, power, out);
        }

        /** evaluate() with s_power = (1 - mu^2)^(m / 2) given, for callers
         *  that loop over m at one mu. */
        void evaluate_sectoral(int num_legendre, int m, double mu,
                               double s_power, double* out) const {
            if (m >= num_legendre) {
                return;
            }
            eigen_assert(num_legendre <= m_max);
            const double pmm = m_start[m] * s_power;
            out[0] = pmm;
            if (num_legendre - m > 1) {
                out[1] = mu * std::sqrt(2.0 * m + 1.0) * pmm;
            }
            const double* a = m_a.data() + m * m_max;
            const double* b = m_b.data() + m * m_max;
            for (int l = m + 2; l < num_legendre; ++l) {
                out[l - m] = a[l] * mu * out[l - m - 1] - b[l] * out[l - m - 2];
            }
        }

      private:
        int m_max;
        std::vector<double> m_start; /**< prod_k -sqrt((2k-1)/(2k)) */
        std::vector<double> m_a;     /**< [m * max + l] */
        std::vector<double> m_b;
    };

    /** Generalised spherical functions of one azimuthal order m for the
     *  Stokes vector (I, Q, U) in the meridian frame, as discrete ordinates
     *  defines them (LegendrePhaseContainer<3>::fill in
     *  sktran_do_polarization_types.h), for l = m .. num_legendre - 1:
     *    p[l - m] = d^l_{m,0}(theta) = pbar(l, m, mu),
     *    r[l - m] = -(d^l_{m,2}(theta) + d^l_{m,-2}(theta)) / 2,
     *    t[l - m] = -(d^l_{m,2}(theta) - d^l_{m,-2}(theta)) / 2,
     *  with mu = cos(theta).  r and t are zero for l < 2 and t for m = 0.
     *  d^l_{m,+-2} come from the upward recurrence of
     *  sasktran2::math::WignerDCalculator (Mishchenko F.4.1) with its
     *  coefficients precomputed.
     */
    class GeneralisedRecurrence {
      public:
        explicit GeneralisedRecurrence(int max_legendre)
            : m_pbar(max_legendre), m_max(max_legendre) {
            for (int k = 0; k < 2; ++k) {
                const int n = k == 0 ? 2 : -2;
                m_start[k].assign(max_legendre, 0.0);
                m_a[k].assign(max_legendre * max_legendre, 0.0);
                m_b[k].assign(max_legendre * max_legendre, 0.0);
                m_c[k].assign(max_legendre * max_legendre, 0.0);
                for (int m = 0; m < max_legendre; ++m) {
                    const int l0 = std::max(m, 2);
                    // d^{l0}_{m,n} = zeta 2^-l0 sqrt((2 l0)! / (|m-n|! |m+n|!))
                    //                (1 - x)^(|m-n|/2) (1 + x)^(|m+n|/2).
                    // |m-n| + |m+n| = 2 l0, so the constant is
                    // sqrt(C(2 l0, |m-n|) / 2^(2 l0)) <= 1, evaluated in logs:
                    // the factorials overflow from l0 of about 135.
                    const int minus = std::abs(m - n);
                    const int plus = std::abs(m + n);
                    const double log_constant =
                        0.5 * (std::lgamma(2.0 * l0 + 1.0) -
                               std::lgamma(minus + 1.0) -
                               std::lgamma(plus + 1.0)) -
                        l0 * std::log(2.0);
                    const double zeta =
                        (n >= m || (m - n) % 2 == 0) ? 1.0 : -1.0;
                    m_start[k][m] = zeta * std::exp(log_constant);
                    for (int l = l0 + 1; l < max_legendre; ++l) {
                        const double scale =
                            1.0 / ((l - 1) * std::sqrt(double(l * l - m * m)) *
                                   std::sqrt(double(l * l - n * n)));
                        m_a[k][m * max_legendre + l] =
                            scale * (2 * l - 1) * l * (l - 1);
                        m_b[k][m * max_legendre + l] =
                            scale * (2 * l - 1) * n * m;
                        m_c[k][m * max_legendre + l] =
                            scale * l *
                            std::sqrt(double((l - 1) * (l - 1) - m * m)) *
                            std::sqrt(double((l - 1) * (l - 1) - n * n));
                    }
                }
            }
        }

        int max_legendre() const { return m_max; }

        const PbarRecurrence& pbar() const { return m_pbar; }
        /** d^l_{m,n} for n = +2 (k = 0) and -2 (k = 1): at l0 = max(m, 2)
         *  start(k, m) sqrt(1 - mu)^|m - n| sqrt(1 + mu)^|m + n|, then
         *  d^l = (a mu - b) d^{l-1} - c d^{l-2}. */
        double start(int k, int m) const { return m_start[k][m]; }
        double a(int k, int m, int l) const { return m_a[k][m * m_max + l]; }
        double b(int k, int m, int l) const { return m_b[k][m * m_max + l]; }
        double c(int k, int m, int l) const { return m_c[k][m * m_max + l]; }

        /** Requires num_legendre <= max_legendre(); p, r and t must hold
         *  num_legendre - m values each. */
        void evaluate(int num_legendre, int m, double mu, double* p, double* r,
                      double* t) const {
            if (m >= num_legendre) {
                return;
            }
            const double s = std::sqrt(std::max(0.0, 1.0 - mu * mu));
            const double s_minus = std::sqrt(std::max(0.0, 1.0 - mu));
            const double s_plus = std::sqrt(std::max(0.0, 1.0 + mu));
            evaluate_powers(
                num_legendre, m, mu, ipow(s, m), ipow(s_minus, std::abs(m - 2)),
                ipow(s_plus, std::abs(m + 2)), ipow(s_minus, std::abs(m + 2)),
                ipow(s_plus, std::abs(m - 2)), p, r, t);
        }

        /** evaluate() with the powers given: s_power = sin^m, and for
         *  d^l_{m,2} minus_a = sqrt(1 - mu)^|m - 2|, plus_a = sqrt(1 +
         *  mu)^|m + 2|, for d^l_{m,-2} minus_b = sqrt(1 - mu)^|m + 2|,
         *  plus_b = sqrt(1 + mu)^|m - 2|. */
        void evaluate_powers(int num_legendre, int m, double mu, double s_power,
                             double minus_a, double plus_a, double minus_b,
                             double plus_b, double* p, double* r,
                             double* t) const {
            if (m >= num_legendre) {
                return;
            }
            eigen_assert(num_legendre <= m_max);
            m_pbar.evaluate_sectoral(num_legendre, m, mu, s_power, p);
            const int l0 = std::max(m, 2);
            for (int l = m; l < std::min(l0, num_legendre); ++l) {
                r[l - m] = 0.0;
                t[l - m] = 0.0;
            }
            if (l0 >= num_legendre) {
                return;
            }
            double previous[2] = {0.0, 0.0};
            double current[2] = {m_start[0][m] * minus_a * plus_a,
                                 m_start[1][m] * minus_b * plus_b};
            for (int l = l0;; ++l) {
                r[l - m] = -0.5 * (current[0] + current[1]);
                t[l - m] = -0.5 * (current[0] - current[1]);
                if (l + 1 >= num_legendre) {
                    break;
                }
                for (int k = 0; k < 2; ++k) {
                    const int index = m * m_max + l + 1;
                    const double next =
                        (m_a[k][index] * mu - m_b[k][index]) * current[k] -
                        m_c[k][index] * previous[k];
                    previous[k] = current[k];
                    current[k] = next;
                }
            }
        }

      private:
        static double ipow(double x, int k) {
            double result = 1.0;
            for (int i = 0; i < k; ++i) {
                result *= x;
            }
            return result;
        }

        PbarRecurrence m_pbar;
        int m_max;
        /** [0]: n = +2, [1]: n = -2.  m_start[k][m] is d^{l0}_{m,n} without
         *  its mu-dependent factor; m_a, m_b, m_c[k][m * max + l] give
         *  d^l = (a mu - b) d^{l-1} - c d^{l-2}. */
        std::vector<double> m_start[2];
        std::vector<double> m_a[2];
        std::vector<double> m_b[2];
        std::vector<double> m_c[2];
    };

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
