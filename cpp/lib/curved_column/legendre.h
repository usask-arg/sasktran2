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

        /** out[l - m] = pbar(l, m, mu) for l = m .. num_legendre - 1;
         *  requires num_legendre <= max_legendre(). */
        void evaluate(int num_legendre, int m, double mu, double* out) const {
            if (m >= num_legendre) {
                return;
            }
            eigen_assert(num_legendre <= m_max);
            const double s = std::sqrt(std::max(0.0, 1.0 - mu * mu));
            double pmm = m_start[m];
            for (int k = 0; k < m; ++k) {
                pmm *= s;
            }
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
