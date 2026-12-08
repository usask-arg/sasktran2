#include "column_operator.h"

#include "legendre.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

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
                const double c = std::exp(-tau_after) * (-std::expm1(-dtau[q]));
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
        if (optics.extinction.size() != n) {
            throw std::invalid_argument("ColumnOperator::build requires "
                                        "extinction.size() == num_levels");
        }
        if (optics.ssa.size() != n) {
            throw std::invalid_argument(
                "ColumnOperator::build requires ssa.size() == num_levels");
        }
        if (optics.legendre.rows() < 1) {
            throw std::invalid_argument(
                "ColumnOperator::build requires legendre.rows() >= 1");
        }
        if (optics.legendre.cols() != n) {
            throw std::invalid_argument(
                "ColumnOperator::build requires legendre.cols() == num_levels");
        }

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

    void
    ColumnOperator::solve(double cos_sza,
                          const Eigen::Ref<const Eigen::VectorXd>& transmission,
                          ColumnSolution& solution) const {
        const int n = m_rays.num_levels();
        const int num_nodes = m_rays.num_nodes();
        const int num_legendre = m_num_legendre;
        if (transmission.size() != n) {
            throw std::invalid_argument("ColumnOperator::solve requires "
                                        "transmission.size() == num_levels");
        }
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
            Eigen::VectorXd rhs =
                Eigen::VectorXd::Zero(core + (m == 0 ? 1 : 0));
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
