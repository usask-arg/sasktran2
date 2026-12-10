// Ladder correction support of ColumnOperator: column forcing, a streaming
// source given at the nodes, and the node radiance of a field.  See
// docs/specs/2026-12-09-curved-column-2d-ladder-design.md, section 4.

#include "column_operator.h"

#include <cmath>
#include <stdexcept>

namespace sasktran2::curved_column {
    namespace {
        void require_scalar(int num_stokes, bool built) {
            if (num_stokes != 1) {
                throw std::logic_error(
                    "the curved-column ladder correction is scalar only");
            }
            if (!built) {
                throw std::logic_error(
                    "the curved-column ladder correction requires a "
                    "successful build()");
            }
        }
    } // namespace

    Eigen::VectorXd ColumnOperator::slot_streaming() const {
        Eigen::VectorXd out(m_rays.num_nodes());
        const auto& mu = m_rays.node_mu();
        const auto& level = m_rays.node_level();
        for (int node = 0; node < m_rays.num_nodes(); ++node) {
            const double s =
                std::sqrt(std::max(0.0, 1.0 - mu[node] * mu[node]));
            out(m_node_slot[node]) = s / m_rays.radii()(level[node]);
        }
        return out;
    }

    void ColumnOperator::field_radiance(int m, const Eigen::MatrixXd& u,
                                        const Eigen::MatrixXd& first,
                                        const RowMatrix& extra,
                                        RowMatrix& radiance) const {
        const int n = m_rays.num_levels();
        const int lm = m_num_legendre - m;
        const int ns = num_source_orders(m);
        const int cols = static_cast<int>(u.cols());
        // D u for the orders that scatter, plus the extra moment sources
        Eigen::MatrixXd sigma =
            first.size() > 0 ? first : Eigen::MatrixXd::Zero(n * lm, cols);
        for (int level = 0; level < n; ++level) {
            for (int li = 0; li < ns; ++li) {
                const double scatter = m_ssa(level) * m_legendre(m + li, level);
                if (scatter == 0.0) {
                    continue;
                }
                sigma.row(level * lm + li) += scatter * u.row(level * lm + li);
            }
        }
        // the surface: R g plus the extra boundary
        RowMatrix boundary;
        if (m < m_surface_modes) {
            boundary = m_reflection[m] * u.bottomRows(surface_rows(m));
            if (extra.size() > 0) {
                boundary += extra;
            }
        } else if (extra.size() > 0) {
            boundary = extra;
        }
        sweep(SweepTerms{m, lm, 1, false}, sigma, boundary, nullptr, nullptr,
              nullptr, &radiance, nullptr);
    }

    void ColumnOperator::solve_column_forcing(
        const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
        const Eigen::Ref<const Eigen::MatrixXd>& transmission,
        std::vector<ColumnSolution>& solutions,
        std::vector<RowMatrix>* node_radiance) const {
        require_scalar(m_num_stokes, m_built);
        const int n = m_rays.num_levels();
        const int num_legendre = m_num_legendre;
        const int cols = static_cast<int>(cos_sza.size());
        if (transmission.rows() != n || transmission.cols() != cols) {
            throw std::invalid_argument(
                "ColumnOperator::solve_column_forcing requires transmission "
                "to be num_levels x cos_sza.size()");
        }
        for (int m = 0; m < m_surface_modes; ++m) {
            if (m_brdf_solar[m].cols() != cols && m_brdf_solar[m].cols() != 1) {
                throw std::invalid_argument(
                    "ColumnOperator::solve_column_forcing requires brdf_solar "
                    "with one column per cos_sza, or a single column");
            }
        }
        solutions.resize(cols);
        for (auto& solution : solutions) {
            solution.psi.resize(num_legendre);
            solution.ground.resize(m_surface_modes);
        }
        if (node_radiance != nullptr) {
            node_radiance->resize(num_legendre);
        }
        Eigen::MatrixXd rhs;
        RowMatrix radiance;
        for (int m = 0; m < num_legendre; ++m) {
            const int lm = num_legendre - m;
            const Eigen::MatrixXd coefficients =
                forcing_coefficients(m, cos_sza);
            // s_l^m(level) = c_l^m ssa beta_l T, all orders: the last
            // scattering towards a node keeps every order
            Eigen::MatrixXd first(n * lm, cols);
            for (int level = 0; level < n; ++level) {
                for (int li = 0; li < lm; ++li) {
                    const double scatter =
                        m_ssa(level) * m_legendre(m + li, level);
                    for (int k = 0; k < cols; ++k) {
                        first(level * lm + li, k) = coefficients(k, li) *
                                                    scatter *
                                                    transmission(level, k);
                    }
                }
            }
            const RowMatrix direct =
                m < m_surface_modes
                    ? direct_boundary(m, cos_sza, transmission, m_brdf_solar[m])
                    : RowMatrix();
            sweep(SweepTerms{m, lm, 1, false}, first, direct, nullptr, nullptr,
                  nullptr, &radiance, nullptr);
            project(m, radiance, cols, rhs);
            const Eigen::MatrixXd u = apply_inverse(m, rhs);
            for (int k = 0; k < cols; ++k) {
                solutions[k].psi[m] =
                    Eigen::Map<const RowMatrix>(u.col(k).data(), n, lm);
                if (m < m_surface_modes) {
                    solutions[k].ground[m] =
                        u.col(k).segment(n * lm, surface_rows(m));
                }
            }
            if (node_radiance != nullptr) {
                field_radiance(m, u, first, direct, (*node_radiance)[m]);
            }
        }
    }

    void ColumnOperator::solve_node_source(
        const std::vector<RowMatrix>& source,
        std::vector<ColumnSolution>& solutions,
        std::vector<RowMatrix>* node_radiance) const {
        require_scalar(m_num_stokes, m_built);
        const int n = m_rays.num_levels();
        const int modes =
            std::min(static_cast<int>(source.size()), m_num_legendre);
        const int cols = modes > 0 ? static_cast<int>(source[0].cols()) : 0;
        const int num_nodes = m_rays.num_nodes();
        for (int m = 0; m < modes; ++m) {
            if (source[m].rows() != num_nodes || source[m].cols() != cols) {
                throw std::invalid_argument(
                    "ColumnOperator::solve_node_source requires every source "
                    "to be num_nodes x columns");
            }
        }

        // Path integrals of exp(-tau to the segment end) against the
        // source at the two ends, linear in path: per sub-step q of length
        // dt, int exp(-tau) dt = c_q dt / dtau_q (its exp(-tau_after) dt as
        // dtau_q -> 0), at the fraction x_q = (q + 1/2) / n of the segment.
        const int num_segments = m_rays.num_segments();
        std::vector<double> weight_from(num_segments);
        std::vector<double> weight_to(num_segments);
        for (int s = 0; s < num_segments; ++s) {
            const int j0 = m_rays.seg_layer()[s];
            const double k0 = m_extinction(j0);
            const double dk = m_extinction(j0 + 1) - k0;
            const double dt = m_seg_dt[s];
            const int q0 = m_seg_ptr[s];
            const int q1 = m_seg_ptr[s + 1];
            double wa = 0.0;
            double wb = 0.0;
            for (int q = q0; q < q1; ++q) {
                const double dtau = (k0 + dk * m_sub_frac[q]) * dt;
                const double w =
                    dtau > 1e-10 ? m_sub_c[q] * dt / dtau : m_sub_dc[q] * dt;
                const double x = (q - q0 + 0.5) / (q1 - q0);
                wa += w * (1.0 - x);
                wb += w * x;
            }
            weight_from[s] = wa;
            weight_to[s] = wb;
        }

        solutions.resize(cols);
        for (auto& solution : solutions) {
            solution.psi.resize(modes);
            solution.ground.resize(std::min(modes, m_surface_modes));
        }
        if (node_radiance != nullptr) {
            node_radiance->resize(modes);
        }
        const int num_rays = static_cast<int>(m_ray_start.size()) - 1;
        RowMatrix forced;
        RowMatrix scattered;
        Eigen::MatrixXd rhs;
        Eigen::RowVectorXd path(cols);
        for (int m = 0; m < modes; ++m) {
            const int lm = m_num_legendre - m;
            const RowMatrix& e = source[m];
            // the source along every ray, nothing entering
            forced.setZero(num_nodes, cols);
            for (int ray = 0; ray < num_rays; ++ray) {
                const int first = m_ray_start[ray];
                const int last = m_ray_start[ray + 1];
                path.setZero();
                for (int s = first; s < last; ++s) {
                    const int a = m_node_slot[m_rays.seg_from()[s]];
                    const int b = m_node_slot[m_rays.seg_to()[s]];
                    path = m_seg_trans[s] * path + weight_from[s] * e.row(a) +
                           weight_to[s] * e.row(b);
                    forced.row(b) = path;
                }
            }
            project(m, forced, cols, rhs);
            const Eigen::MatrixXd u = apply_inverse(m, rhs);
            for (int k = 0; k < cols; ++k) {
                solutions[k].psi[m] =
                    Eigen::Map<const RowMatrix>(u.col(k).data(), n, lm);
                if (m < m_surface_modes) {
                    solutions[k].ground[m] =
                        u.col(k).segment(n * lm, surface_rows(m));
                }
            }
            if (node_radiance != nullptr) {
                field_radiance(m, u, Eigen::MatrixXd(), RowMatrix(), scattered);
                (*node_radiance)[m] = forced + scattered;
            }
        }
    }
} // namespace sasktran2::curved_column
