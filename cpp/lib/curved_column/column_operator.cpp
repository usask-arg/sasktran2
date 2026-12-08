#include "column_operator.h"

#include "legendre.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace sasktran2::curved_column {
    namespace {
        constexpr double kPi = 3.14159265358979323846;
    } // namespace

    ColumnOperator::ColumnOperator(const RaySet& rays, double max_step,
                                   double max_dtau)
        : m_rays(rays), m_max_step(max_step), m_max_dtau(max_dtau) {
        m_is_ground_out.assign(rays.num_nodes(), 0);
        for (int c = 0; c < rays.num_core(); ++c) {
            m_is_ground_out[rays.ground_out()[c]] = 1;
        }
        m_node_slot.assign(rays.num_nodes(), -1);
        m_level_ptr.assign(1, 0);
        for (const auto& nodes : rays.nodes_on_level()) {
            m_level_ptr.push_back(m_level_ptr.back());
            for (int node : nodes) {
                m_node_slot[node] = m_level_ptr.back()++;
            }
        }
        if (static_cast<int>(m_level_ptr.size()) != rays.num_levels() + 1 ||
            m_level_ptr.back() != rays.num_nodes() ||
            std::find(m_node_slot.begin(), m_node_slot.end(), -1) !=
                m_node_slot.end()) {
            throw std::invalid_argument(
                "ColumnOperator requires every node on exactly one level");
        }
        m_slot_half_weight.resize(rays.num_nodes());
        for (int node = 0; node < rays.num_nodes(); ++node) {
            m_slot_half_weight(m_node_slot[node]) =
                0.5 * rays.node_weight()[node];
        }
        m_ground_in_slot.resize(rays.num_core());
        for (int c = 0; c < rays.num_core(); ++c) {
            m_ground_in_slot[c] = m_node_slot[rays.ground_in()[c]];
        }
    }

    void ColumnOperator::build_node_pbar(int num_legendre) {
        Eigen::VectorXd values(num_legendre);
        m_node_pbar.resize(num_legendre);
        for (int m = 0; m < num_legendre; ++m) {
            m_node_pbar[m].resize(m_rays.num_nodes(), num_legendre - m);
            for (int node = 0; node < m_rays.num_nodes(); ++node) {
                pbar(num_legendre, m, m_rays.node_mu()[node],
                     values.head(num_legendre - m));
                m_node_pbar[m].row(m_node_slot[node]) =
                    values.head(num_legendre - m).transpose();
            }
        }
        m_table_legendre = num_legendre;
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
        if (num_legendre > m_table_legendre) {
            build_node_pbar(num_legendre);
        }

        m_response.setZero(num_nodes, n);
        m_ground_response.setZero(num_nodes);
        m_lu.clear();
        m_lu.reserve(num_legendre);

        Eigen::VectorXd pq(num_legendre);
        const int max_size = n * num_legendre + 1;
        m_flat_buffer.resize(static_cast<size_t>(num_nodes) * max_size);
        m_project_buffer.resize(static_cast<size_t>(num_nodes) * num_legendre);
        std::vector<char> deposited(num_nodes);
        for (int m = 0; m < num_legendre; ++m) {
            const int lm = num_legendre - m;
            const int core = n * lm;
            const int size = core + (m == 0 ? 1 : 0);
            // Row of each node (by slot): its scaled response, then for m = 0
            // the response to the surface radiance.  project holds
            // -(w / 2) pbar(l, m, mu_node), so project^T flat summed over the
            // nodes of a level gives -(A G D) for that level's rows.
            Eigen::Map<RowMatrix> flat(m_flat_buffer.data(), num_nodes, size);
            Eigen::Map<RowMatrix> project(m_project_buffer.data(), num_nodes,
                                          lm);
            project.noalias() = -(m_slot_half_weight.asDiagonal() *
                                  m_node_pbar[m].leftCols(lm));
            std::fill(deposited.begin(), deposited.end(), 0);

            // response(level, l - m): radiance at the current node per unit
            // source coefficient; scale = ssa * beta_l (source per unit psi)
            RowMatrix response = RowMatrix::Zero(n, lm);
            RowMatrix scale(n, lm);
            for (int j = 0; j < n; ++j) {
                for (int li = 0; li < lm; ++li) {
                    scale(j, li) = m_ssa(j) * m_legendre(m + li, j);
                }
            }
            Eigen::Map<const Eigen::RowVectorXd> scale_flat(scale.data(), core);
            Eigen::Map<const Eigen::RowVectorXd> response_flat(response.data(),
                                                               core);
            double ground = 0.0;

            // Stores the node's scaled response.
            auto deposit = [&](int node) {
                const int slot = m_node_slot[node];
                deposited[node] = 1;
                flat.row(slot).head(core) =
                    response_flat.cwiseProduct(scale_flat);
                if (m == 0) {
                    flat(slot, core) = ground;
                    m_response.row(slot) = response.col(0).transpose();
                    m_ground_response(slot) = ground;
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
            for (int node = 0; node < num_nodes; ++node) {
                if (!deposited[node]) { // never reached by a sweep: no radiance
                    flat.row(m_node_slot[node]).setZero();
                }
            }

            // kernel = I - K, one matrix product per level
            Eigen::MatrixXd kernel(size, size);
            for (int level = 0; level < n; ++level) {
                const int start = m_level_ptr[level];
                const int count = m_level_ptr[level + 1] - start;
                kernel.middleRows(level * lm, lm).noalias() =
                    project.middleRows(start, count).transpose() *
                    flat.middleRows(start, count);
            }
            if (m == 0) { // surface diffuse radiance row
                kernel.row(core).setZero();
                for (int c = 0; c < m_rays.num_core(); ++c) {
                    kernel.row(core).head(core) -=
                        (2.0 * m_albedo * m_rays.core_weight()(c) *
                         m_rays.core_mu()(c)) *
                        flat.row(m_ground_in_slot[c]).head(core);
                }
            }
            kernel.diagonal().array() += 1.0;
            m_lu.emplace_back(kernel);
        }
    }

    void
    ColumnOperator::solve(const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
                          const Eigen::Ref<const Eigen::MatrixXd>& transmission,
                          std::vector<ColumnSolution>& solutions) const {
        const int n = m_rays.num_levels();
        const int num_legendre = m_num_legendre;
        const int num_columns = static_cast<int>(cos_sza.size());
        if (transmission.rows() != n || transmission.cols() != num_columns) {
            throw std::invalid_argument(
                "ColumnOperator::solve requires transmission to be "
                "num_levels x cos_sza.size()");
        }
        solutions.resize(num_columns);
        Eigen::VectorXd direct(num_columns);
        for (int k = 0; k < num_columns; ++k) {
            direct(k) =
                m_albedo / kPi * std::max(cos_sza(k), 0.0) * transmission(0, k);
            solutions[k].psi.resize(num_legendre);
            solutions[k].ground_radiance_direct = direct(k);
            solutions[k].ground_radiance_diffuse = 0.0;
        }

        // forcing(slot, k * L + l) = H (ssa * beta_l * T_k): path integral of
        // the singly scattered source for Legendre order l in column k
        Eigen::MatrixXd weights(n, num_columns * num_legendre);
        for (int k = 0; k < num_columns; ++k) {
            for (int l = 0; l < num_legendre; ++l) {
                weights.col(k * num_legendre + l) =
                    (m_ssa.array() * m_legendre.row(l).transpose().array() *
                     transmission.col(k).array())
                        .matrix();
            }
        }
        const Eigen::MatrixXd forcing = m_response * weights;

        Eigen::VectorXd ps(num_legendre);
        Eigen::VectorXd coefficient(num_legendre);
        Eigen::MatrixXd radiance(m_rays.num_nodes(), num_columns);
        for (int m = 0; m < num_legendre; ++m) {
            const int lm = num_legendre - m;
            const int core = n * lm;
            const auto node_pbar = m_node_pbar[m].leftCols(lm);
            const double norm = (m == 0 ? 1.0 : 2.0) / (4.0 * kPi);
            // first-order radiance at every node: exact scattering angle
            for (int k = 0; k < num_columns; ++k) {
                pbar(num_legendre, m, cos_sza(k), ps.head(lm));
                for (int li = 0; li < lm; ++li) {
                    const double sign = ((m + li) % 2 == 0) ? 1.0 : -1.0;
                    coefficient(li) = norm * sign * ps(li);
                }
                radiance.col(k).noalias() =
                    (node_pbar.array() *
                     forcing.middleCols(k * num_legendre + m, lm).array())
                        .matrix() *
                    coefficient.head(lm);
                if (m == 0) {
                    radiance.col(k) += m_ground_response * direct(k);
                }
            }

            // its moments at every level, and the surface flux
            const Eigen::MatrixXd weighted =
                m_slot_half_weight.asDiagonal() * radiance;
            Eigen::MatrixXd rhs(core + (m == 0 ? 1 : 0), num_columns);
            for (int level = 0; level < n; ++level) {
                const int start = m_level_ptr[level];
                const int count = m_level_ptr[level + 1] - start;
                rhs.middleRows(level * lm, lm).noalias() =
                    node_pbar.middleRows(start, count).transpose() *
                    weighted.middleRows(start, count);
            }
            if (m == 0) {
                rhs.row(core).setZero();
                for (int c = 0; c < m_rays.num_core(); ++c) {
                    rhs.row(core) += (2.0 * m_albedo * m_rays.core_weight()(c) *
                                      m_rays.core_mu()(c)) *
                                     radiance.row(m_ground_in_slot[c]);
                }
            }

            const Eigen::MatrixXd u = m_lu[m].solve(rhs);
            for (int k = 0; k < num_columns; ++k) {
                solutions[k].psi[m] =
                    Eigen::Map<const RowMatrix>(u.col(k).data(), n, lm);
                if (m == 0) {
                    solutions[k].ground_radiance_diffuse = u(core, k);
                }
            }
        }
    }

    void
    ColumnOperator::solve(double cos_sza,
                          const Eigen::Ref<const Eigen::VectorXd>& transmission,
                          ColumnSolution& solution) const {
        if (transmission.size() != m_rays.num_levels()) {
            throw std::invalid_argument("ColumnOperator::solve requires "
                                        "transmission.size() == num_levels");
        }
        std::vector<ColumnSolution> solutions(1);
        std::swap(solutions[0], solution);
        solve(Eigen::VectorXd::Constant(1, cos_sza), transmission, solutions);
        std::swap(solutions[0], solution);
    }
} // namespace sasktran2::curved_column
