#include "column_operator.h"

#include "legendre.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace sasktran2::curved_column {
    namespace {
        constexpr double kPi = 3.14159265358979323846;
        /** |ssa * beta_l| at or below this adds no source. */
        constexpr double kNoSource = 1e-12;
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
        m_slot_level.resize(rays.num_nodes());
        for (int level = 0; level < rays.num_levels(); ++level) {
            std::fill(m_slot_level.begin() + m_level_ptr[level],
                      m_slot_level.begin() + m_level_ptr[level + 1], level);
        }
        m_ground_in_slot.resize(rays.num_core());
        m_slot_ground_in.assign(rays.num_nodes(), -1);
        for (int c = 0; c < rays.num_core(); ++c) {
            m_ground_in_slot[c] = m_node_slot[rays.ground_in()[c]];
            m_slot_ground_in[m_ground_in_slot[c]] = c;
        }

        // The order build() stores node responses in: a ray's first node,
        // then the end of each of its segments.  Each node is on one ray.
        std::vector<char> visited(rays.num_nodes(), 0);
        auto visit = [&](int node) {
            if (visited[node]) {
                throw std::invalid_argument(
                    "ColumnOperator requires every node on one ray");
            }
            visited[node] = 1;
            m_visit.push_back(m_node_slot[node]);
        };
        int previous = -1;
        for (int s = 0; s < rays.num_segments(); ++s) {
            if (rays.seg_from()[s] != previous) {
                visit(rays.seg_from()[s]);
            }
            visit(rays.seg_to()[s]);
            previous = rays.seg_to()[s];
        }
    }

    void ColumnOperator::set_max_source_legendre(int max_source_legendre) {
        if (max_source_legendre < 1) {
            throw std::invalid_argument(
                "ColumnOperator::set_max_source_legendre requires >= 1");
        }
        m_max_source_legendre = max_source_legendre;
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

        m_built = false; // until every mode is factorised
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
        m_active.assign(num_legendre, {});
        m_inactive.assign(num_legendre, {});
        m_lu.assign(num_legendre, {});
        m_coupling.assign(num_legendre, {});

        if (!m_recurrence || m_recurrence->max_legendre() < num_legendre) {
            m_recurrence = std::make_unique<PbarRecurrence>(num_legendre);
        }
        std::vector<double> pq(num_legendre);
        const int num_visits = static_cast<int>(m_visit.size());
        std::vector<int> block_ptr(n + 1);
        std::vector<int> cursor(n);
        std::vector<int> block_row;
        for (int m = 0; m < num_legendre; ++m) {
            const int lm = num_legendre - m;
            const int core = n * lm;
            const int size = core + (m == 0 ? 1 : 0);

            // scale = ssa * beta_l: source per unit psi
            RowMatrix scale(n, lm);
            for (int j = 0; j < n; ++j) {
                for (int li = 0; li < lm; ++li) {
                    scale(j, li) = m_ssa(j) * m_legendre(m + li, j);
                }
            }
            Eigen::Map<const Eigen::RowVectorXd> scale_flat(scale.data(), core);

            // Only moments with a source are columns of K
            std::vector<int>& active = m_active[m];
            std::vector<int>& inactive = m_inactive[m];
            for (int i = 0; i < core; ++i) {
                const bool source = std::abs(scale_flat(i)) > kNoSource &&
                                    m + i % lm < m_max_source_legendre;
                (source ? active : inactive).push_back(i);
            }
            const int num_sources = static_cast<int>(active.size());
            if (m == 0) {
                active.push_back(core);
            }
            const int num_active = static_cast<int>(active.size());
            if (num_active == 0) { // no source: solve() returns u = rhs
                continue;
            }
            // Active sources are level-major: those on level j are
            // level_start[j] .. level_start[j + 1] - 1, with orders
            // m + active_li[k].
            Eigen::RowVectorXd active_scale(num_sources);
            std::vector<int> active_li(num_sources);
            std::vector<int> level_start(n + 2, 0);
            std::vector<int> level_max_li(n + 1, -1);
            for (int k = 0; k < num_sources; ++k) {
                const int j = active[k] / lm;
                active_li[k] = active[k] % lm;
                active_scale(k) = scale_flat(active[k]);
                ++level_start[j + 1];
                level_max_li[j] = std::max(level_max_li[j], active_li[k]);
            }
            for (int j = 0; j <= n; ++j) {
                level_start[j + 1] += level_start[j];
            }

            // The sweep stores each node's scaled response to the active
            // sources (then for m = 0 its response to the surface radiance)
            // as a row of flat, a block of consecutive visits at a time.
            // Within a block the rows are grouped by level, and project holds
            // the matching -(w / 2) pbar(l, m, mu_node), so project^T flat
            // over a level's rows adds the block's part of that level's rows
            // of -(A G D).
            const std::size_t row_bytes = sizeof(double) * num_active;
            const int capacity = static_cast<int>(std::max<std::size_t>(
                1, std::min<std::size_t>(m_assembly_bytes / row_bytes,
                                         num_visits)));
            const std::size_t flat_size =
                static_cast<std::size_t>(capacity) * num_active;
            if (m_flat_buffer.size() < flat_size) {
                m_flat_buffer.resize(flat_size);
            }
            const std::size_t project_size =
                static_cast<std::size_t>(capacity) * lm;
            if (m_project_buffer.size() < project_size) {
                m_project_buffer.resize(project_size);
            }
            block_row.resize(capacity);
            Eigen::Map<RowMatrix> flat(m_flat_buffer.data(), capacity,
                                       num_active);
            Eigen::Map<RowMatrix> project(m_project_buffer.data(), capacity,
                                          lm);
            const auto node_pbar = m_node_pbar[m].leftCols(lm);
            // -K for every row and the active columns
            Eigen::MatrixXd kernel = Eigen::MatrixXd::Zero(size, num_active);

            int visit = 0; // visits so far
            int block_first = 0;
            int block_end = 0;
            auto start_block = [&]() {
                block_first = visit;
                block_end = std::min(visit + capacity, num_visits);
                std::fill(block_ptr.begin(), block_ptr.end(), 0);
                for (int v = block_first; v < block_end; ++v) {
                    ++block_ptr[m_slot_level[m_visit[v]] + 1];
                }
                for (int j = 0; j < n; ++j) {
                    block_ptr[j + 1] += block_ptr[j];
                }
                std::copy(block_ptr.begin(), block_ptr.end() - 1,
                          cursor.begin());
                for (int v = block_first; v < block_end; ++v) {
                    const int slot = m_visit[v];
                    const int row = cursor[m_slot_level[slot]]++;
                    block_row[v - block_first] = row;
                    project.row(row) =
                        -m_slot_half_weight(slot) * node_pbar.row(slot);
                }
            };
            auto finish_block = [&]() {
                for (int level = 0; level < n; ++level) {
                    const int start = block_ptr[level];
                    const int count = block_ptr[level + 1] - start;
                    if (count > 0) {
                        kernel.middleRows(level * lm, lm).noalias() +=
                            project.middleRows(start, count).transpose() *
                            flat.middleRows(start, count);
                    }
                }
            };

            // response(k): radiance at the current node per unit active
            // source coefficient k; isotropic(j) (m = 0 only): per unit
            // isotropic source at level j, whatever the active set
            Eigen::RowVectorXd response = Eigen::RowVectorXd::Zero(num_sources);
            Eigen::RowVectorXd isotropic =
                Eigen::RowVectorXd::Zero(m == 0 ? n : 0);
            double ground = 0.0;

            // Stores the node's scaled response.
            auto deposit = [&](int node) {
                const int slot = m_node_slot[node];
                eigen_assert(visit < num_visits && m_visit[visit] == slot);
                if (visit == block_end) {
                    start_block();
                }
                const int row = block_row[visit - block_first];
                flat.row(row).head(num_sources) =
                    response.cwiseProduct(active_scale);
                if (m == 0) {
                    flat(row, num_sources) = ground;
                    m_response.row(slot) = isotropic;
                    m_ground_response(slot) = ground;
                    const int c = m_slot_ground_in[slot];
                    if (c >= 0) { // surface diffuse radiance row
                        kernel.row(core).head(num_sources) -=
                            (2.0 * m_albedo * m_rays.core_weight()(c) *
                             m_rays.core_mu()(c)) *
                            flat.row(row).head(num_sources);
                    }
                }
                if (++visit == block_end) {
                    finish_block();
                }
            };

            int previous = -1;
            for (int s = 0; s < m_rays.num_segments(); ++s) {
                const int a = m_rays.seg_from()[s];
                const int b = m_rays.seg_to()[s];
                const int j0 = m_rays.seg_layer()[s];
                if (a != previous) { // a new ray starts at node a
                    response.setZero();
                    isotropic.setZero();
                    ground = m_is_ground_out[a] ? 1.0 : 0.0;
                    deposit(a);
                }
                const double trans = m_seg_trans[s];
                response *= trans;
                ground *= trans;
                if (m == 0) {
                    isotropic *= trans;
                    for (int q = m_seg_ptr[s]; q < m_seg_ptr[s + 1]; ++q) {
                        isotropic(j0) += m_sub_lo[q];
                        isotropic(j0 + 1) += m_sub_hi[q];
                    }
                }
                const int max_li =
                    std::max(level_max_li[j0], level_max_li[j0 + 1]);
                if (max_li >= 0) {
                    const int lower = level_start[j0];
                    const int middle = level_start[j0 + 1];
                    const int upper = level_start[j0 + 2];
                    for (int q = m_seg_ptr[s]; q < m_seg_ptr[s + 1]; ++q) {
                        m_recurrence->evaluate(m + max_li + 1, m, m_sub_mu[q],
                                               pq.data());
                        const double lo = m_sub_lo[q];
                        const double hi = m_sub_hi[q];
                        for (int k = lower; k < middle; ++k) {
                            response(k) += lo * pq[active_li[k]];
                        }
                        for (int k = middle; k < upper; ++k) {
                            response(k) += hi * pq[active_li[k]];
                        }
                    }
                }
                deposit(b);
                previous = b;
            }
            eigen_assert(visit == num_visits);

            if (inactive.empty()) {
                kernel.diagonal().array() += 1.0;
                m_lu[m].compute(kernel);
                continue;
            }
            Eigen::MatrixXd system(num_active, num_active);
            for (int k = 0; k < num_active; ++k) {
                system.row(k) = kernel.row(active[k]);
            }
            system.diagonal().array() += 1.0;
            m_lu[m].compute(system);
            m_coupling[m].resize(inactive.size(), num_active);
            for (size_t k = 0; k < inactive.size(); ++k) {
                m_coupling[m].row(k) = kernel.row(inactive[k]);
            }
        }
        m_built = true;
    }

    void
    ColumnOperator::solve(const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
                          const Eigen::Ref<const Eigen::MatrixXd>& transmission,
                          std::vector<ColumnSolution>& solutions) const {
        if (!m_built) {
            throw std::logic_error(
                "ColumnOperator::solve requires a successful build()");
        }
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

            const std::vector<int>& active = m_active[m];
            const std::vector<int>& inactive = m_inactive[m];
            Eigen::MatrixXd u;
            if (inactive.empty()) {
                u = m_lu[m].solve(rhs);
            } else {
                u = rhs;
                if (!active.empty()) {
                    Eigen::MatrixXd rhs_active(active.size(), num_columns);
                    for (size_t k = 0; k < active.size(); ++k) {
                        rhs_active.row(k) = rhs.row(active[k]);
                    }
                    const Eigen::MatrixXd u_active = m_lu[m].solve(rhs_active);
                    for (size_t k = 0; k < active.size(); ++k) {
                        u.row(active[k]) = u_active.row(k);
                    }
                    const Eigen::MatrixXd coupled = m_coupling[m] * u_active;
                    for (size_t k = 0; k < inactive.size(); ++k) {
                        u.row(inactive[k]) -= coupled.row(k);
                    }
                }
            }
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
        if (!m_built) { // before solution is swapped out
            throw std::logic_error(
                "ColumnOperator::solve requires a successful build()");
        }
        std::vector<ColumnSolution> solutions(1);
        std::swap(solutions[0], solution);
        solve(Eigen::VectorXd::Constant(1, cos_sza), transmission, solutions);
        std::swap(solutions[0], solution);
    }
} // namespace sasktran2::curved_column
