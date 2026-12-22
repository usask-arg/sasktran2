#include "column_operator.h"

#include "legendre.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace sasktran2::curved_column {
    namespace {
        constexpr double kPi = 3.14159265358979323846;
        /** |ssa * B_l| entries at or below this add no source. */
        constexpr double kNoSource = 1e-12;
        /** Extinction altitudes this close [m] to a level count as on it. */
        constexpr double kExtinctionSlack = 1e-6;
    } // namespace

    void set_lambertian(ColumnOptics& optics, double albedo, int num_core,
                        int num_columns) {
        optics.brdf.assign(
            1, Eigen::MatrixXd::Constant(num_core, num_core, albedo / kPi));
        optics.brdf_solar.assign(
            1, Eigen::MatrixXd::Constant(num_core, num_columns, albedo / kPi));
    }

    ColumnOperator::ColumnOperator(const RaySet& rays, int num_stokes,
                                   double max_step, double max_dtau)
        : m_rays(rays), m_num_stokes(num_stokes), m_max_step(max_step),
          m_max_dtau(max_dtau) {
        if (num_stokes != 1 && num_stokes != 3) {
            throw std::invalid_argument(
                "ColumnOperator requires num_stokes = 1 or 3");
        }
        m_ground_out_core.assign(rays.num_nodes(), -1);
        for (int c = 0; c < rays.num_core(); ++c) {
            m_ground_out_core[rays.ground_out()[c]] = c;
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
        // every node of an upward ray from the surface belongs to that ray's
        // core ray
        m_slot_ground_core.assign(rays.num_nodes(), -1);
        {
            int core_ray = -1;
            int previous = -1;
            for (int s = 0; s < rays.num_segments(); ++s) {
                const int a = rays.seg_from()[s];
                if (a != previous) {
                    core_ray = m_ground_out_core[a];
                    m_slot_ground_core[m_node_slot[a]] = core_ray;
                }
                previous = rays.seg_to()[s];
                m_slot_ground_core[m_node_slot[previous]] = core_ray;
            }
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
                m_ray_start.push_back(s);
            }
            visit(rays.seg_to()[s]);
            previous = rays.seg_to()[s];
        }
        m_ray_start.push_back(rays.num_segments());

        m_ext_altitudes = rays.altitudes();
        map_extinction_layers();
    }

    void
    ColumnOperator::set_extinction_altitudes(const Eigen::VectorXd& altitudes) {
        const Eigen::VectorXd& levels = m_rays.altitudes();
        const Eigen::Index n = altitudes.size();
        bool valid = n >= 2 && altitudes.allFinite();
        for (Eigen::Index i = 1; valid && i < n; ++i) {
            valid = altitudes(i) > altitudes(i - 1);
        }
        if (!valid || altitudes(0) > levels(0) + kExtinctionSlack ||
            altitudes(n - 1) < levels(levels.size() - 1) - kExtinctionSlack) {
            throw std::invalid_argument(
                "ColumnOperator::set_extinction_altitudes requires strictly "
                "increasing altitudes that span the levels");
        }
        m_ext_altitudes = altitudes;
        map_extinction_layers();
    }

    void ColumnOperator::map_extinction_layers() {
        const Eigen::VectorXd& levels = m_rays.altitudes();
        const Eigen::VectorXd& ext = m_ext_altitudes;
        const int n = static_cast<int>(ext.size());
        const int layers = m_rays.num_levels() - 1;
        m_layer_ext_first.resize(layers);
        m_layer_ext_count.resize(layers);
        m_ext_sets = 2;
        for (int j = 0; j < layers; ++j) {
            int first = 0;
            while (first + 2 < n &&
                   ext(first + 1) <= levels(j) + kExtinctionSlack) {
                ++first;
            }
            int last = first + 1;
            while (last + 1 < n &&
                   ext(last) < levels(j + 1) - kExtinctionSlack) {
                ++last;
            }
            m_layer_ext_first[j] = first;
            m_layer_ext_count[j] = last - first + 1;
            m_ext_sets = std::max(m_ext_sets, last - first + 1);
        }
    }

    void ColumnOperator::set_max_source_legendre(int max_source_legendre) {
        if (max_source_legendre < 1) {
            throw std::invalid_argument(
                "ColumnOperator::set_max_source_legendre requires >= 1");
        }
        m_max_source_legendre = max_source_legendre;
    }

    void ColumnOperator::set_tolerance(double tolerance) {
        if (!(tolerance > 0.0)) {
            throw std::invalid_argument(
                "ColumnOperator::set_tolerance requires a positive tolerance");
        }
        m_tolerance = tolerance;
    }

    void ColumnOperator::build_node_functions(int num_legendre) {
        const bool vector = m_num_stokes == 3;
        Eigen::VectorXd values(num_legendre);
        Eigen::VectorXd p(num_legendre);
        Eigen::VectorXd r(num_legendre);
        Eigen::VectorXd t(num_legendre);
        std::unique_ptr<GeneralisedRecurrence> functions;
        if (vector) {
            functions = std::make_unique<GeneralisedRecurrence>(num_legendre);
            m_node_r.resize(num_legendre);
            m_node_t.resize(num_legendre);
        }
        m_node_pbar.resize(num_legendre);
        for (int m = 0; m < num_legendre; ++m) {
            const int lm = num_legendre - m;
            m_node_pbar[m].resize(m_rays.num_nodes(), lm);
            if (vector) {
                m_node_r[m].resize(m_rays.num_nodes(), lm);
                m_node_t[m].resize(m_rays.num_nodes(), lm);
            }
            for (int node = 0; node < m_rays.num_nodes(); ++node) {
                const double mu = m_rays.node_mu()[node];
                const int slot = m_node_slot[node];
                pbar(num_legendre, m, mu, values.head(lm));
                m_node_pbar[m].row(slot) = values.head(lm).transpose();
                if (vector) {
                    functions->evaluate(num_legendre, m, mu, p.data(), r.data(),
                                        t.data());
                    m_node_r[m].row(slot) = r.head(lm).transpose();
                    m_node_t[m].row(slot) = t.head(lm).transpose();
                }
            }
        }
        m_table_legendre = num_legendre;
    }

    // Port of _substeps() and add_segment(): midpoint sub-steps, the source
    // linear in altitude between the levels of the layer and the extinction
    // linear in altitude between the extinction altitudes.
    void ColumnOperator::build_substeps(const ColumnOptics& optics) {
        const Eigen::VectorXd& altitudes = m_rays.altitudes();
        const Eigen::VectorXd& ext = m_ext_altitudes;
        const Eigen::VectorXd& k = optics.extinction;
        const double radius_ground = m_rays.radius_ground();
        const int num_segments = m_rays.num_segments();
        m_seg_ptr.assign(1, 0);
        m_seg_trans.resize(num_segments);
        m_seg_dt.resize(num_segments);
        m_sub_mu.clear();
        m_sub_lo.clear();
        m_sub_hi.clear();
        m_sub_frac.clear();
        m_sub_c.clear();
        m_sub_dc.clear();
        m_sub_dtau.clear();
        m_sub_ext.clear();
        m_sub_efrac.clear();
        m_sub_dfrac.clear();
        std::vector<double> layer_w(m_ext_sets);
        std::vector<double> sub_w(m_ext_sets);
        for (int s = 0; s < num_segments; ++s) {
            const int j0 = m_rays.seg_layer()[s];
            const int a = m_layer_ext_first[j0];
            const int last = m_layer_ext_count[j0] - 2; // highest t
            const double t_a = m_rays.seg_t_from()[s];
            const double t_b = m_rays.seg_t_to()[s];
            const double p2 = m_rays.seg_p2()[s];
            const double z0 = altitudes(j0);
            const double dz = altitudes(j0 + 1) - z0;
            auto altitude = [&](double t) {
                return std::sqrt(p2 + t * t) - radius_ground;
            };
            // the extinction interval t of altitude z and the fraction e
            // into it
            auto place = [&](double z, int& t, double& e) {
                t = 0;
                while (t < last && ext(a + t + 1) <= z) {
                    ++t;
                }
                e = std::clamp((z - ext(a + t)) / (ext(a + t + 1) - ext(a + t)),
                               0.0, 1.0);
            };
            auto extinction = [&](int t, double e) {
                const double k0 = k(a + t);
                return k0 + (k(a + t + 1) - k0) * e;
            };
            // w[t]: the weight of the extinction at the layer's t-th
            // extinction altitude in the vertical optical depth from the
            // lower level up to altitude z (extinction linear in altitude)
            const int count = m_layer_ext_count[j0];
            auto vertical_weights = [&](double z, double* w) {
                std::fill(w, w + count, 0.0);
                for (int t = 0; t + 1 < count; ++t) {
                    const double x0 = ext(a + t);
                    const double x1 = ext(a + t + 1);
                    const double lo = std::max(z0, x0);
                    const double hi = std::min(z, x1);
                    if (hi <= lo) {
                        continue;
                    }
                    const double width = x1 - x0;
                    const double u_lo = (lo - x0) / width;
                    const double u_hi = (hi - x0) / width;
                    const double upper =
                        0.5 * width * (u_hi * u_hi - u_lo * u_lo);
                    w[t] += (hi - lo) - upper;
                    w[t + 1] += upper;
                }
            };
            vertical_weights(z0 + dz, layer_w.data());
            double tau_layer = 0.0;
            for (int t = 0; t < count; ++t) {
                tau_layer += layer_w[t] * k(a + t);
            }
            // a layer without extinction keeps the altitude fraction
            const bool by_depth =
                tau_layer > std::numeric_limits<double>::min();
            const double length = t_b - t_a;
            int t_mid = 0;
            double e_mid = 0.0;
            place(altitude(0.5 * (t_a + t_b)), t_mid, e_mid);
            const double tau_estimate = extinction(t_mid, e_mid) * length;
            const int n = static_cast<int>(
                std::clamp(std::max(std::ceil(length / m_max_step),
                                    std::ceil(tau_estimate / m_max_dtau)),
                           2.0, 64.0));
            const double dt = length / n;
            const size_t start = m_sub_mu.size();
            double total = 0.0;
            for (int q = 0; q < n; ++q) {
                const double t = t_a + (q + 0.5) * dt;
                const double z = altitude(t);
                double f = std::clamp((z - z0) / dz, 0.0, 1.0);
                if (by_depth) {
                    vertical_weights(z, sub_w.data());
                    double tau = 0.0;
                    for (int x = 0; x < count; ++x) {
                        tau += sub_w[x] * k(a + x);
                    }
                    f = std::clamp(tau / tau_layer, 0.0, 1.0);
                }
                // d f / d k_x = (w_x - f W_x) / tau_layer; the sub-step
                // sweeps of the derivatives need it without
                // set_derivatives() too
                for (int x = 0; x < m_ext_sets; ++x) {
                    m_sub_dfrac.push_back(by_depth && x < count
                                              ? (sub_w[x] - f * layer_w[x]) /
                                                    tau_layer
                                              : 0.0);
                }
                int interval = 0;
                double e = 0.0;
                place(z, interval, e);
                const double dtau = extinction(interval, e) * dt;
                total += dtau;
                m_sub_mu.push_back(t / std::sqrt(p2 + t * t));
                m_sub_lo.push_back(1.0 - f);
                m_sub_hi.push_back(f);
                m_sub_frac.push_back(f);
                m_sub_dtau.push_back(dtau);
                m_sub_ext.push_back(interval);
                m_sub_efrac.push_back(e);
            }
            m_sub_c.resize(m_sub_mu.size());
            m_sub_dc.resize(m_sub_mu.size());
            double tau_after = 0.0;
            for (int q = n - 1; q >= 0; --q) {
                const double dtau = m_sub_dtau[start + q];
                const double after = std::exp(-tau_after);
                const double c = after * (-std::expm1(-dtau));
                m_sub_lo[start + q] *= c;
                m_sub_hi[start + q] *= c;
                m_sub_c[start + q] = c;
                m_sub_dc[start + q] = after * std::exp(-dtau);
                tau_after += dtau;
            }
            m_seg_dt[s] = dt;
            m_seg_trans[s] = std::exp(-total);
            m_seg_ptr.push_back(static_cast<int>(m_sub_mu.size()));
        }
    }

    void ColumnOperator::release_tables() {
        m_built = false;
        std::vector<std::vector<double>>().swap(m_tables);
        std::vector<int>().swap(m_table_orders);
        std::vector<std::vector<std::vector<double>>>().swap(
            m_derivative_tables);
        std::vector<std::vector<std::vector<double>>>().swap(m_shift_tables);
        std::vector<double>().swap(m_iso_derivative);
        std::vector<double>().swap(m_seg_g);
    }

    void ColumnOperator::build(const ColumnOptics& optics) {
        const int n = m_rays.num_levels();
        const bool vector = m_num_stokes == 3;
        if (optics.extinction.size() != num_extinction()) {
            throw std::invalid_argument("ColumnOperator::build requires "
                                        "extinction.size() == "
                                        "num_extinction()");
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
        if (vector) {
            for (const Eigen::MatrixXd* greek :
                 {&optics.a2, &optics.a3, &optics.b1}) {
                if (greek->rows() != optics.legendre.rows() ||
                    greek->cols() != n) {
                    throw std::invalid_argument(
                        "ColumnOperator::build requires a2, a3 and b1 with "
                        "the shape of legendre when num_stokes = 3");
                }
            }
        }

        const int num_core = m_rays.num_core();
        if (optics.brdf_solar.size() != optics.brdf.size()) {
            throw std::invalid_argument("ColumnOperator::build requires one "
                                        "brdf_solar matrix per brdf mode");
        }
        for (size_t m = 0; m < optics.brdf.size(); ++m) {
            if (optics.brdf[m].rows() != num_core ||
                optics.brdf[m].cols() != num_core ||
                optics.brdf_solar[m].rows() != num_core ||
                optics.brdf_solar[m].cols() != optics.brdf_solar[0].cols()) {
                throw std::invalid_argument(
                    "ColumnOperator::build requires brdf num_core x num_core "
                    "and brdf_solar num_core x columns in every mode");
            }
        }

        m_built = false; // until every mode is factorised
        ++m_build_count;
        int num_legendre = 1;
        for (int l = 0; l < optics.legendre.rows(); ++l) {
            double largest = optics.legendre.row(l).cwiseAbs().maxCoeff();
            if (vector) {
                largest =
                    std::max({largest, optics.a2.row(l).cwiseAbs().maxCoeff(),
                              optics.a3.row(l).cwiseAbs().maxCoeff(),
                              optics.b1.row(l).cwiseAbs().maxCoeff()});
            }
            if (largest > 1e-12) {
                num_legendre = l + 1;
            }
        }
        num_legendre = std::max(
            num_legendre,
            std::min(m_min_legendre, static_cast<int>(optics.legendre.rows())));
        m_num_legendre = num_legendre;
        m_extinction = optics.extinction;
        m_surface_modes =
            std::min(static_cast<int>(optics.brdf.size()), num_legendre);
        m_brdf.assign(optics.brdf.begin(),
                      optics.brdf.begin() + m_surface_modes);
        m_brdf_solar.assign(optics.brdf_solar.begin(),
                            optics.brdf_solar.begin() + m_surface_modes);
        m_reflection.resize(m_surface_modes);
        for (int m = 0; m < m_surface_modes; ++m) {
            m_reflection[m] = reflection_of(m, m_brdf[m]);
        }
        m_ssa = optics.ssa;
        m_legendre = optics.legendre.topRows(num_legendre);
        if (vector) {
            m_a2 = optics.a2.topRows(num_legendre);
            m_a3 = optics.a3.topRows(num_legendre);
            m_b1 = optics.b1.topRows(num_legendre);
        }

        build_substeps(optics);
        if (num_legendre > m_table_legendre) {
            build_node_functions(num_legendre);
        }

        build_tables(m_solver == Solver::iterative || m_derivatives);
        if (m_shift_order > 0 || m_diffuse_shift) {
            build_shift_weights();
        }
        m_active.assign(num_legendre, {});
        m_inactive.assign(num_legendre, {});
        m_lu.assign(num_legendre, {});
        m_coupling.assign(num_legendre, {});

        if (vector) {
            if (!m_generalised ||
                m_generalised->max_legendre() < num_legendre) {
                m_generalised =
                    std::make_unique<GeneralisedRecurrence>(num_legendre);
            }
        } else if (!m_recurrence ||
                   m_recurrence->max_legendre() < num_legendre) {
            m_recurrence = std::make_unique<PbarRecurrence>(num_legendre);
        }
        std::vector<double> pq(num_legendre);
        std::vector<double> rq(num_legendre);
        std::vector<double> tq(num_legendre);
        const int num_visits = static_cast<int>(m_visit.size());
        std::vector<int> block_ptr(n + 1);
        std::vector<int> cursor(n);
        std::vector<int> block_row;
        for (int m = 0; m < num_legendre; ++m) {
            const int lm = num_legendre - m;
            const int components = num_components(m);
            const int per_level = lm * components;
            const int core = n * per_level;
            const int surface = surface_rows(m);
            const int size = core + surface;

            // Column s of ssa * B_l: the (I, Q, U) source coefficients per
            // unit psi_l^m component s at level j.  B_l = [[a1, b1, 0],
            // [b1, a2, 0], [0, 0, a3]]; one component (a1) without
            // polarisation.
            auto source_column = [&](int j, int l, int s) {
                Eigen::Vector3d column = Eigen::Vector3d::Zero();
                if (!vector) {
                    column(0) = m_legendre(l, j);
                } else if (s == 0) {
                    column << m_legendre(l, j), m_b1(l, j), 0.0;
                } else if (s == 1) {
                    column << m_b1(l, j), m_a2(l, j), 0.0;
                } else {
                    column << 0.0, 0.0, m_a3(l, j);
                }
                return Eigen::Vector3d(m_ssa(j) * column);
            };

            // Only moment components with a source are columns of K
            std::vector<int>& active = m_active[m];
            std::vector<int>& inactive = m_inactive[m];
            std::vector<Eigen::Vector3d> active_columns;
            for (int i = 0; i < core; ++i) {
                const int j = i / per_level;
                const int li = (i % per_level) / components;
                const int s = i % components;
                const Eigen::Vector3d column = source_column(j, m + li, s);
                const bool source = column.cwiseAbs().maxCoeff() > kNoSource &&
                                    m + li < m_max_source_legendre;
                (source ? active : inactive).push_back(i);
                if (source) {
                    active_columns.push_back(column);
                }
            }
            const int num_sources = static_cast<int>(active.size());
            for (int c = 0; c < surface; ++c) {
                active.push_back(core + c);
            }
            const int num_active = static_cast<int>(active.size());
            if (num_active == 0 || // no source: solve() returns u = rhs
                m_solver == Solver::iterative) {
                continue;
            }
            // Active sources are level-major: those on level j are
            // level_start[j] .. level_start[j + 1] - 1, with orders
            // m + active_li[k] and (I, Q, U) coefficients
            // (scale_i, scale_q, scale_u)(k).
            Eigen::RowVectorXd scale_i(num_sources);
            Eigen::RowVectorXd scale_q = Eigen::RowVectorXd::Zero(num_sources);
            Eigen::RowVectorXd scale_u = Eigen::RowVectorXd::Zero(num_sources);
            std::vector<int> active_li(num_sources);
            std::vector<int> level_start(n + 2, 0);
            std::vector<int> level_max_li(n + 1, -1);
            for (int k = 0; k < num_sources; ++k) {
                const int j = active[k] / per_level;
                active_li[k] = (active[k] % per_level) / components;
                scale_i(k) = active_columns[k](0);
                scale_q(k) = active_columns[k](1);
                scale_u(k) = active_columns[k](2);
                ++level_start[j + 1];
                level_max_li[j] = std::max(level_max_li[j], active_li[k]);
            }
            for (int j = 0; j <= n; ++j) {
                level_start[j + 1] += level_start[j];
            }

            // The sweep stores each node's scaled response to the active
            // sources (then its response to the surface unknowns)
            // as `components` rows of flat (I, Q, U), a block of consecutive
            // visits at a time.  Within a block the rows are grouped by
            // level, and project holds the matching rows of
            // -(w / 2) Pi_l^m(mu_node), so project^T flat over a level's rows
            // adds the block's part of that level's rows of -(A G D).
            const std::size_t visit_bytes =
                sizeof(double) * num_active * components;
            const int capacity = static_cast<int>(std::max<std::size_t>(
                1, std::min<std::size_t>(m_assembly_bytes / visit_bytes,
                                         num_visits)));
            const int capacity_rows = capacity * components;
            const std::size_t flat_size =
                static_cast<std::size_t>(capacity_rows) * num_active;
            if (m_flat_buffer.size() < flat_size) {
                m_flat_buffer.resize(flat_size);
            }
            const std::size_t project_size =
                static_cast<std::size_t>(capacity_rows) * per_level;
            if (m_project_buffer.size() < project_size) {
                m_project_buffer.resize(project_size);
            }
            block_row.resize(capacity);
            Eigen::Map<RowMatrix> flat(m_flat_buffer.data(), capacity_rows,
                                       num_active);
            Eigen::Map<RowMatrix> project(m_project_buffer.data(),
                                          capacity_rows, per_level);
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
                    const double half_weight = m_slot_half_weight(slot);
                    if (!vector) {
                        project.row(row) = -half_weight * node_pbar.row(slot);
                        continue;
                    }
                    // Rows (I, Q[, U]) of -(w / 2) Pi_l: I -> psi_I with P;
                    // Q -> psi_Q with R, psi_U with -T; U -> psi_Q with -T,
                    // psi_U with R.
                    const int first = row * components;
                    project.middleRows(first, components).setZero();
                    for (int li = 0; li < lm; ++li) {
                        const double p = m_node_pbar[m](slot, li);
                        const double r = m_node_r[m](slot, li);
                        const double t = m_node_t[m](slot, li);
                        project(first, li * components) = -half_weight * p;
                        project(first + 1, li * components + 1) =
                            -half_weight * r;
                        if (components == 3) {
                            project(first + 1, li * components + 2) =
                                half_weight * t;
                            project(first + 2, li * components + 1) =
                                half_weight * t;
                            project(first + 2, li * components + 2) =
                                -half_weight * r;
                        }
                    }
                }
            };
            auto finish_block = [&]() {
                for (int level = 0; level < n; ++level) {
                    const int start = block_ptr[level] * components;
                    const int count =
                        (block_ptr[level + 1] - block_ptr[level]) * components;
                    if (count > 0) {
                        kernel.middleRows(level * per_level, per_level)
                            .noalias() +=
                            project.middleRows(start, count).transpose() *
                            flat.middleRows(start, count);
                    }
                }
            };

            // Path integrals at the current node per active source k of
            // P_l (path_p), and with polarisation of R_l and T_l, for unit
            // source coefficients; isotropic(j) (m = 0 only): per unit
            // isotropic source at level j, whatever the active set.
            Eigen::RowVectorXd path_p = Eigen::RowVectorXd::Zero(num_sources);
            Eigen::RowVectorXd path_r =
                Eigen::RowVectorXd::Zero(vector ? num_sources : 0);
            Eigen::RowVectorXd path_t =
                Eigen::RowVectorXd::Zero(vector ? num_sources : 0);
            double ground = 0.0;
            int ground_core = -1; // core ray of the current upward ray

            // Stores the node's scaled (I, Q, U) response: the source
            // Pi_l(mu) (scale_i, scale_q, scale_u) integrated along the path.
            auto deposit = [&](int node) {
                const int slot = m_node_slot[node];
                eigen_assert(visit < num_visits && m_visit[visit] == slot);
                if (visit == block_end) {
                    start_block();
                }
                const int row = block_row[visit - block_first] * components;
                flat.row(row).head(num_sources) = path_p.cwiseProduct(scale_i);
                if (components >= 2) {
                    flat.row(row + 1).head(num_sources) =
                        path_r.cwiseProduct(scale_q) -
                        path_t.cwiseProduct(scale_u);
                }
                if (components == 3) {
                    flat.row(row + 2).head(num_sources) =
                        path_r.cwiseProduct(scale_u) -
                        path_t.cwiseProduct(scale_q);
                }
                if (surface > 0) {
                    // the surface radiance R ground is unpolarised
                    if (ground_core >= 0) {
                        flat.row(row).segment(num_sources, surface) =
                            ground * m_reflection[m].row(ground_core);
                    } else {
                        flat.row(row).segment(num_sources, surface).setZero();
                    }
                    for (int i = 1; i < components; ++i) {
                        flat.row(row + i)
                            .segment(num_sources, surface)
                            .setZero();
                    }
                    const int c = m_slot_ground_in[slot];
                    if (c >= 0) { // surface row: I arriving along core ray c
                        kernel.row(core + c) -= flat.row(row);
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
                    path_p.setZero();
                    path_r.setZero();
                    path_t.setZero();
                    ground_core = m_ground_out_core[a];
                    ground = ground_core >= 0 ? 1.0 : 0.0;
                    deposit(a);
                }
                const double trans = m_seg_trans[s];
                path_p *= trans;
                path_r *= trans;
                path_t *= trans;
                ground *= trans;
                const int max_li =
                    std::max(level_max_li[j0], level_max_li[j0 + 1]);
                if (max_li >= 0) {
                    const int lower = level_start[j0];
                    const int middle = level_start[j0 + 1];
                    const int upper = level_start[j0 + 2];
                    for (int q = m_seg_ptr[s]; q < m_seg_ptr[s + 1]; ++q) {
                        const double lo = m_sub_lo[q];
                        const double hi = m_sub_hi[q];
                        if (!vector) {
                            m_recurrence->evaluate(m + max_li + 1, m,
                                                   m_sub_mu[q], pq.data());
                            for (int k = lower; k < middle; ++k) {
                                path_p(k) += lo * pq[active_li[k]];
                            }
                            for (int k = middle; k < upper; ++k) {
                                path_p(k) += hi * pq[active_li[k]];
                            }
                            continue;
                        }
                        m_generalised->evaluate(m + max_li + 1, m, m_sub_mu[q],
                                                pq.data(), rq.data(),
                                                tq.data());
                        for (int k = lower; k < upper; ++k) {
                            const double w = k < middle ? lo : hi;
                            const int li = active_li[k];
                            path_p(k) += w * pq[li];
                            path_r(k) += w * rq[li];
                            path_t(k) += w * tq[li];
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

    void ColumnOperator::project(int m, const RowMatrix& radiance,
                                 int num_columns, Eigen::MatrixXd& rhs,
                                 int num_orders) const {
        const int n = m_rays.num_levels();
        const int lm = num_orders >= 0 ? num_orders : m_num_legendre - m;
        const int components = num_components(m);
        const int per_level = lm * components;
        const int core = n * per_level;
        rhs.resize(core + surface_rows(m), num_columns);
        const RowMatrix weighted = m_slot_half_weight.asDiagonal() * radiance;
        const auto node_pbar = m_node_pbar[m].leftCols(lm);
        Eigen::MatrixXd moment(lm, num_columns);
        for (int level = 0; level < n; ++level) {
            const int start = m_level_ptr[level];
            const int count = m_level_ptr[level + 1] - start;
            const auto w = weighted.middleRows(start, count);
            const auto p = node_pbar.middleRows(start, count);
            moment.noalias() = p.transpose() * w.leftCols(num_columns);
            for (int li = 0; li < lm; ++li) {
                rhs.row(level * per_level + li * components) = moment.row(li);
            }
            if (components == 1) {
                continue;
            }
            // psi_Q = 1/2 sum w (R Q - T U), psi_U = 1/2 sum w (-T Q + R U)
            const auto r = m_node_r[m].leftCols(lm).middleRows(start, count);
            const auto t = m_node_t[m].leftCols(lm).middleRows(start, count);
            const auto wq = w.middleCols(num_columns, num_columns);
            moment.noalias() = r.transpose() * wq;
            if (components == 3) {
                const auto wu = w.middleCols(2 * num_columns, num_columns);
                moment.noalias() -= t.transpose() * wu;
            }
            for (int li = 0; li < lm; ++li) {
                rhs.row(level * per_level + li * components + 1) =
                    moment.row(li);
            }
            if (components == 3) {
                const auto wu = w.middleCols(2 * num_columns, num_columns);
                moment.noalias() = r.transpose() * wu;
                moment.noalias() -= t.transpose() * wq;
                for (int li = 0; li < lm; ++li) {
                    rhs.row(level * per_level + li * components + 2) =
                        moment.row(li);
                }
            }
        }
        // surface rows: the I arriving along each core ray
        for (int c = 0; c < surface_rows(m); ++c) {
            rhs.row(core + c) =
                radiance.row(m_ground_in_slot[c]).head(num_columns);
        }
    }

    void ColumnOperator::project_transpose(int m,
                                           const Eigen::MatrixXd& moments,
                                           int num_columns, RowMatrix& radiance,
                                           int num_orders) const {
        const int n = m_rays.num_levels();
        const int lm = num_orders >= 0 ? num_orders : m_num_legendre - m;
        const int components = num_components(m);
        const int per_level = lm * components;
        const int core = n * per_level;
        radiance.setZero(m_rays.num_nodes(), components * num_columns);
        const auto node_pbar = m_node_pbar[m].leftCols(lm);
        std::vector<Eigen::MatrixXd> moment(components,
                                            Eigen::MatrixXd(lm, num_columns));
        for (int level = 0; level < n; ++level) {
            const int start = m_level_ptr[level];
            const int count = m_level_ptr[level + 1] - start;
            for (int li = 0; li < lm; ++li) {
                for (int s = 0; s < components; ++s) {
                    moment[s].row(li) =
                        moments.row(level * per_level + li * components + s);
                }
            }
            auto out = radiance.middleRows(start, count);
            const auto p = node_pbar.middleRows(start, count);
            out.leftCols(num_columns).noalias() = p * moment[0];
            if (components > 1) {
                const auto r =
                    m_node_r[m].leftCols(lm).middleRows(start, count);
                const auto t =
                    m_node_t[m].leftCols(lm).middleRows(start, count);
                out.middleCols(num_columns, num_columns).noalias() =
                    r * moment[1];
                if (components == 3) {
                    out.middleCols(num_columns, num_columns).noalias() -=
                        t * moment[2];
                    out.middleCols(2 * num_columns, num_columns).noalias() =
                        r * moment[2];
                    out.middleCols(2 * num_columns, num_columns).noalias() -=
                        t * moment[1];
                }
            }
            out = m_slot_half_weight.segment(start, count).asDiagonal() * out;
        }
        for (int c = 0; c < surface_rows(m); ++c) {
            radiance.row(m_ground_in_slot[c]).head(num_columns) +=
                moments.row(core + c);
        }
    }

    Eigen::MatrixXd ColumnOperator::apply_inverse(int m,
                                                  const Eigen::MatrixXd& rhs,
                                                  double tolerance) const {
        if (m_solver == Solver::iterative) {
            return iterative_inverse(m, rhs,
                                     tolerance > 0.0 ? tolerance : m_tolerance);
        }
        const std::vector<int>& active = m_active[m];
        const std::vector<int>& inactive = m_inactive[m];
        if (active.empty()) {
            return rhs;
        }
        if (inactive.empty()) {
            return m_lu[m].solve(rhs);
        }
        Eigen::MatrixXd u = rhs;
        Eigen::MatrixXd rhs_active(active.size(), rhs.cols());
        for (size_t k = 0; k < active.size(); ++k) {
            rhs_active.row(k) = rhs.row(active[k]);
        }
        const Eigen::MatrixXd u_active = m_lu[m].solve(rhs_active);
        for (size_t k = 0; k < active.size(); ++k) {
            u.row(active[k]) = u_active.row(k);
        }
        // u_inactive = rhs_inactive + K_inactive,active u_active
        const Eigen::MatrixXd coupled = m_coupling[m] * u_active;
        for (size_t k = 0; k < inactive.size(); ++k) {
            u.row(inactive[k]) -= coupled.row(k);
        }
        return u;
    }

    Eigen::MatrixXd
    ColumnOperator::apply_inverse_transpose(int m,
                                            const Eigen::MatrixXd& rhs) const {
        if (m_solver == Solver::iterative) {
            return iterative_inverse_transpose(m, rhs);
        }
        // (I - K)^T with K = [[K_aa, 0], [K_ia, 0]]: lambda_i = rhs_i and
        // (I - K_aa)^T lambda_a = rhs_a + K_ia^T lambda_i.
        const std::vector<int>& active = m_active[m];
        const std::vector<int>& inactive = m_inactive[m];
        if (active.empty()) {
            return rhs;
        }
        if (inactive.empty()) {
            return m_lu[m].transpose().solve(rhs);
        }
        Eigen::MatrixXd lambda = rhs;
        Eigen::MatrixXd rhs_inactive(inactive.size(), rhs.cols());
        for (size_t k = 0; k < inactive.size(); ++k) {
            rhs_inactive.row(k) = rhs.row(inactive[k]);
        }
        Eigen::MatrixXd rhs_active(active.size(), rhs.cols());
        for (size_t k = 0; k < active.size(); ++k) {
            rhs_active.row(k) = rhs.row(active[k]);
        }
        rhs_active.noalias() -= m_coupling[m].transpose() * rhs_inactive;
        const Eigen::MatrixXd lambda_active =
            m_lu[m].transpose().solve(rhs_active);
        for (size_t k = 0; k < active.size(); ++k) {
            lambda.row(active[k]) = lambda_active.row(k);
        }
        return lambda;
    }

    Eigen::MatrixXd ColumnOperator::forcing_coefficients(
        int m, const Eigen::Ref<const Eigen::VectorXd>& cos_sza) const {
        const int lm = m_num_legendre - m;
        const double norm = (m == 0 ? 1.0 : 2.0) / (4.0 * kPi);
        Eigen::MatrixXd coefficients(cos_sza.size(), lm);
        Eigen::VectorXd ps(m_num_legendre);
        for (Eigen::Index k = 0; k < cos_sza.size(); ++k) {
            // Pi_l(mu_node) B_l Pi_l(-mu0) e_I: pbar(l, m, -mu0) =
            // (-1)^(l + m) pbar(l, m, mu0)
            pbar(m_num_legendre, m, cos_sza(k), ps.head(lm));
            for (int li = 0; li < lm; ++li) {
                const double sign = ((m + li) % 2 == 0) ? 1.0 : -1.0;
                coefficients(k, li) = norm * sign * ps(li);
            }
        }
        return coefficients;
    }

    Eigen::MatrixXd ColumnOperator::forcing_sources(
        const Eigen::VectorXd& ssa, const Eigen::MatrixXd& a1,
        const Eigen::MatrixXd& b1,
        const Eigen::Ref<const Eigen::MatrixXd>& transmission) const {
        const int n = m_rays.num_levels();
        const int num_legendre = m_num_legendre;
        const int num_columns = static_cast<int>(transmission.cols());
        const int channels = m_num_stokes == 3 ? 2 : 1;
        Eigen::MatrixXd sources =
            Eigen::MatrixXd::Zero(n, channels * num_columns * num_legendre);
        for (int b = 0; b < channels; ++b) {
            const Eigen::MatrixXd& coefficient = b == 0 ? a1 : b1;
            const int rows =
                std::min(num_legendre, static_cast<int>(coefficient.rows()));
            for (int k = 0; k < num_columns; ++k) {
                for (int l = 0; l < rows; ++l) {
                    sources.col((b * num_columns + k) * num_legendre + l) =
                        (ssa.array() * coefficient.row(l).transpose().array() *
                         transmission.col(k).array())
                            .matrix();
                }
            }
        }
        return sources;
    }

    void ColumnOperator::add_forcing_radiance(
        int m, const Eigen::MatrixXd& coefficients,
        const Eigen::MatrixXd& forcing, RowMatrix& radiance) const {
        const int lm = m_num_legendre - m;
        const int num_legendre = m_num_legendre;
        const int num_columns = static_cast<int>(coefficients.rows());
        const int components = num_components(m);
        const auto node_pbar = m_node_pbar[m].leftCols(lm);
        for (int k = 0; k < num_columns; ++k) {
            const Eigen::VectorXd coefficient = coefficients.row(k).transpose();
            radiance.col(k).noalias() +=
                (node_pbar.array() *
                 forcing.middleCols(k * num_legendre + m, lm).array())
                    .matrix() *
                coefficient;
            if (components > 1) {
                // the sun scatters into P_l(-mu0) (a1_l, b1_l, 0)
                const auto f_b1 =
                    forcing.middleCols((num_columns + k) * num_legendre + m, lm)
                        .array();
                radiance.col(num_columns + k).noalias() +=
                    (m_node_r[m].leftCols(lm).array() * f_b1).matrix() *
                    coefficient;
                if (components == 3) {
                    radiance.col(2 * num_columns + k).noalias() -=
                        (m_node_t[m].leftCols(lm).array() * f_b1).matrix() *
                        coefficient;
                }
            }
        }
    }

    void ColumnOperator::forcing_radiance_transpose(
        int m, const Eigen::MatrixXd& coefficients, const RowMatrix& radiance,
        RowMatrix& forcing) const {
        const int lm = m_num_legendre - m;
        const int num_legendre = m_num_legendre;
        const int num_columns = static_cast<int>(coefficients.rows());
        const int components = num_components(m);
        const RowMatrix coefficient = coefficients;
        // one slot at a time, every array contiguous in l
        for (Eigen::Index r = 0; r < radiance.rows(); ++r) {
            const double* bar = radiance.row(r).data();
            double* out = forcing.row(r).data();
            const double* p = m_node_pbar[m].row(r).data();
            const double* rr =
                components > 1 ? m_node_r[m].row(r).data() : nullptr;
            const double* tt =
                components == 3 ? m_node_t[m].row(r).data() : nullptr;
            for (int k = 0; k < num_columns; ++k) {
                const double* c = coefficient.row(k).data();
                const double i_bar = bar[k];
                if (i_bar != 0.0) {
                    double* f = out + k * num_legendre + m;
                    for (int li = 0; li < lm; ++li) {
                        f[li] += p[li] * c[li] * i_bar;
                    }
                }
                if (components > 1) {
                    // the sun scatters into P_l(-mu0) (a1_l, b1_l, 0)
                    const double q_bar = bar[num_columns + k];
                    const double u_bar =
                        components == 3 ? bar[2 * num_columns + k] : 0.0;
                    double* f = out + (num_columns + k) * num_legendre + m;
                    if (components == 3) {
                        for (int li = 0; li < lm; ++li) {
                            f[li] += c[li] * (rr[li] * q_bar - tt[li] * u_bar);
                        }
                    } else {
                        for (int li = 0; li < lm; ++li) {
                            f[li] += c[li] * rr[li] * q_bar;
                        }
                    }
                }
            }
        }
    }

    Eigen::MatrixXd
    ColumnOperator::reflection_of(int m, const Eigen::MatrixXd& brdf) const {
        // R(c, c') = pi (1 + delta_m0) w_c' mu_c' rho_m(mu_c', mu_c)
        const Eigen::RowVectorXd flux =
            (kPi * (m == 0 ? 2.0 : 1.0)) *
            m_rays.core_weight().cwiseProduct(m_rays.core_mu()).transpose();
        return brdf.array().rowwise() * flux.array();
    }

    Eigen::MatrixXd
    ColumnOperator::surface_matrix(const std::vector<ColumnSolution>& solutions,
                                   int m) const {
        Eigen::MatrixXd ground(m_rays.num_core(), solutions.size());
        for (size_t k = 0; k < solutions.size(); ++k) {
            ground.col(k) = solutions[k].ground.at(m);
        }
        return ground;
    }

    RowMatrix ColumnOperator::direct_boundary(
        int m, const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
        const Eigen::Ref<const Eigen::MatrixXd>& transmission,
        const Eigen::MatrixXd& brdf_solar) const {
        const int num_columns = static_cast<int>(cos_sza.size());
        const double sign = (m % 2 == 0) ? 1.0 : -1.0;
        RowMatrix direct(m_rays.num_core(), num_columns);
        const bool shared = brdf_solar.cols() == 1;
        for (int k = 0; k < num_columns; ++k) {
            direct.col(k) =
                (sign * std::max(cos_sza(k), 0.0) * transmission(0, k)) *
                brdf_solar.col(shared ? 0 : k);
        }
        return direct;
    }

    int ColumnOperator::num_source_orders(int m) const {
        return std::clamp(m_max_source_legendre - m, 0, m_num_legendre - m);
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
        for (int m = 0; m < m_surface_modes; ++m) {
            if (m_brdf_solar[m].cols() != num_columns &&
                m_brdf_solar[m].cols() != 1) {
                throw std::invalid_argument(
                    "ColumnOperator::solve requires brdf_solar with one "
                    "column per cos_sza, or a single column");
            }
        }
        solutions.resize(num_columns);
        for (int k = 0; k < num_columns; ++k) {
            solutions[k].psi.resize(num_legendre);
            solutions[k].ground.resize(m_surface_modes);
        }

        // path integrals of the singly scattered source per order and column
        const Eigen::MatrixXd forcing = isotropic_sweep(
            forcing_sources(m_ssa, m_legendre, m_b1, transmission));

        const RowMatrix forcing_rows = forcing;
        Eigen::MatrixXd rhs;
        for (int m = 0; m < num_legendre; ++m) {
            const int lm = num_legendre - m;
            const int components = num_components(m);
            const int per_level = lm * components;
            const int core = n * per_level;
            // moments at every level, and the surface flux, of the
            // first-order radiance at every node: exact scattering angle,
            // Pi_l(mu_node) B_l Pi_l(-mu0) e_I
            const RowMatrix direct =
                m < m_surface_modes
                    ? direct_boundary(m, cos_sza, transmission, m_brdf_solar[m])
                    : RowMatrix();
            first_order_moments(m, forcing_coefficients(m, cos_sza),
                                forcing_rows, direct, rhs);
            const Eigen::MatrixXd u = apply_inverse(m, rhs);
            for (int k = 0; k < num_columns; ++k) {
                solutions[k].psi[m] =
                    Eigen::Map<const RowMatrix>(u.col(k).data(), n, per_level);
                if (m < m_surface_modes) {
                    solutions[k].ground[m] =
                        u.col(k).segment(core, surface_rows(m));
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
