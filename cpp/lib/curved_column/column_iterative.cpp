// Matrix-free solver of the curved-column operator.
//
// Per mode m the system is (I - K_m) u = r with K_m = P_m S_m D_m: D_m the
// scattering coefficients ssa B_l (orders below the source cap, pruned
// entries zero), S_m the ray sweep from level sources to node radiance and
// P_m the projection onto the moments (and, for m = 0, the surface).
//
// The sweep is the same sum over sub-steps as build()'s dense assembly, but
// reordered: per segment and order the sub-step weights times the angular
// function are summed once per wavelength (the tables), so one application
// of S_m costs one small product per segment instead of one per sub-step.
// GMRES then solves the system on the source orders; the other orders follow
// from one more application, u = r + K_m u_sources.  The transposed solve
// (derivatives) uses the transposed pieces.

#include "column_operator.h"

#include "legendre.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <type_traits>

#include <spdlog/spdlog.h>

namespace sasktran2::curved_column {
    namespace {
        /** |ssa * B_l| entries at or below this add no source (as build()). */
        constexpr double kNoSource = 1e-12;

        /** Restarted GMRES for every column of b at once (the operator is
         *  applied to the unconverged columns together), each column with its
         *  own Krylov space.  x holds the initial guess (zero costs no
         *  application) and receives the solution; stops when the norm of
         *  every column's residual, as GMRES tracks it, is at most target(k),
         *  or after max_applications (converged is then false).  A column
         *  whose residual is not finite gets NaN rather than passing as
         *  converged.  Returns the number of operator applications. */
        template <class Apply>
        int block_gmres(const Apply& apply, const Eigen::MatrixXd& b,
                        Eigen::MatrixXd& x, const Eigen::VectorXd& target,
                        int restart, int max_applications, bool& converged) {
            converged = true;
            const int rows = static_cast<int>(b.rows());
            const int cols = static_cast<int>(b.cols());
            std::vector<Eigen::MatrixXd> basis(restart + 1,
                                               Eigen::MatrixXd(rows, cols));
            std::vector<Eigen::MatrixXd> hessenberg(
                cols, Eigen::MatrixXd::Zero(restart + 1, restart));
            Eigen::MatrixXd cs(restart, cols);
            Eigen::MatrixXd sn(restart, cols);
            Eigen::MatrixXd g(restart + 1, cols);
            Eigen::MatrixXd w(rows, cols);
            std::vector<char> active(cols);
            int applications = 0;
            bool start = x.isZero(0.0);
            // apply() to the active columns of v only (w's other columns are
            // left as they are): converged columns and zero right-hand sides
            // cost nothing
            std::vector<int> live;
            Eigen::MatrixXd v_live;
            Eigen::MatrixXd w_live;
            auto apply_active = [&](const Eigen::MatrixXd& v,
                                    Eigen::MatrixXd& out) {
                live.clear();
                for (int k = 0; k < cols; ++k) {
                    if (active[k]) {
                        live.push_back(k);
                    }
                }
                if (static_cast<int>(live.size()) == cols) {
                    apply(v, out);
                    return;
                }
                v_live.resize(rows, live.size());
                for (size_t i = 0; i < live.size(); ++i) {
                    v_live.col(i) = v.col(live[i]);
                }
                apply(v_live, w_live);
                for (size_t i = 0; i < live.size(); ++i) {
                    out.col(live[i]) = w_live.col(i);
                }
            };
            while (true) {
                Eigen::MatrixXd r;
                if (start) {
                    r = b;
                    start = false;
                } else {
                    apply(x, w);
                    ++applications;
                    r = b - w;
                }
                bool any = false;
                for (int k = 0; k < cols; ++k) {
                    const double beta = r.col(k).norm();
                    if (!std::isfinite(beta)) {
                        x.col(k).setConstant(
                            std::numeric_limits<double>::quiet_NaN());
                    }
                    active[k] = std::isfinite(beta) && beta > target(k);
                    any = any || active[k];
                    g.col(k).setZero();
                    g(0, k) = beta;
                    basis[0].col(k) = active[k]
                                          ? Eigen::VectorXd(r.col(k) / beta)
                                          : Eigen::VectorXd::Zero(rows);
                }
                if (!any || applications >= max_applications) {
                    converged = !any;
                    return applications;
                }
                std::vector<int> used(cols, 0);
                bool remaining = false;
                for (int i = 0; i < restart; ++i) {
                    apply_active(basis[i], w);
                    ++applications;
                    remaining = false;
                    for (int k = 0; k < cols; ++k) {
                        if (!active[k]) {
                            basis[i + 1].col(k).setZero();
                            continue;
                        }
                        Eigen::MatrixXd& h = hessenberg[k];
                        auto v = w.col(k);
                        // modified Gram-Schmidt, twice for stability
                        for (int pass = 0; pass < 2; ++pass) {
                            for (int j = 0; j <= i; ++j) {
                                const double dot = basis[j].col(k).dot(v);
                                h(j, i) = (pass == 0 ? 0.0 : h(j, i)) + dot;
                                v -= dot * basis[j].col(k);
                            }
                        }
                        const double norm = v.norm();
                        h(i + 1, i) = norm;
                        basis[i + 1].col(k) = norm > 0.0
                                                  ? Eigen::VectorXd(v / norm)
                                                  : Eigen::VectorXd::Zero(rows);
                        for (int j = 0; j < i; ++j) {
                            const double a = h(j, i);
                            const double c = h(j + 1, i);
                            h(j, i) = cs(j, k) * a + sn(j, k) * c;
                            h(j + 1, i) = -sn(j, k) * a + cs(j, k) * c;
                        }
                        const double denominator = std::hypot(h(i, i), norm);
                        cs(i, k) =
                            denominator > 0.0 ? h(i, i) / denominator : 1.0;
                        sn(i, k) = denominator > 0.0 ? norm / denominator : 0.0;
                        h(i, i) = denominator;
                        h(i + 1, i) = 0.0;
                        g(i + 1, k) = -sn(i, k) * g(i, k);
                        g(i, k) = cs(i, k) * g(i, k);
                        used[k] = i + 1;
                        if (std::abs(g(i + 1, k)) <= target(k) || norm == 0.0) {
                            active[k] = 0;
                        } else {
                            remaining = true;
                        }
                    }
                    if (!remaining || applications >= max_applications - 1) {
                        break;
                    }
                }
                for (int k = 0; k < cols; ++k) {
                    const int count = used[k];
                    if (count == 0) {
                        continue;
                    }
                    const Eigen::VectorXd y =
                        hessenberg[k]
                            .topLeftCorner(count, count)
                            .triangularView<Eigen::Upper>()
                            .solve(g.col(k).head(count));
                    for (int j = 0; j < count; ++j) {
                        x.col(k) += y(j) * basis[j].col(k);
                    }
                }
                if (!remaining) {
                    // converged within this cycle: no residual to recompute
                    return applications;
                }
            }
        }

        /** block_gmres() from zero for the span of b's columns instead of
         *  the columns: those of neighbouring solar zenith angles are nearly
         *  dependent.  In units of the targets, b = Q R + rest
         *  (span_basis()) with every column of the rest below its target;
         *  direction i is solved to 1 / max_k |R(i, k)|, so that each column
         *  k ends within about target(k), and the later directions take few
         *  applications.  The rest is its own solution (nothing scatters
         *  it), so a b below the targets costs no application. */
        template <class Apply>
        int span_gmres(const Apply& apply, const Eigen::MatrixXd& b,
                       Eigen::MatrixXd& x, const Eigen::VectorXd& target,
                       int restart, int max_applications, bool& converged) {
            converged = true;
            const int rows = static_cast<int>(b.rows());
            const int cols = static_cast<int>(b.cols());
            x = Eigen::MatrixXd::Zero(rows, cols);
            for (int k = 0; k < cols; ++k) {
                if (!std::isfinite(target(k))) {
                    x.col(k).setConstant(
                        std::numeric_limits<double>::quiet_NaN());
                } else if (target(k) > 0.0) {
                    x.col(k) = b.col(k) / target(k);
                }
            }
            Eigen::MatrixXd q;
            Eigen::MatrixXd r;
            const int rank = span_basis(x, 1.0, q, r);
            int applications = 0;
            if (rank > 0) {
                Eigen::VectorXd size = Eigen::VectorXd::Zero(rank);
                for (int k = 0; k < cols; ++k) {
                    if (std::isfinite(target(k))) {
                        size = size.cwiseMax(r.col(k).cwiseAbs());
                    }
                }
                Eigen::MatrixXd y = Eigen::MatrixXd::Zero(rows, rank);
                applications =
                    block_gmres(apply, q, y, size.cwiseInverse(), restart,
                                max_applications, converged);
                x.noalias() += y * r;
            }
            for (int k = 0; k < cols; ++k) {
                x.col(k) *= target(k);
            }
            return applications;
        }

        /** Columns an operator application takes at once: the most that
         *  with_fixed_columns() has kernels for. */
        constexpr int kMaxFixedColumns = 8;

        /** f(first, count) for blocks of at most kMaxFixedColumns of the
         *  columns, as even as possible. */
        template <class F> void column_blocks(int cols, F&& f) {
            const int blocks =
                std::max(1, (cols + kMaxFixedColumns - 1) / kMaxFixedColumns);
            for (int i = 0; i < blocks; ++i) {
                const int first = cols * i / blocks;
                f(first, cols * (i + 1) / blocks - first);
            }
        }
    } // namespace

    int ColumnOperator::source_rows(int m) const {
        return m_rays.num_levels() * num_source_orders(m) * num_components(m) +
               surface_rows(m);
    }

    void ColumnOperator::build_tables(bool per_mode) {
        const int n = m_rays.num_levels();
        const int num_segments = m_rays.num_segments();
        const int num_legendre = m_num_legendre;
        const bool vector = m_num_stokes == 3;

        // isotropic weights and the surface response
        m_iso_lo.assign(num_segments, 0.0);
        m_iso_hi.assign(num_segments, 0.0);
        for (int s = 0; s < num_segments; ++s) {
            for (int q = m_seg_ptr[s]; q < m_seg_ptr[s + 1]; ++q) {
                m_iso_lo[s] += m_sub_lo[q];
                m_iso_hi[s] += m_sub_hi[q];
            }
        }
        // Their derivatives along the extinction k_t at the layer's t-th
        // extinction altitude.  With dtau_q = (g_q,t k_t + ...) dt and c_q =
        // exp(-tau after q) (1 - exp(-dtau_q)),
        //   d c_q / d k_t = dt (dc_q g_q,t - c_q sum_{q' > q} g_q',t),
        // so for any w_q and values v_q
        //   sum_q (d c_q / d k_t) w_q v_q
        //     = dt sum_q g_q,t (dc_q w_q v_q - sum_{q' < q} c_q' w_q' v_q'):
        // the last sum is the weight table (c w v) before sub-step q is
        // added, and each sub-step adds to the two t it interpolates
        // between.  build tables' run() uses the same identity.
        const int sets = m_ext_sets;
        m_iso_derivative.assign(
            m_derivatives ? static_cast<size_t>(num_segments) * sets * 2 : 0,
            0.0);
        m_seg_g.assign(
            m_derivatives ? static_cast<size_t>(num_segments) * sets : 0, 0.0);
        if (m_derivatives) {
            for (int s = 0; s < num_segments; ++s) {
                const double dt = m_seg_dt[s];
                double* iso =
                    m_iso_derivative.data() + static_cast<size_t>(s) * sets * 2;
                double* g = m_seg_g.data() + static_cast<size_t>(s) * sets;
                double before_lo = 0.0;
                double before_hi = 0.0;
                for (int q = m_seg_ptr[s]; q < m_seg_ptr[s + 1]; ++q) {
                    const double f = m_sub_frac[q];
                    const int t = m_sub_ext[q];
                    const double e = m_sub_efrac[q];
                    const double lo = m_sub_dc[q] * (1.0 - f) - before_lo;
                    const double hi = m_sub_dc[q] * f - before_hi;
                    const double g0 = dt * (1.0 - e);
                    const double g1 = dt * e;
                    iso[2 * t] += g0 * lo;
                    iso[2 * t + 1] += g0 * hi;
                    iso[2 * t + 2] += g1 * lo;
                    iso[2 * t + 3] += g1 * hi;
                    g[t] += g0;
                    g[t + 1] += g1;
                    // the source fraction's own extinction dependence
                    const double c = m_sub_c[q];
                    const double* phi =
                        m_sub_dfrac.data() + static_cast<size_t>(q) * sets;
                    for (int x = 0; x < sets; ++x) {
                        iso[2 * x] -= c * phi[x];
                        iso[2 * x + 1] += c * phi[x];
                    }
                    before_lo += m_sub_lo[q];
                    before_hi += m_sub_hi[q];
                }
            }
        }
        m_ground_response.setZero(m_rays.num_nodes());
        {
            double ground = 0.0;
            int previous = -1;
            for (int s = 0; s < num_segments; ++s) {
                const int a = m_rays.seg_from()[s];
                if (a != previous) {
                    ground = m_ground_out_core[a] >= 0 ? 1.0 : 0.0;
                    m_ground_response(m_node_slot[a]) = ground;
                }
                ground *= m_seg_trans[s];
                const int b = m_rays.seg_to()[s];
                m_ground_response(m_node_slot[b]) = ground;
                previous = b;
            }
        }
        if (!per_mode) {
            m_tables.clear();
            m_table_orders.clear();
            m_segment_orders.clear();
            m_derivative_tables.clear();
            m_shift_tables.clear();
            return;
        }
        // set_diffuse_shift(): two more sets of tables, weights times d and
        // d^2
        const bool displaced = m_diffuse_shift && !m_derivatives;
        m_shift_tables.resize(displaced ? 2 : 0);
        for (auto& tables : m_shift_tables) {
            tables.resize(num_legendre);
        }
        // Without set_derivatives() the derivative tables are unused
        // (has_derivative_tables()); they keep their memory for the next
        // build that has them, as m_tables does.

        // masked coefficients of D, as build()'s active set
        m_source_coefficients.assign(static_cast<size_t>(n) * num_legendre,
                                     {0.0, 0.0, 0.0, 0.0, 0.0});
        std::vector<int> level_orders(n, 0); // 1 + highest order with a source
        for (int j = 0; j < n; ++j) {
            for (int l = 0; l < num_legendre; ++l) {
                if (l >= m_max_source_legendre) {
                    break;
                }
                const double w = m_ssa(j);
                const double a1 = w * m_legendre(l, j);
                double b1 = 0.0;
                double a2 = 0.0;
                double a3 = 0.0;
                if (vector) {
                    b1 = w * m_b1(l, j);
                    a2 = w * m_a2(l, j);
                    a3 = w * m_a3(l, j);
                }
                // columns of ssa B_l: (a1, b1, 0), (b1, a2, 0), (0, 0, a3)
                const bool c0 =
                    std::max(std::abs(a1), std::abs(b1)) > kNoSource;
                const bool c1 =
                    std::max(std::abs(b1), std::abs(a2)) > kNoSource;
                const bool c2 = std::abs(a3) > kNoSource;
                auto& d = m_source_coefficients[j * num_legendre + l];
                d = {c0 ? a1 : 0.0, c0 ? b1 : 0.0, c1 ? b1 : 0.0, c1 ? a2 : 0.0,
                     c2 ? a3 : 0.0};
                // derivatives need every order: a zero moment can have a
                // non-zero derivative
                if (c0 || (vector && (c1 || c2)) || m_derivatives) {
                    level_orders[j] = l + 1;
                }
            }
        }

        const int kinds = vector ? 6 : 2;
        m_tables.resize(num_legendre);
        m_table_orders.assign(num_legendre, 0);
        m_segment_orders.assign(num_legendre, {});
        int end = 0; // one past the highest order any table needs
        int num_modes = 0;
        for (int m = 0; m < num_legendre; ++m) {
            const int ns = num_source_orders(m);
            m_table_orders[m] = ns;
            // run() writes every entry, the orders a segment lacks as zero
            m_tables[m].resize(static_cast<size_t>(num_segments) * kinds * ns);
            if (m_derivatives) {
                m_derivative_tables.resize(sets);
                for (auto& tables : m_derivative_tables) {
                    tables.resize(num_legendre);
                    tables[m].resize(static_cast<size_t>(num_segments) * kinds *
                                     ns);
                }
            }
            for (auto& tables : m_shift_tables) {
                tables[m].resize(m_tables[m].size());
            }
            m_segment_orders[m].assign(num_segments, 0);
            for (int s = 0; s < num_segments; ++s) {
                const int j0 = m_rays.seg_layer()[s];
                const int top =
                    std::max(level_orders[j0], level_orders[j0 + 1]);
                m_segment_orders[m][s] = std::clamp(top - m, 0, ns);
            }
            if (ns > 0) {
                end = std::max(end, m + ns);
                num_modes = m + 1;
            }
        }
        if (end == 0) {
            return;
        }
        if (vector) {
            if (!m_generalised || m_generalised->max_legendre() < end) {
                m_generalised = std::make_unique<GeneralisedRecurrence>(
                    std::max(end, num_legendre));
            }
        } else if (!m_recurrence || m_recurrence->max_legendre() < end) {
            m_recurrence =
                std::make_unique<PbarRecurrence>(std::max(end, num_legendre));
        }
        // The recurrences of all modes at one sub-step are stepped together,
        // order index i = l - m outermost and modes innermost, so each step
        // is a run of independent multiply-adds rather than one long
        // dependency chain per mode.  A segment's orders are
        // max(0, T - m) with T its m = 0 count, so the modes still running
        // at step i are m < T - i.
        const int M = num_modes;
        const PbarRecurrence& pbar_rec =
            vector ? m_generalised->pbar() : *m_recurrence;
        // coefficients as [i * M + m] for l = m + i
        std::vector<double> pa(static_cast<size_t>(end) * M, 0.0);
        std::vector<double> pb(static_cast<size_t>(end) * M, 0.0);
        std::vector<double> pstart(M);
        std::vector<double> pfirst(M);
        for (int m = 0; m < M; ++m) {
            pstart[m] = pbar_rec.start(m);
            pfirst[m] = std::sqrt(2.0 * m + 1.0);
            for (int i = 2; m + i < end; ++i) {
                pa[i * M + m] = pbar_rec.a(m, m + i);
                pb[i * M + m] = pbar_rec.b(m, m + i);
            }
        }
        // d^l_{m,+-2} (k = 0, 1) start at l0 = max(m, 2), i.e. step
        // i0 = 2, 1, 0, 0, ... for m = 0, 1, 2, 3, ...
        std::vector<double> ga[2], gb[2], gc[2], gstart[2];
        if (vector) {
            for (int k = 0; k < 2; ++k) {
                ga[k].assign(static_cast<size_t>(end) * M, 0.0);
                gb[k].assign(static_cast<size_t>(end) * M, 0.0);
                gc[k].assign(static_cast<size_t>(end) * M, 0.0);
                gstart[k].resize(M);
                for (int m = 0; m < M; ++m) {
                    gstart[k][m] = m_generalised->start(k, m);
                    for (int l = std::max(m, 2) + 1; l < end; ++l) {
                        const int i = l - m;
                        ga[k][i * M + m] = m_generalised->a(k, m, l);
                        gb[k][i * M + m] = m_generalised->b(k, m, l);
                        gc[k][i * M + m] = m_generalised->c(k, m, l);
                    }
                }
            }
        }
        std::vector<double> pbuffer(3 * static_cast<size_t>(M));
        std::vector<double> r_row(M);
        std::vector<double> t_row(M);
        std::vector<double> d_cur[2], d_prev[2];
        for (int k = 0; k < 2; ++k) {
            d_cur[k].assign(M, 0.0);
            d_prev[k].assign(M, 0.0);
        }
        // One segment's tables as [set][kind][i * M + m], contiguous over
        // the modes, scattered to the tables once the segment is summed.
        // Set 0 has the weights (lo, hi); with derivatives set 1 + t has
        // their derivatives along the extinction k_t (the identity above:
        // a sub-step adds dt g (dc w v - set 0 so far) to the two sets it
        // interpolates between); with displaced sets 1 and 2 have the
        // weights times d and d^2, d the ray's angle to the segment's end.
        const int num_sets = m_derivatives ? 1 + sets : (displaced ? 3 : 1);
        const size_t stride = static_cast<size_t>(end) * M;
        const size_t set_stride = kinds * stride;
        std::vector<double> acc(num_sets * set_stride);
        std::vector<double> minus_power(M + 3);
        std::vector<double> plus_power(M + 3);
        // derivatives: a sub-step's source fraction depends on every
        // extinction of its layer; those outside the two sets it
        // interpolates between, as offsets into acc and coefficients c dfrac
        std::vector<size_t> extra_offset(sets);
        std::vector<double> extra_coefficient(sets);
        auto run = [&](auto derivatives, auto displacements) {
            // types, not constexpr locals: MSVC rejects the latter in
            // if constexpr within a generic lambda (C2131)
            using Deriv = decltype(derivatives);
            using Displaced = decltype(displacements);
            const int nsets = num_sets;
            auto table_set = [&](int set) -> std::vector<std::vector<double>>& {
                return set == 0
                           ? m_tables
                           : (Displaced::value ? m_shift_tables[set - 1]
                                               : m_derivative_tables[set - 1]);
            };
            // segment s's tables of the modes from first_mode on are zero
            auto zero_modes = [&](int s, int first_mode) {
                for (int set = 0; set < nsets; ++set) {
                    std::vector<std::vector<double>>& tables = table_set(set);
                    for (int m = first_mode; m < num_legendre; ++m) {
                        const size_t block =
                            static_cast<size_t>(kinds) * m_table_orders[m];
                        std::fill_n(tables[m].data() + s * block, block, 0.0);
                    }
                }
            };
            for (int s = 0; s < num_segments; ++s) {
                const int top = M > 0 ? m_segment_orders[0][s] : 0;
                if (top == 0) {
                    zero_modes(s, 0);
                    continue;
                }
                const int modes = std::min(top, M);
                zero_modes(s, modes);
                const size_t used = static_cast<size_t>(top) * M;
                for (int set = 0; set < nsets; ++set) {
                    for (int kind = 0; kind < kinds; ++kind) {
                        std::fill_n(acc.data() + set * set_stride +
                                        kind * stride,
                                    used, 0.0);
                    }
                }
                const double dt = m_seg_dt[s];
                const int q0 = m_seg_ptr[s];
                const double impact =
                    std::sqrt(std::max(m_rays.seg_p2()[s], 0.0));
                const double alpha_end =
                    std::atan2(m_rays.seg_t_to()[s], impact);
                for (int q = q0; q < m_seg_ptr[s + 1]; ++q) {
                    // displaced: the angle d to the segment's end
                    double turn = 0.0;
                    if constexpr (Displaced::value) {
                        turn = alpha_end - std::atan2(m_rays.seg_t_from()[s] +
                                                          (q - q0 + 0.5) * dt,
                                                      impact);
                    }
                    const double mu = m_sub_mu[q];
                    const double w_lo = m_sub_lo[q];
                    const double w_hi = m_sub_hi[q];
                    // derivatives: dc w for each side, and the two sets
                    // with their interpolation weights dt g
                    double dc_lo = 0.0;
                    double dc_hi = 0.0;
                    double g0 = 0.0;
                    double g1 = 0.0;
                    // c d f / d k on the two sets, and the other sets
                    double a0 = 0.0;
                    double a1 = 0.0;
                    int num_extra = 0;
                    size_t first_set = 0;
                    if constexpr (Deriv::value) {
                        const double f = m_sub_frac[q];
                        const double e = m_sub_efrac[q];
                        const int t = m_sub_ext[q];
                        dc_lo = m_sub_dc[q] * (1.0 - f);
                        dc_hi = m_sub_dc[q] * f;
                        g0 = dt * (1.0 - e);
                        g1 = dt * e;
                        first_set = (1 + t) * set_stride;
                        const double c = m_sub_c[q];
                        const double* phi =
                            m_sub_dfrac.data() + static_cast<size_t>(q) * sets;
                        a0 = c * phi[t];
                        a1 = c * phi[t + 1];
                        for (int x = 0; x < sets; ++x) {
                            if (x != t && x != t + 1 && phi[x] != 0.0) {
                                extra_offset[num_extra] = (1 + x) * set_stride;
                                extra_coefficient[num_extra] = c * phi[x];
                                ++num_extra;
                            }
                        }
                    }
                    // values of the modes begin <= m < count at step i into
                    // rows (kind, kind + 1) of set 0 and, with derivatives,
                    // of the two sets of this sub-step
                    auto deposit = [&](int kind, int i, int begin, int count,
                                       const double* value) {
                        double* out_lo = acc.data() + kind * stride +
                                         static_cast<size_t>(i) * M;
                        double* out_hi = out_lo + stride;
                        if constexpr (Deriv::value) {
                            double* d0_lo = out_lo + first_set;
                            double* d0_hi = d0_lo + stride;
                            double* d1_lo = d0_lo + set_stride;
                            double* d1_hi = d1_lo + stride;
                            for (int m = begin; m < count; ++m) {
                                const double v = value[m];
                                const double lo = dc_lo * v - out_lo[m];
                                const double hi = dc_hi * v - out_hi[m];
                                d0_lo[m] += g0 * lo - a0 * v;
                                d0_hi[m] += g0 * hi + a0 * v;
                                d1_lo[m] += g1 * lo - a1 * v;
                                d1_hi[m] += g1 * hi + a1 * v;
                                out_lo[m] += w_lo * v;
                                out_hi[m] += w_hi * v;
                            }
                            for (int x = 0; x < num_extra; ++x) {
                                double* dx_lo = out_lo + extra_offset[x];
                                double* dx_hi = dx_lo + stride;
                                const double a = extra_coefficient[x];
                                for (int m = begin; m < count; ++m) {
                                    dx_lo[m] -= a * value[m];
                                    dx_hi[m] += a * value[m];
                                }
                            }
                        } else {
                            for (int m = begin; m < count; ++m) {
                                out_lo[m] += w_lo * value[m];
                                out_hi[m] += w_hi * value[m];
                            }
                            if constexpr (Displaced::value) {
                                double weight = 1.0;
                                for (int set = 1; set < 3; ++set) {
                                    weight *= turn;
                                    double* lo = out_lo + set * set_stride;
                                    double* hi = lo + stride;
                                    for (int m = begin; m < count; ++m) {
                                        lo[m] += w_lo * weight * value[m];
                                        hi[m] += w_hi * weight * value[m];
                                    }
                                }
                            }
                        }
                    };
                    const double sine = std::sqrt(std::max(0.0, 1.0 - mu * mu));
                    double* p0 = pbuffer.data();
                    double* p1 = p0 + M;
                    double* p2 = p1 + M;
                    double power = 1.0;
                    for (int m = 0; m < modes; ++m) {
                        p0[m] = pstart[m] * power;
                        power *= sine;
                    }
                    deposit(0, 0, 0, modes, p0);
                    if (top > 1) {
                        const int count = std::min(top - 1, M);
                        for (int m = 0; m < count; ++m) {
                            p1[m] = mu * pfirst[m] * p0[m];
                        }
                        deposit(0, 1, 0, count, p1);
                    }
                    for (int i = 2; i < top; ++i) {
                        const double* a = pa.data() + i * M;
                        const double* b = pb.data() + i * M;
                        const int count = std::min(top - i, M);
                        for (int m = 0; m < count; ++m) {
                            p2[m] = a[m] * mu * p1[m] - b[m] * p0[m];
                        }
                        deposit(0, i, 0, count, p2);
                        double* rotate = p0;
                        p0 = p1;
                        p1 = p2;
                        p2 = rotate;
                    }
                    if (!vector) {
                        continue;
                    }
                    const double sm = std::sqrt(std::max(0.0, 1.0 - mu));
                    const double sp = std::sqrt(std::max(0.0, 1.0 + mu));
                    minus_power[0] = plus_power[0] = 1.0;
                    for (int k = 1; k <= modes + 2; ++k) {
                        minus_power[k] = minus_power[k - 1] * sm;
                        plus_power[k] = plus_power[k - 1] * sp;
                    }
                    auto start = [&](int m) {
                        const int am = std::abs(m - 2);
                        d_cur[0][m] =
                            gstart[0][m] * minus_power[am] * plus_power[m + 2];
                        d_cur[1][m] =
                            gstart[1][m] * minus_power[m + 2] * plus_power[am];
                        d_prev[0][m] = 0.0;
                        d_prev[1][m] = 0.0;
                    };
                    auto advance = [&](int i, int begin, int count) {
                        for (int k = 0; k < 2; ++k) {
                            const double* a = ga[k].data() + i * M;
                            const double* b = gb[k].data() + i * M;
                            const double* c = gc[k].data() + i * M;
                            double* cur = d_cur[k].data();
                            double* prev = d_prev[k].data();
                            for (int m = begin; m < count; ++m) {
                                const double next =
                                    (a[m] * mu - b[m]) * cur[m] -
                                    c[m] * prev[m];
                                prev[m] = cur[m];
                                cur[m] = next;
                            }
                        }
                    };
                    const double* plus = d_cur[0].data();
                    const double* minus = d_cur[1].data();
                    for (int i = 0; i < top; ++i) {
                        const int count = std::min(top - i, M);
                        // m >= 2 start at i = 0, m = 1 at i = 1, m = 0 at i = 2
                        if (i == 0) {
                            for (int m = 2; m < count; ++m) {
                                start(m);
                            }
                        } else {
                            advance(i, 2, count);
                        }
                        if (count > 1 && i >= 1) {
                            i == 1 ? start(1) : advance(i, 1, 2);
                        }
                        if (count > 0 && i >= 2) {
                            i == 2 ? start(0) : advance(i, 0, 1);
                        }
                        const int first = i >= 2 ? 0 : (i == 1 ? 1 : 2);
                        for (int m = first; m < count; ++m) {
                            r_row[m] = -0.5 * (plus[m] + minus[m]);
                            t_row[m] = -0.5 * (plus[m] - minus[m]);
                        }
                        deposit(2, i, first, count, r_row.data());
                        deposit(4, i, first, count, t_row.data());
                    }
                }
                for (int set = 0; set < nsets; ++set) {
                    std::vector<std::vector<double>>& tables = table_set(set);
                    for (int m = 0; m < modes; ++m) {
                        const int ns = m_table_orders[m];
                        double* table = tables[m].data() +
                                        static_cast<size_t>(s) * kinds * ns;
                        const int orders = top - m;
                        for (int kind = 0; kind < kinds; ++kind) {
                            const double* from = acc.data() + set * set_stride +
                                                 kind * stride + m;
                            double* to = table + kind * ns;
                            for (int i = 0; i < orders; ++i) {
                                to[i] = from[static_cast<size_t>(i) * M];
                            }
                            std::fill(to + orders, to + ns, 0.0);
                        }
                    }
                }
            }
        };
        if (m_derivatives) {
            run(std::true_type{}, std::false_type{});
        } else if (displaced) {
            run(std::false_type{}, std::true_type{});
        } else {
            run(std::false_type{}, std::false_type{});
        }
    }

    void ColumnOperator::apply_source(int m, const Eigen::MatrixXd& x,
                                      RowMatrix& sigma) const {
        const int n = m_rays.num_levels();
        const int ns = num_source_orders(m);
        const int components = num_components(m);
        const int cols = static_cast<int>(x.cols());
        const int L = m_num_legendre;
        sigma.resize(static_cast<Eigen::Index>(n) * ns * components, cols);
        for (int j = 0; j < n; ++j) {
            for (int li = 0; li < ns; ++li) {
                const auto& d = m_source_coefficients[j * L + m + li];
                const int row = (j * ns + li) * components;
                for (int k = 0; k < cols; ++k) {
                    const double xi = x(row, k);
                    if (components == 1) {
                        sigma(row, k) = d[0] * xi;
                        continue;
                    }
                    // column 0 of ssa B_l = (a1, b1), column 1 = (b1', a2)
                    const double xq = x(row + 1, k);
                    sigma(row, k) = d[0] * xi + d[2] * xq;
                    sigma(row + 1, k) = d[1] * xi + d[3] * xq;
                    if (components == 3) {
                        sigma(row + 2, k) = d[4] * x(row + 2, k);
                    }
                }
            }
        }
    }

    void ColumnOperator::apply_source_transpose(int m,
                                                const RowMatrix& sigma_bar,
                                                Eigen::MatrixXd& x_bar) const {
        const int n = m_rays.num_levels();
        const int ns = num_source_orders(m);
        const int components = num_components(m);
        const int cols = static_cast<int>(sigma_bar.cols());
        const int L = m_num_legendre;
        x_bar.resize(source_rows(m), cols);
        for (int j = 0; j < n; ++j) {
            for (int li = 0; li < ns; ++li) {
                const auto& d = m_source_coefficients[j * L + m + li];
                const int row = (j * ns + li) * components;
                for (int k = 0; k < cols; ++k) {
                    const double bi = sigma_bar(row, k);
                    if (components == 1) {
                        x_bar(row, k) = d[0] * bi;
                        continue;
                    }
                    const double bq = sigma_bar(row + 1, k);
                    x_bar(row, k) = d[0] * bi + d[1] * bq;
                    x_bar(row + 1, k) = d[2] * bi + d[3] * bq;
                    if (components == 3) {
                        x_bar(row + 2, k) = d[4] * sigma_bar(row + 2, k);
                    }
                }
            }
        }
    }

    namespace {
        /** Adds (w / 2) Pi_l^T of the node radiance path[s * C + k] to the
         *  moments out[(level * orders + li) * S + s][k] (row-major, C
         *  columns) of the node's level.  p, r, t: the node's functions. */
        template <int FS, int FC>
        inline void deposit_moments(int components_in, int cols_in, int orders,
                                    double hw, const double* p, const double* r,
                                    const double* t, const double* path,
                                    double* out) {
            const int cols = FC > 0 ? FC : cols_in;
            const int components = FS > 0 ? FS : components_in;
            if (components == 1) {
                for (int li = 0; li < orders; ++li) {
                    const double c = hw * p[li];
                    double* o = out + li * cols;
                    for (int k = 0; k < cols; ++k) {
                        o[k] += c * path[k];
                    }
                }
                return;
            }
            const double* pi = path;
            const double* pq = path + cols;
            const double* pu = path + 2 * cols;
            for (int li = 0; li < orders; ++li) {
                const double cp = hw * p[li];
                const double cr = hw * r[li];
                const double ct = hw * t[li];
                double* oi = out + (li * components) * cols;
                double* oq = oi + cols;
                if (components == 2) {
                    for (int k = 0; k < cols; ++k) {
                        oi[k] += cp * pi[k];
                        oq[k] += cr * pq[k];
                    }
                    continue;
                }
                double* ou = oq + cols;
                for (int k = 0; k < cols; ++k) {
                    oi[k] += cp * pi[k];
                    oq[k] += cr * pq[k] - ct * pu[k];
                    ou[k] += cr * pu[k] - ct * pq[k];
                }
            }
        }

        /** Transpose of deposit_moments(): path_bar += (w / 2) Pi_l y. */
        template <int FS, int FC>
        inline void gather_moments(int components_in, int cols_in, int orders,
                                   double hw, const double* p, const double* r,
                                   const double* t, const double* y,
                                   double* path_bar) {
            const int cols = FC > 0 ? FC : cols_in;
            const int components = FS > 0 ? FS : components_in;
            if (components == 1) {
                for (int li = 0; li < orders; ++li) {
                    const double c = hw * p[li];
                    const double* o = y + li * cols;
                    for (int k = 0; k < cols; ++k) {
                        path_bar[k] += c * o[k];
                    }
                }
                return;
            }
            double* bi = path_bar;
            double* bq = path_bar + cols;
            double* bu = path_bar + 2 * cols;
            for (int li = 0; li < orders; ++li) {
                const double cp = hw * p[li];
                const double cr = hw * r[li];
                const double ct = hw * t[li];
                const double* yi = y + (li * components) * cols;
                const double* yq = yi + cols;
                if (components == 2) {
                    for (int k = 0; k < cols; ++k) {
                        bi[k] += cp * yi[k];
                        bq[k] += cr * yq[k];
                    }
                    continue;
                }
                const double* yu = yq + cols;
                for (int k = 0; k < cols; ++k) {
                    bi[k] += cp * yi[k];
                    bq[k] += cr * yq[k] - ct * yu[k];
                    bu[k] += cr * yu[k] - ct * yq[k];
                }
            }
        }

        /** path[s * C + k] += the segment's integral of the sources s0 (lower
         *  level) and s1 (upper level), [li * S + s][k] row-major, with the
         *  table w = (P lo, P hi[, R lo, R hi, T lo, T hi]) of ns orders,
         *  the first `orders` used. */
        template <int FS, int FC>
        inline void add_segment(int components_in, int cols_in, int ns,
                                int orders, const double* w, const double* s0,
                                const double* s1, double* path) {
            const int cols = FC > 0 ? FC : cols_in;
            const int components = FS > 0 ? FS : components_in;
            if (components == 1) {
                for (int li = 0; li < orders; ++li) {
                    const double a = w[li];
                    const double b = w[ns + li];
                    const double* x0 = s0 + li * cols;
                    const double* x1 = s1 + li * cols;
                    for (int k = 0; k < cols; ++k) {
                        path[k] += a * x0[k] + b * x1[k];
                    }
                }
                return;
            }
            double* pi = path;
            double* pq = path + cols;
            double* pu = path + 2 * cols;
            for (int li = 0; li < orders; ++li) {
                const double plo = w[li];
                const double phi = w[ns + li];
                const double rlo = w[2 * ns + li];
                const double rhi = w[3 * ns + li];
                const double* i0 = s0 + (li * components) * cols;
                const double* i1 = s1 + (li * components) * cols;
                const double* q0 = i0 + cols;
                const double* q1 = i1 + cols;
                if (components == 2) {
                    for (int k = 0; k < cols; ++k) {
                        pi[k] += plo * i0[k] + phi * i1[k];
                        pq[k] += rlo * q0[k] + rhi * q1[k];
                    }
                    continue;
                }
                const double tlo = w[4 * ns + li];
                const double thi = w[5 * ns + li];
                const double* u0 = q0 + cols;
                const double* u1 = q1 + cols;
                // Q: R sQ - T sU; U: R sU - T sQ
                for (int k = 0; k < cols; ++k) {
                    pi[k] += plo * i0[k] + phi * i1[k];
                    pq[k] +=
                        rlo * q0[k] + rhi * q1[k] - (tlo * u0[k] + thi * u1[k]);
                    pu[k] +=
                        rlo * u0[k] + rhi * u1[k] - (tlo * q0[k] + thi * q1[k]);
                }
            }
        }

        /** Transpose of add_segment(): s0_bar, s1_bar += from path_bar. */
        template <int FS, int FC>
        inline void add_segment_transpose(int components_in, int cols_in,
                                          int ns, int orders, const double* w,
                                          const double* path_bar,
                                          double* s0_bar, double* s1_bar) {
            const int cols = FC > 0 ? FC : cols_in;
            const int components = FS > 0 ? FS : components_in;
            if (components == 1) {
                for (int li = 0; li < orders; ++li) {
                    const double a = w[li];
                    const double b = w[ns + li];
                    double* x0 = s0_bar + li * cols;
                    double* x1 = s1_bar + li * cols;
                    for (int k = 0; k < cols; ++k) {
                        x0[k] += a * path_bar[k];
                        x1[k] += b * path_bar[k];
                    }
                }
                return;
            }
            const double* bi = path_bar;
            const double* bq = path_bar + cols;
            const double* bu = path_bar + 2 * cols;
            for (int li = 0; li < orders; ++li) {
                const double plo = w[li];
                const double phi = w[ns + li];
                const double rlo = w[2 * ns + li];
                const double rhi = w[3 * ns + li];
                double* i0 = s0_bar + (li * components) * cols;
                double* i1 = s1_bar + (li * components) * cols;
                double* q0 = i0 + cols;
                double* q1 = i1 + cols;
                if (components == 2) {
                    for (int k = 0; k < cols; ++k) {
                        i0[k] += plo * bi[k];
                        i1[k] += phi * bi[k];
                        q0[k] += rlo * bq[k];
                        q1[k] += rhi * bq[k];
                    }
                    continue;
                }
                const double tlo = w[4 * ns + li];
                const double thi = w[5 * ns + li];
                double* u0 = q0 + cols;
                double* u1 = q1 + cols;
                for (int k = 0; k < cols; ++k) {
                    i0[k] += plo * bi[k];
                    i1[k] += phi * bi[k];
                    q0[k] += rlo * bq[k] - tlo * bu[k];
                    q1[k] += rhi * bq[k] - thi * bu[k];
                    u0[k] += rlo * bu[k] - tlo * bq[k];
                    u1[k] += rhi * bu[k] - thi * bq[k];
                }
            }
        }
        /** Calls f with std::integral_constant<int, cols> for 1 to
         *  kMaxFixedColumns columns (so the kernels' column loops have a fixed
         * length) and with 0 (run-time length) otherwise. */
        template <class F> void with_fixed_columns(int cols, F&& f) {
            switch (cols) {
            case 1:
                f(std::integral_constant<int, 1>{});
                break;
            case 2:
                f(std::integral_constant<int, 2>{});
                break;
            case 3:
                f(std::integral_constant<int, 3>{});
                break;
            case 4:
                f(std::integral_constant<int, 4>{});
                break;
            case 5:
                f(std::integral_constant<int, 5>{});
                break;
            case 6:
                f(std::integral_constant<int, 6>{});
                break;
            case 7:
                f(std::integral_constant<int, 7>{});
                break;
            case 8:
                f(std::integral_constant<int, 8>{});
                break;
            default:
                f(std::integral_constant<int, 0>{});
            }
        }
        /** with_fixed_columns() for the Stokes components (1 to 3) as well:
         *  f(components, columns) as integral constants. */
        template <class F>
        void with_fixed_shape(int components, int cols, F&& f) {
            with_fixed_columns(cols, [&](auto fc) {
                switch (components) {
                case 1:
                    f(std::integral_constant<int, 1>{}, fc);
                    break;
                case 2:
                    f(std::integral_constant<int, 2>{}, fc);
                    break;
                case 3:
                    f(std::integral_constant<int, 3>{}, fc);
                    break;
                default:
                    f(std::integral_constant<int, 0>{}, fc);
                }
            });
        }
    } // namespace

    void ColumnOperator::sweep_project(int m, const RowMatrix& sigma,
                                       const RowMatrix& boundary,
                                       int num_orders, RowMatrix& out) const {
        const int n = m_rays.num_levels();
        const int components = num_components(m);
        const int cols = static_cast<int>(sigma.cols());
        const int width = components * cols;
        const int ns = m_table_orders[m];
        const int kinds = m_num_stokes == 3 ? 6 : 2;
        const int per_level = ns * components;
        const int out_level = num_orders * components;
        const int core = n * out_level;
        const bool has_boundary = boundary.size() > 0;
        const bool surface = surface_rows(m) > 0;
        out.setZero(core + surface_rows(m), cols);
        const RowMatrix& node_p = m_node_pbar[m];
        const bool vector = components > 1;
        std::vector<double> heap(width);
        const double* table_base = m_tables[m].data();
        const std::vector<int>& segment_orders = m_segment_orders[m];

        with_fixed_shape(components, cols, [&](auto fs, auto fc) {
            constexpr int FS = decltype(fs)::value;
            constexpr int FC = decltype(fc)::value;
            constexpr int FW = FS * FC;
            // the path in registers when its size is known
            std::array<double, (FW > 0 ? FW : 1)> fixed_path{};
            double* path = FW > 0 ? fixed_path.data() : heap.data();
            const int w = FW > 0 ? FW : width;
            // types, not the constexpr locals: MSVC rejects those as
            // template arguments in a nested lambda (C2672)
            using Fs = decltype(fs);
            using Fc = decltype(fc);
            auto deposit = [&](int node) {
                const int slot = m_node_slot[node];
                const int level = m_slot_level[slot];
                deposit_moments<Fs::value, Fc::value>(
                    components, cols, num_orders, m_slot_half_weight(slot),
                    node_p.row(slot).data(),
                    vector ? m_node_r[m].row(slot).data() : nullptr,
                    vector ? m_node_t[m].row(slot).data() : nullptr, path,
                    out.data() +
                        static_cast<Eigen::Index>(level) * out_level * cols);
                if (surface) {
                    const int c = m_slot_ground_in[slot];
                    if (c >= 0) { // I arriving along core ray c
                        for (int k = 0; k < cols; ++k) {
                            out(core + c, k) += path[k];
                        }
                    }
                }
            };

            const int num_rays = static_cast<int>(m_ray_start.size()) - 1;
            for (int ray = 0; ray < num_rays; ++ray) {
                const int first = m_ray_start[ray];
                const int last = m_ray_start[ray + 1];
                const int start_node = m_rays.seg_from()[first];
                std::fill(path, path + w, 0.0);
                const int start_core = m_ground_out_core[start_node];
                if (has_boundary && start_core >= 0) {
                    for (int k = 0; k < cols; ++k) {
                        path[k] = boundary(start_core, k);
                    }
                    deposit(start_node);
                }
                for (int s = first; s < last; ++s) {
                    const double trans = m_seg_trans[s];
                    for (int i = 0; i < w; ++i) {
                        path[i] *= trans;
                    }
                    const int orders = segment_orders[s];
                    if (orders > 0) {
                        const int j0 = m_rays.seg_layer()[s];
                        const double* s0 =
                            sigma.data() +
                            static_cast<Eigen::Index>(j0) * per_level * cols;
                        add_segment<FS, FC>(
                            components, cols, ns, orders,
                            table_base + static_cast<size_t>(s) * kinds * ns,
                            s0, s0 + per_level * cols, path);
                    }
                    deposit(m_rays.seg_to()[s]);
                }
            }
        });
    }

    void ColumnOperator::displaced_sweep(int m, const RowMatrix& sigma,
                                         const RowMatrix& boundary,
                                         RowMatrix& first,
                                         RowMatrix& second) const {
        const int components = num_components(m);
        const int num_columns =
            static_cast<int>(sigma.cols() > 0 ? sigma.cols() : boundary.cols());
        const int ns = m_table_orders[m];
        const int kinds = m_num_stokes == 3 ? 6 : 2;
        const bool has_boundary = boundary.size() > 0;
        first.setZero(m_rays.num_nodes(), components * num_columns);
        second.setZero(m_rays.num_nodes(), components * num_columns);
        const double* tables[3] = {m_tables[m].data(),
                                   m_shift_tables[0][m].data(),
                                   m_shift_tables[1][m].data()};
        const int num_rays = static_cast<int>(m_ray_start.size()) - 1;
        column_blocks(num_columns, [&](int first_column, int cols) {
            RowMatrix sources;
            if (sigma.cols() > 0) {
                sources = sigma.middleCols(first_column, cols);
            }
            const int width = components * cols;
            const Eigen::Index per_level =
                static_cast<Eigen::Index>(ns) * components * cols;
            with_fixed_shape(components, cols, [&](auto fs, auto fc) {
                constexpr int FS = decltype(fs)::value;
                constexpr int FC = decltype(fc)::value;
                const int w = FS * FC > 0 ? FS * FC : width;
                // path[i]: the integral with weights d^i
                std::array<double, 3 * kMaxFixedColumns> path[3];
                auto store = [&](const double* from, double* row) {
                    for (int s = 0; s < components; ++s) {
                        std::copy_n(from + s * cols, cols,
                                    row + s * num_columns + first_column);
                    }
                };
                for (int ray = 0; ray < num_rays; ++ray) {
                    for (auto& p : path) {
                        p.fill(0.0);
                    }
                    const int start_core =
                        m_ground_out_core[m_rays.seg_from()[m_ray_start[ray]]];
                    if (has_boundary && start_core >= 0) {
                        for (int k = 0; k < cols; ++k) {
                            path[0][k] = boundary(start_core, first_column + k);
                        }
                    }
                    for (int s = m_ray_start[ray]; s < m_ray_start[ray + 1];
                         ++s) {
                        // moving the receiver on by h turns every earlier
                        // emitter by h more
                        const double q = m_seg_trans[s];
                        const double h = m_seg_dalpha[s];
                        for (int i = 0; i < w; ++i) {
                            path[2][i] =
                                q * (path[2][i] + 2.0 * h * path[1][i] +
                                     h * h * path[0][i]);
                            path[1][i] = q * (path[1][i] + h * path[0][i]);
                            path[0][i] *= q;
                        }
                        const int orders = m_segment_orders[m][s];
                        if (orders > 0) {
                            const double* s0 =
                                sources.data() +
                                m_rays.seg_layer()[s] * per_level;
                            for (int i = 0; i < 3; ++i) {
                                add_segment<FS, FC>(
                                    components, cols, ns, orders,
                                    tables[i] +
                                        static_cast<size_t>(s) * kinds * ns,
                                    s0, s0 + per_level, path[i].data());
                            }
                        }
                        const int slot = m_node_slot[m_rays.seg_to()[s]];
                        store(path[1].data(), first.row(slot).data());
                        store(path[2].data(), second.row(slot).data());
                    }
                }
            });
        });
    }

    void ColumnOperator::sweep_project_transpose(
        int m, const RowMatrix& y, int num_orders, RowMatrix& sigma_bar,
        RowMatrix* boundary_bar) const {
        const int n = m_rays.num_levels();
        const int components = num_components(m);
        const int cols = static_cast<int>(y.cols());
        const int width = components * cols;
        const int ns = m_table_orders[m];
        const int kinds = m_num_stokes == 3 ? 6 : 2;
        const int per_level = ns * components;
        const int out_level = num_orders * components;
        const int core = n * out_level;
        sigma_bar.setZero(static_cast<Eigen::Index>(n) * per_level, cols);
        if (boundary_bar != nullptr) {
            boundary_bar->setZero(m_rays.num_core(), cols);
        }
        const bool surface = surface_rows(m) > 0;
        const RowMatrix& node_p = m_node_pbar[m];
        const bool vector = components > 1;
        std::vector<double> heap(width);
        const double* table_base = m_tables[m].data();
        const std::vector<int>& segment_orders = m_segment_orders[m];

        with_fixed_shape(components, cols, [&](auto fs, auto fc) {
            constexpr int FS = decltype(fs)::value;
            constexpr int FC = decltype(fc)::value;
            constexpr int FW = FS * FC;
            // the path in registers when its size is known
            std::array<double, (FW > 0 ? FW : 1)> fixed_bar{};
            double* path_bar = FW > 0 ? fixed_bar.data() : heap.data();
            const int w = FW > 0 ? FW : width;
            // types, not the constexpr locals: MSVC rejects those as
            // template arguments in a nested lambda (C2672)
            using Fs = decltype(fs);
            using Fc = decltype(fc);
            auto gather = [&](int node) {
                const int slot = m_node_slot[node];
                const int level = m_slot_level[slot];
                gather_moments<Fs::value, Fc::value>(
                    components, cols, num_orders, m_slot_half_weight(slot),
                    node_p.row(slot).data(),
                    vector ? m_node_r[m].row(slot).data() : nullptr,
                    vector ? m_node_t[m].row(slot).data() : nullptr,
                    y.data() +
                        static_cast<Eigen::Index>(level) * out_level * cols,
                    path_bar);
                if (surface) {
                    const int c = m_slot_ground_in[slot];
                    if (c >= 0) {
                        for (int k = 0; k < cols; ++k) {
                            path_bar[k] += y(core + c, k);
                        }
                    }
                }
            };

            const int num_rays = static_cast<int>(m_ray_start.size()) - 1;
            for (int ray = 0; ray < num_rays; ++ray) {
                const int first = m_ray_start[ray];
                const int last = m_ray_start[ray + 1];
                std::fill(path_bar, path_bar + w, 0.0);
                gather(m_rays.seg_to()[last - 1]);
                for (int s = last - 1; s >= first; --s) {
                    const int orders = segment_orders[s];
                    if (orders > 0) {
                        const int j0 = m_rays.seg_layer()[s];
                        double* s0 =
                            sigma_bar.data() +
                            static_cast<Eigen::Index>(j0) * per_level * cols;
                        add_segment_transpose<FS, FC>(
                            components, cols, ns, orders,
                            table_base + static_cast<size_t>(s) * kinds * ns,
                            path_bar, s0, s0 + per_level * cols);
                    }
                    const double trans = m_seg_trans[s];
                    for (int i = 0; i < w; ++i) {
                        path_bar[i] *= trans;
                    }
                    const int from = m_rays.seg_from()[s];
                    // a ray's first node carries radiance only from the surface
                    if (s > first || m_ground_out_core[from] >= 0) {
                        gather(from);
                    }
                }
                const int start_core =
                    m_ground_out_core[m_rays.seg_from()[first]];
                if (boundary_bar != nullptr && start_core >= 0) {
                    for (int k = 0; k < cols; ++k) {
                        (*boundary_bar)(start_core, k) += path_bar[k];
                    }
                }
            }
        });
    }

    void ColumnOperator::first_order_moments(
        const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
        const Eigen::Ref<const Eigen::MatrixXd>& transmission,
        std::vector<Eigen::MatrixXd>& rhs) const {
        const int n = m_rays.num_levels();
        const int L = m_num_legendre;
        const int num_columns = static_cast<int>(cos_sza.size());
        const int channels = m_num_stokes == 3 ? 2 : 1;
        rhs.resize(L);
        std::vector<Eigen::MatrixXd> coefficients(L); // (k, l - m)
        std::vector<RowMatrix> direct(m_surface_modes);
        for (int m = 0; m < L; ++m) {
            rhs[m].resize(n * (L - m) * num_components(m) + surface_rows(m),
                          num_columns);
            coefficients[m] = forcing_coefficients(m, cos_sza);
            if (m < m_surface_modes) {
                direct[m] =
                    direct_boundary(m, cos_sza, transmission, m_brdf_solar[m]);
            }
        }
        column_blocks(num_columns, [&](int first_column, int cols) {
            // ssa a1_l T_k and ssa b1_l T_k, [level][(b * L + l) * cols + k],
            // and their path integrals
            const int width = channels * L * cols;
            RowMatrix sources = RowMatrix::Zero(n, width);
            for (int b = 0; b < channels; ++b) {
                const Eigen::MatrixXd& moments = b == 0 ? m_legendre : m_b1;
                const int orders =
                    std::min(L, static_cast<int>(moments.rows()));
                for (int j = 0; j < n; ++j) {
                    for (int l = 0; l < orders; ++l) {
                        const double scatter = m_ssa(j) * moments(l, j);
                        for (int k = 0; k < cols; ++k) {
                            sources(j, (b * L + l) * cols + k) =
                                scatter * transmission(j, first_column + k);
                        }
                    }
                }
            }
            std::vector<double> integral(width);
            // [m][(l - m) * cols + k], the sun's P_l(-mu0)
            std::vector<RowMatrix> coefficient(L);
            std::vector<RowMatrix> out(L);
            for (int m = 0; m < L; ++m) {
                coefficient[m] =
                    coefficients[m].middleRows(first_column, cols).transpose();
                out[m].setZero(rhs[m].rows(), cols);
            }
            with_fixed_columns(cols, [&](auto fc) {
                using Fc = decltype(fc);
                // adds the node's moments of mode m
                auto add_mode = [&](int slot, int m, auto fs) {
                    constexpr int FS = decltype(fs)::value;
                    constexpr int FC = Fc::value;
                    constexpr int kSize = FC > 0 ? FC : kMaxFixedColumns;
                    const int nc = FC > 0 ? FC : cols;
                    const int lm = L - m;
                    const double* p = m_node_pbar[m].row(slot).data();
                    const double* r =
                        FS > 1 ? m_node_r[m].row(slot).data() : nullptr;
                    const double* t =
                        FS > 1 ? m_node_t[m].row(slot).data() : nullptr;
                    const double* c = coefficient[m].data();
                    // first-order radiance at the node: exact scattering
                    // angle, Pi_l(mu_node) B_l Pi_l(-mu0) e_I, where the sun
                    // scatters into P_l(-mu0) (a1_l, b1_l, 0)
                    std::array<double, FS * kSize> radiance{};
                    const double* a1 = integral.data() + m * nc;
                    for (int li = 0; li < lm; ++li) {
                        for (int k = 0; k < nc; ++k) {
                            radiance[k] +=
                                p[li] * (c[li * nc + k] * a1[li * nc + k]);
                        }
                    }
                    if constexpr (FS > 1) {
                        const double* b1 = integral.data() + (L + m) * nc;
                        for (int li = 0; li < lm; ++li) {
                            for (int k = 0; k < nc; ++k) {
                                const double x =
                                    c[li * nc + k] * b1[li * nc + k];
                                radiance[nc + k] += r[li] * x;
                                if constexpr (FS == 3) {
                                    radiance[2 * nc + k] -= t[li] * x;
                                }
                            }
                        }
                    }
                    const int core = m_slot_ground_core[slot];
                    if (core >= 0 && m < m_surface_modes) {
                        for (int k = 0; k < nc; ++k) {
                            radiance[k] += m_ground_response(slot) *
                                           direct[m](core, first_column + k);
                        }
                    }
                    const int out_level = lm * FS;
                    deposit_moments<FS, FC>(
                        FS, nc, lm, m_slot_half_weight(slot), p, r, t,
                        radiance.data(),
                        out[m].data() +
                            static_cast<Eigen::Index>(m_slot_level[slot]) *
                                out_level * nc);
                    const int arriving = m_slot_ground_in[slot];
                    if (arriving >= 0 && m < m_surface_modes) {
                        for (int k = 0; k < nc; ++k) {
                            out[m](n * out_level + arriving, k) += radiance[k];
                        }
                    }
                };
                auto add_node = [&](int slot) {
                    for (int m = 0; m < L; ++m) {
                        switch (num_components(m)) {
                        case 1:
                            add_mode(slot, m, std::integral_constant<int, 1>{});
                            break;
                        case 2:
                            add_mode(slot, m, std::integral_constant<int, 2>{});
                            break;
                        default:
                            add_mode(slot, m, std::integral_constant<int, 3>{});
                        }
                    }
                };
                const int num_rays = static_cast<int>(m_ray_start.size()) - 1;
                for (int ray = 0; ray < num_rays; ++ray) {
                    std::fill(integral.begin(), integral.end(), 0.0);
                    const int start =
                        m_node_slot[m_rays.seg_from()[m_ray_start[ray]]];
                    if (m_slot_ground_core[start] >= 0) {
                        add_node(start); // the direct beam only
                    }
                    for (int s = m_ray_start[ray]; s < m_ray_start[ray + 1];
                         ++s) {
                        const double* s0 =
                            sources.row(m_rays.seg_layer()[s]).data();
                        const double* s1 = s0 + width;
                        const double trans = m_seg_trans[s];
                        const double lo = m_iso_lo[s];
                        const double hi = m_iso_hi[s];
                        double* path = integral.data();
                        for (int i = 0; i < width; ++i) {
                            path[i] = trans * path[i] + lo * s0[i] + hi * s1[i];
                        }
                        add_node(m_node_slot[m_rays.seg_to()[s]]);
                    }
                }
            });
            for (int m = 0; m < L; ++m) {
                rhs[m].middleCols(first_column, cols) = out[m];
            }
        });
    }

    void ColumnOperator::project(int m, const RowMatrix& radiance,
                                 int num_columns, Eigen::MatrixXd& rhs) const {
        const int n = m_rays.num_levels();
        const int lm = m_num_legendre - m;
        const int components = num_components(m);
        const int out_level = lm * components;
        const int core = n * out_level;
        rhs.resize(core + surface_rows(m), num_columns);
        column_blocks(num_columns, [&](int first, int cols) {
            RowMatrix out = RowMatrix::Zero(core, cols);
            with_fixed_shape(components, cols, [&](auto fs, auto fc) {
                std::array<double, 3 * kMaxFixedColumns> value{};
                for (int slot = 0; slot < m_num_visits; ++slot) {
                    const double* from = radiance.row(slot).data() + first;
                    for (int s = 0; s < components; ++s) {
                        std::copy_n(from + s * num_columns, cols,
                                    value.data() + s * cols);
                    }
                    deposit_moments<decltype(fs)::value, decltype(fc)::value>(
                        components, cols, lm, m_slot_half_weight(slot),
                        m_node_pbar[m].row(slot).data(),
                        components > 1 ? m_node_r[m].row(slot).data() : nullptr,
                        components > 1 ? m_node_t[m].row(slot).data() : nullptr,
                        value.data(),
                        out.data() +
                            static_cast<Eigen::Index>(m_slot_level[slot]) *
                                out_level * cols);
                }
            });
            rhs.block(0, first, core, cols) = out;
        });
        // surface rows: the I arriving along each core ray
        for (int c = 0; c < surface_rows(m); ++c) {
            rhs.row(core + c) =
                radiance.row(m_ground_in_slot[c]).head(num_columns);
        }
    }

    void ColumnOperator::project_transpose(int m,
                                           const Eigen::MatrixXd& moments,
                                           int num_columns,
                                           RowMatrix& radiance) const {
        const int n = m_rays.num_levels();
        const int lm = m_num_legendre - m;
        const int components = num_components(m);
        const int per_level = lm * components;
        const int core = n * per_level;
        radiance.setZero(m_rays.num_nodes(), components * num_columns);
        column_blocks(num_columns, [&](int first, int cols) {
            const RowMatrix y = moments.block(0, first, core, cols);
            with_fixed_shape(components, cols, [&](auto fs, auto fc) {
                std::array<double, 3 * kMaxFixedColumns> value{};
                for (int slot = 0; slot < m_num_visits; ++slot) {
                    value.fill(0.0);
                    gather_moments<decltype(fs)::value, decltype(fc)::value>(
                        components, cols, lm, m_slot_half_weight(slot),
                        m_node_pbar[m].row(slot).data(),
                        components > 1 ? m_node_r[m].row(slot).data() : nullptr,
                        components > 1 ? m_node_t[m].row(slot).data() : nullptr,
                        y.data() +
                            static_cast<Eigen::Index>(m_slot_level[slot]) *
                                per_level * cols,
                        value.data());
                    double* to = radiance.row(slot).data() + first;
                    for (int s = 0; s < components; ++s) {
                        std::copy_n(value.data() + s * cols, cols,
                                    to + s * num_columns);
                    }
                }
            });
        });
        for (int c = 0; c < surface_rows(m); ++c) {
            radiance.row(m_ground_in_slot[c]).head(num_columns) +=
                moments.row(core + c);
        }
    }

    Eigen::MatrixXd
    ColumnOperator::isotropic_sweep(const Eigen::MatrixXd& sources) const {
        const int width = static_cast<int>(sources.cols());
        const RowMatrix rows = sources;
        RowMatrix out = RowMatrix::Zero(m_rays.num_nodes(), width);
        Eigen::RowVectorXd path(width);
        int previous = -1;
        for (int s = 0; s < m_rays.num_segments(); ++s) {
            const int a = m_rays.seg_from()[s];
            const int b = m_rays.seg_to()[s];
            const int j0 = m_rays.seg_layer()[s];
            if (a != previous) {
                path.setZero();
            }
            path = m_seg_trans[s] * path + m_iso_lo[s] * rows.row(j0) +
                   m_iso_hi[s] * rows.row(j0 + 1);
            out.row(m_node_slot[b]) = path;
            previous = b;
        }
        return out;
    }

    RowMatrix
    ColumnOperator::isotropic_sweep_transpose(const RowMatrix& bar) const {
        const int width = static_cast<int>(bar.cols());
        RowMatrix sources_bar = RowMatrix::Zero(m_rays.num_levels(), width);
        Eigen::RowVectorXd path_bar(width);
        const int num_rays = static_cast<int>(m_ray_start.size()) - 1;
        for (int ray = 0; ray < num_rays; ++ray) {
            const int first = m_ray_start[ray];
            const int last = m_ray_start[ray + 1];
            path_bar = bar.row(m_node_slot[m_rays.seg_to()[last - 1]]);
            for (int s = last - 1; s >= first; --s) {
                const int j0 = m_rays.seg_layer()[s];
                sources_bar.row(j0) += m_iso_lo[s] * path_bar;
                sources_bar.row(j0 + 1) += m_iso_hi[s] * path_bar;
                path_bar = m_seg_trans[s] * path_bar;
                if (s > first) {
                    path_bar += bar.row(m_node_slot[m_rays.seg_from()[s]]);
                }
            }
        }
        return sources_bar;
    }

    void ColumnOperator::apply_kernel(int m, const Eigen::MatrixXd& x,
                                      int num_orders,
                                      Eigen::MatrixXd& out) const {
        const int cols = static_cast<int>(x.cols());
        const int orders = num_orders >= 0 ? num_orders : m_num_legendre - m;
        const int surface = surface_rows(m);
        out.resize(m_rays.num_levels() * orders * num_components(m) + surface,
                   cols);
        RowMatrix sigma;
        RowMatrix boundary;
        RowMatrix projected;
        column_blocks(cols, [&](int first, int count) {
            const auto block = x.middleCols(first, count);
            apply_source(m, block, sigma);
            if (surface > 0) {
                boundary.noalias() =
                    m_reflection[m] * block.bottomRows(surface);
            }
            sweep_project(m, sigma, boundary, orders, projected);
            out.middleCols(first, count) = projected;
        });
    }

    void ColumnOperator::apply_kernel_transpose(int m, const Eigen::MatrixXd& y,
                                                int num_orders,
                                                Eigen::MatrixXd& out) const {
        const int cols = static_cast<int>(y.cols());
        const int orders = num_orders >= 0 ? num_orders : m_num_legendre - m;
        const int surface = surface_rows(m);
        out.resize(source_rows(m), cols);
        RowMatrix sigma_bar;
        RowMatrix boundary_bar;
        Eigen::MatrixXd values;
        column_blocks(cols, [&](int first, int count) {
            const RowMatrix rows = y.middleCols(first, count);
            sweep_project_transpose(m, rows, orders, sigma_bar,
                                    surface > 0 ? &boundary_bar : nullptr);
            apply_source_transpose(m, sigma_bar, values);
            if (surface > 0) {
                values.bottomRows(surface).noalias() =
                    m_reflection[m].transpose() * boundary_bar;
            }
            out.middleCols(first, count) = values;
        });
    }

    namespace {
        /** Rows of the source space of mode m within the full space:
         *  orders below ns of every level and component, then the surface
         *  rows. */
        std::vector<int> source_index(int n, int lm, int ns, int components,
                                      int surface) {
            std::vector<int> index;
            index.reserve(static_cast<size_t>(n) * ns * components + surface);
            for (int j = 0; j < n; ++j) {
                for (int li = 0; li < ns; ++li) {
                    for (int s = 0; s < components; ++s) {
                        index.push_back((j * lm + li) * components + s);
                    }
                }
            }
            for (int c = 0; c < surface; ++c) {
                index.push_back(n * lm * components + c);
            }
            return index;
        }

        constexpr int kRestart = 40;
        constexpr int kMaxApplications = 400;

        /** Logs, once per process, a solve that stopped at
         *  kMaxApplications short of the tolerance. */
        void warn_not_converged(bool converged) {
            static std::atomic<bool> warned{false};
            if (!converged && !warned.exchange(true)) {
                spdlog::warn("curved_column: GMRES stopped after {} operator "
                             "applications short of its tolerance; the "
                             "multiple scatter may be inaccurate (reported "
                             "once)",
                             kMaxApplications);
            }
        }
    } // namespace

    Eigen::MatrixXd
    ColumnOperator::iterative_inverse(int m, const Eigen::MatrixXd& rhs,
                                      double tolerance,
                                      Eigen::VectorXd* largest) const {
        const int n = m_rays.num_levels();
        const int lm = m_num_legendre - m;
        const int ns = num_source_orders(m);
        const int components = num_components(m);
        const int cols = static_cast<int>(rhs.cols());
        if (ns == 0 && surface_rows(m) == 0) {
            return rhs; // no source
        }
        const std::vector<int> index =
            source_index(n, lm, ns, components, surface_rows(m));
        Eigen::MatrixXd b(index.size(), cols);
        for (size_t i = 0; i < index.size(); ++i) {
            b.row(i) = rhs.row(index[i]);
        }
        Eigen::VectorXd size = b.colwise().norm().transpose();
        if (largest != nullptr) {
            if (largest->size() == 0) {
                largest->setZero(cols);
            }
            *largest = largest->cwiseMax(size);
            size = *largest;
        }
        Eigen::MatrixXd x;
        bool converged = true;
        const int applications = span_gmres(
            [&](const Eigen::MatrixXd& v, Eigen::MatrixXd& w) {
                apply_kernel(m, v, ns, w);
                w = v - w;
            },
            b, x, tolerance * size, kRestart, kMaxApplications, converged);
        m_applications += applications;
        warn_not_converged(converged);
        if (ns == lm) {
            return x; // the source space is every unknown
        }
        // the other orders: u = rhs + K x
        ++m_applications;
        Eigen::MatrixXd u;
        apply_kernel(m, x, -1, u);
        u += rhs;
        return u;
    }

    Eigen::MatrixXd ColumnOperator::iterative_inverse_transpose(
        int m, const Eigen::MatrixXd& rhs) const {
        // (I - K)^T lambda = rhs with K = [[K_ss, 0], [K_rs, 0]] (rows:
        // source space s, the rest r): lambda_r = rhs_r and
        // (I - K_ss)^T lambda_s = rhs_s + K_rs^T lambda_r.
        const int n = m_rays.num_levels();
        const int lm = m_num_legendre - m;
        const int ns = num_source_orders(m);
        const int components = num_components(m);
        const int cols = static_cast<int>(rhs.cols());
        if (ns == 0 && surface_rows(m) == 0) {
            return rhs;
        }
        const std::vector<int> index =
            source_index(n, lm, ns, components, surface_rows(m));
        Eigen::MatrixXd b(index.size(), cols);
        for (size_t i = 0; i < index.size(); ++i) {
            b.row(i) = rhs.row(index[i]);
        }
        if (ns < lm) {
            Eigen::MatrixXd rest = rhs;
            for (size_t i = 0; i < index.size(); ++i) {
                rest.row(index[i]).setZero();
            }
            Eigen::MatrixXd coupled;
            apply_kernel_transpose(m, rest, -1, coupled);
            b += coupled;
            ++m_applications;
        }
        Eigen::MatrixXd x;
        bool converged = true;
        const int applications = span_gmres(
            [&](const Eigen::MatrixXd& v, Eigen::MatrixXd& w) {
                apply_kernel_transpose(m, v, ns, w);
                w = v - w;
            },
            b, x, m_tolerance * b.colwise().norm().transpose(), kRestart,
            kMaxApplications, converged);
        m_applications += applications;
        warn_not_converged(converged);
        Eigen::MatrixXd lambda = rhs;
        for (size_t i = 0; i < index.size(); ++i) {
            lambda.row(index[i]) = x.row(i);
        }
        return lambda;
    }
    bool ColumnOperator::has_derivative_tables(const SweepTerms& terms) const {
        if (!m_derivatives || m_seg_g.empty()) {
            return false;
        }
        if (terms.isotropic) {
            return true;
        }
        return !m_derivative_tables.empty() &&
               terms.m < static_cast<int>(m_derivative_tables[0].size()) &&
               terms.num_orders == m_table_orders[terms.m] &&
               terms.components == num_components(terms.m);
    }

    namespace {
        /** What the table sweeps share: the sources of one segment and the
         *  tables (or isotropic weights) that integrate them. */
        struct SegmentSources {
            bool isotropic;
            int components;
            int cols;
            int ns;        /**< orders per level of the sources */
            int per_level; /**< rows per level of the sources */
            int kinds;
            const std::vector<int>* segment_orders;

            /** Segment s's block of a table. */
            const double* block(const double* table, int s) const {
                return table == nullptr
                           ? nullptr
                           : table + static_cast<size_t>(s) * kinds * ns;
            }

            /** out += the segment's integral of src (rows per level,
             *  row-major) with its table block t, or the weights (lo, hi) if
             *  isotropic. */
            template <int FS, int FC>
            void add(int s, int j0, const double* t, double lo, double hi,
                     const double* src, double* out) const {
                const double* s0 =
                    src + static_cast<size_t>(j0) * per_level * cols;
                const double* s1 = s0 + static_cast<size_t>(per_level) * cols;
                if (isotropic) {
                    for (int k = 0; k < cols; ++k) {
                        out[k] += lo * s0[k] + hi * s1[k];
                    }
                    return;
                }
                const int orders = (*segment_orders)[s];
                if (orders > 0) {
                    add_segment<FS, FC>(components, cols, ns, orders, t, s0, s1,
                                        out);
                }
            }

            /** Transpose of add(): src_bar += from path_bar (t the
             *  segment's block). */
            template <int FS, int FC>
            void add_transpose(int s, int j0, const double* t, double lo,
                               double hi, const double* path_bar,
                               double* src_bar) const {
                double* s0 =
                    src_bar + static_cast<size_t>(j0) * per_level * cols;
                double* s1 = s0 + static_cast<size_t>(per_level) * cols;
                if (isotropic) {
                    for (int k = 0; k < cols; ++k) {
                        s0[k] += lo * path_bar[k];
                        s1[k] += hi * path_bar[k];
                    }
                    return;
                }
                const int orders = (*segment_orders)[s];
                if (orders > 0) {
                    add_segment_transpose<FS, FC>(components, cols, ns, orders,
                                                  t, path_bar, s0, s1);
                }
            }
        };
    } // namespace

    // As sweep(), with the per-sub-step sums replaced by the tables:
    //   path   <- trans path + W sigma,
    //   d path <- trans d path + d trans path + W d sigma
    //             + sum_t d k_t W_t sigma,
    // d trans = -trans sum_t g_t d k_t over the extinctions k_t of the
    // segment's layer, W_t the derivative tables (W_t sigma = sum_q (d c_q /
    // d k_t) ((1 - f_q) e_lo,q + f_q e_hi,q) with e the sources at the
    // sub-step's direction), summed into one table per segment.
    void ColumnOperator::table_sweep(
        const SweepTerms& terms, const Eigen::MatrixXd& sigma_in,
        const RowMatrix& boundary, const Eigen::VectorXd* d_extinction,
        const Eigen::MatrixXd* d_sigma_in, const RowMatrix* d_boundary,
        RowMatrix* radiance, RowMatrix* d_radiance) const {
        const bool isotropic = terms.isotropic;
        const int m = terms.m;
        const int components = isotropic ? 1 : terms.components;
        const int cols = static_cast<int>(sigma_in.cols());
        const int width = components * cols;
        const int ns = isotropic ? 1 : terms.num_orders;
        const int per_level = isotropic ? 1 : ns * components;
        const bool has_source = per_level > 0;
        const bool has_boundary = boundary.size() > 0;
        const bool tangent = d_radiance != nullptr;
        const int num_nodes = m_rays.num_nodes();
        const int sets = m_ext_sets;
        const int kinds = m_num_stokes == 3 ? 6 : 2;
        const RowMatrix sigma = sigma_in;
        RowMatrix d_sigma;
        if (d_sigma_in != nullptr) {
            d_sigma = *d_sigma_in;
        }
        if (radiance != nullptr) {
            radiance->setZero(num_nodes, width);
        }
        if (tangent) {
            d_radiance->setZero(num_nodes, width);
        }
        const SegmentSources sources{
            isotropic,
            components,
            cols,
            ns,
            per_level,
            kinds,
            isotropic || !has_source ? nullptr : &m_segment_orders[m]};
        const bool sourced = has_source && (isotropic || ns > 0);
        const double* table =
            sourced && !isotropic ? m_tables[m].data() : nullptr;
        std::vector<double> path(width);
        std::vector<double> d_path(width);
        std::vector<double> dk(sets);
        // sum_t d k_t W_t of one segment
        std::vector<double> combined(
            sourced && !isotropic ? static_cast<size_t>(kinds) * ns : 0);

        with_fixed_shape(components, cols, [&](auto fs, auto fc) {
            constexpr int FS = decltype(fs)::value;
            constexpr int FC = decltype(fc)::value;
            auto store = [&](int node) {
                const int slot = m_node_slot[node];
                if (radiance != nullptr) {
                    std::copy(path.begin(), path.end(),
                              radiance->row(slot).data());
                }
                if (tangent) {
                    std::copy(d_path.begin(), d_path.end(),
                              d_radiance->row(slot).data());
                }
            };
            const int num_rays = static_cast<int>(m_ray_start.size()) - 1;
            for (int ray = 0; ray < num_rays; ++ray) {
                const int first = m_ray_start[ray];
                const int last = m_ray_start[ray + 1];
                const int start_node = m_rays.seg_from()[first];
                std::fill(path.begin(), path.end(), 0.0);
                std::fill(d_path.begin(), d_path.end(), 0.0);
                const int start_core = m_ground_out_core[start_node];
                if (has_boundary && start_core >= 0) {
                    for (int k = 0; k < cols; ++k) {
                        path[k] = boundary(start_core, k);
                        if (d_boundary != nullptr) {
                            d_path[k] = (*d_boundary)(start_core, k);
                        }
                    }
                }
                store(start_node);
                for (int s = first; s < last; ++s) {
                    const int j0 = m_rays.seg_layer()[s];
                    const int a = m_layer_ext_first[j0];
                    const int count = m_layer_ext_count[j0];
                    const double trans = m_seg_trans[s];
                    bool moved = false;
                    if (tangent) {
                        double d_tau = 0.0;
                        const double* g =
                            m_seg_g.data() + static_cast<size_t>(s) * sets;
                        for (int t = 0; t < count; ++t) {
                            dk[t] = d_extinction != nullptr
                                        ? (*d_extinction)(a + t)
                                        : 0.0;
                            d_tau += dk[t] * g[t];
                            moved = moved || dk[t] != 0.0;
                        }
                        const double d_trans = -trans * d_tau;
                        for (int i = 0; i < width; ++i) {
                            d_path[i] = trans * d_path[i] + d_trans * path[i];
                        }
                    }
                    for (int i = 0; i < width; ++i) {
                        path[i] *= trans;
                    }
                    if (sourced) {
                        sources.add<FS, FC>(s, j0, sources.block(table, s),
                                            m_iso_lo[s], m_iso_hi[s],
                                            sigma.data(), path.data());
                        if (moved) {
                            const double* iso =
                                m_iso_derivative.data() +
                                static_cast<size_t>(s) * sets * 2;
                            double lo = 0.0;
                            double hi = 0.0;
                            if (isotropic) {
                                for (int t = 0; t < count; ++t) {
                                    lo += dk[t] * iso[2 * t];
                                    hi += dk[t] * iso[2 * t + 1];
                                }
                            } else {
                                std::fill(combined.begin(), combined.end(),
                                          0.0);
                                for (int t = 0; t < count; ++t) {
                                    if (dk[t] == 0.0) {
                                        continue;
                                    }
                                    const double* from = sources.block(
                                        m_derivative_tables[t][m].data(), s);
                                    for (size_t i = 0; i < combined.size();
                                         ++i) {
                                        combined[i] += dk[t] * from[i];
                                    }
                                }
                            }
                            sources.add<FS, FC>(s, j0, combined.data(), lo, hi,
                                                sigma.data(), d_path.data());
                        }
                        if (tangent && d_sigma_in != nullptr) {
                            sources.add<FS, FC>(s, j0, sources.block(table, s),
                                                m_iso_lo[s], m_iso_hi[s],
                                                d_sigma.data(), d_path.data());
                        }
                    }
                    store(m_rays.seg_to()[s]);
                }
            }
        });
    }

    void ColumnOperator::table_forward(const SweepTerms& terms,
                                       const Eigen::MatrixXd& sigma_in,
                                       const RowMatrix& boundary,
                                       RowMatrix& forward,
                                       RowMatrix& along) const {
        const int m = terms.m;
        const int components = terms.components;
        const int cols = static_cast<int>(sigma_in.cols());
        const int width = components * cols;
        const int ns = terms.num_orders;
        const bool sourced = ns > 0;
        const bool has_boundary = boundary.size() > 0;
        const int sets = m_ext_sets;
        const RowMatrix sigma = sigma_in;
        forward.setZero(m_rays.num_nodes(), width);
        along.setZero(static_cast<Eigen::Index>(m_rays.num_segments()) * sets,
                      width);
        const SegmentSources sources{false,
                                     components,
                                     cols,
                                     ns,
                                     ns * components,
                                     m_num_stokes == 3 ? 6 : 2,
                                     sourced ? &m_segment_orders[m] : nullptr};
        const double* table = sourced ? m_tables[m].data() : nullptr;
        std::vector<double> path(width);

        with_fixed_shape(components, cols, [&](auto fs, auto fc) {
            constexpr int FS = decltype(fs)::value;
            constexpr int FC = decltype(fc)::value;
            auto store = [&](int node) {
                std::copy(path.begin(), path.end(),
                          forward.row(m_node_slot[node]).data());
            };
            const int num_rays = static_cast<int>(m_ray_start.size()) - 1;
            for (int ray = 0; ray < num_rays; ++ray) {
                const int first = m_ray_start[ray];
                const int last = m_ray_start[ray + 1];
                const int start_node = m_rays.seg_from()[first];
                std::fill(path.begin(), path.end(), 0.0);
                const int start_core = m_ground_out_core[start_node];
                if (has_boundary && start_core >= 0) {
                    for (int k = 0; k < cols; ++k) {
                        path[k] = boundary(start_core, k);
                    }
                }
                store(start_node);
                for (int s = first; s < last; ++s) {
                    const double trans = m_seg_trans[s];
                    for (int i = 0; i < width; ++i) {
                        path[i] *= trans;
                    }
                    if (sourced) {
                        const int j0 = m_rays.seg_layer()[s];
                        sources.add<FS, FC>(s, j0, sources.block(table, s), 0.0,
                                            0.0, sigma.data(), path.data());
                        for (int t = 0; t < m_layer_ext_count[j0]; ++t) {
                            sources.add<FS, FC>(
                                s, j0,
                                sources.block(m_derivative_tables[t][m].data(),
                                              s),
                                0.0, 0.0, sigma.data(),
                                along
                                    .row(static_cast<Eigen::Index>(s) * sets +
                                         t)
                                    .data());
                        }
                    }
                    store(m_rays.seg_to()[s]);
                }
            }
        });
    }

    // Reverse pass of the tangent of table_sweep(), for several cotangents
    // side by side, from AdjointWork's forward pass: per segment
    //   trans_bar = path_bar . path_before,
    //   k_t_bar += path_bar . W_t sigma - trans trans_bar g_t,
    //   sigma_bar += W^T path_bar,
    // with the dot products summed per set.
    void ColumnOperator::table_adjoint_rows(
        const SweepTerms& terms, const std::vector<int>& column,
        const std::vector<int>& group, const RowMatrix& forward,
        const RowMatrix& along, const RowMatrix& radiance_bar,
        RowMatrix* sigma_bar, RowMatrix* boundary_bar,
        Eigen::MatrixXd& extinction_bar) const {
        const int m = terms.m;
        const int components = terms.components;
        const int wide = static_cast<int>(radiance_bar.cols()) / components;
        if (wide > kMaxFixedColumns) { // a block of wide columns at a time
            column_blocks(wide, [&](int first, int count) {
                RowMatrix bar(radiance_bar.rows(), components * count);
                for (int s = 0; s < components; ++s) {
                    bar.middleCols(s * count, count) =
                        radiance_bar.middleCols(s * wide + first, count);
                }
                RowMatrix sigma;
                RowMatrix boundary;
                if (sigma_bar != nullptr) {
                    sigma.setZero(sigma_bar->rows(), count);
                }
                if (boundary_bar != nullptr) {
                    boundary.setZero(boundary_bar->rows(), count);
                }
                table_adjoint_rows(
                    terms,
                    {column.begin() + first, column.begin() + first + count},
                    {group.begin() + first, group.begin() + first + count},
                    forward, along, bar,
                    sigma_bar != nullptr ? &sigma : nullptr,
                    boundary_bar != nullptr ? &boundary : nullptr,
                    extinction_bar);
                if (sigma_bar != nullptr) {
                    sigma_bar->middleCols(first, count) += sigma;
                }
                if (boundary_bar != nullptr) {
                    boundary_bar->middleCols(first, count) += boundary;
                }
            });
            return;
        }
        const int cols = static_cast<int>(forward.cols()) / components;
        const int groups = static_cast<int>(extinction_bar.cols());
        const int width = components * wide;
        const int ns = terms.num_orders;
        const bool sourced = ns > 0;
        const int sets = m_ext_sets;
        const SegmentSources sources{false,
                                     components,
                                     wide,
                                     ns,
                                     ns * components,
                                     m_num_stokes == 3 ? 6 : 2,
                                     sourced ? &m_segment_orders[m] : nullptr};
        const double* table = sourced ? m_tables[m].data() : nullptr;
        std::vector<double> path_bar(width);
        std::vector<double> attenuation(groups);
        std::vector<double> along_bar(groups);
        // out[group] = sum_s sum_c bar[s * wide + c] v[s * cols + column[c]]
        auto group_dot = [&](const double* bar, const double* v,
                             std::vector<double>& out) {
            std::fill(out.begin(), out.end(), 0.0);
            for (int s = 0; s < components; ++s) {
                const double* b = bar + s * wide;
                const double* x = v + s * cols;
                for (int c = 0; c < wide; ++c) {
                    out[group[c]] += b[c] * x[column[c]];
                }
            }
        };

        with_fixed_shape(components, wide, [&](auto fs, auto fc) {
            constexpr int FS = decltype(fs)::value;
            constexpr int FC = decltype(fc)::value;
            const int num_rays = static_cast<int>(m_ray_start.size()) - 1;
            for (int ray = 0; ray < num_rays; ++ray) {
                const int first = m_ray_start[ray];
                const int last = m_ray_start[ray + 1];
                std::copy_n(
                    radiance_bar.row(m_node_slot[m_rays.seg_to()[last - 1]])
                        .data(),
                    width, path_bar.data());
                for (int s = last - 1; s >= first; --s) {
                    const int j0 = m_rays.seg_layer()[s];
                    const int a = m_layer_ext_first[j0];
                    const double trans = m_seg_trans[s];
                    const int from = m_rays.seg_from()[s];
                    group_dot(path_bar.data(),
                              forward.row(m_node_slot[from]).data(),
                              attenuation);
                    for (int g = 0; g < groups; ++g) {
                        attenuation[g] *= -trans;
                    }
                    const double* seg_g =
                        m_seg_g.data() + static_cast<size_t>(s) * sets;
                    for (int t = 0; t < m_layer_ext_count[j0]; ++t) {
                        if (sourced) {
                            group_dot(
                                path_bar.data(),
                                along
                                    .row(static_cast<Eigen::Index>(s) * sets +
                                         t)
                                    .data(),
                                along_bar);
                        }
                        for (int g = 0; g < groups; ++g) {
                            extinction_bar(a + t, g) +=
                                attenuation[g] * seg_g[t] +
                                (sourced ? along_bar[g] : 0.0);
                        }
                    }
                    if (sourced && sigma_bar != nullptr) {
                        sources.add_transpose<FS, FC>(
                            s, j0, sources.block(table, s), 0.0, 0.0,
                            path_bar.data(), sigma_bar->data());
                    }
                    const double* from_bar =
                        radiance_bar.row(m_node_slot[from]).data();
                    for (int i = 0; i < width; ++i) {
                        path_bar[i] = trans * path_bar[i] + from_bar[i];
                    }
                }
                const int start_core =
                    m_ground_out_core[m_rays.seg_from()[first]];
                if (boundary_bar != nullptr && start_core >= 0) {
                    for (int k = 0; k < wide; ++k) {
                        (*boundary_bar)(start_core, k) += path_bar[k];
                    }
                }
            }
        });
    }

    void ColumnOperator::isotropic_extinction_adjoint(
        const AdjointWork& work, const std::vector<int>& wide_column,
        const std::vector<int>& wide_group, const RowMatrix& forcing_bar,
        Eigen::MatrixXd& extinction_bar) const {
        const int width = static_cast<int>(work.forcing_rows.cols());
        const int wide_width = static_cast<int>(forcing_bar.cols());
        const int L = m_num_legendre;
        const int wide = static_cast<int>(wide_column.size());
        const int num_columns = width / (wide_width / wide);
        const int groups = static_cast<int>(extinction_bar.cols());
        const int sets = m_ext_sets;
        // forcing_bar column (b * wide + c) * L + l is forcing column (b *
        // cols + wide_column[c]) * L + l of set wide_group[c]
        std::vector<int> column(wide_width);
        std::vector<int> group(wide_width);
        for (int p = 0; p < wide_width; ++p) {
            const int l = p % L;
            const int b = (p / L) / wide;
            const int c = (p / L) % wide;
            column[p] = (b * num_columns + wide_column[c]) * L + l;
            group[p] = wide_group[c];
        }
        std::vector<double> path_bar(wide_width);
        // per group: path_bar . path before, and path_bar against the
        // sources at the lower and upper level
        std::vector<double> trans_bar(groups);
        std::vector<double> lower_bar(groups);
        std::vector<double> upper_bar(groups);
        const int num_rays = static_cast<int>(m_ray_start.size()) - 1;
        for (int ray = 0; ray < num_rays; ++ray) {
            const int first = m_ray_start[ray];
            const int last = m_ray_start[ray + 1];
            std::copy_n(
                forcing_bar.row(m_node_slot[m_rays.seg_to()[last - 1]]).data(),
                wide_width, path_bar.data());
            for (int s = last - 1; s >= first; --s) {
                const int j0 = m_rays.seg_layer()[s];
                const int a = m_layer_ext_first[j0];
                const double trans = m_seg_trans[s];
                const int from = m_rays.seg_from()[s];
                const double* before =
                    work.forcing_rows.row(m_node_slot[from]).data();
                const double* s0 = work.sources_rows.row(j0).data();
                const double* s1 = work.sources_rows.row(j0 + 1).data();
                std::fill(trans_bar.begin(), trans_bar.end(), 0.0);
                std::fill(lower_bar.begin(), lower_bar.end(), 0.0);
                std::fill(upper_bar.begin(), upper_bar.end(), 0.0);
                for (int p = 0; p < wide_width; ++p) {
                    const double bar = path_bar[p];
                    const int q = column[p];
                    trans_bar[group[p]] += bar * before[q];
                    lower_bar[group[p]] += bar * s0[q];
                    upper_bar[group[p]] += bar * s1[q];
                }
                const double* iso =
                    m_iso_derivative.data() + static_cast<size_t>(s) * sets * 2;
                const double* seg_g =
                    m_seg_g.data() + static_cast<size_t>(s) * sets;
                for (int t = 0; t < m_layer_ext_count[j0]; ++t) {
                    for (int g = 0; g < groups; ++g) {
                        extinction_bar(a + t, g) +=
                            -trans * trans_bar[g] * seg_g[t] +
                            iso[2 * t] * lower_bar[g] +
                            iso[2 * t + 1] * upper_bar[g];
                    }
                }
                const double* from_bar =
                    forcing_bar.row(m_node_slot[from]).data();
                for (int p = 0; p < wide_width; ++p) {
                    path_bar[p] = trans * path_bar[p] + from_bar[p];
                }
            }
        }
    }
} // namespace sasktran2::curved_column
