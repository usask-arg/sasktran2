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
#include <cmath>
#include <stdexcept>
#include <type_traits>

namespace sasktran2::curved_column {
    namespace {
        /** |ssa * B_l| entries at or below this add no source (as build()). */
        constexpr double kNoSource = 1e-12;

        /** Restarted GMRES for every column of b at once (the operator is
         *  applied to all columns together), each column with its own
         *  Krylov space.  x holds the initial guess (zero costs no
         *  application) and receives the solution; stops when every column's
         * residual is at most tolerance times its right-hand side.  Returns the
         * number of operator applications. */
        template <class Apply>
        int block_gmres(const Apply& apply, const Eigen::MatrixXd& b,
                        Eigen::MatrixXd& x, double tolerance, int restart,
                        int max_applications) {
            const int rows = static_cast<int>(b.rows());
            const int cols = static_cast<int>(b.cols());
            Eigen::VectorXd target = tolerance * b.colwise().norm().transpose();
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
                    active[k] = beta > target(k);
                    any = any || active[k];
                    g.col(k).setZero();
                    g(0, k) = beta;
                    basis[0].col(k) = active[k]
                                          ? Eigen::VectorXd(r.col(k) / beta)
                                          : Eigen::VectorXd::Zero(rows);
                }
                if (!any || applications >= max_applications) {
                    return applications;
                }
                std::vector<int> used(cols, 0);
                for (int i = 0; i < restart; ++i) {
                    apply(basis[i], w);
                    ++applications;
                    bool remaining = false;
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
            }
        }
    } // namespace

    int ColumnOperator::source_rows(int m) const {
        return m_rays.num_levels() * num_source_orders(m) * num_components(m) +
               (m == 0 ? 1 : 0);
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
        m_ground_response.setZero(m_rays.num_nodes());
        {
            double ground = 0.0;
            int previous = -1;
            for (int s = 0; s < num_segments; ++s) {
                const int a = m_rays.seg_from()[s];
                if (a != previous) {
                    ground = m_is_ground_out[a] ? 1.0 : 0.0;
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
            return;
        }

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
                if (c0 || (vector && (c1 || c2))) {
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
            m_tables[m].assign(static_cast<size_t>(num_segments) * kinds * ns,
                               0.0);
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
        std::vector<double> d_cur[2], d_prev[2];
        for (int k = 0; k < 2; ++k) {
            d_cur[k].assign(M, 0.0);
            d_prev[k].assign(M, 0.0);
        }
        // one segment's tables as [kind][i * M + m], contiguous over the
        // modes, scattered to m_tables once the segment is summed
        const size_t stride = static_cast<size_t>(end) * M;
        std::vector<double> acc(kinds * stride);
        std::vector<double> minus_power(M + 3);
        std::vector<double> plus_power(M + 3);
        for (int s = 0; s < num_segments; ++s) {
            const int top = M > 0 ? m_segment_orders[0][s] : 0;
            if (top == 0) {
                continue;
            }
            const int modes = std::min(top, M);
            const size_t used = static_cast<size_t>(top) * M;
            for (int kind = 0; kind < kinds; ++kind) {
                std::fill_n(acc.data() + kind * stride, used, 0.0);
            }
            double* p_lo = acc.data();
            double* p_hi = p_lo + stride;
            // R and T rows exist only for the vector tables
            double* r_lo = vector ? p_lo + 2 * stride : nullptr;
            double* r_hi = vector ? p_lo + 3 * stride : nullptr;
            double* t_lo = vector ? p_lo + 4 * stride : nullptr;
            double* t_hi = vector ? p_lo + 5 * stride : nullptr;
            for (int q = m_seg_ptr[s]; q < m_seg_ptr[s + 1]; ++q) {
                const double mu = m_sub_mu[q];
                const double lo = m_sub_lo[q];
                const double hi = m_sub_hi[q];
                const double sine = std::sqrt(std::max(0.0, 1.0 - mu * mu));
                double* p0 = pbuffer.data();
                double* p1 = p0 + M;
                double* p2 = p1 + M;
                double power = 1.0;
                for (int m = 0; m < modes; ++m) {
                    p0[m] = pstart[m] * power;
                    power *= sine;
                    p_lo[m] += lo * p0[m];
                    p_hi[m] += hi * p0[m];
                }
                for (int m = 0; m < std::min(top - 1, M); ++m) {
                    p1[m] = mu * pfirst[m] * p0[m];
                    p_lo[M + m] += lo * p1[m];
                    p_hi[M + m] += hi * p1[m];
                }
                for (int i = 2; i < top; ++i) {
                    const double* a = pa.data() + i * M;
                    const double* b = pb.data() + i * M;
                    double* out_lo = p_lo + i * M;
                    double* out_hi = p_hi + i * M;
                    const int count = std::min(top - i, M);
                    for (int m = 0; m < count; ++m) {
                        const double value = a[m] * mu * p1[m] - b[m] * p0[m];
                        p2[m] = value;
                        out_lo[m] += lo * value;
                        out_hi[m] += hi * value;
                    }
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
                                (a[m] * mu - b[m]) * cur[m] - c[m] * prev[m];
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
                    const size_t row = static_cast<size_t>(i) * M;
                    for (int m = first; m < count; ++m) {
                        const double r = -0.5 * (plus[m] + minus[m]);
                        const double t = -0.5 * (plus[m] - minus[m]);
                        r_lo[row + m] += lo * r;
                        r_hi[row + m] += hi * r;
                        t_lo[row + m] += lo * t;
                        t_hi[row + m] += hi * t;
                    }
                }
            }
            for (int m = 0; m < modes; ++m) {
                const int ns = m_table_orders[m];
                double* table =
                    m_tables[m].data() + static_cast<size_t>(s) * kinds * ns;
                const int orders = top - m;
                for (int kind = 0; kind < kinds; ++kind) {
                    const double* from = acc.data() + kind * stride + m;
                    double* to = table + kind * ns;
                    for (int i = 0; i < orders; ++i) {
                        to[i] = from[static_cast<size_t>(i) * M];
                    }
                }
            }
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
        /** Calls f with std::integral_constant<int, cols> for 1 to 8
         *  columns (so the kernels' column loops have a fixed length) and
         *  with 0 (run-time length) otherwise. */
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
                                       const Eigen::RowVectorXd& boundary,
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
        out.setZero(core + (m == 0 ? 1 : 0), cols);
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
            auto deposit = [&](int node) {
                const int slot = m_node_slot[node];
                const int level = m_slot_level[slot];
                deposit_moments<FS, FC>(
                    components, cols, num_orders, m_slot_half_weight(slot),
                    node_p.row(slot).data(),
                    vector ? m_node_r[m].row(slot).data() : nullptr,
                    vector ? m_node_t[m].row(slot).data() : nullptr, path,
                    out.data() +
                        static_cast<Eigen::Index>(level) * out_level * cols);
                if (m == 0) {
                    const int c = m_slot_ground_in[slot];
                    if (c >= 0) {
                        const double f = 2.0 * m_albedo *
                                         m_rays.core_weight()(c) *
                                         m_rays.core_mu()(c);
                        for (int k = 0; k < cols; ++k) {
                            out(core, k) += f * path[k];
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
                if (has_boundary && m_is_ground_out[start_node]) {
                    for (int k = 0; k < cols; ++k) {
                        path[k] = boundary(k);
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

    void ColumnOperator::sweep_project_transpose(
        int m, const RowMatrix& y, int num_orders, RowMatrix& sigma_bar,
        Eigen::RowVectorXd* boundary_bar) const {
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
            boundary_bar->setZero(cols);
        }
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
            auto gather = [&](int node) {
                const int slot = m_node_slot[node];
                const int level = m_slot_level[slot];
                gather_moments<FS, FC>(
                    components, cols, num_orders, m_slot_half_weight(slot),
                    node_p.row(slot).data(),
                    vector ? m_node_r[m].row(slot).data() : nullptr,
                    vector ? m_node_t[m].row(slot).data() : nullptr,
                    y.data() +
                        static_cast<Eigen::Index>(level) * out_level * cols,
                    path_bar);
                if (m == 0) {
                    const int c = m_slot_ground_in[slot];
                    if (c >= 0) {
                        const double f = 2.0 * m_albedo *
                                         m_rays.core_weight()(c) *
                                         m_rays.core_mu()(c);
                        for (int k = 0; k < cols; ++k) {
                            path_bar[k] += f * y(core, k);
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
                    if (s > first || m_is_ground_out[from]) {
                        gather(from);
                    }
                }
                const int start_node = m_rays.seg_from()[first];
                if (boundary_bar != nullptr && m_is_ground_out[start_node]) {
                    for (int k = 0; k < cols; ++k) {
                        (*boundary_bar)(k) += path_bar[k];
                    }
                }
            }
        });
    }

    void ColumnOperator::first_order_moments(
        int m, const Eigen::MatrixXd& coefficients, const RowMatrix& forcing,
        const Eigen::RowVectorXd& direct, Eigen::MatrixXd& rhs) const {
        const int n = m_rays.num_levels();
        const int lm = m_num_legendre - m;
        const int num_legendre = m_num_legendre;
        const int components = num_components(m);
        const int cols = static_cast<int>(coefficients.rows());
        const int width = components * cols;
        const int out_level = lm * components;
        const int core = n * out_level;
        RowMatrix out = RowMatrix::Zero(core + (m == 0 ? 1 : 0), cols);
        const RowMatrix& node_p = m_node_pbar[m];
        const RowMatrix coefficient = coefficients; // [k][li]
        std::vector<double> heap(width);
        with_fixed_shape(components, cols, [&](auto fs, auto fc) {
            constexpr int FS = decltype(fs)::value;
            constexpr int FC = decltype(fc)::value;
            constexpr int FW = FS * FC;
            // the path in registers when its size is known
            std::array<double, (FW > 0 ? FW : 1)> fixed_path{};
            double* path = FW > 0 ? fixed_path.data() : heap.data();
            const int nc = FC > 0 ? FC : cols;
            const int ncomp = FS > 0 ? FS : components;
            for (int slot = 0; slot < m_rays.num_nodes(); ++slot) {
                const double* p = node_p.row(slot).data();
                const double* f = forcing.row(slot).data();
                const double* r =
                    ncomp > 1 ? m_node_r[m].row(slot).data() : nullptr;
                const double* t =
                    ncomp > 1 ? m_node_t[m].row(slot).data() : nullptr;
                // first-order radiance at the node, as add_forcing_radiance()
                for (int k = 0; k < nc; ++k) {
                    const double* c = coefficient.row(k).data();
                    const double* fa = f + k * num_legendre + m;
                    double value = 0.0;
                    for (int li = 0; li < lm; ++li) {
                        value += p[li] * fa[li] * c[li];
                    }
                    if (m == 0) {
                        value += m_ground_response(slot) * direct(k);
                    }
                    path[k] = value;
                    if (ncomp > 1) {
                        const double* fb = f + (nc + k) * num_legendre + m;
                        double q = 0.0;
                        double u = 0.0;
                        for (int li = 0; li < lm; ++li) {
                            q += r[li] * fb[li] * c[li];
                            u -= t[li] * fb[li] * c[li];
                        }
                        path[nc + k] = q;
                        if (ncomp == 3) {
                            path[2 * nc + k] = u;
                        }
                    }
                }
                const int level = m_slot_level[slot];
                deposit_moments<FS, FC>(components, cols, lm,
                                        m_slot_half_weight(slot), p, r, t, path,
                                        out.data() +
                                            static_cast<Eigen::Index>(level) *
                                                out_level * cols);
                if (m == 0) {
                    const int c = m_slot_ground_in[slot];
                    if (c >= 0) {
                        const double g = 2.0 * m_albedo *
                                         m_rays.core_weight()(c) *
                                         m_rays.core_mu()(c);
                        for (int k = 0; k < cols; ++k) {
                            out(core, k) += g * path[k];
                        }
                    }
                }
            }
        });
        rhs = out;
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

    Eigen::MatrixXd ColumnOperator::isotropic_sweep_transpose(
        const Eigen::MatrixXd& out_bar) const {
        const int width = static_cast<int>(out_bar.cols());
        const RowMatrix bar = out_bar;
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
        RowMatrix sigma;
        apply_source(m, x, sigma);
        Eigen::RowVectorXd boundary;
        if (m == 0) {
            boundary = x.row(x.rows() - 1);
        }
        RowMatrix projected;
        sweep_project(m, sigma, boundary,
                      num_orders >= 0 ? num_orders : m_num_legendre - m,
                      projected);
        out = projected;
    }

    void ColumnOperator::apply_kernel_transpose(int m, const Eigen::MatrixXd& y,
                                                int num_orders,
                                                Eigen::MatrixXd& out) const {
        const RowMatrix rows = y;
        RowMatrix sigma_bar;
        Eigen::RowVectorXd boundary_bar;
        sweep_project_transpose(
            m, rows, num_orders >= 0 ? num_orders : m_num_legendre - m,
            sigma_bar, m == 0 ? &boundary_bar : nullptr);
        apply_source_transpose(m, sigma_bar, out);
        if (m == 0) {
            out.row(out.rows() - 1) = boundary_bar;
        }
    }

    namespace {
        /** Rows of the source space of mode m within the full space:
         *  orders below ns of every level and component, then (m = 0) the
         *  surface. */
        std::vector<int> source_index(int n, int lm, int ns, int components,
                                      bool surface) {
            std::vector<int> index;
            index.reserve(static_cast<size_t>(n) * ns * components + 1);
            for (int j = 0; j < n; ++j) {
                for (int li = 0; li < ns; ++li) {
                    for (int s = 0; s < components; ++s) {
                        index.push_back((j * lm + li) * components + s);
                    }
                }
            }
            if (surface) {
                index.push_back(n * lm * components);
            }
            return index;
        }

        constexpr int kRestart = 40;
        constexpr int kMaxApplications = 400;
    } // namespace

    Eigen::MatrixXd
    ColumnOperator::iterative_inverse(int m, const Eigen::MatrixXd& rhs) const {
        const int n = m_rays.num_levels();
        const int lm = m_num_legendre - m;
        const int ns = num_source_orders(m);
        const int components = num_components(m);
        const int cols = static_cast<int>(rhs.cols());
        if (ns == 0 && m != 0) {
            return rhs; // no source
        }
        const std::vector<int> index =
            source_index(n, lm, ns, components, m == 0);
        Eigen::MatrixXd b(index.size(), cols);
        for (size_t i = 0; i < index.size(); ++i) {
            b.row(i) = rhs.row(index[i]);
        }
        Eigen::MatrixXd x = Eigen::MatrixXd::Zero(b.rows(), cols);
        const int applications = block_gmres(
            [&](const Eigen::MatrixXd& v, Eigen::MatrixXd& w) {
                apply_kernel(m, v, ns, w);
                w = v - w;
            },
            b, x, m_tolerance, kRestart, kMaxApplications);
        m_applications += applications;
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
        if (ns == 0 && m != 0) {
            return rhs;
        }
        const std::vector<int> index =
            source_index(n, lm, ns, components, m == 0);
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
        Eigen::MatrixXd x = Eigen::MatrixXd::Zero(b.rows(), cols);
        const int applications = block_gmres(
            [&](const Eigen::MatrixXd& v, Eigen::MatrixXd& w) {
                apply_kernel_transpose(m, v, ns, w);
                w = v - w;
            },
            b, x, m_tolerance, kRestart, kMaxApplications);
        m_applications += applications + 1;
        Eigen::MatrixXd lambda = rhs;
        for (size_t i = 0; i < index.size(); ++i) {
            lambda.row(index[i]) = x.row(i);
        }
        return lambda;
    }
} // namespace sasktran2::curved_column
