// Finite-rotation corrections of ColumnOperator: an emitter upstream on a ray
// sits further round the planet than the receiving node, so it has its own
// solar zenith angle and azimuth.  The first-order forcing uses a polynomial
// in cos(SZA) for the solar transmission about each column, whose rotation is
// exact; the diffuse field is expanded to second order in the angle.  See
// docs/specs/2026-12-16-curved-column-shifted-forcing-design.md.

#include "column_operator.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace sasktran2::curved_column {
    namespace {
        constexpr double kPi = 3.14159265358979323846;
        constexpr int kMaxOrder = ColumnOperator::kMaxForcingOrder;
        /** Relative residual of the solves the diffuse rotation only takes
         *  derivatives of: the correction is of order 1 % of the field. */
        constexpr double kDerivativeTolerance = 1e-7;
        /** Phase function moments a level may be off by in the first-order
         *  forcing, relative to the largest level's. */
        constexpr double kMomentTolerance = 1e-14;

        /** cos^(n - j)(d) sin^j(d) = sum_k t[n][j][k] cos(k d) (j even) or
         *  sin(k d) (j odd), and cos^j(phi) = sum_p t[j][0][p] cos(p phi). */
        struct TrigonometricPowers {
            double t[kMaxOrder + 1][kMaxOrder + 1][kMaxOrder + 1] = {};
            double binomial[kMaxOrder + 1][kMaxOrder + 1] = {};
            TrigonometricPowers() {
                // the trapezoidal rule is exact below its node count
                constexpr int nodes = 4 * kMaxOrder;
                for (int n = 0; n <= kMaxOrder; ++n) {
                    for (int j = 0; j <= n; ++j) {
                        binomial[n][j] =
                            j == 0 ? 1.0 : binomial[n][j - 1] * (n - j + 1) / j;
                        for (int k = 0; k <= n; ++k) {
                            double sum = 0.0;
                            for (int i = 0; i < nodes; ++i) {
                                const double d = 2.0 * kPi * i / nodes;
                                sum += std::pow(std::cos(d), n - j) *
                                       std::pow(std::sin(d), j) *
                                       (j % 2 == 0 ? std::cos(k * d)
                                                   : std::sin(k * d));
                            }
                            t[n][j][k] =
                                (n - k) % 2 != 0
                                    ? 0.0
                                    : (k == 0 ? 1.0 : 2.0) * sum / nodes;
                        }
                    }
                }
            }
        };

        const TrigonometricPowers& trigonometric_powers() {
            static const TrigonometricPowers powers;
            return powers;
        }

        /** Values for every power of cos(phi) or harmonic p <= kMaxOrder side
         *  by side, padded to an even count for the vector registers. */
        constexpr int kLanes = kMaxOrder + 2;
        using Lanes = Eigen::Array<double, kLanes, 1>;

        /** Adds sum_p cos(p phi) sum_k value[p * num_modes + k] {cos,
         *  sin}(k phi) to modes[m], the coefficients of {cos, sin}(m phi), k
         *  and m < num_modes: cos for I and Q, sin (sine) for U. */
        void couple_modes(int num_modes, int num_p, bool sine,
                          const double* value, double* modes) {
            for (int p = 0; p < num_p; ++p) {
                const double* v = value + p * num_modes;
                for (int k = 0; k + p < num_modes; ++k) {
                    modes[k + p] += 0.5 * v[k];
                }
                for (int k = std::max(0, p - num_modes + 1);
                     k < std::min(p, num_modes); ++k) {
                    modes[p - k] += (sine ? -0.5 : 0.5) * v[k];
                }
                for (int m = sine ? 1 : 0; m + p < num_modes; ++m) {
                    modes[m] += 0.5 * v[m + p];
                }
            }
        }

        /** Its transpose, setting value_bar[k * kLanes + p]. */
        void couple_modes_transpose(int num_modes, int num_p, bool sine,
                                    const double* modes_bar,
                                    double* value_bar) {
            std::fill(value_bar, value_bar + num_modes * kLanes, 0.0);
            for (int p = 0; p < num_p; ++p) {
                double* v = value_bar + p;
                for (int k = 0; k + p < num_modes; ++k) {
                    v[k * kLanes] += 0.5 * modes_bar[k + p];
                }
                for (int k = std::max(0, p - num_modes + 1);
                     k < std::min(p, num_modes); ++k) {
                    v[k * kLanes] += (sine ? -0.5 : 0.5) * modes_bar[p - k];
                }
                for (int k = sine ? p + 1 : p; k < num_modes; ++k) {
                    v[k * kLanes] += 0.5 * modes_bar[k - p];
                }
            }
        }

        /** r . x[i] for four x. */
        std::array<double, 4> four_dots(const double* r,
                                        const std::array<const double*, 4>& x,
                                        int size) {
            using Pair = Eigen::Array2d;
            using ConstPair = Eigen::Map<const Pair>;
            Pair sum[4] = {Pair::Zero(), Pair::Zero(), Pair::Zero(),
                           Pair::Zero()};
            int l = 0;
            for (; l + 1 < size; l += 2) {
                const Pair value = ConstPair(r + l);
                for (int i = 0; i < 4; ++i) {
                    sum[i] += value * ConstPair(x[i] + l);
                }
            }
            std::array<double, 4> out;
            for (int i = 0; i < 4; ++i) {
                out[i] = sum[i].sum() + (l < size ? r[l] * x[i][l] : 0.0);
            }
            return out;
        }

        /** cos(k d) and sin(k d) for k < count (at most kMaxOrder + 1). */
        struct Harmonics {
            double c[kMaxOrder + 1];
            double s[kMaxOrder + 1];
            Harmonics(double d, int count) {
                c[0] = 1.0;
                s[0] = 0.0;
                const double c1 = std::cos(d);
                const double s1 = std::sin(d);
                for (int k = 1; k < count; ++k) {
                    c[k] = c1 * c[k - 1] - s1 * s[k - 1];
                    s[k] = s1 * c[k - 1] + c1 * s[k - 1];
                }
            }
        };

        /** The sun at the surface point an angle d before a node, for the
         *  azimuths phi = pi q / intervals at the node: x(q) the cosine of
         *  its zenith angle and azimuth(k, q) = cos(k phi_a), k < modes,
         *  phi_a its azimuth.  With h_a the horizontal along the ray there,
         *  sun . h_a = X sin(d) + Y cos(d) cos(phi) = sin(SZA_a) cos(phi_a),
         *  X and Y the cosine and sine of the column's solar zenith angle. */
        void surface_sun(double cos_sza, double d, int intervals, int modes,
                         Eigen::VectorXd& x, Eigen::MatrixXd& azimuth) {
            x.resize(intervals + 1);
            azimuth.resize(modes, intervals + 1);
            const double cos_d = std::cos(d);
            const double sin_d = std::sin(d);
            const double big_x = std::clamp(cos_sza, -1.0, 1.0);
            const double big_y = std::sqrt(1.0 - big_x * big_x);
            for (int q = 0; q <= intervals; ++q) {
                const double phi = kPi * q / intervals;
                const double y = big_y * std::cos(phi);
                x(q) = big_x * cos_d - y * sin_d;
                azimuth(0, q) = 1.0;
                if (modes == 1) {
                    continue;
                }
                const double along = big_x * sin_d + y * cos_d;
                const double sine = std::hypot(along, big_y * std::sin(phi));
                const double c = sine > 0.0 ? along / sine : 1.0;
                azimuth(1, q) = c;
                for (int k = 2; k < modes; ++k) {
                    azimuth(k, q) =
                        2.0 * c * azimuth(k - 1, q) - azimuth(k - 2, q);
                }
            }
        }
    } // namespace

    // The emitter sees x_a = X cos(d) - Y sin(d) cos(phi), X = cos(SZA) and
    // Y = sin(SZA) of the column, so
    //   x_a^i = sum_{k, p} C(i, k, p) {cos, sin}(k d) cos(p phi)
    // with cos(k d) for p even and sin(k d) for p odd.
    struct ColumnOperator::RotationPlan {
        /** One term per degree i and harmonic k = i, i - 2, ... */
        struct Term {
            int degree;
            int harmonic;
        };
        int num_p = 0; /**< degree + 1 */
        std::vector<Term> terms;
        /** C [(term * num_p + p) * cols + c] */
        std::vector<double> coefficient;
        std::vector<RowMatrix>
            phase; /**< forcing_coefficients() [k](c, l - k) */
        /** The reflected direct beam is projected onto the modes at the node
         *  by the trapezoidal rule in phi (even, periodic): project(m, q) for
         *  phi = pi q / intervals.  Without azimuthal dependence it is a
         *  polynomial of the forcing's degree in cos(phi). */
        int intervals = 0;
        Eigen::MatrixXd project;
    };

    void ColumnOperator::set_forcing_shift_order(int order) {
        if (order < 0 || order > kMaxForcingOrder) {
            throw std::invalid_argument(
                "ColumnOperator::set_forcing_shift_order requires an order "
                "from 0 to 4");
        }
        m_shift_order = order;
    }

    void ColumnOperator::build_shift_weights() {
        const int num_segments = m_rays.num_segments();
        const int harmonics = m_shift_order + 1;
        const size_t size = static_cast<size_t>(num_segments) * harmonics;
        m_seg_dalpha.assign(num_segments, 0.0);
        m_shift_weights.assign(size, ShiftWeights{});
        m_ground_dalpha.setZero(m_rays.num_nodes());
        m_sub_turn.resize(m_sub_mu.size());
        // alpha = asin(mu) = atan2(t, p) along a ray of impact parameter p,
        // t the signed distance from the tangent point: it grows along the
        // propagation at d alpha / dt = s / r.
        double alpha_ground = 0.0;
        bool from_ground = false;
        int previous = -1;
        for (int s = 0; s < num_segments; ++s) {
            const int a = m_rays.seg_from()[s];
            const int b = m_rays.seg_to()[s];
            const double p = std::sqrt(std::max(m_rays.seg_p2()[s], 0.0));
            const double t_a = m_rays.seg_t_from()[s];
            const double t_b = m_rays.seg_t_to()[s];
            const double alpha_b = std::atan2(t_b, p);
            if (a != previous) {
                from_ground = m_ground_out_core[a] >= 0;
                alpha_ground = std::atan2(t_a, p);
            }
            const double h = alpha_b - std::atan2(t_a, p);
            m_seg_dalpha[s] = h;
            ShiftWeights* w =
                m_shift_weights.data() + static_cast<size_t>(s) * harmonics;
            const Harmonics turn(h, harmonics);
            for (int k = 0; k < harmonics; ++k) {
                w[k].turn_cos = m_seg_trans[s] * turn.c[k];
                w[k].turn_sin = m_seg_trans[s] * turn.s[k];
            }
            const int q0 = m_seg_ptr[s];
            for (int q = q0; q < m_seg_ptr[s + 1]; ++q) {
                const double t = t_a + (q - q0 + 0.5) * m_seg_dt[s];
                m_sub_turn[q] = alpha_b - std::atan2(t, p);
                const Harmonics sub(m_sub_turn[q], harmonics);
                for (int k = 0; k < harmonics; ++k) {
                    w[k].lo_cos += sub.c[k] * m_sub_lo[q];
                    w[k].lo_sin += sub.s[k] * m_sub_lo[q];
                    w[k].hi_cos += sub.c[k] * m_sub_hi[q];
                    w[k].hi_sin += sub.s[k] * m_sub_hi[q];
                }
            }
            if (from_ground) {
                m_ground_dalpha(m_node_slot[b]) = alpha_b - alpha_ground;
            }
            previous = b;
        }
    }

    void ColumnOperator::segment_shift_derivatives(
        int s, std::vector<double>& d_tau,
        std::vector<ShiftWeights>& d_weights) const {
        const int harmonics = m_shift_order + 1;
        const int sets = m_ext_sets;
        d_tau.assign(sets, 0.0);
        d_weights.assign(static_cast<size_t>(sets) * harmonics, ShiftWeights{});
        // As the isotropic weights in build_tables(): the derivative of
        // sum_q c_q w_q v_q along k_t is sum_q g_q,t (dc_q w_q v_q - what the
        // sub-steps before q add up to), plus that of the source fraction.
        ShiftWeights before[kMaxOrder + 1];
        for (int q = m_seg_ptr[s]; q < m_seg_ptr[s + 1]; ++q) {
            const Harmonics turn(m_sub_turn[q], harmonics);
            const double f = m_sub_frac[q];
            const double e = m_sub_efrac[q];
            const double g[2] = {(1.0 - e) * m_seg_dt[s], e * m_seg_dt[s]};
            const double lower = m_sub_dc[q] * (1.0 - f);
            const double upper = m_sub_dc[q] * f;
            for (int i = 0; i < 2; ++i) {
                const int t = m_sub_ext[q] + i;
                d_tau[t] += g[i];
                ShiftWeights* w =
                    d_weights.data() + static_cast<size_t>(t) * harmonics;
                for (int k = 0; k < harmonics; ++k) {
                    w[k].lo_cos +=
                        g[i] * (lower * turn.c[k] - before[k].lo_cos);
                    w[k].lo_sin +=
                        g[i] * (lower * turn.s[k] - before[k].lo_sin);
                    w[k].hi_cos +=
                        g[i] * (upper * turn.c[k] - before[k].hi_cos);
                    w[k].hi_sin +=
                        g[i] * (upper * turn.s[k] - before[k].hi_sin);
                }
            }
            const double* phi =
                m_sub_dfrac.data() + static_cast<size_t>(q) * sets;
            for (int t = 0; t < sets; ++t) {
                const double moved = m_sub_c[q] * phi[t];
                ShiftWeights* w =
                    d_weights.data() + static_cast<size_t>(t) * harmonics;
                for (int k = 0; k < harmonics; ++k) {
                    w[k].lo_cos -= moved * turn.c[k];
                    w[k].lo_sin -= moved * turn.s[k];
                    w[k].hi_cos += moved * turn.c[k];
                    w[k].hi_sin += moved * turn.s[k];
                }
            }
            for (int k = 0; k < harmonics; ++k) {
                before[k].lo_cos += m_sub_lo[q] * turn.c[k];
                before[k].lo_sin += m_sub_lo[q] * turn.s[k];
                before[k].hi_cos += m_sub_hi[q] * turn.c[k];
                before[k].hi_sin += m_sub_hi[q] * turn.s[k];
            }
        }
        const ShiftWeights* weights =
            m_shift_weights.data() + static_cast<size_t>(s) * harmonics;
        for (int t = 0; t < sets; ++t) {
            for (int k = 0; k < harmonics; ++k) {
                ShiftWeights& w =
                    d_weights[static_cast<size_t>(t) * harmonics + k];
                w.turn_cos = -d_tau[t] * weights[k].turn_cos;
                w.turn_sin = -d_tau[t] * weights[k].turn_sin;
            }
        }
    }

    int ColumnOperator::check_shift(const ForcingShift& shift, int cols) const {
        const int order = static_cast<int>(shift.transmission.size()) - 1;
        if (order < 1 || order > m_shift_order) {
            throw std::invalid_argument(
                "ColumnOperator: the forcing polynomial must have degree 1 "
                "up to set_forcing_shift_order() of the build");
        }
        for (const Eigen::MatrixXd& t : shift.transmission) {
            if (t.rows() != m_rays.num_levels() || t.cols() != cols) {
                throw std::invalid_argument(
                    "ColumnOperator: the forcing polynomial must have "
                    "num_levels x cos_sza.size() coefficients per degree");
            }
        }
        if (static_cast<int>(shift.ground.size()) != m_surface_modes) {
            throw std::invalid_argument(
                "ColumnOperator: the surface forcing polynomial must have one "
                "matrix per mode with a surface");
        }
        for (const Eigen::MatrixXd& ground : shift.ground) {
            if (ground.rows() != (order + 1) * m_rays.num_core() ||
                ground.cols() != cols) {
                throw std::invalid_argument(
                    "ColumnOperator: the surface forcing polynomial must be "
                    "((degree + 1) * num_core) x cos_sza.size()");
            }
        }
        return order;
    }

    ColumnOperator::RotationPlan ColumnOperator::rotation_plan(
        const Eigen::Ref<const Eigen::VectorXd>& cos_sza, int order) const {
        const int L = m_num_legendre;
        const int cols = static_cast<int>(cos_sza.size());
        RotationPlan plan;
        const int num_p = order + 1;
        plan.num_p = num_p;
        for (int i = 0; i <= order; ++i) {
            for (int k = i; k >= 0; k -= 2) {
                plan.terms.push_back({i, k});
            }
        }
        const TrigonometricPowers& powers = trigonometric_powers();
        const int num_terms = static_cast<int>(plan.terms.size());
        plan.coefficient.assign(static_cast<size_t>(num_terms) * num_p * cols,
                                0.0);
        for (int c = 0; c < cols; ++c) {
            const double x = std::clamp(cos_sza(c), -1.0, 1.0);
            const double y = std::sqrt(1.0 - x * x);
            for (int i = 0; i < num_terms; ++i) {
                const auto [degree, k] = plan.terms[i];
                for (int j = 0; j <= degree; ++j) {
                    const double value =
                        powers.binomial[degree][j] * std::pow(x, degree - j) *
                        std::pow(-y, j) * powers.t[degree][j][k];
                    for (int p = j; p >= 0; p -= 2) {
                        plan.coefficient[(static_cast<size_t>(i) * num_p + p) *
                                             cols +
                                         c] += value * powers.t[j][0][p];
                    }
                }
            }
        }
        plan.phase.resize(L);
        for (int k = 0; k < L; ++k) {
            plan.phase[k] = forcing_coefficients(k, cos_sza);
        }
        if (m_surface_modes > 0) {
            plan.intervals =
                m_surface_modes == 1 ? num_p : 2 * std::max(L, num_p);
            const int num_targets =
                m_surface_modes == 1 ? std::min(L, num_p) : L;
            plan.project.resize(num_targets, plan.intervals + 1);
            for (int q = 0; q <= plan.intervals; ++q) {
                for (int m = 0; m < num_targets; ++m) {
                    plan.project(m, q) =
                        (m == 0 ? 1.0 : 2.0) / plan.intervals *
                        (q == 0 || q == plan.intervals ? 0.5 : 1.0) *
                        std::cos(m * kPi * q / plan.intervals);
                }
            }
        }
        return plan;
    }

    void ColumnOperator::rotated_forcing(
        const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
        const ForcingShift& shift, std::vector<RowMatrix>& radiance,
        const ColumnOptics* d_optics, const ForcingShift* d_shift) const {
        const int L = m_num_legendre;
        const int cols = static_cast<int>(cos_sza.size());
        const int order = check_shift(shift, cols);
        const bool tangent = d_optics != nullptr;
        if (tangent && check_shift(*d_shift, cols) != order) {
            throw std::invalid_argument("ColumnOperator: the tangent of the "
                                        "forcing polynomial must have its "
                                        "degree");
        }
        const RotationPlan plan = rotation_plan(cos_sza, order);
        const int num_p = plan.num_p;
        const int num_terms = static_cast<int>(plan.terms.size());
        const int channels = m_num_stokes == 3 ? 2 : 1;
        // The moments the sun scatters by, ssa a1_l and ssa b1_l, mix a few
        // scatterers' over the levels: [b * L + l, level] = basis * weight
        // with few basis vectors, whose path integrals are all it takes.
        auto scattering = [&](const Eigen::VectorXd& ssa,
                              const Eigen::MatrixXd& a1,
                              const Eigen::MatrixXd& b1) {
            const int n = m_rays.num_levels();
            Eigen::MatrixXd out = Eigen::MatrixXd::Zero(channels * L, n);
            for (int b = 0; b < channels; ++b) {
                const Eigen::MatrixXd& moments = b == 0 ? a1 : b1;
                const int rows = std::min(L, static_cast<int>(moments.rows()));
                out.middleRows(b * L, rows) =
                    moments.topRows(rows) * ssa.asDiagonal();
            }
            return out;
        };
        Eigen::MatrixXd rest = scattering(m_ssa, m_legendre, m_b1);
        // The tangent's moments are brought to the size of the moments: what
        // the basis leaves out is then relative to either, and the result
        // linear in the tangent however small it is.
        double tangent_scale = 1.0;
        if (tangent) {
            const Eigen::Index n = rest.cols();
            rest.conservativeResize(Eigen::NoChange, 2 * n);
            rest.rightCols(n) =
                scattering(d_optics->ssa, m_legendre, m_b1) +
                scattering(m_ssa, d_optics->legendre, d_optics->b1);
            const double ratio = rest.leftCols(n).colwise().norm().maxCoeff() /
                                 rest.rightCols(n).colwise().norm().maxCoeff();
            if (std::isfinite(ratio) && ratio > 0.0) {
                tangent_scale = ratio;
                rest.rightCols(n) *= ratio;
            }
        }
        Eigen::MatrixXd basis;
        Eigen::MatrixXd weight;
        if (rest.allFinite()) {
            const double largest = rest.colwise().norm().maxCoeff();
            span_basis(rest, kMomentTolerance * largest, basis, weight);
        } else { // every moment on its own, to where it scatters
            basis.setIdentity(rest.rows(), rest.rows());
            weight = rest;
        }
        if (tangent) {
            weight.rightCols(weight.cols() / 2) /= tangent_scale;
        }
        const int rank = static_cast<int>(basis.cols());
        const int width = cols * rank;
        // [degree](level, c * rank + a)
        std::vector<RowMatrix> sources(num_p);
        std::vector<RowMatrix> d_sources(tangent ? num_p : 0);
        for (int i = 0; i <= order; ++i) {
            const Eigen::MatrixXd& t = shift.transmission[i];
            const int n = m_rays.num_levels();
            sources[i].resize(n, width);
            if (tangent) {
                d_sources[i].resize(n, width);
            }
            for (int j = 0; j < n; ++j) {
                for (int c = 0; c < cols; ++c) {
                    for (int a = 0; a < rank; ++a) {
                        sources[i](j, c * rank + a) = weight(a, j) * t(j, c);
                        if (tangent) {
                            d_sources[i](j, c * rank + a) =
                                weight(a, n + j) * t(j, c) +
                                weight(a, j) * d_shift->transmission[i](j, c);
                        }
                    }
                }
            }
        }
        // the plan's coefficients for every basis vector
        std::vector<double> coefficient(static_cast<size_t>(num_terms) * num_p *
                                        width);
        for (int i = 0; i < num_terms * num_p; ++i) {
            for (int x = 0; x < width; ++x) {
                coefficient[static_cast<size_t>(i) * width + x] =
                    plan.coefficient[static_cast<size_t>(i) * cols + x / rank];
            }
        }
        // [b][k](l - k, c * rank + a): the sun scatters into P_l(-mu0)
        // (a1_l, b1_l, 0)
        std::vector<Eigen::MatrixXd> phase[2];
        for (int b = 0; b < channels; ++b) {
            phase[b].resize(L);
            for (int k = 0; k < L; ++k) {
                phase[b][k].resize(L - k, width);
                for (int x = 0; x < width; ++x) {
                    phase[b][k].col(x) =
                        plan.phase[k].row(x / rank).transpose().cwiseProduct(
                            basis.col(x % rank).segment(b * L + k, L - k));
                }
            }
        }
        radiance.resize(L);
        for (int m = 0; m < L; ++m) {
            radiance[m].setZero(m_rays.num_nodes(), num_components(m) * cols);
        }

        // The nodes are evaluated a few at a time, consecutive ones of a ray
        // (their slots are too).  integral[(i * num_p + p) * width + x]: at
        // the i-th of them, the forcing integrals (as isotropic_sweep(),
        // column and basis vector x) of the part of the emitters'
        // transmission on cos(p phi)
        constexpr int kNodes = 32;
        std::vector<double> integral(static_cast<size_t>(kNodes) * num_p *
                                     width);
        // [s][(i * width + x) * L + k]: mode k's radiance per unit integral x
        std::vector<double> response(static_cast<size_t>(m_num_stokes) *
                                     kNodes * width * L);
        std::vector<double> value(static_cast<size_t>(num_p) * L);
        std::vector<double> modes(L);
        RowMatrix product;
        auto add_nodes = [&](int first, int count) {
            const size_t per_stokes = static_cast<size_t>(kNodes) * width * L;
            auto evaluate = [&](const std::vector<RowMatrix>& functions, int b,
                                int s, double sign) {
                for (int k = 0; k < L; ++k) {
                    product.noalias() =
                        functions[k].block(first, 0, count, L - k) *
                        phase[b][k];
                    double* to = response.data() + s * per_stokes + k;
                    for (int x = 0; x < count * width; ++x) {
                        to[static_cast<size_t>(x) * L] =
                            sign * product.data()[x];
                    }
                }
            };
            evaluate(m_node_pbar, 0, 0, 1.0);
            if (m_num_stokes == 3) {
                evaluate(m_node_r, 1, 1, 1.0);
                evaluate(m_node_t, 1, 2, -1.0); // 0 for k = 0
            }
            for (int i = 0; i < count; ++i) {
                for (int c = 0; c < cols; ++c) {
                    for (int s = 0; s < m_num_stokes; ++s) {
                        std::fill(value.begin(), value.end(), 0.0);
                        for (int a = 0; a < rank; ++a) {
                            const int x = c * rank + a;
                            const double* from =
                                response.data() + s * per_stokes +
                                (static_cast<size_t>(i) * width + x) * L;
                            for (int p = 0; p < num_p; ++p) {
                                const double f =
                                    integral[(static_cast<size_t>(i) * num_p +
                                              p) *
                                                 width +
                                             x];
                                double* to = value.data() + p * L;
                                for (int k = 0; k < L; ++k) {
                                    to[k] += f * from[k];
                                }
                            }
                        }
                        std::fill(modes.begin(), modes.end(), 0.0);
                        couple_modes(L, num_p, s == 2, value.data(),
                                     modes.data());
                        for (int m = s == 2 ? 1 : 0; m < L; ++m) {
                            radiance[m](first + i, s * cols + c) += modes[m];
                        }
                    }
                }
            }
        };

        // state[term]: the real and imaginary part of the sum over the
        // emitters so far of their contribution times exp(i k d)
        using Array = Eigen::Map<Eigen::ArrayXd>;
        using ConstArray = Eigen::Map<const Eigen::ArrayXd>;
        const size_t state_size = static_cast<size_t>(num_terms) * 2 * width;
        std::vector<double> state(state_size);
        std::vector<double> d_state(tangent ? state_size : 0);
        Eigen::ArrayXd previous_re(width);
        const int harmonics = m_shift_order + 1;
        std::vector<double> d_tau;
        std::vector<ShiftWeights> d_weights;
        Eigen::VectorXd d_response; // of m_ground_response
        if (tangent) {
            d_response.setZero(m_rays.num_nodes());
        }
        double depth = 0.0; // tangent of the optical depth along the ray
        int previous = -1;
        int first_node = 0; // slot of the first node not evaluated yet
        int num_nodes = 0;
        for (int s = 0; s < m_rays.num_segments(); ++s) {
            const int j0 = m_rays.seg_layer()[s];
            if (m_rays.seg_from()[s] != previous || num_nodes == kNodes) {
                add_nodes(first_node, num_nodes);
                num_nodes = 0;
            }
            if (m_rays.seg_from()[s] != previous) {
                std::fill(state.begin(), state.end(), 0.0);
                std::fill(d_state.begin(), d_state.end(), 0.0);
                depth = 0.0;
            }
            previous = m_rays.seg_to()[s];
            const int slot = m_node_slot[previous];
            const ShiftWeights* weights =
                m_shift_weights.data() + static_cast<size_t>(s) * harmonics;
            ShiftWeights d_w[kMaxOrder + 1];
            if (tangent) {
                segment_shift_derivatives(s, d_tau, d_weights);
                for (int t = 0; t < m_layer_ext_count[j0]; ++t) {
                    const double d_k =
                        d_optics->extinction(m_layer_ext_first[j0] + t);
                    depth += d_k * d_tau[t];
                    for (int k = 0; k <= order; ++k) {
                        const ShiftWeights& w =
                            d_weights[static_cast<size_t>(t) * harmonics + k];
                        d_w[k].lo_cos += d_k * w.lo_cos;
                        d_w[k].lo_sin += d_k * w.lo_sin;
                        d_w[k].hi_cos += d_k * w.hi_cos;
                        d_w[k].hi_sin += d_k * w.hi_sin;
                        d_w[k].turn_cos += d_k * w.turn_cos;
                        d_w[k].turn_sin += d_k * w.turn_sin;
                    }
                }
                d_response(slot) = -m_ground_response(slot) * depth;
            }
            if (num_nodes == 0) {
                first_node = slot;
            }
            double* node_integral =
                integral.data() +
                static_cast<size_t>(num_nodes++) * num_p * width;
            std::fill_n(node_integral, static_cast<size_t>(num_p) * width, 0.0);
            for (int i = 0; i < num_terms; ++i) {
                const auto [degree, k] = plan.terms[i];
                const ShiftWeights& w = weights[k];
                const ConstArray lo(sources[degree].row(j0).data(), width);
                const ConstArray hi(sources[degree].row(j0 + 1).data(), width);
                const size_t offset = static_cast<size_t>(i) * 2 * width;
                Array re(state.data() + offset, width);
                Array im(re.data() + width, width);
                const double* out_re = re.data();
                if (tangent) {
                    // from the state before the segment
                    const ConstArray d_lo(d_sources[degree].row(j0).data(),
                                          width);
                    const ConstArray d_hi(d_sources[degree].row(j0 + 1).data(),
                                          width);
                    Array d_re(d_state.data() + offset, width);
                    Array d_im(d_re.data() + width, width);
                    out_re = d_re.data();
                    if (k == 0) {
                        d_re = w.turn_cos * d_re + w.lo_cos * d_lo +
                               w.hi_cos * d_hi + d_w[k].turn_cos * re +
                               d_w[k].lo_cos * lo + d_w[k].hi_cos * hi;
                    } else {
                        previous_re = d_re;
                        d_re = w.turn_cos * d_re - w.turn_sin * d_im +
                               w.lo_cos * d_lo + w.hi_cos * d_hi +
                               d_w[k].turn_cos * re - d_w[k].turn_sin * im +
                               d_w[k].lo_cos * lo + d_w[k].hi_cos * hi;
                        d_im = w.turn_sin * previous_re + w.turn_cos * d_im +
                               w.lo_sin * d_lo + w.hi_sin * d_hi +
                               d_w[k].turn_sin * re + d_w[k].turn_cos * im +
                               d_w[k].lo_sin * lo + d_w[k].hi_sin * hi;
                    }
                }
                // earlier emitters turn by the segment's angle more
                if (k == 0) {
                    re = w.turn_cos * re + w.lo_cos * lo + w.hi_cos * hi;
                } else {
                    previous_re = re;
                    re = w.turn_cos * re - w.turn_sin * im + w.lo_cos * lo +
                         w.hi_cos * hi;
                    im = w.turn_sin * previous_re + w.turn_cos * im +
                         w.lo_sin * lo + w.hi_sin * hi;
                }
                for (int p = 0; p <= degree; ++p) {
                    if (p % 2 != 0 && k == 0) {
                        continue; // sin(0 d)
                    }
                    Array(node_integral + p * width, width) +=
                        ConstArray(coefficient.data() +
                                       (static_cast<size_t>(i) * num_p + p) *
                                           width,
                                   width) *
                        ConstArray(p % 2 == 0 ? out_re : out_re + width, width);
                }
            }
        }
        add_nodes(first_node, num_nodes);

        // the direct beam reflected at the surface point of each upward ray
        if (m_surface_modes == 0) {
            return;
        }
        const int num_core = m_rays.num_core();
        const int num_targets = static_cast<int>(plan.project.rows());
        Eigen::VectorXd x;
        Eigen::MatrixXd azimuth;
        Eigen::VectorXd reflected(plan.intervals + 1);
        for (int slot = 0; slot < m_rays.num_nodes(); ++slot) {
            const int core = m_slot_ground_core[slot];
            if (core < 0) {
                continue;
            }
            for (int c = 0; c < cols; ++c) {
                surface_sun(cos_sza(c), m_ground_dalpha(slot), plan.intervals,
                            m_surface_modes, x, azimuth);
                reflected.setZero();
                auto reflect = [&](const std::vector<Eigen::MatrixXd>& ground,
                                   double response) {
                    for (int q = 0; q <= plan.intervals; ++q) {
                        double sum = 0.0;
                        for (int k = 0; k < m_surface_modes; ++k) {
                            double value = 0.0;
                            for (int i = order; i >= 0; --i) {
                                value = value * x(q) +
                                        ground[k](i * num_core + core, c);
                            }
                            sum += value * azimuth(k, q);
                        }
                        reflected(q) += response * sum;
                    }
                };
                if (tangent) {
                    reflect(d_shift->ground, m_ground_response(slot));
                    reflect(shift.ground, d_response(slot));
                } else {
                    reflect(shift.ground, m_ground_response(slot));
                }
                for (int m = 0; m < num_targets; ++m) {
                    radiance[m](slot, c) += plan.project.row(m).dot(reflected);
                }
            }
        }
    }

    void ColumnOperator::rotated_forcing_adjoint(
        const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
        const ForcingShift& shift, const std::vector<int>& column,
        const std::vector<int>& group,
        const std::vector<RowMatrix>& radiance_bar,
        std::vector<ColumnOptics>& gradients,
        std::vector<ForcingShift>& shift_gradients) const {
        const int L = m_num_legendre;
        const int wide = static_cast<int>(column.size());
        const int groups = static_cast<int>(gradients.size());
        const int order = check_shift(shift, static_cast<int>(cos_sza.size()));
        // forward only for the columns reached: wide column c is the
        // cotangent of reached[local[c]] = column[c]
        std::vector<int> reached = column;
        std::sort(reached.begin(), reached.end());
        reached.erase(std::unique(reached.begin(), reached.end()),
                      reached.end());
        const int cols = static_cast<int>(reached.size());
        std::vector<int> local(wide);
        for (int c = 0; c < wide; ++c) {
            local[c] = static_cast<int>(
                std::lower_bound(reached.begin(), reached.end(), column[c]) -
                reached.begin());
        }
        Eigen::VectorXd reached_cos_sza(cols);
        for (int c = 0; c < cols; ++c) {
            reached_cos_sza(c) = cos_sza(reached[c]);
        }
        const RotationPlan plan = rotation_plan(reached_cos_sza, order);
        const int num_p = plan.num_p;
        const int num_terms = static_cast<int>(plan.terms.size());

        // The reflected direct beam: response_bar [slot, group], the cotangent
        // of m_ground_response times that response.
        RowMatrix response_bar;
        if (m_surface_modes > 0) {
            response_bar.setZero(m_rays.num_nodes(), groups);
            const int num_core = m_rays.num_core();
            const int num_targets = static_cast<int>(plan.project.rows());
            Eigen::VectorXd x;
            Eigen::MatrixXd azimuth;
            Eigen::VectorXd targets_bar(num_targets);
            Eigen::VectorXd reflected_bar;
            for (int slot = 0; slot < m_rays.num_nodes(); ++slot) {
                const int core = m_slot_ground_core[slot];
                if (core < 0) {
                    continue;
                }
                int evaluated = -1;
                for (int c = 0; c < wide; ++c) {
                    if (column[c] != evaluated) {
                        evaluated = column[c];
                        surface_sun(cos_sza(evaluated), m_ground_dalpha(slot),
                                    plan.intervals, m_surface_modes, x,
                                    azimuth);
                    }
                    for (int m = 0; m < num_targets; ++m) {
                        targets_bar(m) = radiance_bar[m](slot, c);
                    }
                    reflected_bar.noalias() =
                        m_ground_response(slot) *
                        (plan.project.transpose() * targets_bar);
                    for (int k = 0; k < m_surface_modes; ++k) {
                        Eigen::MatrixXd& bar =
                            shift_gradients[group[c]].ground[k];
                        for (int q = 0; q <= plan.intervals; ++q) {
                            double value = reflected_bar(q) * azimuth(k, q);
                            for (int i = 0; i <= order; ++i) {
                                const int row = i * num_core + core;
                                bar(row, column[c]) += value;
                                response_bar(slot, group[c]) +=
                                    value * shift.ground[k](row, column[c]);
                                value *= x(q);
                            }
                        }
                    }
                }
            }
        }

        const int channels = m_num_stokes == 3 ? 2 : 1;
        const int width = channels * cols * L;
        const int wide_width = channels * wide * L;
        std::vector<RowMatrix> sources(num_p);
        std::vector<RowMatrix> sources_bar(num_p);
        Eigen::MatrixXd transmission(m_rays.num_levels(), cols);
        for (int i = 0; i <= order; ++i) {
            for (int c = 0; c < cols; ++c) {
                transmission.col(c) = shift.transmission[i].col(reached[c]);
            }
            sources[i] = forcing_sources(m_ssa, m_legendre, m_b1, transmission);
            sources_bar[i].setZero(m_rays.num_levels(), wide_width);
        }

        // the transpose of rotated_forcing()'s add_node() at one node
        std::vector<double> integral_bar(static_cast<size_t>(num_p) *
                                         wide_width);
        std::vector<double> lanes(static_cast<size_t>(channels) * L * kLanes);
        std::vector<double> value_bar(static_cast<size_t>(m_num_stokes) * L *
                                      kLanes);
        std::vector<double> modes_bar(L);
        auto node_adjoint = [&](int slot) {
            for (int c = 0; c < wide; ++c) {
                for (int s = 0; s < m_num_stokes; ++s) {
                    modes_bar[0] = 0.0; // no U in mode 0
                    for (int m = s == 2 ? 1 : 0; m < L; ++m) {
                        modes_bar[m] = radiance_bar[m](slot, s * wide + c);
                    }
                    couple_modes_transpose(L, num_p, s == 2, modes_bar.data(),
                                           value_bar.data() + s * L * kLanes);
                }
                std::fill(lanes.begin(), lanes.end(), 0.0);
                for (int k = 0; k < L; ++k) {
                    const double* coefficients =
                        plan.phase[k].row(local[c]).data();
                    auto spread = [&](const RowMatrix& function, int b, int s,
                                      double sign) {
                        const double* f = function.row(slot).data();
                        double* to = lanes.data() + (b * L + k) * kLanes;
                        const Lanes bar =
                            sign * Eigen::Map<const Lanes>(
                                       value_bar.data() + (s * L + k) * kLanes);
                        for (int l = 0; l < L - k; ++l) {
                            Eigen::Map<Lanes>(to + l * kLanes) +=
                                (f[l] * coefficients[l]) * bar;
                        }
                    };
                    spread(m_node_pbar[k], 0, 0, 1.0);
                    if (m_num_stokes == 3) {
                        spread(m_node_r[k], 1, 1, 1.0);
                        spread(m_node_t[k], 1, 2, -1.0);
                    }
                }
                for (int b = 0; b < channels; ++b) {
                    for (int p = 0; p < num_p; ++p) {
                        const double* from = lanes.data() + b * L * kLanes + p;
                        double* to = integral_bar.data() +
                                     static_cast<size_t>(p) * wide_width +
                                     (b * wide + c) * L;
                        for (int l = 0; l < L; ++l) {
                            to[l] = from[l * kLanes];
                        }
                    }
                }
            }
        };

        // One ray at a time: forward for the state before every segment, then
        // back for its cotangent.
        using Array = Eigen::Map<Eigen::ArrayXd>;
        using ConstArray = Eigen::Map<const Eigen::ArrayXd>;
        const size_t state_size = static_cast<size_t>(num_terms) * 2 * width;
        const int harmonics = m_shift_order + 1;
        std::vector<double> states;
        std::vector<double> state_bar(static_cast<size_t>(num_terms) * 2 *
                                      wide_width);
        Eigen::ArrayXd previous_bar(wide_width);
        std::vector<ShiftWeights> weight_bar(static_cast<size_t>(groups) *
                                             harmonics);
        Eigen::VectorXd depth_bar(groups);
        std::vector<double> d_tau;
        std::vector<ShiftWeights> d_weights;
        const int num_rays = static_cast<int>(m_ray_start.size()) - 1;
        for (int ray = 0; ray < num_rays; ++ray) {
            const int first = m_ray_start[ray];
            const int last = m_ray_start[ray + 1];
            states.resize((last - first) * state_size);
            std::fill(states.begin(), states.begin() + state_size, 0.0);
            for (int s = first; s + 1 < last; ++s) {
                const int j0 = m_rays.seg_layer()[s];
                for (int i = 0; i < num_terms; ++i) {
                    const auto [degree, k] = plan.terms[i];
                    const ShiftWeights& w =
                        m_shift_weights[static_cast<size_t>(s) * harmonics + k];
                    const ConstArray lo(sources[degree].row(j0).data(), width);
                    const ConstArray hi(sources[degree].row(j0 + 1).data(),
                                        width);
                    const double* from = states.data() +
                                         (s - first) * state_size +
                                         static_cast<size_t>(i) * 2 * width;
                    const ConstArray re(from, width);
                    const ConstArray im(from + width, width);
                    double* to =
                        states.data() + (from - states.data()) + state_size;
                    Array(to, width) = w.turn_cos * re - w.turn_sin * im +
                                       w.lo_cos * lo + w.hi_cos * hi;
                    Array(to + width, width) = w.turn_sin * re +
                                               w.turn_cos * im + w.lo_sin * lo +
                                               w.hi_sin * hi;
                }
            }

            const bool from_ground =
                m_ground_out_core[m_rays.seg_from()[first]] >= 0;
            std::fill(state_bar.begin(), state_bar.end(), 0.0);
            depth_bar.setZero();
            for (int s = last - 1; s >= first; --s) {
                const int j0 = m_rays.seg_layer()[s];
                const int slot = m_node_slot[m_rays.seg_to()[s]];
                node_adjoint(slot);
                if (from_ground && m_surface_modes > 0) {
                    depth_bar -= response_bar.row(slot).transpose();
                }
                std::fill(weight_bar.begin(), weight_bar.end(), ShiftWeights{});
                for (int i = 0; i < num_terms; ++i) {
                    const auto [degree, k] = plan.terms[i];
                    double* re_bar = state_bar.data() +
                                     static_cast<size_t>(i) * 2 * wide_width;
                    double* im_bar = re_bar + wide_width;
                    for (int p = 0; p <= degree; ++p) {
                        if (p % 2 != 0 && k == 0) {
                            continue; // sin(0 d)
                        }
                        const double* from =
                            integral_bar.data() +
                            static_cast<size_t>(p) * wide_width;
                        double* to = p % 2 == 0 ? re_bar : im_bar;
                        const double* cp =
                            plan.coefficient.data() +
                            (static_cast<size_t>(i) * num_p + p) * cols;
                        for (int g = 0; g < channels * wide; ++g) {
                            Array(to + g * L, L) += cp[local[g % wide]] *
                                                    ConstArray(from + g * L, L);
                        }
                    }

                    const ShiftWeights& w =
                        m_shift_weights[static_cast<size_t>(s) * harmonics + k];
                    const double* re = states.data() +
                                       (s - first) * state_size +
                                       static_cast<size_t>(i) * 2 * width;
                    const double* im = re + width;
                    const double* lo = sources[degree].row(j0).data();
                    const double* hi = sources[degree].row(j0 + 1).data();
                    for (int g = 0; g < channels * wide; ++g) {
                        const int c = g % wide;
                        const size_t at =
                            static_cast<size_t>(g / wide * cols + local[c]) * L;
                        ShiftWeights& bar =
                            weight_bar[static_cast<size_t>(group[c]) *
                                           harmonics +
                                       k];
                        const std::array<const double*, 4> with = {
                            re + at, im + at, lo + at, hi + at};
                        const auto r = four_dots(re_bar + g * L, with, L);
                        bar.turn_cos += r[0];
                        bar.lo_cos += r[2];
                        bar.hi_cos += r[3];
                        if (k == 0) {
                            continue;
                        }
                        const auto j = four_dots(im_bar + g * L, with, L);
                        bar.turn_cos += j[1];
                        bar.turn_sin += j[0] - r[1];
                        bar.lo_sin += j[2];
                        bar.hi_sin += j[3];
                    }

                    Array r(re_bar, wide_width);
                    Array j(im_bar, wide_width);
                    Array lo_bar(sources_bar[degree].row(j0).data(),
                                 wide_width);
                    Array hi_bar(sources_bar[degree].row(j0 + 1).data(),
                                 wide_width);
                    if (k == 0) {
                        lo_bar += w.lo_cos * r;
                        hi_bar += w.hi_cos * r;
                        r *= w.turn_cos;
                    } else {
                        lo_bar += w.lo_cos * r + w.lo_sin * j;
                        hi_bar += w.hi_cos * r + w.hi_sin * j;
                        previous_bar = r;
                        r = w.turn_cos * r + w.turn_sin * j;
                        j = w.turn_cos * j - w.turn_sin * previous_bar;
                    }
                }

                segment_shift_derivatives(s, d_tau, d_weights);
                for (int g = 0; g < groups; ++g) {
                    const ShiftWeights* bar =
                        weight_bar.data() + static_cast<size_t>(g) * harmonics;
                    for (int t = 0; t < m_layer_ext_count[j0]; ++t) {
                        double sum = depth_bar(g) * d_tau[t];
                        for (int k = 0; k <= order; ++k) {
                            const ShiftWeights& w =
                                d_weights[static_cast<size_t>(t) * harmonics +
                                          k];
                            sum += bar[k].lo_cos * w.lo_cos +
                                   bar[k].lo_sin * w.lo_sin +
                                   bar[k].hi_cos * w.hi_cos +
                                   bar[k].hi_sin * w.hi_sin +
                                   bar[k].turn_cos * w.turn_cos +
                                   bar[k].turn_sin * w.turn_sin;
                        }
                        gradients[g].extinction(m_layer_ext_first[j0] + t) +=
                            sum;
                    }
                }
            }
        }

        std::vector<Eigen::MatrixXd*> transmission_bar(groups);
        for (int i = 0; i <= order; ++i) {
            for (int g = 0; g < groups; ++g) {
                transmission_bar[g] = &shift_gradients[g].transmission[i];
            }
            forcing_sources_transpose(sources_bar[i], shift.transmission[i],
                                      column, group, gradients,
                                      transmission_bar);
        }
    }

    void ColumnOperator::add_diffuse_rotation(
        const DiffuseShift& diffuse, std::vector<RowMatrix>& radiance) const {
        const int n = m_rays.num_levels();
        const int L = m_num_legendre;
        const int cols = static_cast<int>(diffuse.sza.size());
        const double h = diffuse.step;
        if (m_shift_tables.size() != 2) {
            throw std::logic_error(
                "ColumnOperator: the diffuse rotation requires a build() with "
                "set_diffuse_shift(true) and the iterative solver");
        }
        if (!(h > 0.0) || radiance.empty() ||
            radiance[0].cols() != num_components(0) * cols) {
            throw std::invalid_argument(
                "ColumnOperator: the diffuse rotation requires a positive step "
                "and one solar zenith angle per column");
        }
        // columns at SZA - h (j = 0), SZA and SZA + h, column c at 3 c + j
        Eigen::VectorXd cos_sza(3 * cols);
        Eigen::VectorXd cot(cols);
        Eigen::VectorXd csc2(cols);
        for (int c = 0; c < cols; ++c) {
            const double sine = std::sin(diffuse.sza(c));
            if (!(sine > 0.0) || !(diffuse.sza(c) - h >= 0.0) ||
                !(diffuse.sza(c) + h <= kPi)) {
                throw std::invalid_argument(
                    "ColumnOperator: the diffuse rotation requires solar "
                    "zenith angles at least a step from 0 and pi");
            }
            cot(c) = std::cos(diffuse.sza(c)) / sine;
            csc2(c) = 1.0 / (sine * sine);
            for (int j = 0; j < 3; ++j) {
                cos_sza(3 * c + j) = std::cos(diffuse.sza(c) + (j - 1) * h);
            }
        }
        std::vector<RowMatrix> first;
        rotated_forcing(cos_sza, diffuse.forcing, first);

        Eigen::MatrixXd rhs;
        RowMatrix moment[2];
        Eigen::VectorXd largest;
        for (int k = 0; k < L; ++k) {
            const int components = num_components(k);
            const int ns = num_source_orders(k);
            const int lm = L - k;
            if (ns == 0 && surface_rows(k) == 0) {
                continue;
            }
            project(k, first[k], 3 * cols, rhs);
            first[k].resize(0, 0);
            const Eigen::MatrixXd u =
                apply_inverse(k, rhs, &largest, kDerivativeTolerance);
            Eigen::MatrixXd x(source_rows(k), 3 * cols);
            for (int level = 0; level < n; ++level) {
                x.middleRows(level * ns * components, ns * components) =
                    u.middleRows(level * lm * components, ns * components);
            }
            x.bottomRows(surface_rows(k)) = u.bottomRows(surface_rows(k));
            RowMatrix sigma;
            apply_source(k, x, sigma);
            RowMatrix boundary;
            if (surface_rows(k) > 0) {
                boundary = m_reflection[k] * u.bottomRows(surface_rows(k));
            }
            displaced_sweep(k, sigma, boundary, moment[0], moment[1]);

            // With F_k(SZA) the radiance integral of d^n times mode k's
            // sources, the generator of the emitter's displacement is
            //   G = cos(phi) d/dSZA - cot(SZA) sin(phi) d/dphi,
            // which takes mode k to k + 1 (1/2 (F' - k cot F), twice that
            // from k = 0) and to k - 1 (1/2 (F' + k cot F)), for I and Q on
            // cos(k phi) and U on sin(k phi) alike.  The correction is
            // G F(1) + 1/2 G^2 F(2); G^2 passes through every mode, also
            // those that do not scatter.
            for (int s = 0; s < components; ++s) {
                // of modes k - 2 to k + 2, or null where there is none
                std::array<double*, 5> target;
                for (int i = 0; i < 5; ++i) {
                    const int m = k + i - 2;
                    target[i] = m >= 0 && m < L && s < num_components(m)
                                    ? radiance[m].data() + s * cols
                                    : nullptr;
                }
                // mode 0 has no U: sin(0 phi) = 0
                const bool down = k > 1 || (k == 1 && s < 2);
                const double up = k == 0 ? 1.0 : 0.5;
                for (int slot = 0; slot < m_rays.num_nodes(); ++slot) {
                    const double* f = moment[0].row(slot).data() + s * 3 * cols;
                    const double* g = moment[1].row(slot).data() + s * 3 * cols;
                    for (int c = 0; c < cols; ++c, f += 3, g += 3) {
                        std::array<double, 5> sum{};
                        const double kc = k * cot(c);
                        // G F(1)
                        const double f1 = (f[2] - f[0]) / (2.0 * h);
                        sum[3] += up * (f1 - kc * f[1]);
                        sum[1] += 0.5 * (f1 + kc * f[1]);
                        // G F(2), value and SZA derivative on the modes j = k
                        // +- 1, then 1/2 G of it
                        const double g1 = (g[2] - g[0]) / (2.0 * h);
                        const double g2 = (g[2] - 2.0 * g[1] + g[0]) / (h * h);
                        const double a = kc * g[1];
                        const double da = kc * g1 - k * csc2(c) * g[1];
                        {
                            const double value = (k + 1) * cot(c) * (g1 - a);
                            const double slope = g2 - da;
                            sum[4] += 0.25 * up * (slope - value);
                            sum[2] += 0.25 * up * (slope + value);
                        }
                        if (down) {
                            const double value = (k - 1) * cot(c) * (g1 + a);
                            const double slope = g2 + da;
                            sum[2] += (k == 1 ? 0.25 : 0.125) * (slope - value);
                            if (k > 1) {
                                sum[0] += 0.125 * (slope + value);
                            }
                        }
                        for (int i = 0; i < 5; ++i) {
                            if (target[i] != nullptr) {
                                target[i][c] += sum[i];
                            }
                        }
                    }
                    for (int i = 0; i < 5; ++i) {
                        if (target[i] != nullptr) {
                            target[i] += radiance[k + i - 2].cols();
                        }
                    }
                }
            }
        }
    }

    void ColumnOperator::solve_shifted(
        const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
        const ForcingShift& shift, std::vector<ColumnSolution>& solutions,
        const DiffuseShift* diffuse) const {
        if (!m_built) {
            throw std::logic_error(
                "ColumnOperator::solve_shifted requires a successful build()");
        }
        const int n = m_rays.num_levels();
        const int cols = static_cast<int>(cos_sza.size());
        std::vector<RowMatrix> radiance;
        rotated_forcing(cos_sza, shift, radiance);
        if (diffuse != nullptr) {
            add_diffuse_rotation(*diffuse, radiance);
        }
        solutions.resize(cols);
        for (int k = 0; k < cols; ++k) {
            solutions[k].psi.resize(m_num_legendre);
            solutions[k].ground.resize(m_surface_modes);
        }
        Eigen::MatrixXd rhs;
        Eigen::VectorXd largest;
        for (int m = 0; m < m_num_legendre; ++m) {
            const int per_level = (m_num_legendre - m) * num_components(m);
            project(m, radiance[m], cols, rhs);
            const Eigen::MatrixXd u = apply_inverse(m, rhs, &largest);
            for (int k = 0; k < cols; ++k) {
                solutions[k].psi[m] =
                    Eigen::Map<const RowMatrix>(u.col(k).data(), n, per_level);
                if (m < m_surface_modes) {
                    solutions[k].ground[m] =
                        u.col(k).segment(n * per_level, surface_rows(m));
                }
            }
        }
    }
} // namespace sasktran2::curved_column
