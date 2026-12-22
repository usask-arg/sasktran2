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

        /** The coefficient of cos(m phi) (cosine components I, Q) or sin(m
         *  phi) (sine component U) in cos(p phi) times that of mode k. */
        double product_coefficient(int k, int p, int m, bool sine) {
            double c = 0.0;
            if (k + p == m) {
                c += 0.5;
            }
            if (!sine) {
                if (std::abs(k - p) == m) {
                    c += 0.5;
                }
            } else if (m > 0) {
                if (k - p == m) {
                    c += 0.5;
                } else if (p - k == m) {
                    c -= 0.5; // sin(-x) = -sin(x)
                }
            }
            return c;
        }
    } // namespace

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
            for (int k = 0; k < harmonics; ++k) {
                w[k].turn_cos = m_seg_trans[s] * std::cos(k * h);
                w[k].turn_sin = m_seg_trans[s] * std::sin(k * h);
            }
            const int q0 = m_seg_ptr[s];
            for (int q = q0; q < m_seg_ptr[s + 1]; ++q) {
                const double t = t_a + (q - q0 + 0.5) * m_seg_dt[s];
                const double d = alpha_b - std::atan2(t, p);
                for (int k = 0; k < harmonics; ++k) {
                    const double c = std::cos(k * d);
                    const double e = std::sin(k * d);
                    w[k].lo_cos += c * m_sub_lo[q];
                    w[k].lo_sin += e * m_sub_lo[q];
                    w[k].hi_cos += c * m_sub_hi[q];
                    w[k].hi_sin += e * m_sub_hi[q];
                }
            }
            if (from_ground) {
                m_ground_dalpha(m_node_slot[b]) = alpha_b - alpha_ground;
            }
            previous = b;
        }
    }

    void ColumnOperator::rotated_forcing(
        const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
        const ForcingShift& shift, std::vector<RowMatrix>& radiance) const {
        const int n = m_rays.num_levels();
        const int L = m_num_legendre;
        const int cols = static_cast<int>(cos_sza.size());
        const int order = static_cast<int>(shift.transmission.size()) - 1;
        if (order < 1 || order > m_shift_order) {
            throw std::invalid_argument(
                "ColumnOperator: the forcing polynomial must have degree 1 "
                "up to set_forcing_shift_order() of the build");
        }
        for (const Eigen::MatrixXd& t : shift.transmission) {
            if (t.rows() != n || t.cols() != cols) {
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
        const int num_core = m_rays.num_core();
        for (const Eigen::MatrixXd& ground : shift.ground) {
            if (ground.rows() != (order + 1) * num_core ||
                ground.cols() != cols) {
                throw std::invalid_argument(
                    "ColumnOperator: the surface forcing polynomial must be "
                    "((degree + 1) * num_core) x cos_sza.size()");
            }
        }

        // The emitter sees x_a = X cos(d) - Y sin(d) cos(phi), X = cos(SZA)
        // and Y = sin(SZA) of the column, so
        //   x_a^i = sum_{k, p} C(i, k, p) {cos, sin}(k d) cos(p phi)
        // with cos(k d) for p even and sin(k d) for p odd.  One term per
        // (i, k) with k = i, i - 2, ...
        const TrigonometricPowers& powers = trigonometric_powers();
        struct Term {
            int degree;
            int harmonic;
        };
        std::vector<Term> terms;
        for (int i = 0; i <= order; ++i) {
            for (int k = i; k >= 0; k -= 2) {
                terms.push_back({i, k});
            }
        }
        const int num_terms = static_cast<int>(terms.size());
        // [(term * (order + 1) + p) * cols + c]
        std::vector<double> coefficient(
            static_cast<size_t>(num_terms) * (order + 1) * cols, 0.0);
        for (int c = 0; c < cols; ++c) {
            const double x = std::clamp(cos_sza(c), -1.0, 1.0);
            const double y = std::sqrt(1.0 - x * x);
            for (int i = 0; i < num_terms; ++i) {
                const auto [degree, k] = terms[i];
                for (int j = 0; j <= degree; ++j) {
                    const double value =
                        powers.binomial[degree][j] * std::pow(x, degree - j) *
                        std::pow(-y, j) * powers.t[degree][j][k];
                    for (int p = j; p >= 0; p -= 2) {
                        coefficient[(static_cast<size_t>(i) * (order + 1) + p) *
                                        cols +
                                    c] += value * powers.t[j][0][p];
                    }
                }
            }
        }

        const int channels = m_num_stokes == 3 ? 2 : 1;
        const int width = channels * cols * L;
        const int num_p = order + 1;
        std::vector<RowMatrix> sources(num_p);
        for (int i = 0; i <= order; ++i) {
            sources[i] =
                forcing_sources(m_ssa, m_legendre, m_b1, shift.transmission[i]);
        }
        std::vector<RowMatrix> phase(L); // [k](c, l - k)
        for (int k = 0; k < L; ++k) {
            phase[k] = forcing_coefficients(k, cos_sza);
        }
        radiance.resize(L);
        for (int m = 0; m < L; ++m) {
            radiance[m].setZero(m_rays.num_nodes(), num_components(m) * cols);
        }

        // cos(p phi) times mode k adds factor[s] of its Stokes components s
        // to mode m = k + p and |k - p| (once if they coincide)
        struct Coupling {
            int mode;
            double factor[3];
        };
        // [(k * num_p + p) * 2 + 0, 1], mode -1: none
        std::vector<Coupling> couplings(static_cast<size_t>(L) * num_p * 2,
                                        Coupling{-1, {0.0, 0.0, 0.0}});
        for (int k = 0; k < L; ++k) {
            for (int p = 0; p < num_p; ++p) {
                const int modes[2] = {k + p, std::abs(k - p)};
                for (int i = 0; i < (modes[0] == modes[1] ? 1 : 2); ++i) {
                    const int m = modes[i];
                    if (m >= L) {
                        continue;
                    }
                    Coupling& coupling = couplings[(k * num_p + p) * 2 + i];
                    coupling.mode = m;
                    for (int s = 0;
                         s < std::min(num_components(m), num_components(k));
                         ++s) {
                        coupling.factor[s] =
                            product_coefficient(k, p, m, s == 2);
                    }
                }
            }
        }
        const int max_components = m_num_stokes;
        std::vector<double> modes(static_cast<size_t>(L) * 3);
        // modes += value[s] cos(p phi) of mode k
        auto couple = [&](int k, int p, const double* value) {
            for (int i = 0; i < 2; ++i) {
                const Coupling& coupling = couplings[(k * num_p + p) * 2 + i];
                if (coupling.mode < 0) {
                    continue;
                }
                double* to = modes.data() + 3 * coupling.mode;
                for (int s = 0; s < max_components; ++s) {
                    to[s] += coupling.factor[s] * value[s];
                }
            }
        };
        // radiance += modes at one node and column
        auto store_modes = [&](int slot, int c) {
            for (int m = 0; m < L; ++m) {
                for (int s = 0; s < num_components(m); ++s) {
                    radiance[m](slot, s * cols + c) += modes[3 * m + s];
                }
            }
        };

        // integral[p][g * L + l]: at one node, the forcing integrals (as
        // isotropic_sweep(), channel and column g) of the part of the
        // emitters' transmission on cos(p phi)
        std::vector<double> integral(static_cast<size_t>(num_p) * width);
        std::vector<double> weight(L);
        auto add_node = [&](int slot) {
            for (int c = 0; c < cols; ++c) {
                std::fill(modes.begin(), modes.end(), 0.0);
                for (int k = 0; k < L; ++k) {
                    const int lm = L - k;
                    const int components = num_components(k);
                    const double* coefficients = phase[k].row(c).data();
                    double value[kMaxOrder + 1][3] = {};
                    // the sun scatters into P_l(-mu0) (a1_l, b1_l, 0)
                    auto project_on = [&](const RowMatrix& function, int g,
                                          int s, double sign) {
                        const double* f = function.row(slot).data();
                        for (int l = 0; l < lm; ++l) {
                            weight[l] = sign * f[l] * coefficients[l];
                        }
                        for (int p = 0; p < num_p; ++p) {
                            const double* w = integral.data() +
                                              static_cast<size_t>(p) * width +
                                              g * L + k;
                            value[p][s] =
                                Eigen::Map<const Eigen::VectorXd>(weight.data(),
                                                                  lm)
                                    .dot(Eigen::Map<const Eigen::VectorXd>(w,
                                                                           lm));
                        }
                    };
                    project_on(m_node_pbar[k], c, 0, 1.0);
                    if (components > 1) {
                        project_on(m_node_r[k], cols + c, 1, 1.0);
                    }
                    if (components > 2) {
                        project_on(m_node_t[k], cols + c, 2, -1.0);
                    }
                    for (int p = 0; p < num_p; ++p) {
                        couple(k, p, value[p]);
                    }
                }
                store_modes(slot, c);
            }
        };

        // state[term]: the real and imaginary part of the sum over the
        // emitters so far of their contribution times exp(i k d)
        using Array = Eigen::Map<Eigen::ArrayXd>;
        using ConstArray = Eigen::Map<const Eigen::ArrayXd>;
        std::vector<double> state(static_cast<size_t>(num_terms) * 2 * width);
        Eigen::ArrayXd previous_re(width);
        const int harmonics = m_shift_order + 1;
        int previous = -1;
        for (int s = 0; s < m_rays.num_segments(); ++s) {
            const int j0 = m_rays.seg_layer()[s];
            if (m_rays.seg_from()[s] != previous) {
                std::fill(state.begin(), state.end(), 0.0);
            }
            previous = m_rays.seg_to()[s];
            const ShiftWeights* weights =
                m_shift_weights.data() + static_cast<size_t>(s) * harmonics;
            std::fill(integral.begin(), integral.end(), 0.0);
            for (int i = 0; i < num_terms; ++i) {
                const auto [degree, k] = terms[i];
                const ShiftWeights& w = weights[k];
                const ConstArray lo(sources[degree].row(j0).data(), width);
                const ConstArray hi(sources[degree].row(j0 + 1).data(), width);
                Array re(state.data() + static_cast<size_t>(i) * 2 * width,
                         width);
                Array im(re.data() + width, width);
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
                    const double* from = p % 2 == 0 ? re.data() : im.data();
                    double* to =
                        integral.data() + static_cast<size_t>(p) * width;
                    const double* cp =
                        coefficient.data() +
                        (static_cast<size_t>(i) * num_p + p) * cols;
                    for (int g = 0; g < channels * cols; ++g) {
                        Array(to + g * L, L) +=
                            cp[g % cols] * ConstArray(from + g * L, L);
                    }
                }
            }
            add_node(m_node_slot[previous]);
        }

        // The direct beam reflected at the surface point of each upward ray,
        // a function of that point's own solar zenith angle and azimuth
        // phi_a: with h_a its horizontal along the ray,
        //   sun . h_a = X sin(d) + Y cos(d) cos(phi) = sin(SZA_a) cos(phi_a).
        // Projected onto the modes at the node by the trapezoidal rule in
        // phi (even, periodic); without azimuthal dependence it is a
        // polynomial of degree order in cos(phi).
        if (m_surface_modes == 0) {
            return;
        }
        const int intervals =
            m_surface_modes == 1 ? order + 1 : 2 * std::max(L, order + 1);
        const int num_targets =
            m_surface_modes == 1 ? std::min(L, order + 1) : L;
        Eigen::MatrixXd project_phi(num_targets, intervals + 1);
        for (int q = 0; q <= intervals; ++q) {
            for (int m = 0; m < num_targets; ++m) {
                project_phi(m, q) = (m == 0 ? 1.0 : 2.0) / intervals *
                                    (q == 0 || q == intervals ? 0.5 : 1.0) *
                                    std::cos(m * kPi * q / intervals);
            }
        }
        Eigen::VectorXd reflected(intervals + 1);
        for (int slot = 0; slot < m_rays.num_nodes(); ++slot) {
            const int core = m_slot_ground_core[slot];
            if (core < 0) {
                continue;
            }
            const double cos_d = std::cos(m_ground_dalpha(slot));
            const double sin_d = std::sin(m_ground_dalpha(slot));
            for (int c = 0; c < cols; ++c) {
                const double x = std::clamp(cos_sza(c), -1.0, 1.0);
                const double sine = std::sqrt(1.0 - x * x);
                for (int q = 0; q <= intervals; ++q) {
                    const double phi = kPi * q / intervals;
                    const double y = sine * std::cos(phi);
                    const double x_a = x * cos_d - y * sin_d;
                    const double phi_a =
                        m_surface_modes == 1
                            ? 0.0
                            : std::atan2(sine * std::sin(phi),
                                         x * sin_d + y * cos_d);
                    double sum = 0.0;
                    for (int k = 0; k < m_surface_modes; ++k) {
                        double value = 0.0;
                        for (int i = order; i >= 0; --i) {
                            value = value * x_a +
                                    shift.ground[k](i * num_core + core, c);
                        }
                        sum += value * std::cos(k * phi_a);
                    }
                    reflected(q) = m_ground_response(slot) * sum;
                }
                for (int m = 0; m < num_targets; ++m) {
                    radiance[m](slot, c) += project_phi.row(m).dot(reflected);
                }
            }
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

        // target += weight times the columns s * cols + c of values
        using Values = Eigen::ArrayXXd; // [slot, c]
        auto add = [&](int m, int s, const Values& values) {
            if (m >= 0 && m < L && s < num_components(m)) {
                radiance[m].middleCols(s * cols, cols).array() += values;
            }
        };
        const Eigen::RowVectorXd cot_row = cot.transpose();
        const Eigen::RowVectorXd csc2_row = csc2.transpose();
        auto times = [](const Values& v, const Eigen::RowVectorXd& row,
                        double factor) -> Values {
            return v.rowwise() * (factor * row).array();
        };

        Eigen::MatrixXd rhs;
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
                apply_inverse(k, rhs, kDerivativeTolerance);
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
            RowMatrix moment[2];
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
                auto jet = [&](const RowMatrix& f, Values& f0, Values& f1,
                               Values* f2) {
                    f0.resize(f.rows(), cols);
                    f1.resize(f.rows(), cols);
                    if (f2 != nullptr) {
                        f2->resize(f.rows(), cols);
                    }
                    for (int c = 0; c < cols; ++c) {
                        const auto minus = f.col(s * 3 * cols + 3 * c).array();
                        const auto centre =
                            f.col(s * 3 * cols + 3 * c + 1).array();
                        const auto plus =
                            f.col(s * 3 * cols + 3 * c + 2).array();
                        f0.col(c) = centre;
                        f1.col(c) = (plus - minus) / (2.0 * h);
                        if (f2 != nullptr) {
                            f2->col(c) =
                                (plus - 2.0 * centre + minus) / (h * h);
                        }
                    }
                };
                Values f0, f1, f2;
                jet(moment[0], f0, f1, nullptr);
                const Values kcf = times(f0, cot_row, k);
                add(k + 1, s, (k == 0 ? 1.0 : 0.5) * (f1 - kcf));
                add(k - 1, s, 0.5 * (f1 + kcf));

                jet(moment[1], f0, f1, &f2);
                // the first application: value g and SZA derivative dg on
                // mode j = k +- 1, then the second from there
                auto second = [&](int j, const Values& g, const Values& dg) {
                    const Values jcg = times(g, cot_row, j);
                    add(j + 1, s, (j == 0 ? 0.5 : 0.25) * (dg - jcg));
                    if (j > 0) {
                        add(j - 1, s, 0.25 * (dg + jcg));
                    }
                };
                const Values a = times(f0, cot_row, k);
                const Values da =
                    times(f1, cot_row, k) - times(f0, csc2_row, k);
                const double up = k == 0 ? 1.0 : 0.5;
                second(k + 1, up * (f1 - a), up * (f2 - da));
                // mode 0 has no U: sin(0 phi) = 0
                if (k > 1 || (k == 1 && s < 2)) {
                    second(k - 1, 0.5 * (f1 + a), 0.5 * (f2 + da));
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
        for (int m = 0; m < m_num_legendre; ++m) {
            const int per_level = (m_num_legendre - m) * num_components(m);
            project(m, radiance[m], cols, rhs);
            const Eigen::MatrixXd u = apply_inverse(m, rhs);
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
