// Derivatives of the curved-column operator: the tangent (solve_tangent) and
// adjoint (solve_adjoint) of ColumnOperator::solve, as designed in
// docs/specs/2026-12-08-curved-column-polarisation-derivatives-design.md §5.
//
// Per mode m the solution u (moments and, for a mode with a surface, the I
// arriving at the surface along each core ray, g_m) satisfies
//
//     u = P_m(rad_m),   rad_m = S_m[sigma_m, b_m] + Phi_m F,
//
// where
//  - S_m is the ray sweep: the radiance at every node from the moment sources
//    sigma_m = ssa B_l u_l (orders below the source cap) integrated along the
//    rays, starting from b_m = direct + R_m g_m (I) at the surface node of
//    each core ray, R_m carrying the BRDF (docs/specs/
//    2026-12-09-curved-column-brdf-design.md);
//  - F = H Y are the path integrals of the first-order sources Y = ssa a1_l T
//    and ssa b1_l T, and Phi_m turns them into node radiance at the exact
//    scattering angle;
//  - P_m projects node radiance onto the moments and picks the I arriving at
//    the surface.
//
// The tangent of u along the optics is (I - K_m)^{-1} applied to the tangent
// of the right-hand side with u held fixed; the adjoint applies the
// transposed solve to the cotangent of u and pulls the result back through
// the same pieces.  The sweeps are matrix-free; the solves use the operator's
// solver (GMRES on K or its transpose, or the dense factorisation).
//
// solve_shifted() has the same equation with Phi_m F and the direct beam in
// b_m replaced by the node radiance of rotated_forcing() (column_shift.cpp),
// which has its own tangent and adjoint.

#include "column_operator.h"

#include "legendre.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace sasktran2::curved_column {
    namespace {
        double coefficient(const Eigen::MatrixXd& values, int l, int j) {
            return l < values.rows() ? values(l, j) : 0.0;
        }

        /** Row-major flattening of an [N, P] matrix into a column. */
        Eigen::VectorXd flatten(const Eigen::MatrixXd& values) {
            const RowMatrix row_major = values;
            return Eigen::Map<const Eigen::VectorXd>(row_major.data(),
                                                     row_major.size());
        }

        Eigen::MatrixXd unflatten(const Eigen::Ref<const Eigen::VectorXd>& v,
                                  int rows, int cols) {
            return Eigen::Map<const RowMatrix>(v.data(), rows, cols);
        }

        void require_shape(bool ok, const char* what) {
            if (!ok) {
                throw std::invalid_argument(
                    std::string("ColumnOperator derivatives require ") + what);
            }
        }
    } // namespace

    void apply_scattering(int m, int num_orders, int components,
                          const Eigen::VectorXd& ssa,
                          const ColumnOptics& coefficients,
                          const Eigen::MatrixXd& psi, Eigen::MatrixXd& out,
                          bool accumulate) {
        const int n = static_cast<int>(psi.rows());
        if (!accumulate) {
            out.setZero(n, num_orders * components);
        }
        for (int j = 0; j < n; ++j) {
            const double w = ssa(j);
            if (w == 0.0) {
                continue;
            }
            for (int li = 0; li < num_orders; ++li) {
                const int l = m + li;
                const int col = li * components;
                const double a1 = coefficient(coefficients.legendre, l, j);
                if (components == 1) {
                    out(j, col) += w * a1 * psi(j, col);
                    continue;
                }
                const double b1 = coefficient(coefficients.b1, l, j);
                const double a2 = coefficient(coefficients.a2, l, j);
                const double psi_i = psi(j, col);
                const double psi_q = psi(j, col + 1);
                out(j, col) += w * (a1 * psi_i + b1 * psi_q);
                out(j, col + 1) += w * (b1 * psi_i + a2 * psi_q);
                if (components == 3) {
                    out(j, col + 2) += w * coefficient(coefficients.a3, l, j) *
                                       psi(j, col + 2);
                }
            }
        }
    }

    void scattering_gradient(int m, int num_orders, int components,
                             const Eigen::VectorXd& ssa,
                             const ColumnOptics& coefficients,
                             const Eigen::MatrixXd& psi,
                             const Eigen::MatrixXd& out_bar,
                             ColumnOptics& gradient) {
        const int n = static_cast<int>(psi.rows());
        for (int j = 0; j < n; ++j) {
            const double w = ssa(j);
            for (int li = 0; li < num_orders; ++li) {
                const int l = m + li;
                const int col = li * components;
                const double a1 = coefficient(coefficients.legendre, l, j);
                const double bar_i = out_bar(j, col);
                const double psi_i = psi(j, col);
                if (components == 1) {
                    gradient.ssa(j) += bar_i * a1 * psi_i;
                    gradient.legendre(l, j) += w * bar_i * psi_i;
                    continue;
                }
                const double b1 = coefficient(coefficients.b1, l, j);
                const double a2 = coefficient(coefficients.a2, l, j);
                const double bar_q = out_bar(j, col + 1);
                const double psi_q = psi(j, col + 1);
                gradient.ssa(j) += bar_i * (a1 * psi_i + b1 * psi_q) +
                                   bar_q * (b1 * psi_i + a2 * psi_q);
                gradient.legendre(l, j) += w * bar_i * psi_i;
                gradient.b1(l, j) += w * (bar_i * psi_q + bar_q * psi_i);
                gradient.a2(l, j) += w * bar_q * psi_q;
                if (components == 3) {
                    const double a3 = coefficient(coefficients.a3, l, j);
                    const double bar_u = out_bar(j, col + 2);
                    const double psi_u = psi(j, col + 2);
                    gradient.ssa(j) += bar_u * a3 * psi_u;
                    gradient.a3(l, j) += w * bar_u * psi_u;
                }
            }
        }
    }

    namespace {
        /** Angular functions of the sweep at one propagation cosine:
         *  angular(s, li * S + s') maps the moment component s' of order
         *  m + li to the radiance component s,
         *  Pi_l = [[P, 0, 0], [0, R, -T], [0, -T, R]]. */
        class SweepAngles {
          public:
            SweepAngles(int m, int num_orders, int components,
                        const PbarRecurrence* scalar,
                        const GeneralisedRecurrence* vector)
                : m_m(m), m_num_orders(num_orders), m_components(components),
                  m_scalar(scalar), m_vector(vector),
                  m_angular(
                      RowMatrix::Zero(components, num_orders * components)),
                  m_p(num_orders), m_r(num_orders), m_t(num_orders) {}

            const RowMatrix& at(double mu) {
                const int end = m_m + m_num_orders;
                const int s = m_components;
                if (m_vector == nullptr) {
                    m_scalar->evaluate(end, m_m, mu, m_p.data());
                    for (int li = 0; li < m_num_orders; ++li) {
                        m_angular(0, li) = m_p[li];
                    }
                    return m_angular;
                }
                m_vector->evaluate(end, m_m, mu, m_p.data(), m_r.data(),
                                   m_t.data());
                for (int li = 0; li < m_num_orders; ++li) {
                    m_angular(0, li * s) = m_p[li];
                    if (s > 1) {
                        m_angular(1, li * s + 1) = m_r[li];
                    }
                    if (s > 2) {
                        m_angular(1, li * s + 2) = -m_t[li];
                        m_angular(2, li * s + 1) = -m_t[li];
                        m_angular(2, li * s + 2) = m_r[li];
                    }
                }
                return m_angular;
            }

          private:
            int m_m;
            int m_num_orders;
            int m_components;
            const PbarRecurrence* m_scalar;
            const GeneralisedRecurrence* m_vector;
            RowMatrix m_angular;
            std::vector<double> m_p;
            std::vector<double> m_r;
            std::vector<double> m_t;
        };
    } // namespace

    void ColumnOperator::sweep(const SweepTerms& terms,
                               const Eigen::MatrixXd& sigma,
                               const RowMatrix& boundary,
                               const Eigen::VectorXd* d_extinction,
                               const Eigen::MatrixXd* d_sigma,
                               const RowMatrix* d_boundary, RowMatrix* radiance,
                               RowMatrix* d_radiance) const {
        if (has_derivative_tables(terms)) {
            table_sweep(terms, sigma, boundary, d_extinction, d_sigma,
                        d_boundary, radiance, d_radiance);
            return;
        }
        const int components = terms.isotropic ? 1 : terms.components;
        const int num_columns = static_cast<int>(sigma.cols());
        const int width = components * num_columns;
        const int per_level =
            terms.isotropic ? 1 : terms.num_orders * terms.components;
        const bool has_source = per_level > 0;
        const bool has_boundary = boundary.size() > 0;
        const bool tangent = d_radiance != nullptr;
        const int num_nodes = m_rays.num_nodes();
        if (radiance != nullptr) {
            radiance->setZero(num_nodes, width);
        }
        if (tangent) {
            d_radiance->setZero(num_nodes, width);
        }
        SweepAngles angles(terms.m, terms.num_orders, terms.components,
                           m_recurrence.get(), m_generalised.get());
        RowMatrix e0(components, num_columns);
        RowMatrix e1(components, num_columns);
        RowMatrix de0(components, num_columns);
        RowMatrix de1(components, num_columns);
        Eigen::RowVectorXd path(width);
        Eigen::RowVectorXd d_path(width);
        std::vector<double> d_dtau;
        std::vector<double> d_c;
        auto flat = [width](RowMatrix& values) {
            return Eigen::Map<Eigen::RowVectorXd>(values.data(), width);
        };
        auto store = [&](int node) {
            const int slot = m_node_slot[node];
            if (radiance != nullptr) {
                radiance->row(slot) = path;
            }
            if (tangent) {
                d_radiance->row(slot) = d_path;
            }
        };

        const int num_rays = static_cast<int>(m_ray_start.size()) - 1;
        for (int ray = 0; ray < num_rays; ++ray) {
            const int first = m_ray_start[ray];
            const int last = m_ray_start[ray + 1];
            const int start_node = m_rays.seg_from()[first];
            path.setZero();
            d_path.setZero();
            const int start_core = m_ground_out_core[start_node];
            if (has_boundary && start_core >= 0) {
                path.head(num_columns) = boundary.row(start_core);
                if (d_boundary != nullptr) {
                    d_path.head(num_columns) = d_boundary->row(start_core);
                }
            }
            store(start_node);
            for (int s = first; s < last; ++s) {
                const int j0 = m_rays.seg_layer()[s];
                const int q0 = m_seg_ptr[s];
                const int q1 = m_seg_ptr[s + 1];
                const double trans = m_seg_trans[s];
                if (tangent) {
                    double d_trans = 0.0;
                    d_c.assign(q1 - q0, 0.0);
                    if (d_extinction != nullptr) {
                        const int a = m_layer_ext_first[j0];
                        const double dt = m_seg_dt[s];
                        d_dtau.resize(q1 - q0);
                        double total = 0.0;
                        for (int q = q0; q < q1; ++q) {
                            const int t = a + m_sub_ext[q];
                            const double e = m_sub_efrac[q];
                            d_dtau[q - q0] = ((1.0 - e) * (*d_extinction)(t) +
                                              e * (*d_extinction)(t + 1)) *
                                             dt;
                            total += d_dtau[q - q0];
                        }
                        d_trans = -trans * total;
                        double after = 0.0;
                        for (int q = q1 - 1; q >= q0; --q) {
                            d_c[q - q0] = -m_sub_c[q] * after +
                                          m_sub_dc[q] * d_dtau[q - q0];
                            after += d_dtau[q - q0];
                        }
                    }
                    d_path = trans * d_path + d_trans * path;
                }
                path *= trans;
                if (!has_source) {
                    store(m_rays.seg_to()[s]);
                    continue;
                }
                for (int q = q0; q < q1; ++q) {
                    if (terms.isotropic) {
                        e0 = sigma.row(j0);
                        e1 = sigma.row(j0 + 1);
                    } else {
                        const RowMatrix& angular = angles.at(m_sub_mu[q]);
                        e0.noalias() = angular * sigma.middleRows(
                                                     j0 * per_level, per_level);
                        e1.noalias() =
                            angular *
                            sigma.middleRows((j0 + 1) * per_level, per_level);
                    }
                    const double lo = m_sub_lo[q];
                    const double hi = m_sub_hi[q];
                    path += lo * flat(e0) + hi * flat(e1);
                    if (!tangent) {
                        continue;
                    }
                    const double f = m_sub_frac[q];
                    d_path +=
                        d_c[q - q0] * ((1.0 - f) * flat(e0) + f * flat(e1));
                    if (d_extinction != nullptr) {
                        // the source fraction's extinction dependence
                        const int a = m_layer_ext_first[j0];
                        const double* phi = m_sub_dfrac.data() +
                                            static_cast<size_t>(q) * m_ext_sets;
                        double d_f = 0.0;
                        for (int x = 0; x < m_layer_ext_count[j0]; ++x) {
                            d_f += phi[x] * (*d_extinction)(a + x);
                        }
                        d_path += m_sub_c[q] * d_f * (flat(e1) - flat(e0));
                    }
                    if (d_sigma != nullptr) {
                        if (terms.isotropic) {
                            de0 = d_sigma->row(j0);
                            de1 = d_sigma->row(j0 + 1);
                        } else {
                            const RowMatrix& angular = angles.at(m_sub_mu[q]);
                            de0.noalias() =
                                angular *
                                d_sigma->middleRows(j0 * per_level, per_level);
                            de1.noalias() =
                                angular * d_sigma->middleRows(
                                              (j0 + 1) * per_level, per_level);
                        }
                        d_path += lo * flat(de0) + hi * flat(de1);
                    }
                }
                store(m_rays.seg_to()[s]);
            }
        }
    }

    void ColumnOperator::sweep_adjoint(
        const SweepTerms& terms, const Eigen::MatrixXd& sigma,
        const RowMatrix& boundary, const RowMatrix& radiance_bar,
        Eigen::MatrixXd* sigma_bar, RowMatrix* boundary_bar,
        Eigen::VectorXd& extinction_bar, RowMatrix* radiance) const {
        const int components = terms.isotropic ? 1 : terms.components;
        const int num_columns = static_cast<int>(sigma.cols());
        const int width = components * num_columns;
        const int per_level =
            terms.isotropic ? 1 : terms.num_orders * terms.components;
        const bool has_source = per_level > 0;
        const bool has_boundary = boundary.size() > 0;
        if (radiance != nullptr) {
            radiance->setZero(m_rays.num_nodes(), width);
        }
        SweepAngles angles(terms.m, terms.num_orders, terms.components,
                           m_recurrence.get(), m_generalised.get());
        RowMatrix e0(components, num_columns);
        RowMatrix e1(components, num_columns);
        Eigen::RowVectorXd path(width);
        Eigen::RowVectorXd path_bar(width);
        RowMatrix values; // path at the nodes of the current ray
        std::vector<double> c_bar;
        auto flat = [width](RowMatrix& v) {
            return Eigen::Map<Eigen::RowVectorXd>(v.data(), width);
        };
        auto evaluate = [&](int q, int j0) -> const RowMatrix* {
            if (terms.isotropic) {
                e0 = sigma.row(j0);
                e1 = sigma.row(j0 + 1);
                return nullptr;
            }
            const RowMatrix& angular = angles.at(m_sub_mu[q]);
            e0.noalias() =
                angular * sigma.middleRows(j0 * per_level, per_level);
            e1.noalias() =
                angular * sigma.middleRows((j0 + 1) * per_level, per_level);
            return &angular;
        };

        const int num_rays = static_cast<int>(m_ray_start.size()) - 1;
        for (int ray = 0; ray < num_rays; ++ray) {
            const int first = m_ray_start[ray];
            const int last = m_ray_start[ray + 1];
            const int start_node = m_rays.seg_from()[first];
            // forward: the path at every node of the ray
            values.resize(last - first + 1, width);
            path.setZero();
            const int start_core = m_ground_out_core[start_node];
            if (has_boundary && start_core >= 0) {
                path.head(num_columns) = boundary.row(start_core);
            }
            values.row(0) = path;
            for (int s = first; s < last; ++s) {
                const int j0 = m_rays.seg_layer()[s];
                path *= m_seg_trans[s];
                if (has_source) {
                    for (int q = m_seg_ptr[s]; q < m_seg_ptr[s + 1]; ++q) {
                        evaluate(q, j0);
                        path += m_sub_lo[q] * flat(e0) + m_sub_hi[q] * flat(e1);
                    }
                }
                values.row(s - first + 1) = path;
            }
            if (radiance != nullptr) {
                radiance->row(m_node_slot[start_node]) = values.row(0);
                for (int s = first; s < last; ++s) {
                    radiance->row(m_node_slot[m_rays.seg_to()[s]]) =
                        values.row(s - first + 1);
                }
            }

            // reverse
            path_bar = radiance_bar.row(m_node_slot[m_rays.seg_to()[last - 1]]);
            for (int s = last - 1; s >= first; --s) {
                const int j0 = m_rays.seg_layer()[s];
                const int q0 = m_seg_ptr[s];
                const int q1 = m_seg_ptr[s + 1];
                const double trans = m_seg_trans[s];
                const double trans_bar = path_bar.dot(values.row(s - first));
                c_bar.assign(q1 - q0, 0.0);
                if (has_source) {
                    const Eigen::Map<const RowMatrix> bar(
                        path_bar.data(), components, num_columns);
                    for (int q = q0; q < q1; ++q) {
                        const RowMatrix* angular = evaluate(q, j0);
                        const double lower = path_bar.dot(flat(e0));
                        const double upper = path_bar.dot(flat(e1));
                        const double f = m_sub_frac[q];
                        c_bar[q - q0] = (1.0 - f) * lower + f * upper;
                        // the source fraction's extinction dependence
                        const int a = m_layer_ext_first[j0];
                        const double* phi = m_sub_dfrac.data() +
                                            static_cast<size_t>(q) * m_ext_sets;
                        const double f_bar = m_sub_c[q] * (upper - lower);
                        for (int x = 0; x < m_layer_ext_count[j0]; ++x) {
                            extinction_bar(a + x) += f_bar * phi[x];
                        }
                        if (sigma_bar == nullptr) {
                            continue;
                        }
                        if (terms.isotropic) {
                            sigma_bar->row(j0) += m_sub_lo[q] * path_bar;
                            sigma_bar->row(j0 + 1) += m_sub_hi[q] * path_bar;
                        } else {
                            sigma_bar->middleRows(j0 * per_level, per_level)
                                .noalias() +=
                                m_sub_lo[q] * angular->transpose() * bar;
                            sigma_bar
                                ->middleRows((j0 + 1) * per_level, per_level)
                                .noalias() +=
                                m_sub_hi[q] * angular->transpose() * bar;
                        }
                    }
                }
                // dtau_bar_q = dc_q c_bar_q - sum_{q' < q} c_q' c_bar_q'
                //              - trans trans_bar
                const double dt = m_seg_dt[s];
                const int a = m_layer_ext_first[j0];
                double before = 0.0;
                for (int q = q0; q < q1; ++q) {
                    const double dtau_bar = m_sub_dc[q] * c_bar[q - q0] -
                                            before - trans * trans_bar;
                    before += m_sub_c[q] * c_bar[q - q0];
                    const int t = a + m_sub_ext[q];
                    const double e = m_sub_efrac[q];
                    extinction_bar(t) += dtau_bar * (1.0 - e) * dt;
                    extinction_bar(t + 1) += dtau_bar * e * dt;
                }
                path_bar = trans * path_bar +
                           radiance_bar.row(m_node_slot[m_rays.seg_from()[s]]);
            }
            if (boundary_bar != nullptr && has_boundary && start_core >= 0) {
                boundary_bar->row(start_core) += path_bar.head(num_columns);
            }
        }
    }

    void ColumnOperator::solve_tangent(
        const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
        const Eigen::Ref<const Eigen::MatrixXd>& transmission,
        const std::vector<ColumnSolution>& solutions,
        const ColumnOptics& d_optics,
        const Eigen::Ref<const Eigen::MatrixXd>& d_transmission,
        std::vector<ColumnSolution>& d_solutions) const {
        tangent(cos_sza, Sunlight{&transmission, nullptr}, solutions, d_optics,
                Sunlight{&d_transmission, nullptr}, d_solutions);
    }

    void ColumnOperator::solve_shifted_tangent(
        const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
        const ForcingShift& shift, const std::vector<ColumnSolution>& solutions,
        const ColumnOptics& d_optics, const ForcingShift& d_shift,
        std::vector<ColumnSolution>& d_solutions) const {
        tangent(cos_sza, Sunlight{nullptr, &shift}, solutions, d_optics,
                Sunlight{nullptr, &d_shift}, d_solutions);
    }

    void ColumnOperator::tangent(
        const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
        const Sunlight& sunlight, const std::vector<ColumnSolution>& solutions,
        const ColumnOptics& d_optics, const Sunlight& d_sunlight,
        std::vector<ColumnSolution>& d_solutions) const {
        if (!m_built) {
            throw std::logic_error("the tangent of a ColumnOperator solve "
                                   "requires a successful build()");
        }
        const int n = m_rays.num_levels();
        const int num_legendre = m_num_legendre;
        const int num_columns = static_cast<int>(cos_sza.size());
        const bool shifted = sunlight.shift != nullptr;
        if (!shifted) {
            require_shape(sunlight.transmission->rows() == n &&
                              sunlight.transmission->cols() == num_columns &&
                              d_sunlight.transmission->rows() == n &&
                              d_sunlight.transmission->cols() == num_columns,
                          "transmission and its tangent num_levels x columns");
        }
        require_shape(static_cast<int>(solutions.size()) == num_columns,
                      "one solution per column");
        require_shape(d_optics.extinction.size() == num_extinction() &&
                          d_optics.ssa.size() == n,
                      "extinction tangent per extinction altitude and ssa "
                      "tangent per level");
        for (const Eigen::MatrixXd* greek :
             {&d_optics.legendre, &d_optics.a2, &d_optics.a3, &d_optics.b1}) {
            require_shape(greek->rows() == 0 || greek->cols() == n,
                          "moment tangents with one column per level");
        }
        for (const auto& solution : solutions) {
            require_shape(static_cast<int>(solution.psi.size()) == num_legendre,
                          "solutions from the current build");
        }

        ColumnOptics built;
        built.legendre = m_legendre;
        built.a2 = m_a2;
        built.a3 = m_a3;
        built.b1 = m_b1;

        for (int m = 0; m < m_surface_modes; ++m) {
            const int num_core = m_rays.num_core();
            require_shape(
                (static_cast<int>(d_optics.brdf.size()) <= m ||
                 (d_optics.brdf[m].rows() == num_core &&
                  d_optics.brdf[m].cols() == num_core)) &&
                    (static_cast<int>(d_optics.brdf_solar.size()) <= m ||
                     (d_optics.brdf_solar[m].rows() == num_core &&
                      (d_optics.brdf_solar[m].cols() == num_columns ||
                       d_optics.brdf_solar[m].cols() == 1))),
                "brdf tangents shaped as the build's brdf");
            for (const auto& solution : solutions) {
                require_shape(static_cast<int>(solution.ground.size()) ==
                                      m_surface_modes &&
                                  solution.ground[m].size() == num_core,
                              "solutions from the current build");
            }
        }

        Eigen::MatrixXd d_forcing;
        std::vector<RowMatrix> d_first; // node radiance, solve_shifted() only
        if (shifted) {
            rotated_forcing(cos_sza, *sunlight.shift, d_first, &d_optics,
                            d_sunlight.shift);
        } else {
            // F = H Y and its tangent H dY + dH Y
            const auto& transmission = *sunlight.transmission;
            const Eigen::MatrixXd sources =
                forcing_sources(m_ssa, m_legendre, m_b1, transmission);
            const Eigen::MatrixXd d_sources =
                forcing_sources(d_optics.ssa, m_legendre, m_b1, transmission) +
                forcing_sources(m_ssa, d_optics.legendre, d_optics.b1,
                                transmission) +
                forcing_sources(m_ssa, m_legendre, m_b1,
                                *d_sunlight.transmission);
            d_forcing = isotropic_sweep(d_sources);
            RowMatrix d_response_sources;
            SweepTerms isotropic;
            isotropic.isotropic = true;
            sweep(isotropic, sources, RowMatrix(), &d_optics.extinction,
                  nullptr, nullptr, nullptr, &d_response_sources);
            d_forcing += d_response_sources;
        }

        d_solutions.resize(num_columns);
        for (int k = 0; k < num_columns; ++k) {
            d_solutions[k].psi.resize(num_legendre);
            d_solutions[k].ground.resize(m_surface_modes);
        }

        RowMatrix d_radiance;
        Eigen::MatrixXd rhs;
        Eigen::VectorXd largest;
        Eigen::MatrixXd source;
        for (int m = 0; m < num_legendre; ++m) {
            const int lm = num_legendre - m;
            const int components = num_components(m);
            const int per_level = lm * components;
            const int core = n * per_level;
            const int num_orders = num_source_orders(m);

            // sigma = D u and dD u, D = ssa B_l below the cap
            Eigen::MatrixXd sigma(n * num_orders * components, num_columns);
            Eigen::MatrixXd d_sigma(sigma.rows(), num_columns);
            for (int k = 0; k < num_columns; ++k) {
                const Eigen::MatrixXd& psi = solutions[k].psi[m];
                require_shape(psi.rows() == n && psi.cols() == per_level,
                              "solutions from the current build");
                apply_scattering(m, num_orders, components, m_ssa, built, psi,
                                 source);
                sigma.col(k) = flatten(source);
                apply_scattering(m, num_orders, components, d_optics.ssa, built,
                                 psi, source);
                apply_scattering(m, num_orders, components, m_ssa, d_optics,
                                 psi, source, true);
                d_sigma.col(k) = flatten(source);
            }
            // the surface boundary R g + direct and its tangent dR g +
            // d direct (g held fixed); the direct beam of solve_shifted() is
            // in d_first
            const int surface = surface_rows(m);
            RowMatrix boundary;
            RowMatrix d_boundary;
            if (surface > 0) {
                const Eigen::MatrixXd ground = surface_matrix(solutions, m);
                boundary = m_reflection[m] * ground;
                d_boundary.setZero(surface, num_columns);
                if (static_cast<int>(d_optics.brdf.size()) > m) {
                    d_boundary += reflection_of(m, d_optics.brdf[m]) * ground;
                }
                if (!shifted) {
                    boundary += direct_boundary(
                        m, cos_sza, *sunlight.transmission, m_brdf_solar[m]);
                    d_boundary += direct_boundary(
                        m, cos_sza, *d_sunlight.transmission, m_brdf_solar[m]);
                    if (static_cast<int>(d_optics.brdf_solar.size()) > m) {
                        d_boundary +=
                            direct_boundary(m, cos_sza, *sunlight.transmission,
                                            d_optics.brdf_solar[m]);
                    }
                }
            }
            if (num_orders > 0 || surface > 0) {
                SweepTerms terms;
                terms.m = m;
                terms.num_orders = num_orders;
                terms.components = components;
                sweep(terms, sigma, boundary, &d_optics.extinction, &d_sigma,
                      surface > 0 ? &d_boundary : nullptr, nullptr,
                      &d_radiance);
            } else {
                d_radiance.setZero(m_rays.num_nodes(),
                                   components * num_columns);
            }
            if (shifted) {
                d_radiance += d_first[m];
            } else {
                add_forcing_radiance(m, forcing_coefficients(m, cos_sza),
                                     d_forcing, d_radiance);
            }
            project(m, d_radiance, num_columns, rhs);
            const Eigen::MatrixXd du = apply_inverse(m, rhs, &largest);
            for (int k = 0; k < num_columns; ++k) {
                d_solutions[k].psi[m] =
                    Eigen::Map<const RowMatrix>(du.col(k).data(), n, per_level);
                if (surface > 0) {
                    d_solutions[k].ground[m] = du.col(k).segment(core, surface);
                }
            }
        }
    }

    void ColumnOperator::solve_adjoint(
        const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
        const Eigen::Ref<const Eigen::MatrixXd>& transmission,
        const std::vector<ColumnSolution>& solutions,
        const std::vector<ColumnSolution>& cotangents, ColumnOptics& gradient,
        Eigen::MatrixXd& d_transmission) const {
        std::vector<ColumnOptics> gradients;
        std::vector<Eigen::MatrixXd> d_transmissions;
        solve_adjoint(cos_sza, transmission, solutions, {cotangents}, gradients,
                      d_transmissions);
        gradient = std::move(gradients[0]);
        d_transmission = std::move(d_transmissions[0]);
    }

    void ColumnOperator::prepare_adjoint(
        const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
        const Eigen::Ref<const Eigen::MatrixXd>& transmission,
        const std::vector<ColumnSolution>& solutions, AdjointWork& work) const {
        prepare(cos_sza, &transmission, solutions, work);
    }

    void ColumnOperator::prepare_shifted_adjoint(
        const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
        const std::vector<ColumnSolution>& solutions, AdjointWork& work) const {
        prepare(cos_sza, nullptr, solutions, work);
    }

    void ColumnOperator::prepare(
        const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
        const Eigen::Ref<const Eigen::MatrixXd>* transmission,
        const std::vector<ColumnSolution>& solutions, AdjointWork& work) const {
        if (!m_built) {
            throw std::logic_error("the adjoint of a ColumnOperator solve "
                                   "requires a successful build()");
        }
        const int n = m_rays.num_levels();
        const int num_legendre = m_num_legendre;
        const int num_columns = static_cast<int>(cos_sza.size());
        require_shape(transmission == nullptr ||
                          (transmission->rows() == n &&
                           transmission->cols() == num_columns),
                      "transmission num_levels x columns");
        require_shape(static_cast<int>(solutions.size()) == num_columns,
                      "one solution per column");
        for (const auto& solution : solutions) {
            require_shape(
                static_cast<int>(solution.psi.size()) == num_legendre &&
                    static_cast<int>(solution.ground.size()) == m_surface_modes,
                "solutions from the current build");
        }
        ColumnOptics built;
        built.legendre = m_legendre;
        built.a2 = m_a2;
        built.a3 = m_a3;
        built.b1 = m_b1;

        work.build = m_build_count;
        work.shifted = transmission == nullptr;
        work.boundary.assign(m_surface_modes, {});
        work.sources.resize(0, 0);
        work.forcing.resize(0, 0);
        if (transmission != nullptr) {
            work.sources =
                forcing_sources(m_ssa, m_legendre, m_b1, *transmission);
            work.forcing = isotropic_sweep(work.sources);
        }
        work.sources_rows = work.sources;
        work.forcing_rows = work.forcing;
        work.sigma.assign(num_legendre, {});
        work.forward.assign(num_legendre, {});
        work.along.assign(num_legendre, {});
        Eigen::MatrixXd source;
        for (int m = 0; m < num_legendre; ++m) {
            const int components = num_components(m);
            const int per_level = (num_legendre - m) * components;
            const int num_orders = num_source_orders(m);
            Eigen::MatrixXd& sigma = work.sigma[m];
            sigma.resize(static_cast<Eigen::Index>(n) * num_orders * components,
                         num_columns);
            for (int k = 0; k < num_columns; ++k) {
                const Eigen::MatrixXd& psi = solutions[k].psi[m];
                require_shape(psi.rows() == n && psi.cols() == per_level,
                              "solutions from the current build");
                apply_scattering(m, num_orders, components, m_ssa, built, psi,
                                 source);
                sigma.col(k) = flatten(source);
            }
            const int surface = surface_rows(m);
            if (surface > 0) {
                // the surface boundary R g + reflected direct beam
                work.boundary[m] =
                    m_reflection[m] * surface_matrix(solutions, m);
                if (transmission != nullptr) {
                    work.boundary[m] += direct_boundary(
                        m, cos_sza, *transmission, m_brdf_solar[m]);
                }
            }
            if (num_orders == 0 && surface == 0) {
                continue;
            }
            SweepTerms terms;
            terms.m = m;
            terms.num_orders = num_orders;
            terms.components = components;
            if (has_derivative_tables(terms)) {
                table_forward(terms, sigma,
                              surface > 0 ? work.boundary[m] : RowMatrix(),
                              work.forward[m], work.along[m]);
            }
        }
    }

    void ColumnOperator::solve_adjoint(
        const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
        const Eigen::Ref<const Eigen::MatrixXd>& transmission,
        const std::vector<ColumnSolution>& solutions,
        const std::vector<std::vector<ColumnSolution>>& cotangents,
        std::vector<ColumnOptics>& gradients,
        std::vector<Eigen::MatrixXd>& d_transmission,
        const AdjointWork* work) const {
        adjoint(cos_sza, Sunlight{&transmission, nullptr}, solutions,
                cotangents, gradients, &d_transmission, nullptr, work);
    }

    void ColumnOperator::solve_shifted_adjoint(
        const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
        const ForcingShift& shift, const std::vector<ColumnSolution>& solutions,
        const std::vector<std::vector<ColumnSolution>>& cotangents,
        std::vector<ColumnOptics>& gradients,
        std::vector<ForcingShift>& shift_gradients,
        const AdjointWork* work) const {
        adjoint(cos_sza, Sunlight{nullptr, &shift}, solutions, cotangents,
                gradients, nullptr, &shift_gradients, work);
    }

    void ColumnOperator::adjoint(
        const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
        const Sunlight& sunlight, const std::vector<ColumnSolution>& solutions,
        const std::vector<std::vector<ColumnSolution>>& cotangents,
        std::vector<ColumnOptics>& gradients,
        std::vector<Eigen::MatrixXd>* d_transmission,
        std::vector<ForcingShift>* shift_gradients,
        const AdjointWork* prepared) const {
        if (!m_built) {
            throw std::logic_error("the adjoint of a ColumnOperator solve "
                                   "requires a successful build()");
        }
        const int n = m_rays.num_levels();
        const int num_legendre = m_num_legendre;
        const int num_columns = static_cast<int>(cos_sza.size());
        const int groups = static_cast<int>(cotangents.size());
        const bool vector = m_num_stokes == 3;
        const bool shifted = sunlight.shift != nullptr;
        const int order =
            shifted ? check_shift(*sunlight.shift, num_columns) : 0;
        require_shape(shifted || (sunlight.transmission->rows() == n &&
                                  sunlight.transmission->cols() == num_columns),
                      "transmission num_levels x columns");
        require_shape(static_cast<int>(solutions.size()) == num_columns,
                      "one solution per column");
        for (const auto& set : cotangents) {
            require_shape(static_cast<int>(set.size()) == num_columns,
                          "one cotangent per column");
            for (int k = 0; k < num_columns; ++k) {
                require_shape(
                    static_cast<int>(solutions[k].psi.size()) == num_legendre &&
                        static_cast<int>(set[k].psi.size()) == num_legendre,
                    "solutions and cotangents from the current build");
            }
        }
        AdjointWork local;
        const AdjointWork* work = prepared;
        if (work == nullptr) {
            prepare(cos_sza, sunlight.transmission, solutions, local);
            work = &local;
        } else if (work->build != m_build_count || work->shifted != shifted) {
            throw std::logic_error("the adjoint of a ColumnOperator solve: the "
                                   "AdjointWork is from another build() or "
                                   "another kind of solve");
        }

        ColumnOptics built;
        built.legendre = m_legendre;
        built.a2 = m_a2;
        built.a3 = m_a3;
        built.b1 = m_b1;

        gradients.resize(groups);
        if (shifted) {
            ForcingShift zero;
            zero.transmission.assign(order + 1,
                                     Eigen::MatrixXd::Zero(n, num_columns));
            zero.ground.assign(
                m_surface_modes,
                Eigen::MatrixXd::Zero((order + 1) * m_rays.num_core(),
                                      num_columns));
            shift_gradients->assign(groups, zero);
        } else {
            d_transmission->assign(groups,
                                   Eigen::MatrixXd::Zero(n, num_columns));
        }
        for (int g = 0; g < groups; ++g) {
            ColumnOptics& gradient = gradients[g];
            gradient.extinction.setZero(num_extinction());
            gradient.ssa.setZero(n);
            gradient.legendre.setZero(num_legendre, n);
            if (vector) {
                gradient.a2.setZero(num_legendre, n);
                gradient.a3.setZero(num_legendre, n);
                gradient.b1.setZero(num_legendre, n);
            } else {
                gradient.a2.resize(0, 0);
                gradient.a3.resize(0, 0);
                gradient.b1.resize(0, 0);
            }
            gradient.brdf.assign(
                m_surface_modes,
                Eigen::MatrixXd::Zero(m_rays.num_core(), m_rays.num_core()));
            gradient.brdf_solar.assign(
                m_surface_modes,
                Eigen::MatrixXd::Zero(m_rays.num_core(), num_columns));
        }
        // the adjoint carries one wide column c per nonzero cotangent: column
        // column[c] of set group[c] (a line of sight reaches only the columns
        // it interpolates between)
        std::vector<int> column;
        std::vector<int> group;
        for (int g = 0; g < groups; ++g) {
            for (int k = 0; k < num_columns; ++k) {
                const ColumnSolution& bar = cotangents[g][k];
                require_shape(static_cast<int>(bar.ground.size()) ==
                                  m_surface_modes,
                              "cotangents shaped as the solutions");
                bool nonzero = false;
                for (int m = 0; m < m_surface_modes && !nonzero; ++m) {
                    require_shape(bar.ground[m].size() == m_rays.num_core(),
                                  "cotangents shaped as the solutions");
                    nonzero = (bar.ground[m].array() != 0.0).any();
                }
                for (int m = 0; m < num_legendre && !nonzero; ++m) {
                    nonzero = (bar.psi[m].array() != 0.0).any();
                }
                if (nonzero) {
                    column.push_back(k);
                    group.push_back(g);
                }
            }
        }
        const int wide = static_cast<int>(column.size());
        if (wide == 0) {
            return;
        }

        // cotangent of the forcing, the columns of forcing_sources() for
        // `wide` columns (work->forcing is empty for solve_shifted(), whose
        // forcing needs the node radiance of every mode)
        RowMatrix forcing_bar = RowMatrix::Zero(
            work->forcing.rows(), work->forcing.cols() / num_columns * wide);
        std::vector<RowMatrix> first_bar(shifted ? num_legendre : 0);

        RowMatrix radiance_bar;
        for (int m = 0; m < num_legendre; ++m) {
            const int lm = num_legendre - m;
            const int components = num_components(m);
            const int per_level = lm * components;
            const int core = n * per_level;
            const int num_orders = num_source_orders(m);
            const Eigen::MatrixXd column_coefficients =
                forcing_coefficients(m, cos_sza);
            Eigen::MatrixXd coefficients(wide, column_coefficients.cols());
            const int surface = surface_rows(m);
            Eigen::MatrixXd u_bar(core + surface, wide);
            for (int c = 0; c < wide; ++c) {
                const ColumnSolution& bar = cotangents[group[c]][column[c]];
                const Eigen::MatrixXd& psi_bar = bar.psi[m];
                require_shape(psi_bar.rows() == n &&
                                  psi_bar.cols() == per_level,
                              "cotangents shaped as the solutions");
                coefficients.row(c) = column_coefficients.row(column[c]);
                u_bar.col(c).head(core) = flatten(psi_bar);
                if (surface > 0) {
                    u_bar.col(c).segment(core, surface) = bar.ground[m];
                }
            }
            const Eigen::MatrixXd lambda = apply_inverse_transpose(m, u_bar);
            project_transpose(m, lambda, wide, radiance_bar);

            const Eigen::MatrixXd& sigma = work->sigma[m];
            if (num_orders > 0 || surface > 0) {
                SweepTerms terms;
                terms.m = m;
                terms.num_orders = num_orders;
                terms.components = components;
                RowMatrix sigma_bar = RowMatrix::Zero(sigma.rows(), wide);
                RowMatrix boundary_bar;
                if (surface > 0) {
                    boundary_bar.setZero(m_rays.num_core(), wide);
                }
                Eigen::MatrixXd extinction_bar =
                    Eigen::MatrixXd::Zero(num_extinction(), groups);
                if (has_derivative_tables(terms)) {
                    table_adjoint_rows(terms, column, group, work->forward[m],
                                       work->along[m], radiance_bar, &sigma_bar,
                                       surface > 0 ? &boundary_bar : nullptr,
                                       extinction_bar);
                } else {
                    // one set at a time through the sub-step sweep
                    const RowMatrix boundary =
                        surface > 0 ? work->boundary[m] : RowMatrix();
                    RowMatrix set_bar(radiance_bar.rows(),
                                      components * num_columns);
                    for (int g = 0; g < groups; ++g) {
                        set_bar.setZero();
                        bool any = false;
                        for (int c = 0; c < wide; ++c) {
                            if (group[c] != g) {
                                continue;
                            }
                            any = true;
                            for (int s = 0; s < components; ++s) {
                                set_bar.col(s * num_columns + column[c]) =
                                    radiance_bar.col(s * wide + c);
                            }
                        }
                        if (!any) {
                            continue;
                        }
                        Eigen::MatrixXd set_sigma_bar =
                            Eigen::MatrixXd::Zero(sigma.rows(), num_columns);
                        RowMatrix set_boundary_bar;
                        if (surface > 0) {
                            set_boundary_bar.setZero(m_rays.num_core(),
                                                     num_columns);
                        }
                        Eigen::VectorXd set_extinction_bar =
                            Eigen::VectorXd::Zero(num_extinction());
                        sweep_adjoint(terms, sigma, boundary, set_bar,
                                      &set_sigma_bar,
                                      surface > 0 ? &set_boundary_bar : nullptr,
                                      set_extinction_bar, nullptr);
                        for (int c = 0; c < wide; ++c) {
                            if (group[c] != g) {
                                continue;
                            }
                            sigma_bar.col(c) = set_sigma_bar.col(column[c]);
                            if (surface > 0) {
                                boundary_bar.col(c) =
                                    set_boundary_bar.col(column[c]);
                            }
                        }
                        extinction_bar.col(g) = set_extinction_bar;
                    }
                }
                for (int g = 0; g < groups; ++g) {
                    gradients[g].extinction += extinction_bar.col(g);
                }
                for (int c = 0; c < wide; ++c) {
                    const int g = group[c];
                    const int k = column[c];
                    const Eigen::VectorXd values = sigma_bar.col(c);
                    scattering_gradient(
                        m, num_orders, components, m_ssa, built,
                        solutions[k].psi[m],
                        unflatten(values, n, num_orders * components),
                        gradients[g]);
                }
                if (surface > 0) {
                    // boundary = R(brdf) g + (-1)^m brdf_solar mu0 T(0), the
                    // direct beam only without the shift
                    const double sign = (m % 2 == 0) ? 1.0 : -1.0;
                    const Eigen::MatrixXd ground = surface_matrix(solutions, m);
                    std::vector<Eigen::MatrixXd> outer(
                        groups, Eigen::MatrixXd::Zero(m_rays.num_core(),
                                                      m_rays.num_core()));
                    for (int c = 0; c < wide; ++c) {
                        const int g = group[c];
                        const int k = column[c];
                        outer[g].noalias() +=
                            boundary_bar.col(c) * ground.col(k).transpose();
                        if (shifted) {
                            continue;
                        }
                        const double mu0 = std::max(cos_sza(k), 0.0);
                        gradients[g].brdf_solar[m].col(k) +=
                            (sign * mu0 * (*sunlight.transmission)(0, k)) *
                            boundary_bar.col(c);
                        const int solar_column =
                            m_brdf_solar[m].cols() == 1 ? 0 : k;
                        (*d_transmission)[g](0, k) +=
                            sign * mu0 *
                            m_brdf_solar[m]
                                .col(solar_column)
                                .dot(boundary_bar.col(c));
                    }
                    for (int g = 0; g < groups; ++g) {
                        gradients[g].brdf[m] += reflection_of(m, outer[g]);
                    }
                }
            }
            if (shifted) {
                first_bar[m].swap(radiance_bar);
            } else {
                forcing_radiance_transpose(m, coefficients, radiance_bar,
                                           forcing_bar);
            }
        }
        if (shifted) {
            rotated_forcing_adjoint(cos_sza, *sunlight.shift, column, group,
                                    first_bar, gradients, *shift_gradients);
            return;
        }

        // F = H Y
        const RowMatrix sources_bar = isotropic_sweep_transpose(forcing_bar);
        {
            Eigen::MatrixXd extinction_bar =
                Eigen::MatrixXd::Zero(num_extinction(), groups);
            SweepTerms isotropic;
            isotropic.isotropic = true;
            const RowMatrix& forcing_bar_rows = forcing_bar;
            if (has_derivative_tables(isotropic)) {
                isotropic_extinction_adjoint(*work, column, group,
                                             forcing_bar_rows, extinction_bar);
            } else {
                const int width = static_cast<int>(work->forcing.cols());
                const int channels = width / (num_columns * num_legendre);
                RowMatrix set_bar(forcing_bar_rows.rows(), width);
                for (int g = 0; g < groups; ++g) {
                    set_bar.setZero();
                    for (int c = 0; c < wide; ++c) {
                        if (group[c] != g) {
                            continue;
                        }
                        for (int b = 0; b < channels; ++b) {
                            set_bar.middleCols((b * num_columns + column[c]) *
                                                   num_legendre,
                                               num_legendre) =
                                forcing_bar_rows.middleCols((b * wide + c) *
                                                                num_legendre,
                                                            num_legendre);
                        }
                    }
                    Eigen::VectorXd set_extinction_bar =
                        Eigen::VectorXd::Zero(num_extinction());
                    sweep_adjoint(isotropic, work->sources, RowMatrix(),
                                  set_bar, nullptr, nullptr, set_extinction_bar,
                                  nullptr);
                    extinction_bar.col(g) = set_extinction_bar;
                }
            }
            for (int g = 0; g < groups; ++g) {
                gradients[g].extinction += extinction_bar.col(g);
            }
        }
        std::vector<Eigen::MatrixXd*> transmission_bar(groups);
        for (int g = 0; g < groups; ++g) {
            transmission_bar[g] = &(*d_transmission)[g];
        }
        forcing_sources_transpose(sources_bar, *sunlight.transmission, column,
                                  group, gradients, transmission_bar);
    }

    void ColumnOperator::forcing_sources_transpose(
        const RowMatrix& sources_bar,
        const Eigen::Ref<const Eigen::MatrixXd>& transmission,
        const std::vector<int>& column, const std::vector<int>& group,
        std::vector<ColumnOptics>& gradients,
        const std::vector<Eigen::MatrixXd*>& transmission_bar) const {
        // Y = ssa coefficient_l T_k, coefficient a1 then (vector) b1
        const int num_legendre = m_num_legendre;
        const int wide = static_cast<int>(column.size());
        const int channels = m_num_stokes == 3 ? 2 : 1;
        for (int c = 0; c < wide; ++c) {
            const int g = group[c];
            const int k = column[c];
            ColumnOptics& gradient = gradients[g];
            for (int b = 0; b < channels; ++b) {
                const Eigen::MatrixXd& values = b == 0 ? m_legendre : m_b1;
                Eigen::MatrixXd& values_bar =
                    b == 0 ? gradient.legendre : gradient.b1;
                for (int l = 0; l < num_legendre; ++l) {
                    const auto y_bar =
                        sources_bar.col((b * wide + c) * num_legendre + l);
                    const auto coefficient = values.row(l).transpose();
                    gradient.ssa.array() += y_bar.array() *
                                            coefficient.array() *
                                            transmission.col(k).array();
                    values_bar.row(l).transpose().array() +=
                        y_bar.array() * m_ssa.array() *
                        transmission.col(k).array();
                    transmission_bar[g]->col(k).array() +=
                        y_bar.array() * m_ssa.array() * coefficient.array();
                }
            }
        }
    }
} // namespace sasktran2::curved_column
