// Gate D1 (operator): the tangent of ColumnOperator::solve against central
// finite differences, and the adjoint identity <J t, c> = <t, J^T c>, for
// both solvers, with and without the derivative tables (set_derivatives()),
// with the extinction at the levels and on its own altitudes
// (set_extinction_altitudes()); the same for solve_shifted(); the two sweeps
// against each other; and the iterative solve against the dense one.

#include "../../curved_column/column_operator.h"
#include "../../curved_column/ray_set.h"

#include <sasktran2/test_helper.h>

#include <algorithm>
#include <cmath>
#include <random>
#include <string>
#include <vector>

using sasktran2::curved_column::ColumnOperator;
using sasktran2::curved_column::ColumnOptics;
using sasktran2::curved_column::ColumnSolution;
using sasktran2::curved_column::RaySet;

namespace {
    Eigen::VectorXd altitudes() {
        Eigen::VectorXd z(5);
        z << 0.0, 10e3, 20e3, 30e3, 40e3;
        return z;
    }

    /** Extinction altitudes: none (the levels), every 2.5 km (four
     *  intervals per layer), and every 3 km from -1 km (not on the levels,
     *  past both ends). */
    enum class Grid { levels, fine, offset };

    Eigen::VectorXd extinction_altitudes(Grid grid) {
        switch (grid) {
        case Grid::fine:
            return Eigen::VectorXd::LinSpaced(17, 0.0, 40e3);
        case Grid::offset:
            return Eigen::VectorXd::LinSpaced(15, -1e3, 41e3);
        default:
            return Eigen::VectorXd();
        }
    }

    /** Four stored orders; order 3 of a1 and (vector) a2 at order 1 are
     *  zero somewhere, so their components are pruned but differentiable.
     *  With extinction altitudes, an extinction that is not linear between
     *  the levels. */
    ColumnOptics optics(int num_stokes, Grid grid = Grid::levels) {
        ColumnOptics o;
        o.extinction.resize(5);
        o.extinction << 4e-5, 2e-5, 9e-6, 3e-6, 1e-6;
        if (grid != Grid::levels) {
            const Eigen::VectorXd z = extinction_altitudes(grid);
            o.extinction.resize(z.size());
            for (Eigen::Index i = 0; i < z.size(); ++i) {
                o.extinction(i) =
                    4e-5 * std::exp(-z(i) / 8e3) +
                    6e-6 * std::exp(-0.5 * std::pow((z(i) - 21e3) / 3e3, 2));
            }
        }
        o.ssa.resize(5);
        o.ssa << 0.90, 0.92, 0.85, 0.96, 0.98;
        o.legendre.setZero(4, 5);
        o.legendre.row(0).setConstant(1.0);
        o.legendre.row(1) << 0.3, 0.4, 0.2, 0.5, 0.1;
        o.legendre.row(2) << 0.5, 0.6, 0.4, 0.7, 0.5;
        o.legendre.row(3) << 0.2, 0.0, 0.1, 0.3, 0.0;
        if (num_stokes == 3) {
            o.a2.setZero(4, 5);
            o.a3.setZero(4, 5);
            o.b1.setZero(4, 5);
            o.a2.row(1) << 0.0, 0.1, 0.0, 0.2, 0.0;
            o.a2.row(2) << 2.0, 1.5, 1.8, 2.1, 1.2;
            o.a3.row(2) << 0.3, 0.2, 0.4, 0.1, 0.3;
            o.a3.row(3) << 0.1, 0.0, 0.2, 0.0, 0.1;
            o.b1.row(2) << 0.9, 0.7, 0.8, 0.6, 1.0;
            o.b1.row(3) << -0.2, 0.1, 0.0, 0.3, 0.1;
        }
        // a surface with three azimuthal modes (mode 3 has none), not
        // reciprocal and depending on both cosines, for 4 core rays and the
        // 2 columns of setup()
        o.brdf.resize(3);
        o.brdf_solar.resize(3);
        for (int m = 0; m < 3; ++m) {
            const double scale = 0.08 / (1.0 + m);
            o.brdf[m].resize(4, 4);
            for (int out = 0; out < 4; ++out) {
                for (int in = 0; in < 4; ++in) {
                    o.brdf[m](out, in) =
                        scale * (1.0 + 0.3 * out + 0.1 * in + 0.05 * out * in);
                }
            }
            o.brdf_solar[m].resize(4, 2);
            for (int out = 0; out < 4; ++out) {
                for (int k = 0; k < 2; ++k) {
                    o.brdf_solar[m](out, k) =
                        scale * (1.2 - 0.2 * out + 0.4 * k);
                }
            }
        }
        return o;
    }

    struct Setup {
        Eigen::VectorXd cos_sza;
        Eigen::MatrixXd transmission;
    };

    Setup setup() {
        Setup s;
        s.cos_sza.resize(2);
        s.cos_sza << 0.6, 0.25;
        s.transmission.resize(5, 2);
        s.transmission.col(0) << 0.74, 0.92, 0.98, 0.995, 1.0;
        s.transmission.col(1) << 0.45, 0.78, 0.93, 0.985, 1.0;
        return s;
    }

    using Solver = ColumnOperator::Solver;

    std::vector<ColumnSolution> solve(const RaySet& rays, const ColumnOptics& o,
                                      const Setup& s, int num_stokes, int cap,
                                      Solver solver,
                                      ColumnOperator* keep = nullptr,
                                      Grid grid = Grid::levels) {
        ColumnOperator local(rays, num_stokes);
        ColumnOperator& op = keep != nullptr ? *keep : local;
        if (grid != Grid::levels) {
            op.set_extinction_altitudes(extinction_altitudes(grid));
        }
        op.set_solver(solver);
        // tight enough that the adjoint identity holds to 1e-12
        op.set_tolerance(1e-14);
        op.set_max_source_legendre(cap);
        op.set_min_legendre(static_cast<int>(o.legendre.rows()));
        op.build(o);
        std::vector<ColumnSolution> solutions;
        op.solve(s.cos_sza, s.transmission, solutions);
        return solutions;
    }

    double inner(const std::vector<ColumnSolution>& a,
                 const std::vector<ColumnSolution>& b) {
        double total = 0.0;
        for (size_t k = 0; k < a.size(); ++k) {
            for (size_t m = 0; m < a[k].psi.size(); ++m) {
                total += a[k].psi[m].cwiseProduct(b[k].psi[m]).sum();
            }
            for (size_t m = 0; m < a[k].ground.size(); ++m) {
                total += a[k].ground[m].dot(b[k].ground[m]);
            }
        }
        return total;
    }

    /** Sum of the magnitudes of inner()'s terms: what its rounding goes by
     *  when they cancel. */
    double inner_size(const std::vector<ColumnSolution>& a,
                      const std::vector<ColumnSolution>& b) {
        double total = 0.0;
        for (size_t k = 0; k < a.size(); ++k) {
            for (size_t m = 0; m < a[k].psi.size(); ++m) {
                total += a[k].psi[m].cwiseProduct(b[k].psi[m]).cwiseAbs().sum();
            }
            for (size_t m = 0; m < a[k].ground.size(); ++m) {
                total += a[k].ground[m]
                             .cwiseProduct(b[k].ground[m])
                             .cwiseAbs()
                             .sum();
            }
        }
        return total;
    }

    std::vector<ColumnSolution>
    random_like(const std::vector<ColumnSolution>& a, std::mt19937& rng) {
        std::uniform_real_distribution<double> u(-1.0, 1.0);
        std::vector<ColumnSolution> c = a;
        for (auto& solution : c) {
            for (auto& psi : solution.psi) {
                for (Eigen::Index i = 0; i < psi.size(); ++i) {
                    psi.data()[i] = u(rng);
                }
            }
            for (auto& ground : solution.ground) {
                for (Eigen::Index i = 0; i < ground.size(); ++i) {
                    ground(i) = u(rng);
                }
            }
        }
        return c;
    }

    enum class Part { extinction, ssa, moments, surface, transmission, all };

    /** A tangent of one kind, scaled to each quantity's size. */
    ColumnOptics direction(const ColumnOptics& o, Part part, std::mt19937& rng,
                           Eigen::MatrixXd& d_transmission, const Setup& s) {
        std::uniform_real_distribution<double> u(-1.0, 1.0);
        ColumnOptics d;
        d.extinction.setZero(o.extinction.size());
        d.ssa.setZero(5);
        d_transmission.setZero(5, s.cos_sza.size());
        const bool all = part == Part::all;
        if (all || part == Part::extinction) {
            for (Eigen::Index j = 0; j < o.extinction.size(); ++j) {
                d.extinction(j) = u(rng) * o.extinction(j);
            }
        }
        if (all || part == Part::ssa) {
            for (int j = 0; j < 5; ++j) {
                d.ssa(j) = 0.05 * u(rng);
            }
        }
        if (all || part == Part::moments) {
            for (Eigen::MatrixXd* greek : {&d.legendre, &d.a2, &d.a3, &d.b1}) {
                const Eigen::MatrixXd& base = greek == &d.legendre ? o.legendre
                                              : greek == &d.a2     ? o.a2
                                              : greek == &d.a3     ? o.a3
                                                                   : o.b1;
                greek->setZero(base.rows(), base.cols());
                for (Eigen::Index i = 0; i < greek->size(); ++i) {
                    greek->data()[i] = 0.1 * u(rng);
                }
            }
        }
        if (all || part == Part::surface) {
            d.brdf = o.brdf;
            d.brdf_solar = o.brdf_solar;
            for (auto* list : {&d.brdf, &d.brdf_solar}) {
                for (auto& values : *list) {
                    for (Eigen::Index i = 0; i < values.size(); ++i) {
                        values.data()[i] = 0.05 * u(rng);
                    }
                }
            }
        }
        if (all || part == Part::transmission) {
            for (Eigen::Index i = 0; i < d_transmission.size(); ++i) {
                d_transmission.data()[i] = 0.05 * u(rng);
            }
        }
        return d;
    }

    ColumnOptics axpy(const ColumnOptics& o, double h, const ColumnOptics& d) {
        ColumnOptics r = o;
        r.extinction += h * d.extinction;
        r.ssa += h * d.ssa;
        for (size_t m = 0; m < d.brdf.size(); ++m) {
            r.brdf[m] += h * d.brdf[m];
        }
        for (size_t m = 0; m < d.brdf_solar.size(); ++m) {
            r.brdf_solar[m] += h * d.brdf_solar[m];
        }
        if (d.legendre.size() > 0) {
            r.legendre += h * d.legendre;
        }
        if (d.a2.size() > 0) {
            r.a2 += h * d.a2;
            r.a3 += h * d.a3;
            r.b1 += h * d.b1;
        }
        return r;
    }

    double optics_inner(const ColumnOptics& gradient, const ColumnOptics& d) {
        double total =
            gradient.extinction.dot(d.extinction) + gradient.ssa.dot(d.ssa);
        for (size_t m = 0; m < std::min(gradient.brdf.size(), d.brdf.size());
             ++m) {
            total += gradient.brdf[m].cwiseProduct(d.brdf[m]).sum();
        }
        for (size_t m = 0;
             m < std::min(gradient.brdf_solar.size(), d.brdf_solar.size());
             ++m) {
            total += gradient.brdf_solar[m].cwiseProduct(d.brdf_solar[m]).sum();
        }
        for (auto [g, t] :
             {std::pair{&gradient.legendre, &d.legendre},
              std::pair{&gradient.a2, &d.a2}, std::pair{&gradient.a3, &d.a3},
              std::pair{&gradient.b1, &d.b1}}) {
            const Eigen::Index rows = std::min(g->rows(), t->rows());
            if (rows > 0) {
                total += g->topRows(rows).cwiseProduct(t->topRows(rows)).sum();
            }
        }
        return total;
    }

    /** tangent is (up - down) / (2 h), to 1e-6 of each mode of solutions. */
    void require_differences(const std::vector<ColumnSolution>& solutions,
                             const std::vector<ColumnSolution>& tangent,
                             const std::vector<ColumnSolution>& up,
                             const std::vector<ColumnSolution>& down,
                             double h) {
        for (size_t k = 0; k < solutions.size(); ++k) {
            for (size_t m = 0; m < solutions[k].psi.size(); ++m) {
                const Eigen::MatrixXd fd =
                    (up[k].psi[m] - down[k].psi[m]) / (2.0 * h);
                const double scale =
                    std::max(solutions[k].psi[m].cwiseAbs().maxCoeff(), 1e-30);
                const double error =
                    (tangent[k].psi[m] - fd).cwiseAbs().maxCoeff();
                INFO("column " << k << " mode " << m << " error " << error
                               << " scale " << scale << " fd max "
                               << fd.cwiseAbs().maxCoeff());
                REQUIRE(error <= 1e-6 * scale);
            }
            REQUIRE(tangent[k].ground.size() == solutions[k].ground.size());
            for (size_t m = 0; m < solutions[k].ground.size(); ++m) {
                const Eigen::VectorXd fd =
                    (up[k].ground[m] - down[k].ground[m]) / (2.0 * h);
                const double scale = std::max(
                    solutions[k].ground[m].cwiseAbs().maxCoeff(), 1e-30);
                const double error =
                    (tangent[k].ground[m] - fd).cwiseAbs().maxCoeff();
                INFO("ground mode " << m << " error " << error << " scale "
                                    << scale);
                REQUIRE(error <= 1e-6 * scale);
            }
        }
    }

    void check(int num_stokes, int cap, Part part, Solver solver, bool tables,
               Grid grid = Grid::levels) {
        const RaySet rays(6372000.0, altitudes(), 4);
        const ColumnOptics base = optics(num_stokes, grid);
        const Setup s = setup();
        std::mt19937 rng(17 + static_cast<int>(part) + 10 * num_stokes + cap);
        ColumnOperator op(rays, num_stokes);
        op.set_derivatives(tables);
        const auto solutions =
            solve(rays, base, s, num_stokes, cap, solver, &op, grid);
        Eigen::MatrixXd d_transmission;
        const ColumnOptics d = direction(base, part, rng, d_transmission, s);
        std::vector<ColumnSolution> tangent;
        op.solve_tangent(s.cos_sza, s.transmission, solutions, d,
                         d_transmission, tangent);

        // central differences
        const double h = 1e-5;
        Setup plus = s;
        Setup minus = s;
        plus.transmission += h * d_transmission;
        minus.transmission -= h * d_transmission;
        const auto up = solve(rays, axpy(base, h, d), plus, num_stokes, cap,
                              solver, nullptr, grid);
        const auto down = solve(rays, axpy(base, -h, d), minus, num_stokes, cap,
                                solver, nullptr, grid);
        INFO("stokes " << num_stokes << " cap " << cap << " part "
                       << static_cast<int>(part) << " tables " << tables
                       << " grid " << static_cast<int>(grid));
        require_differences(solutions, tangent, up, down, h);

        // adjoint identity
        const auto cotangent = random_like(solutions, rng);
        ColumnOptics gradient;
        Eigen::MatrixXd transmission_gradient;
        op.solve_adjoint(s.cos_sza, s.transmission, solutions, cotangent,
                         gradient, transmission_gradient);
        const double forward = inner(tangent, cotangent);
        const double reverse =
            optics_inner(gradient, d) +
            transmission_gradient.cwiseProduct(d_transmission).sum();
        INFO("forward " << forward << " reverse " << reverse);
        REQUIRE(std::abs(forward - reverse) <=
                1e-12 * std::max(std::abs(forward), 1e-300) + 1e-300);
    }

    using ForcingShift = ColumnOperator::ForcingShift;

    /** A forcing polynomial of the given degree for setup()'s columns and the
     *  surface of o, or (scale > 0) a random tangent of that size. */
    ForcingShift forcing_shift(int order, const ColumnOptics& o,
                               double scale = 0.0,
                               std::mt19937* rng = nullptr) {
        std::uniform_real_distribution<double> u(-1.0, 1.0);
        ForcingShift shift;
        shift.transmission.resize(order + 1);
        for (int i = 0; i <= order; ++i) {
            shift.transmission[i].resize(5, 2);
            for (int j = 0; j < 5; ++j) {
                for (int k = 0; k < 2; ++k) {
                    shift.transmission[i](j, k) =
                        scale > 0.0 ? scale * u(*rng)
                                    : (0.3 + 0.1 * j + 0.05 * k) / (1.0 + i);
                }
            }
        }
        shift.ground.resize(o.brdf.size());
        for (size_t m = 0; m < o.brdf.size(); ++m) {
            shift.ground[m].resize((order + 1) * 4, 2);
            for (int row = 0; row < (order + 1) * 4; ++row) {
                for (int k = 0; k < 2; ++k) {
                    shift.ground[m](row, k) =
                        scale > 0.0 ? scale * u(*rng)
                                    : (m % 2 == 0 ? 0.02 : -0.02) *
                                          (1.0 + 0.1 * (row % 4) + 0.2 * k) /
                                          (1.0 + m + row / 4);
                }
            }
        }
        return shift;
    }

    ForcingShift axpy(const ForcingShift& shift, double h,
                      const ForcingShift& d) {
        ForcingShift r = shift;
        for (size_t i = 0; i < r.transmission.size(); ++i) {
            r.transmission[i] += h * d.transmission[i];
        }
        for (size_t m = 0; m < r.ground.size(); ++m) {
            r.ground[m] += h * d.ground[m];
        }
        return r;
    }

    double shift_inner(const ForcingShift& a, const ForcingShift& b) {
        double total = 0.0;
        for (size_t i = 0; i < a.transmission.size(); ++i) {
            total += a.transmission[i].cwiseProduct(b.transmission[i]).sum();
        }
        for (size_t m = 0; m < a.ground.size(); ++m) {
            total += a.ground[m].cwiseProduct(b.ground[m]).sum();
        }
        return total;
    }

    /** o without azimuthal dependence of its surface, or without surface. */
    ColumnOptics keep_surface_modes(ColumnOptics o, int modes) {
        o.brdf.resize(modes);
        o.brdf_solar.resize(modes);
        return o;
    }

    void prepare_shifted(ColumnOperator& op, const ColumnOptics& o, int cap,
                         int order, bool tables, Solver solver, Grid grid) {
        if (grid != Grid::levels) {
            op.set_extinction_altitudes(extinction_altitudes(grid));
        }
        op.set_solver(solver);
        op.set_tolerance(1e-14);
        op.set_max_source_legendre(cap);
        op.set_min_legendre(static_cast<int>(o.legendre.rows()));
        op.set_derivatives(tables);
        op.set_forcing_shift_order(order);
        op.build(o);
    }

    /** check() for solve_shifted(); Part::transmission is the shift. */
    void check_shifted(int num_stokes, int cap, int order, int surface_modes,
                       Part part, Solver solver, bool tables, Grid grid) {
        const RaySet rays(6372000.0, altitudes(), 4);
        const ColumnOptics base =
            keep_surface_modes(optics(num_stokes, grid), surface_modes);
        const Setup s = setup();
        std::mt19937 rng(31 + static_cast<int>(part) + 10 * num_stokes + cap);
        Eigen::MatrixXd unused;
        const ColumnOptics d = keep_surface_modes(
            direction(base, part, rng, unused, s),
            part == Part::all || part == Part::surface ? surface_modes : 0);
        const ForcingShift shift = forcing_shift(order, base);
        ForcingShift d_shift = forcing_shift(order, base, 0.05, &rng);
        if (part != Part::all && part != Part::transmission) {
            d_shift = axpy(d_shift, -1.0, d_shift);
        }

        ColumnOperator op(rays, num_stokes);
        prepare_shifted(op, base, cap, order, tables, solver, grid);
        std::vector<ColumnSolution> solutions;
        op.solve_shifted(s.cos_sza, shift, solutions);
        std::vector<ColumnSolution> tangent;
        op.solve_shifted_tangent(s.cos_sza, shift, solutions, d, d_shift,
                                 tangent);

        const double h = 1e-5;
        std::vector<ColumnSolution> moved[2];
        for (int i = 0; i < 2; ++i) {
            const double step = i == 0 ? h : -h;
            ColumnOperator other(rays, num_stokes);
            prepare_shifted(other, axpy(base, step, d), cap, order, false,
                            solver, grid);
            other.solve_shifted(s.cos_sza, axpy(shift, step, d_shift),
                                moved[i]);
        }
        INFO("stokes " << num_stokes << " cap " << cap << " order " << order
                       << " surface modes " << surface_modes << " part "
                       << static_cast<int>(part) << " tables " << tables
                       << " grid " << static_cast<int>(grid));
        require_differences(solutions, tangent, moved[0], moved[1], h);

        // adjoint identity, for two sets of which the second misses a column,
        // with and without prepared work
        std::vector<std::vector<ColumnSolution>> sets = {
            random_like(solutions, rng), random_like(solutions, rng)};
        for (auto& psi : sets[1][0].psi) {
            psi.setZero();
        }
        for (auto& ground : sets[1][0].ground) {
            ground.setZero();
        }
        ColumnOperator::AdjointWork work;
        op.prepare_shifted_adjoint(s.cos_sza, solutions, work);
        for (const ColumnOperator::AdjointWork* prepared :
             {static_cast<const ColumnOperator::AdjointWork*>(nullptr),
              static_cast<const ColumnOperator::AdjointWork*>(&work)}) {
            std::vector<ColumnOptics> gradients;
            std::vector<ForcingShift> shift_gradients;
            op.solve_shifted_adjoint(s.cos_sza, shift, solutions, sets,
                                     gradients, shift_gradients, prepared);
            REQUIRE(gradients.size() == 2);
            REQUIRE(shift_gradients.size() == 2);
            for (int g = 0; g < 2; ++g) {
                const double forward = inner(tangent, sets[g]);
                const double reverse = optics_inner(gradients[g], d) +
                                       shift_inner(shift_gradients[g], d_shift);
                INFO("set " << g << " forward " << forward << " reverse "
                            << reverse);
                REQUIRE(std::abs(forward - reverse) <=
                        1e-13 * inner_size(tangent, sets[g]) + 1e-300);
            }
        }
    }
} // namespace

TEST_CASE("curved column shifted tangent matches finite differences",
          "[curved_column]") {
    for (int num_stokes : {1, 3}) {
        for (Part part : {Part::extinction, Part::ssa, Part::moments,
                          Part::surface, Part::transmission, Part::all}) {
            for (Solver solver : {Solver::iterative, Solver::dense}) {
                for (bool tables : {false, true}) {
                    check_shifted(num_stokes, 1000, 4, 3, part, solver, tables,
                                  Grid::levels);
                }
            }
        }
        // the other degrees, surfaces, extinction altitudes and a source cap
        for (int order : {1, 2, 3}) {
            for (int surface_modes : {0, 1, 3}) {
                for (Grid grid : {Grid::levels, Grid::fine, Grid::offset}) {
                    check_shifted(num_stokes, order == 2 ? 2 : 1000, order,
                                  surface_modes, Part::all, Solver::iterative,
                                  true, grid);
                }
            }
        }
    }
}

TEST_CASE("curved column shifted derivatives check their input",
          "[curved_column]") {
    const RaySet rays(6372000.0, altitudes(), 4);
    const ColumnOptics base = optics(1);
    const Setup s = setup();
    ColumnOperator op(rays, 1);
    prepare_shifted(op, base, 1000, 3, true, Solver::iterative, Grid::levels);
    const ForcingShift shift = forcing_shift(3, base);
    std::vector<ColumnSolution> solutions;
    op.solve_shifted(s.cos_sza, shift, solutions);
    std::mt19937 rng(3);
    Eigen::MatrixXd d_transmission;
    const ColumnOptics d = direction(base, Part::all, rng, d_transmission, s);
    std::vector<ColumnSolution> tangent;
    REQUIRE_THROWS_AS(op.solve_shifted_tangent(s.cos_sza, shift, solutions, d,
                                               forcing_shift(2, base), tangent),
                      std::invalid_argument);
    // the work of the other kind of solve
    ColumnOperator::AdjointWork work;
    op.prepare_adjoint(s.cos_sza, s.transmission, solutions, work);
    std::vector<ColumnOptics> gradients;
    std::vector<ForcingShift> shift_gradients;
    REQUIRE_THROWS_AS(op.solve_shifted_adjoint(s.cos_sza, shift, solutions,
                                               {solutions}, gradients,
                                               shift_gradients, &work),
                      std::logic_error);
}

TEST_CASE("curved column operator tangent matches finite differences",
          "[curved_column]") {
    for (int num_stokes : {1, 3}) {
        for (int cap : {1000, 2}) {
            for (Part part : {Part::extinction, Part::ssa, Part::moments,
                              Part::surface, Part::transmission, Part::all}) {
                for (Solver solver : {Solver::iterative, Solver::dense}) {
                    for (bool tables : {false, true}) {
                        check(num_stokes, cap, part, solver, tables);
                    }
                }
            }
        }
    }
}

TEST_CASE("curved column tangent matches finite differences with its own "
          "extinction altitudes",
          "[curved_column]") {
    for (Grid grid : {Grid::fine, Grid::offset}) {
        for (int num_stokes : {1, 3}) {
            for (Part part : {Part::extinction, Part::all}) {
                for (Solver solver : {Solver::iterative, Solver::dense}) {
                    for (bool tables : {false, true}) {
                        check(num_stokes, 1000, part, solver, tables, grid);
                    }
                }
            }
        }
    }
}

TEST_CASE("curved column extinction altitudes reduce to the levels",
          "[curved_column]") {
    // The levels themselves give the default operator exactly, and finer
    // altitudes with the extinction interpolated linearly from the levels
    // give the same transport to rounding.
    const RaySet rays(6372000.0, altitudes(), 4);
    const Setup s = setup();
    for (int num_stokes : {1, 3}) {
        const ColumnOptics base = optics(num_stokes);
        const auto reference =
            solve(rays, base, s, num_stokes, 1000, Solver::iterative);
        ColumnOperator same(rays, num_stokes);
        same.set_extinction_altitudes(altitudes());
        const auto exact =
            solve(rays, base, s, num_stokes, 1000, Solver::iterative, &same);
        ColumnOptics fine = base;
        const Eigen::VectorXd z = extinction_altitudes(Grid::fine);
        fine.extinction.resize(z.size());
        for (Eigen::Index i = 0; i < z.size(); ++i) {
            const int j = std::min(static_cast<int>(z(i) / 10e3), 3);
            const double f = (z(i) - 10e3 * j) / 10e3;
            fine.extinction(i) =
                (1.0 - f) * base.extinction(j) + f * base.extinction(j + 1);
        }
        const auto interpolated = solve(rays, fine, s, num_stokes, 1000,
                                        Solver::iterative, nullptr, Grid::fine);
        for (size_t k = 0; k < reference.size(); ++k) {
            for (size_t m = 0; m < reference[k].psi.size(); ++m) {
                const Eigen::MatrixXd& psi = reference[k].psi[m];
                const double scale = std::max(psi.cwiseAbs().maxCoeff(), 1e-30);
                INFO("stokes " << num_stokes << " column " << k << " mode "
                               << m);
                REQUIRE((exact[k].psi[m] - psi).cwiseAbs().maxCoeff() == 0.0);
                REQUIRE((interpolated[k].psi[m] - psi).cwiseAbs().maxCoeff() <=
                        1e-11 * scale);
            }
        }
    }
}

TEST_CASE("curved column extinction altitudes are checked", "[curved_column]") {
    const RaySet rays(6372000.0, altitudes(), 4);
    ColumnOperator op(rays, 1);
    REQUIRE(op.num_extinction() == 5);
    Eigen::VectorXd z(3);
    z << 0.0, 20e3, 20e3;
    REQUIRE_THROWS_AS(op.set_extinction_altitudes(z), std::invalid_argument);
    z << 1e3, 20e3, 40e3; // starts above the surface
    REQUIRE_THROWS_AS(op.set_extinction_altitudes(z), std::invalid_argument);
    z << 0.0, 20e3, 39e3; // ends below the top level
    REQUIRE_THROWS_AS(op.set_extinction_altitudes(z), std::invalid_argument);
    REQUIRE(op.num_extinction() == 5);
    z << 0.0, 20e3, 40e3;
    op.set_extinction_altitudes(z);
    REQUIRE(op.num_extinction() == 3);
    // the optics must then have three extinctions
    REQUIRE_THROWS_AS(op.build(optics(1)), std::invalid_argument);
}

TEST_CASE("curved column derivative tables match the sub-step sweeps",
          "[curved_column]") {
    const RaySet rays(6372000.0, altitudes(), 4);
    const Setup s = setup();
    for (Grid grid : {Grid::levels, Grid::offset}) {
        for (int num_stokes : {1, 3}) {
            for (int cap : {1000, 2}) {
                const ColumnOptics base = optics(num_stokes, grid);
                std::mt19937 rng(5 + num_stokes + cap);
                Eigen::MatrixXd d_transmission;
                const ColumnOptics d =
                    direction(base, Part::all, rng, d_transmission, s);
                std::vector<ColumnSolution> tangent[2];
                ColumnOptics gradient[2];
                Eigen::MatrixXd transmission_gradient[2];
                std::vector<ColumnSolution> cotangent;
                for (int tables = 0; tables < 2; ++tables) {
                    ColumnOperator op(rays, num_stokes);
                    op.set_derivatives(tables == 1);
                    const auto solutions = solve(rays, base, s, num_stokes, cap,
                                                 Solver::iterative, &op, grid);
                    if (tables == 0) {
                        cotangent = random_like(solutions, rng);
                    }
                    op.solve_tangent(s.cos_sza, s.transmission, solutions, d,
                                     d_transmission, tangent[tables]);
                    op.solve_adjoint(s.cos_sza, s.transmission, solutions,
                                     cotangent, gradient[tables],
                                     transmission_gradient[tables]);
                }
                auto close = [](const Eigen::MatrixXd& a,
                                const Eigen::MatrixXd& b) {
                    const double scale =
                        std::max(b.cwiseAbs().maxCoeff(), 1e-300);
                    return (a - b).cwiseAbs().maxCoeff() <= 1e-12 * scale;
                };
                INFO("stokes " << num_stokes << " cap " << cap << " grid "
                               << static_cast<int>(grid));
                for (size_t k = 0; k < tangent[0].size(); ++k) {
                    for (size_t m = 0; m < tangent[0][k].psi.size(); ++m) {
                        REQUIRE(
                            close(tangent[1][k].psi[m], tangent[0][k].psi[m]));
                    }
                }
                REQUIRE(close(gradient[1].extinction, gradient[0].extinction));
                REQUIRE(close(gradient[1].ssa, gradient[0].ssa));
                REQUIRE(close(gradient[1].legendre, gradient[0].legendre));
                REQUIRE(
                    close(transmission_gradient[1], transmission_gradient[0]));
                for (size_t m = 0; m < gradient[0].brdf.size(); ++m) {
                    REQUIRE(close(gradient[1].brdf[m], gradient[0].brdf[m]));
                    REQUIRE(close(gradient[1].brdf_solar[m],
                                  gradient[0].brdf_solar[m]));
                }
                if (num_stokes == 3) {
                    REQUIRE(close(gradient[1].a2, gradient[0].a2));
                    REQUIRE(close(gradient[1].a3, gradient[0].a3));
                    REQUIRE(close(gradient[1].b1, gradient[0].b1));
                }
            }
        }
    }
}

TEST_CASE("curved column multi-set adjoint matches one set at a time",
          "[curved_column]") {
    const RaySet rays(6372000.0, altitudes(), 4);
    const Setup s = setup();
    for (int num_stokes : {1, 3}) {
        for (bool tables : {false, true}) {
            // with the tables, the extinction on its own altitudes
            const Grid grid = tables ? Grid::offset : Grid::levels;
            const ColumnOptics base = optics(num_stokes, grid);
            std::mt19937 rng(23 + num_stokes);
            ColumnOperator op(rays, num_stokes);
            op.set_derivatives(tables);
            const auto solutions = solve(rays, base, s, num_stokes, 1000,
                                         Solver::iterative, &op, grid);
            // set 1 and set 2 each miss one column, as a line of sight does
            std::vector<std::vector<ColumnSolution>> sets;
            for (int g = 0; g < 3; ++g) {
                sets.push_back(random_like(solutions, rng));
            }
            for (int g = 1; g < 3; ++g) {
                ColumnSolution& zero = sets[g][g - 1];
                for (auto& psi : zero.psi) {
                    psi.setZero();
                }
                for (auto& ground : zero.ground) {
                    ground.setZero();
                }
            }
            ColumnOperator::AdjointWork work;
            op.prepare_adjoint(s.cos_sza, s.transmission, solutions, work);
            std::vector<ColumnOptics> gradients;
            std::vector<Eigen::MatrixXd> transmission_gradients;
            op.solve_adjoint(s.cos_sza, s.transmission, solutions, sets,
                             gradients, transmission_gradients, &work);
            REQUIRE(gradients.size() == 3);
            auto close = [](const Eigen::MatrixXd& a,
                            const Eigen::MatrixXd& b) {
                const double scale = std::max(b.cwiseAbs().maxCoeff(), 1e-300);
                return (a - b).cwiseAbs().maxCoeff() <= 1e-12 * scale;
            };
            for (int g = 0; g < 3; ++g) {
                ColumnOptics gradient;
                Eigen::MatrixXd transmission_gradient;
                op.solve_adjoint(s.cos_sza, s.transmission, solutions, sets[g],
                                 gradient, transmission_gradient);
                INFO("stokes " << num_stokes << " tables " << tables << " set "
                               << g);
                REQUIRE(close(gradients[g].extinction, gradient.extinction));
                REQUIRE(close(gradients[g].ssa, gradient.ssa));
                REQUIRE(close(gradients[g].legendre, gradient.legendre));
                REQUIRE(
                    close(transmission_gradients[g], transmission_gradient));
                for (size_t m = 0; m < gradient.brdf.size(); ++m) {
                    REQUIRE(close(gradients[g].brdf[m], gradient.brdf[m]));
                    REQUIRE(close(gradients[g].brdf_solar[m],
                                  gradient.brdf_solar[m]));
                }
                if (num_stokes == 3) {
                    REQUIRE(close(gradients[g].a2, gradient.a2));
                    REQUIRE(close(gradients[g].a3, gradient.a3));
                    REQUIRE(close(gradients[g].b1, gradient.b1));
                }
            }
        }
    }
}

TEST_CASE("curved column operator tangent is zero along a zero direction",
          "[curved_column]") {
    const RaySet rays(6372000.0, altitudes(), 4);
    const ColumnOptics base = optics(3);
    const Setup s = setup();
    ColumnOperator op(rays, 3);
    const auto solutions =
        solve(rays, base, s, 3, 1000, Solver::iterative, &op);
    ColumnOptics d;
    d.extinction.setZero(5);
    d.ssa.setZero(5);
    std::vector<ColumnSolution> tangent;
    op.solve_tangent(s.cos_sza, s.transmission, solutions, d,
                     Eigen::MatrixXd::Zero(5, 2), tangent);
    for (const auto& column : tangent) {
        for (const auto& psi : column.psi) {
            REQUIRE(psi.isZero(0.0));
        }
        for (const auto& ground : column.ground) {
            REQUIRE(ground.isZero(0.0));
        }
    }
}

TEST_CASE("curved column iterative solve matches the dense solve",
          "[curved_column]") {
    const RaySet rays(6372000.0, altitudes(), 4);
    const Setup s = setup();
    for (int num_stokes : {1, 3}) {
        for (int cap : {1000, 3, 2}) {
            // thin, and thick enough that every order scatters many times
            for (double scale : {1.0, 300.0}) {
                ColumnOptics o = optics(num_stokes);
                o.extinction *= scale;
                std::vector<ColumnSolution> result[2];
                for (int which = 0; which < 2; ++which) {
                    ColumnOperator op(rays, num_stokes);
                    op.set_solver(which == 0
                                      ? ColumnOperator::Solver::dense
                                      : ColumnOperator::Solver::iterative);
                    op.set_max_source_legendre(cap);
                    op.build(o);
                    op.solve(s.cos_sza, s.transmission, result[which]);
                }
                double largest = 0.0;
                double difference = 0.0;
                for (size_t k = 0; k < result[0].size(); ++k) {
                    for (size_t m = 0; m < result[0][k].psi.size(); ++m) {
                        largest = std::max(
                            largest, result[0][k].psi[m].cwiseAbs().maxCoeff());
                        difference = std::max(difference, (result[0][k].psi[m] -
                                                           result[1][k].psi[m])
                                                              .cwiseAbs()
                                                              .maxCoeff());
                    }
                    for (size_t m = 0; m < result[0][k].ground.size(); ++m) {
                        const Eigen::VectorXd& ground = result[0][k].ground[m];
                        REQUIRE((result[1][k].ground[m] - ground)
                                    .cwiseAbs()
                                    .maxCoeff() <=
                                1e-8 * ground.cwiseAbs().maxCoeff());
                    }
                }
                INFO("stokes " << num_stokes << " cap " << cap << " scale "
                               << scale << " difference " << difference
                               << " largest " << largest);
                // default tolerance 1e-10 on the residual of each mode
                REQUIRE(difference <= 1e-8 * largest);
            }
        }
    }
}
