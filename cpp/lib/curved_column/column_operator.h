#pragma once

#include "legendre.h"
#include "ray_set.h"

#include <Eigen/Dense>

#include <array>
#include <atomic>
#include <cstddef>
#include <limits>
#include <memory>
#include <vector>

namespace sasktran2::curved_column {
    using RowMatrix =
        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

    /** Optical properties of one column at one wavelength: the extinction
     *  on the operator's extinction altitudes, everything else at the
     *  levels. */
    struct ColumnOptics {
        /** [ColumnOperator::num_extinction()] 1/m at the extinction
         *  altitudes (by default the levels), linear in altitude between
         *  them */
        Eigen::VectorXd extinction;
        Eigen::VectorXd ssa;      /**< [N] */
        Eigen::MatrixXd legendre; /**< [L, N] beta_l (a1_l), row 0 is 1 */
        /** [L, N] Greek coefficients a2, a3 and b1 (de Rooij-Hovenier, as
         *  stored by the atmosphere, b1 not negated).  Required with the
         *  shape of legendre when the operator has num_stokes = 3; ignored
         *  otherwise. */
        Eigen::MatrixXd a2;
        Eigen::MatrixXd a3;
        Eigen::MatrixXd b1;
        /** Surface BRDF (its I->I element) as a cosine series in the
         *  azimuth difference of the propagation directions, rho = sum_m
         *  rho_m cos(m dphi), dphi = 0 for forward reflection:
         *  brdf[m](c_out, c_in) = rho_m(mu_in = core_mu(c_in), mu_out =
         *  core_mu(c_out)), num_core x num_core.  Modes past brdf.size() are
         *  zero (a Lambertian albedo A is brdf = {A / pi everywhere}); an
         *  empty brdf is a black surface with no surface unknowns, so no
         *  surface derivatives either. */
        std::vector<Eigen::MatrixXd> brdf;
        /** brdf_solar[m](c_out, k) = rho_m(mu_in = cos_sza(k), mu_out =
         *  core_mu(c_out)) for the columns k of the solve(), one matrix per
         *  mode of brdf.  A single column applies to every column (a BRDF
         *  that does not depend on mu_in, such as a Lambertian one). */
        std::vector<Eigen::MatrixXd> brdf_solar;
    };

    /** A Lambertian albedo as ColumnOptics::brdf and brdf_solar. */
    void set_lambertian(ColumnOptics& optics, double albedo, int num_core,
                        int num_columns);

    /** Pivoted Gram-Schmidt: a = basis * weight + rest with orthonormal basis
     *  vectors, as many as it takes until no column of the rest, which
     *  replaces a, has a norm above limit.  Returns their number.  Columns
     *  that are not finite stay so in weight and the rest. */
    int span_basis(Eigen::MatrixXd& a, double limit, Eigen::MatrixXd& basis,
                   Eigen::MatrixXd& weight);

    /** Diffuse field of one SZA column. */
    struct ColumnSolution {
        /** psi[m](level, (l - m) * S_m + s): moments of the diffuse radiance,
         *  S_m = ColumnOperator::num_components(m) Stokes components s (I, Q,
         *  U) per order.  psi_l^m = 1/2 int Pi_l^m(mu) (I, Q, U)^m(mu) dmu,
         *  with I and Q of mode m on cos(m phi) and U on -sin(m phi), phi
         *  the propagation azimuth (pi: the solar forward direction). */
        std::vector<Eigen::MatrixXd> psi;
        /** ground[m](c): diffuse I of mode m reaching the surface along core
         *  ray c (its ground_in node), for the modes with a surface
         *  (ColumnOperator::num_surface_modes()).  The radiance leaving the
         *  surface along core ray c is sum_c' R_m(c, c') ground[m](c') plus
         *  the reflected direct beam (ColumnOperator::reflection()). */
        std::vector<Eigen::VectorXd> ground;
    };

    /** out(j, li * S + s) = (ssa_j B_l psi_l(j))_s for l = m + li,
     *  li < num_orders, S = components (1: a1 only; 2: I, Q; 3: I, Q, U),
     *  B_l = [[a1, b1, 0], [b1, a2, 0], [0, 0, a3]] from coefficients
     *  (legendre = a1, a2, a3, b1; rows past their end are zero).  psi has
     *  the same layout and at least num_orders * S columns.  With
     *  accumulate the product is added to out, which must then have the
     *  right shape.  B_l is symmetric, so this is also its own transpose. */
    void apply_scattering(int m, int num_orders, int components,
                          const Eigen::VectorXd& ssa,
                          const ColumnOptics& coefficients,
                          const Eigen::MatrixXd& psi, Eigen::MatrixXd& out,
                          bool accumulate = false);

    /** Adds to gradient.ssa and gradient.legendre (and a2, a3, b1 with
     *  S > 1) the cotangent of ssa and coefficients from out_bar, the
     *  cotangent of out in apply_scattering().  gradient must have enough
     *  rows. */
    void scattering_gradient(int m, int num_orders, int components,
                             const Eigen::VectorXd& ssa,
                             const ColumnOptics& coefficients,
                             const Eigen::MatrixXd& psi,
                             const Eigen::MatrixXd& out_bar,
                             ColumnOptics& gradient);

    /** Curved-column operator of one wavelength.
     *
     *  The source is linear in altitude between the levels, the nodes of the
     *  ray set.  The extinction has its own altitude grid
     *  (set_extinction_altitudes()), by default the levels: the levels can
     *  then be coarser than the atmosphere while the transport between them
     *  still sees its extinction.
     *
     *  build() splits the ray segments into sub-steps and, with the default
     *  iterative solver, sums each segment's sub-step weights times the
     *  angular functions into per-mode tables (the dense solver instead
     *  assembles (I - K) for every azimuthal mode and factorises it).
     *  solve() forms the first-order forcing of each SZA column (exact
     *  scattering angle, column solar transmission) and solves every mode
     *  for all columns together: GMRES with K applied matrix-free (one table
     *  sweep per application), or back-substitution.  Nothing in build()
     *  depends on the sun.
     *
     *  Port of _substeps, node_response, CurvedColumnSolver.__init__,
     *  first_order and solve_forcing in tools/curved_column/curved_column.py.
     *
     *  Polarisation (num_stokes = 3) follows discrete ordinates: with
     *  Pi_l = [[P, 0, 0], [0, R, -T], [0, -T, R]] (GeneralisedRecurrence) and
     *  B_l = [[a1, b1, 0], [b1, a2, 0], [0, 0, a3]], the source of mode m is
     *  ssa sum_l Pi_l^m(mu) B_l psi_l^m.  Mode 0 has no U (T = 0 there), so
     *  it carries (I, Q); the other modes carry (I, Q, U).  Extinction is
     *  unpolarised and the surface reflects I only (into I).
     *
     *  Lifetime and concurrency: the operator keeps a reference to the
     *  RaySet, which must outlive it (constructing from a temporary is
     *  deleted).  solve() is const and may be called concurrently on one
     *  operator; build() must not overlap solve() on the same operator.
     */
    class ColumnOperator {
      public:
        /** num_stokes is 1 (I) or 3 (I, Q, U); anything else throws
         *  std::invalid_argument. */
        explicit ColumnOperator(const RaySet& rays, int num_stokes = 1,
                                double max_step = 2000.0,
                                double max_dtau = 0.2);
        ColumnOperator(const RaySet&&, int = 1, double = 2000.0,
                       double = 0.2) = delete;

        /** Altitudes above the surface (as RaySet::altitudes()) of
         *  ColumnOptics::extinction, strictly increasing and spanning the
         *  levels (to 1e-6 m).  The extinction of a sub-step is interpolated
         *  linearly in altitude on them.  The default is the levels.  Applies
         *  from the next build(); throws std::invalid_argument otherwise. */
        void set_extinction_altitudes(const Eigen::VectorXd& altitudes);
        /** Entries of ColumnOptics::extinction (and of its tangent and
         *  gradient). */
        int num_extinction() const {
            return static_cast<int>(m_ext_altitudes.size());
        }

        /** Throws std::invalid_argument if extinction does not have
         *  num_extinction() entries, ssa or the legendre columns do not have
         *  one entry per level, legendre has no rows,
         *  or (num_stokes = 3) a2, a3 or b1 differ in shape from legendre;
         *  the previous build then stays in use.  If build() throws after
         *  that (e.g. out of memory), solve() throws until a build succeeds.
         */
        void build(const ColumnOptics& optics);

        /** Frees the radiance and derivative tables, most of a built
         *  operator's memory, and leaves it unbuilt: solves throw until the
         *  next build(), which allocates them again.  For callers that build
         *  before every use (Geometry2D builds each column itself). */
        void release_tables();

        int num_stokes() const { return m_num_stokes; }

        /** Stokes components per order in mode m: 1 for num_stokes = 1,
         *  otherwise 2 (I, Q) for m = 0 and 3 (I, Q, U) for m >= 1. */
        int num_components(int m) const {
            return m_num_stokes == 1 ? 1 : (m == 0 ? 2 : 3);
        }

        /** Number of Legendre orders in use: one more than the highest order
         *  with a coefficient (of a1, or with num_stokes = 3 of any of a1,
         *  a2, a3, b1) above 1e-12 at any level.  Also the number of
         *  azimuthal modes. */
        int num_legendre() const { return m_num_legendre; }

        /** Only Legendre orders below max_source_legendre are sources in the
         *  operator, i.e. scatter the diffuse field again.  Higher orders
         *  still enter the first-order forcing and the returned moments, so
         *  the last scattering towards an observer keeps them.  Applies from
         *  the next build().  Throws std::invalid_argument unless >= 1. */
        void set_max_source_legendre(int max_source_legendre);

        /** Scratch memory build() uses to assemble K: node responses are
         *  gathered and multiplied out in blocks of at most this many bytes
         *  (at least one node each).  Default 16 MiB; build time was the
         *  same from 1 to 64 MiB at 66 levels and 16 moments.  Applies from
         *  the next build(). */
        void set_assembly_bytes(std::size_t bytes) { m_assembly_bytes = bytes; }

        /** Size of the system factorised for mode m: the moment components
         *  psi_l^m (level, s) whose column of ssa * B_l has an entry above
         *  1e-12 (|ssa * beta_l| for one component), with l below the
         *  source cap, plus the num_core surface unknowns of a mode with a
         *  surface.  The other moments add no
         *  source; solve() still returns them, computed from the factorised
         *  ones. */
        int num_active(int m) const {
            return static_cast<int>(m_active.at(m).size());
        }

        /** Column k has solar zenith cosine cos_sza(k) and direct-beam
         *  transmission(j, k) to level j (0 in shadow); its diffuse field goes
         *  to solutions[k].  Throws std::invalid_argument unless transmission
         *  is num_levels x cos_sza.size(), and std::logic_error if no build()
         *  has succeeded since the last one that failed (or at all).
         */
        void solve(const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
                   const Eigen::Ref<const Eigen::MatrixXd>& transmission,
                   std::vector<ColumnSolution>& solutions) const;

        /** One column; transmission(j) as above. */
        void solve(double cos_sza,
                   const Eigen::Ref<const Eigen::VectorXd>& transmission,
                   ColumnSolution& solution) const;

        /** Tangent of solve(): d_solutions[k] is the derivative of
         *  solutions[k] along the optics tangent d_optics and the
         *  transmission tangent d_transmission (num_levels x cos_sza.size()).
         *  solutions must be what solve() returned for cos_sza and
         *  transmission since the last build().
         *
         *  d_optics has the fields of ColumnOptics: extinction with
         *  num_extinction() entries, ssa with one per level, legendre (and
         *  with num_stokes = 3 a2, a3 and
         *  b1) with one column per level; rows past num_legendre() are
         *  ignored and missing rows (or an empty a2, a3 or b1) are zero.
         *  brdf and brdf_solar are shaped as in the build, or empty (zero).
         *
         *  The model is differentiated as computed: moments are pruned and
         *  capped as in build(), the number of sub-steps of a segment is
         *  held fixed, and orders at or above num_legendre() do not exist.
         *  A moment that build() pruned because it is zero still has a
         *  derivative.  Throws as solve() does, and std::invalid_argument
         *  for mismatched shapes. */
        void
        solve_tangent(const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
                      const Eigen::Ref<const Eigen::MatrixXd>& transmission,
                      const std::vector<ColumnSolution>& solutions,
                      const ColumnOptics& d_optics,
                      const Eigen::Ref<const Eigen::MatrixXd>& d_transmission,
                      std::vector<ColumnSolution>& d_solutions) const;

        /** Adjoint of solve_tangent(): for cotangents of the solutions
         *  (psi and ground of every column, shaped as solutions), sets
         *  gradient to the cotangent of the optics (extinction, ssa, brdf,
         *  brdf_solar, and legendre, plus a2, a3 and b1 with num_stokes = 3,
         *  with num_legendre() rows) and d_transmission to that of the
         *  transmission. */
        void
        solve_adjoint(const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
                      const Eigen::Ref<const Eigen::MatrixXd>& transmission,
                      const std::vector<ColumnSolution>& solutions,
                      const std::vector<ColumnSolution>& cotangents,
                      ColumnOptics& gradient,
                      Eigen::MatrixXd& d_transmission) const;

        /** What solve_adjoint() needs from the solutions alone: the
         *  first-order forcing, and per mode the scattering sources, the
         *  forward node radiance and (with set_derivatives()) the
         *  extinction-derivative terms of every segment.  Many adjoints of
         *  one solve share it.  Filled by prepare_adjoint(); valid until the
         *  next build(). */
        struct AdjointWork {
            long build = -1; /**< build_count() it was prepared at */
            /** by prepare_shifted_adjoint(): without the forcing and the
             *  direct beam in boundary */
            bool shifted = false;
            Eigen::MatrixXd sources; /**< forcing_sources() */
            Eigen::MatrixXd forcing; /**< isotropic_sweep(sources) */
            RowMatrix sources_rows;
            RowMatrix forcing_rows;
            /** per mode: D psi [level * orders * S + s, column] */
            std::vector<Eigen::MatrixXd> sigma;
            /** per mode (tables only): node radiance [slot, s * cols + k],
             *  and per segment the radiance increments along the extinction
             *  at each extinction altitude t its layer touches
             *  [segment * extinction sets + t, s * cols + k] */
            std::vector<RowMatrix> forward;
            std::vector<RowMatrix> along;
            /** per surface mode: the surface boundary [core ray, k] of the
             *  forward sweep (reflected diffuse and direct beam) */
            std::vector<RowMatrix> boundary;
        };
        void
        prepare_adjoint(const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
                        const Eigen::Ref<const Eigen::MatrixXd>& transmission,
                        const std::vector<ColumnSolution>& solutions,
                        AdjointWork& work) const;
        /** solve_adjoint() for several sets of cotangents at once (one
         *  gradient and transmission cotangent per set), sharing the solves.
         *  work, if not null, must come from prepare_adjoint() with the same
         *  cos_sza, transmission and solutions since the last build();
         *  std::logic_error if it is from another build. */
        void solve_adjoint(
            const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
            const Eigen::Ref<const Eigen::MatrixXd>& transmission,
            const std::vector<ColumnSolution>& solutions,
            const std::vector<std::vector<ColumnSolution>>& cotangents,
            std::vector<ColumnOptics>& gradients,
            std::vector<Eigen::MatrixXd>& d_transmission,
            const AdjointWork* work = nullptr) const;
        /** Increases with every build(). */
        long build_count() const { return m_build_count; }

        // Finite-rotation corrections (column_shift.cpp).  An emitter that
        // the ray leaves an angle d before the receiving node has its own
        // solar zenith angle Theta_a and azimuth; solve() gives it the
        // column's.  See
        // docs/specs/2026-12-16-curved-column-shifted-forcing-design.md.

        static constexpr int kMaxForcingOrder = 4;

        /** Solar transmission of the first-order forcing about every column,
         *  a polynomial in x = cos(solar zenith angle). */
        struct ForcingShift {
            /** transmission[i] [num_levels, columns]: T(level, x) = sum_i
             *  transmission[i] x^i, i = 0 .. degree (at most
             *  set_forcing_shift_order()) */
            std::vector<Eigen::MatrixXd> transmission;
            /** ground[k] [(degree + 1) * num_core, columns], for the modes
             *  with a surface: row i * num_core + c is the coefficient of x^i
             *  in the direct beam reflected along core ray c, (-1)^k rho_k(x,
             *  mu_c) max(x, 0) T(0, x), rho_k as ColumnOptics::brdf_solar */
            std::vector<Eigen::MatrixXd> ground;
        };

        /** The second-order rotation of the diffuse field. */
        struct DiffuseShift {
            /** [columns] solar zenith angles [rad] the correction is
             *  evaluated at, at least a step from 0 and pi */
            Eigen::VectorXd sza;
            /** step of the central differences in solar zenith angle [rad] */
            double step = 0.0;
            /** The forcing of the columns 3 c + j at sza(c) + (j - 1) step,
             *  j = 0, 1, 2 */
            ForcingShift forcing;
        };

        /** Highest degree of the forcing polynomial of solve_shifted(), 0
         *  (the default, solve() only) to kMaxForcingOrder; otherwise throws
         *  std::invalid_argument.  Applies from the next build(). */
        void set_forcing_shift_order(int order);
        int forcing_shift_order() const { return m_shift_order; }

        /** Build the tables a DiffuseShift needs (iterative solver only, and
         *  not together with set_derivatives()): the angular tables with
         *  their weights times the angle to the end of the segment, and its
         *  square.  Applies from the next build(). */
        void set_diffuse_shift(bool shift) { m_diffuse_shift = shift; }

        /** solve() with every emitter of the first-order forcing at its own
         *  solar zenith angle, cos(Theta_a) = cos(Theta) cos(d) - sin(Theta)
         *  cos(phi) sin(d): exact for the polynomial of shift.  The scattering
         *  angle is exact, as in solve().  The direct beam reflected by the
         *  surface is rotated the same way, with the azimuth and the angle
         *  of incidence of its own surface point (shift.ground replaces
         *  brdf_solar).
         *
         *  With diffuse, also the diffuse field: the moments u0 of the
         *  columns at SZA -/+ step give the first- and second-order terms
         *  K1 u0 + K2 u0 of the operator's expansion in d about the column,
         *  which are added to the right-hand side.  (The term K1 (I - K)^-1
         *  K1 u0, of second order too, is at most 0.03 % and left out.) */
        void solve_shifted(const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
                           const ForcingShift& shift,
                           std::vector<ColumnSolution>& solutions,
                           const DiffuseShift* diffuse = nullptr) const;

        /** solve_tangent() of solve_shifted() without diffuse: d_shift,
         *  shaped as shift, is the tangent of shift, and solutions are what
         *  solve_shifted() returned for them.  d_optics.brdf_solar is not
         *  used (shift.ground replaces brdf_solar). */
        void
        solve_shifted_tangent(const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
                              const ForcingShift& shift,
                              const std::vector<ColumnSolution>& solutions,
                              const ColumnOptics& d_optics,
                              const ForcingShift& d_shift,
                              std::vector<ColumnSolution>& d_solutions) const;

        /** prepare_adjoint() and solve_adjoint() of the same.
         *  shift_gradients[g], shaped as shift, is the cotangent of shift;
         *  gradients[g].brdf_solar is zero. */
        void prepare_shifted_adjoint(
            const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
            const std::vector<ColumnSolution>& solutions,
            AdjointWork& work) const;
        void solve_shifted_adjoint(
            const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
            const ForcingShift& shift,
            const std::vector<ColumnSolution>& solutions,
            const std::vector<std::vector<ColumnSolution>>& cotangents,
            std::vector<ColumnOptics>& gradients,
            std::vector<ForcingShift>& shift_gradients,
            const AdjointWork* work = nullptr) const;

        // Ladder correction (column_ladder.cpp; num_stokes = 1 only, else
        // std::logic_error).  See docs/specs/2026-12-09-curved-column-2d-
        // ladder-design.md, section 4.

        /** solve() with column forcing: the singly scattered radiance is the
         *  sweep of the moment source s_l^m = c_l^m(cos_sza) ssa beta_l T
         *  (forcing_coefficients()) instead of its exact-angle path integral
         *  (main spec 3.6), the zeroth-order problem of the ladder series.
         *  If node_radiance is not null, (*node_radiance)[m](slot, k) is the
         *  whole diffuse radiance of mode m and column k at every node. */
        void solve_column_forcing(
            const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
            const Eigen::Ref<const Eigen::MatrixXd>& transmission,
            std::vector<ColumnSolution>& solutions,
            std::vector<RowMatrix>* node_radiance) const;

        /** The diffuse field driven by a streaming source E given at the
         *  nodes, linear in path length between them and not multiplied by
         *  the extinction (dI/dt = -k (I - J) + E): source[m](slot, c) for
         *  the modes m < min(source.size(), num_legendre()).  Sets
         *  solutions[c] for those modes (psi and, for the modes with a
         *  surface, ground) and, if node_radiance is not null, the whole
         *  radiance of the field at the nodes as in solve_column_forcing(). */
        void solve_node_source(const std::vector<RowMatrix>& source,
                               std::vector<ColumnSolution>& solutions,
                               std::vector<RowMatrix>* node_radiance) const;

        /** sqrt(1 - mu^2) / r of the node in every slot, the row index of
         *  node radiances. */
        Eigen::VectorXd slot_streaming() const;

        /** Modes with surface unknowns: min(brdf.size(), num_legendre()). */
        int num_surface_modes() const { return m_surface_modes; }
        /** R_m(c, c') = pi (1 + delta_m0) w_c' mu_c' rho_m(mu_c', mu_c):
         *  the diffuse I leaving the surface along core ray c per unit
         *  ground[m](c'). */
        const Eigen::MatrixXd& reflection(int m) const {
            return m_reflection.at(m);
        }

        /** Keep at least this many Legendre orders (as far as the optics
         *  have rows) even if the higher ones are zero, so that their
         *  derivatives exist.  Applies from the next build(). */
        void set_min_legendre(int min_legendre) {
            m_min_legendre = min_legendre;
        }

        int max_source_legendre() const { return m_max_source_legendre; }

        const std::vector<double>& segment_transmission() const {
            return m_seg_trans;
        }

        /** How (I - K_m) u = r is solved.  iterative (the default) applies
         *  K_m matrix-free with per-segment angular tables and solves with
         *  GMRES to the relative residual tolerance(); dense assembles K_m
         *  and factorises it (exact, much slower with many moments; kept as
         *  a reference).  Applies from the next build(). */
        enum class Solver { iterative, dense };
        void set_solver(Solver solver) { m_solver = solver; }
        Solver solver() const { return m_solver; }

        /** Residual at which the iterative solves stop, relative to the
         *  largest right-hand side of the column over the modes so far
         *  (default 1e-10).  Throws std::invalid_argument unless positive. */
        void set_tolerance(double tolerance);
        double tolerance() const { return m_tolerance; }

        /** Operator applications of the iterative solves so far (summed
         *  over modes; one per GMRES step and column block), for
         *  diagnostics. */
        long num_applications() const { return m_applications.load(); }

        /** Prepare build() for solve_tangent() and solve_adjoint(): the
         *  angular tables then cover every order below the cap in every
         *  segment (a pruned zero moment can have a non-zero derivative), and
         *  tables of their derivatives along the level extinctions are added,
         *  so the derivative sweeps run on the tables like the forward solve
         *  (one more table per extinction altitude a layer touches: three
         *  times the table memory with the default extinction altitudes, and
         *  about three times the build time).  Without it
         *  the derivatives integrate every sub-step instead, which gives the
         *  same result more slowly.  Applies from the next build(). */
        void set_derivatives(bool derivatives) { m_derivatives = derivatives; }
        bool derivatives() const { return m_derivatives; }

      private:
        /** Which moments a sweep integrates: orders m .. m + num_orders - 1
         *  of mode m, `components` Stokes components each, or (isotropic) one
         *  direction-independent value per level. */
        struct SweepTerms {
            int m = 0;
            int num_orders = 0;
            int components = 1;
            bool isotropic = false;
        };

        /** The direct sunlight of a solve: the transmission of solve(), or
         *  the shift of solve_shifted(); the other is null. */
        struct Sunlight {
            const Eigen::Ref<const Eigen::MatrixXd>* transmission = nullptr;
            const ForcingShift* shift = nullptr;
        };

        void build_substeps(const ColumnOptics& optics);
        void build_node_functions(int num_legendre);
        // The derivatives of either solve (public wrappers above).
        void tangent(const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
                     const Sunlight& sunlight,
                     const std::vector<ColumnSolution>& solutions,
                     const ColumnOptics& d_optics, const Sunlight& d_sunlight,
                     std::vector<ColumnSolution>& d_solutions) const;
        /** transmission null: of solve_shifted() */
        void prepare(const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
                     const Eigen::Ref<const Eigen::MatrixXd>* transmission,
                     const std::vector<ColumnSolution>& solutions,
                     AdjointWork& work) const;
        /** Fills d_transmission or shift_gradients, whichever sunlight
         *  has. */
        void adjoint(const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
                     const Sunlight& sunlight,
                     const std::vector<ColumnSolution>& solutions,
                     const std::vector<std::vector<ColumnSolution>>& cotangents,
                     std::vector<ColumnOptics>& gradients,
                     std::vector<Eigen::MatrixXd>* d_transmission,
                     std::vector<ForcingShift>* shift_gradients,
                     const AdjointWork* work) const;

        /** (w / 2) Pi^T projection of node radiances, rad[slot,
         *  s * cols + k], onto the moments of mode m, plus the surface rows
         *  (I at the ground_in nodes) of a mode with a surface: rhs[core +
         *  surface_rows(m), cols]. */
        void project(int m, const RowMatrix& radiance, int num_columns,
                     Eigen::MatrixXd& rhs) const;
        /** Transpose of project(). */
        void project_transpose(int m, const Eigen::MatrixXd& moments,
                               int num_columns, RowMatrix& radiance) const;

        // Iterative solver (column_iterative.cpp).  Mode m's source space
        // holds the orders below the cap, rows (level * ns + li) * S + s
        // with ns = num_source_orders(m), and the surface rows last.

        /** Per-segment angular tables, the isotropic tables, the masked
         *  scattering coefficients and the surface response. */
        void build_tables(bool per_mode);
        /** sigma = D x for the source space x (surface rows ignored), and
         *  x_bar = D^T sigma_bar (surface rows left for the caller). */
        void apply_source(int m, const Eigen::MatrixXd& x,
                          RowMatrix& sigma) const;
        void apply_source_transpose(int m, const RowMatrix& sigma_bar,
                                    Eigen::MatrixXd& x_bar) const;
        /** P_m S_m: the node radiance from sources sigma[(level * ns + li)
         *  * S + s, k] of mode m and the surface radiance boundary(c, k) (I,
         *  num_core rows, may be empty) leaving the surface along core ray
         *  c, swept with the tables and projected onto num_orders orders per
         *  level (and the surface rows) as it is reached. */
        void sweep_project(int m, const RowMatrix& sigma,
                           const RowMatrix& boundary, int num_orders,
                           RowMatrix& out) const;
        /** Transpose of sweep_project(): sets sigma_bar and (if not null)
         *  boundary_bar [num_core, cols] from the cotangent y of out. */
        void sweep_project_transpose(int m, const RowMatrix& y, int num_orders,
                                     RowMatrix& sigma_bar,
                                     RowMatrix* boundary_bar) const;
        /** rhs[m]: the moments (and surface rows) of the first-order
         *  radiance of every mode, project() of add_forcing_radiance() plus
         *  the reflected direct beam, in one pass down the rays that stores
         *  nothing per node. */
        void first_order_moments(
            const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
            const Eigen::Ref<const Eigen::MatrixXd>& transmission,
            std::vector<Eigen::MatrixXd>& rhs) const;
        /** pi (1 + delta_m0) brdf(c, c') w_c' mu_c': reflection() for the
         *  cosine coefficients brdf of mode m (or their tangent). */
        Eigen::MatrixXd reflection_of(int m, const Eigen::MatrixXd& brdf) const;
        /** ground[m] of the solutions side by side: [num_core, columns]. */
        Eigen::MatrixXd
        surface_matrix(const std::vector<ColumnSolution>& solutions,
                       int m) const;
        /** Surface rows of mode m: num_core with a surface, else 0. */
        int surface_rows(int m) const {
            return m < m_surface_modes ? m_rays.num_core() : 0;
        }
        /** The reflected direct beam of mode m leaving the surface along
         *  core ray c: (-1)^m brdf_solar(c, k) mu0_k T(0, k), mu0 clipped at
         *  0 (the sun's propagation azimuth is pi).  A one-column brdf_solar
         *  applies to every column. */
        RowMatrix
        direct_boundary(int m, const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
                        const Eigen::Ref<const Eigen::MatrixXd>& transmission,
                        const Eigen::MatrixXd& brdf_solar) const;
        /** out[slot, p] = sum_level H[slot, level] sources(level, p): the
         *  path integrals of isotropic sources. */
        Eigen::MatrixXd isotropic_sweep(const Eigen::MatrixXd& sources) const;
        /** sources_bar = H^T out_bar. */
        RowMatrix isotropic_sweep_transpose(const RowMatrix& out_bar) const;
        /** out = P_m S_m D x (out with num_orders orders per level, -1 for
         *  all) for x in the source space, and its transpose. */
        void apply_kernel(int m, const Eigen::MatrixXd& x, int num_orders,
                          Eigen::MatrixXd& out) const;
        /** first and second [slot, s * cols + k]: the node radiance of
         *  sources sigma and surface radiance boundary (as sweep_project())
         *  with each contribution times d and d^2, d the angle the ray turns
         *  from its emitter to the node (set_diffuse_shift()). */
        void displaced_sweep(int m, const RowMatrix& sigma,
                             const RowMatrix& boundary, RowMatrix& first,
                             RowMatrix& second) const;
        /** What the first-order forcing of solve_shifted() needs from the
         *  solar zenith angles alone (column_shift.cpp). */
        struct RotationPlan;
        RotationPlan
        rotation_plan(const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
                      int order) const;
        /** The degree of shift; throws std::invalid_argument unless it is
         *  shaped for cols columns of this build. */
        int check_shift(const ForcingShift& shift, int cols) const;
        /** radiance[m] [slot, s * cols + k]: the node radiance of the
         *  first-order forcing of solve_shifted(), or with d_optics and
         *  d_shift its tangent along them. */
        void rotated_forcing(const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
                             const ForcingShift& shift,
                             std::vector<RowMatrix>& radiance,
                             const ColumnOptics* d_optics = nullptr,
                             const ForcingShift* d_shift = nullptr) const;
        /** Transpose of the tangent: from radiance_bar[m] [slot, s * W + c]
         *  for W wide columns c, each the cotangent of column column[c] in
         *  set group[c], adds to the sets' gradients and shift_gradients. */
        void rotated_forcing_adjoint(
            const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
            const ForcingShift& shift, const std::vector<int>& column,
            const std::vector<int>& group,
            const std::vector<RowMatrix>& radiance_bar,
            std::vector<ColumnOptics>& gradients,
            std::vector<ForcingShift>& shift_gradients) const;
        /** Adds the node radiance of K1 u0 + K2 u0 to radiance (as
         *  rotated_forcing()). */
        void add_diffuse_rotation(const DiffuseShift& diffuse,
                                  std::vector<RowMatrix>& radiance) const;
        void apply_kernel_transpose(int m, const Eigen::MatrixXd& y,
                                    int num_orders, Eigen::MatrixXd& out) const;
        Eigen::MatrixXd iterative_inverse(int m, const Eigen::MatrixXd& rhs,
                                          double tolerance,
                                          Eigen::VectorXd* largest) const;
        Eigen::MatrixXd
        iterative_inverse_transpose(int m, const Eigen::MatrixXd& rhs) const;
        /** Rows of the source space of mode m. */
        int source_rows(int m) const;
        /** u = (I - K_m)^{-1} rhs, and its transpose.  A positive tolerance
         *  replaces tolerance() in the iterative solver.  Modes solved in
         *  turn, whose radiances add up, share largest (initially empty): the
         *  largest norm of each column's right-hand sides so far, which the
         *  tolerance is then relative to. */
        Eigen::MatrixXd apply_inverse(int m, const Eigen::MatrixXd& rhs,
                                      Eigen::VectorXd* largest = nullptr,
                                      double tolerance = 0.0) const;
        Eigen::MatrixXd
        apply_inverse_transpose(int m, const Eigen::MatrixXd& rhs) const;
        /** coefficient(k, l - m) of the singly scattered radiance of mode m
         *  in column k. */
        Eigen::MatrixXd forcing_coefficients(
            int m, const Eigen::Ref<const Eigen::VectorXd>& cos_sza) const;
        /** Node radiance of the first-order source of mode m, added to
         *  radiance[slot, s * cols + k]; forcing[slot, (b1 * cols + k) * L +
         *  l] are the path integrals of ssa a1_l T_k (b1 = 0) and ssa b1_l
         *  T_k (b1 = 1). */
        void add_forcing_radiance(int m, const Eigen::MatrixXd& coefficients,
                                  const Eigen::MatrixXd& forcing,
                                  RowMatrix& radiance) const;
        void forcing_radiance_transpose(int m,
                                        const Eigen::MatrixXd& coefficients,
                                        const RowMatrix& radiance,
                                        RowMatrix& forcing) const;
        /** ssa a1_l T_k and ssa b1_l T_k at the levels, the sources of
         *  forcing: [N, 2 * cols * L] (b1 columns only with num_stokes = 3,
         *  otherwise [N, cols * L]). */
        Eigen::MatrixXd forcing_sources(
            const Eigen::VectorXd& ssa, const Eigen::MatrixXd& a1,
            const Eigen::MatrixXd& b1,
            const Eigen::Ref<const Eigen::MatrixXd>& transmission) const;
        /** Transpose of the tangent of forcing_sources(m_ssa, m_legendre,
         *  m_b1, transmission) for wide columns c, the cotangents of column
         *  column[c] in set group[c]: adds to the sets' gradients and to
         *  transmission_bar[group] [N, columns]. */
        void forcing_sources_transpose(
            const RowMatrix& sources_bar,
            const Eigen::Ref<const Eigen::MatrixXd>& transmission,
            const std::vector<int>& column, const std::vector<int>& group,
            std::vector<ColumnOptics>& gradients,
            const std::vector<Eigen::MatrixXd*>& transmission_bar) const;

        /** Integrates sigma[(level * num_orders + li) * components + s, k]
         *  along every ray: radiance[slot, s * cols + k], starting from
         *  boundary(c, k) (I) at the surface node of core ray c when
         *  boundary is not empty.
         *  With d_extinction, d_sigma or d_boundary (any may be null) also
         *  the tangent d_radiance.  radiance or d_radiance may be null. */
        void sweep(const SweepTerms& terms, const Eigen::MatrixXd& sigma,
                   const RowMatrix& boundary,
                   const Eigen::VectorXd* d_extinction,
                   const Eigen::MatrixXd* d_sigma, const RowMatrix* d_boundary,
                   RowMatrix* radiance, RowMatrix* d_radiance) const;
        /** Transpose of the tangent of sweep(): from radiance_bar, adds to
         *  sigma_bar (if not null), boundary_bar (if not null and boundary is
         *  not empty) and extinction_bar.  radiance (if not null) receives
         *  the forward values. */
        void sweep_adjoint(const SweepTerms& terms,
                           const Eigen::MatrixXd& sigma,
                           const RowMatrix& boundary,
                           const RowMatrix& radiance_bar,
                           Eigen::MatrixXd* sigma_bar, RowMatrix* boundary_bar,
                           Eigen::VectorXd& extinction_bar,
                           RowMatrix* radiance) const;
        /** sweep() and sweep_adjoint() on the tables (set_derivatives()). */
        void table_sweep(const SweepTerms& terms, const Eigen::MatrixXd& sigma,
                         const RowMatrix& boundary,
                         const Eigen::VectorXd* d_extinction,
                         const Eigen::MatrixXd* d_sigma,
                         const RowMatrix* d_boundary, RowMatrix* radiance,
                         RowMatrix* d_radiance) const;
        /** The forward pass of the adjoint sweep on the tables: node
         *  radiance, and per segment the increments W_t sigma along each
         *  extinction t of its layer (AdjointWork). */
        void table_forward(const SweepTerms& terms,
                           const Eigen::MatrixXd& sigma,
                           const RowMatrix& boundary, RowMatrix& forward,
                           RowMatrix& along) const;
        /** The reverse pass for several cotangents side by side:
         *  radiance_bar [slot, s * W + c] for W wide columns c, each the
         *  cotangent of forward column column[c] in set group[c].  Adds to
         *  sigma_bar [row, c] (if not null), boundary_bar [core ray, c] (if
         *  not null) and extinction_bar [level, group]. */
        void table_adjoint_rows(const SweepTerms& terms,
                                const std::vector<int>& column,
                                const std::vector<int>& group,
                                const RowMatrix& forward,
                                const RowMatrix& along,
                                const RowMatrix& radiance_bar,
                                RowMatrix* sigma_bar, RowMatrix* boundary_bar,
                                Eigen::MatrixXd& extinction_bar) const;
        /** Extinction cotangent [level, group] of the isotropic sweep
         *  forcing = H sources for forcing_bar [slot, (b * W + c) * L + l]
         *  (the layout of forcing_radiance_transpose() with W columns),
         *  wide column c as in table_adjoint_rows(). */
        void isotropic_extinction_adjoint(
            const AdjointWork& work, const std::vector<int>& column,
            const std::vector<int>& group, const RowMatrix& forcing_bar,
            Eigen::MatrixXd& extinction_bar) const;
        /** Whether table_sweep() can integrate these terms. */
        bool has_derivative_tables(const SweepTerms& terms) const;
        /** Number of orders of mode m that are sources (below the cap). */
        int num_source_orders(int m) const;
        /** The node radiance of the field with moments u (rows of the
         *  solution space of mode m, surface rows last) plus the extra
         *  moment sources first (empty: none, else [N * (L - m), cols]) and
         *  the surface boundary extra (empty: none). */
        void field_radiance(int m, const Eigen::MatrixXd& u,
                            const Eigen::MatrixXd& first,
                            const RowMatrix& extra, RowMatrix& radiance) const;

        /** Each layer's extinction altitudes: the first (the last at or
         *  below its lower level) and how many, up to the first at or above
         *  its upper level.  m_ext_sets is the most of any layer. */
        void map_extinction_layers();

        const RaySet& m_rays;
        int m_num_stokes;
        double m_max_step;
        double m_max_dtau;
        int m_max_source_legendre = std::numeric_limits<int>::max();
        int m_min_legendre = 1;
        std::size_t m_assembly_bytes = std::size_t{16} << 20;
        /** [node] core ray whose surface node (ground_out) this is, or -1 */
        std::vector<int> m_ground_out_core;
        /** [slot] core ray of the upward ray from the surface the node is
         *  on, or -1: the surface radiance there is m_ground_response(slot)
         *  times that ray's boundary */
        std::vector<int> m_slot_ground_core;
        /** Slot of each node, in the order the sweeps reach the nodes: the
         *  first m_num_visits are on a ray, along it one after the other.
         *  Per-node arrays below are by slot. */
        std::vector<int> m_node_slot;
        int m_num_visits = 0;
        std::vector<int> m_slot_level;      /**< [slot] */
        Eigen::VectorXd m_slot_half_weight; /**< [slot] node weight / 2 */
        std::vector<int> m_ground_in_slot;  /**< [core ray] */
        /** [slot] core ray whose last inbound node this is, or -1 */
        std::vector<int> m_slot_ground_in;
        /** m_node_pbar[m](slot, l - m) = pbar(l, m, mu_node) for
         *  l < m_table_legendre; m_node_r and m_node_t likewise hold R and T
         *  when num_stokes = 3.  Depend on the geometry only. */
        std::vector<RowMatrix> m_node_pbar;
        std::vector<RowMatrix> m_node_r;
        std::vector<RowMatrix> m_node_t;
        int m_table_legendre = 0;
        std::unique_ptr<PbarRecurrence> m_recurrence;
        std::unique_ptr<GeneralisedRecurrence> m_generalised;
        /** Scratch for build(): scaled node responses and projection rows of
         *  one block of visits, at most m_assembly_bytes of responses.  Kept
         *  between builds. */
        std::vector<double> m_flat_buffer;
        std::vector<double> m_project_buffer;

        bool m_built = false;
        int m_num_legendre = 0;
        int m_surface_modes = 0;
        /** ColumnOptics::brdf and brdf_solar of the build, and
         *  reflection() */
        std::vector<Eigen::MatrixXd> m_brdf;
        std::vector<Eigen::MatrixXd> m_brdf_solar;
        std::vector<Eigen::MatrixXd> m_reflection;
        Eigen::VectorXd m_ssa;
        Eigen::MatrixXd m_legendre; /**< [num_legendre, N] a1 */
        /** [num_legendre, N], num_stokes = 3 only */
        Eigen::MatrixXd m_a2;
        Eigen::MatrixXd m_a3;
        Eigen::MatrixXd m_b1;

        /** First segment of each ray, in sweep order, and num_segments. */
        std::vector<int> m_ray_start;
        std::vector<int> m_seg_ptr;      /**< [segments + 1] */
        std::vector<double> m_seg_trans; /**< [segments] */
        std::vector<double> m_seg_dt;    /**< sub-step length per segment */
        std::vector<double> m_sub_mu;    /**< propagation cosine per sub-step */
        std::vector<double> m_sub_lo;    /**< weight on the lower level */
        std::vector<double> m_sub_hi;    /**< weight on the upper level */
        /** Per sub-step q: altitude fraction f_q between the levels of its
         *  layer (the source is (1 - f_q) at the lower level plus f_q at
         *  the upper), its weight c_q = exp(-tau_after) (1 - exp(-dtau_q))
         *  (lo = (1 - f) c, hi = f c), dc_q / d dtau_q =
         *  exp(-tau_after - dtau_q) and dtau_q itself.  m_sub_ext and
         *  m_sub_efrac place it among the extinction altitudes:
         *  dtau_q = ((1 - e) k_{a + t} + e k_{a + t + 1}) dt with a the
         *  layer's first extinction altitude, t = m_sub_ext[q] and e =
         *  m_sub_efrac[q]. */
        std::vector<double> m_sub_frac;
        std::vector<double> m_sub_c;
        std::vector<double> m_sub_dc;
        std::vector<double> m_sub_dtau;
        std::vector<int> m_sub_ext;
        std::vector<double> m_sub_efrac;
        /** [q * m_ext_sets + t]: d f_q / d k_t along the
         *  extinction at the layer's t-th extinction altitude (zero with
         *  the altitude fraction and past the layer's count). */
        std::vector<double> m_sub_dfrac;
        Eigen::VectorXd m_extinction; /**< as built */
        /** set_extinction_altitudes(), and map_extinction_layers() */
        Eigen::VectorXd m_ext_altitudes;
        std::vector<int> m_layer_ext_first;
        std::vector<int> m_layer_ext_count;
        int m_ext_sets = 2;

        Eigen::VectorXd m_ground_response; /**< [slot] GB */

        /** set_forcing_shift_order() > 0 or set_diffuse_shift(): per
         *  segment the angle the ray turns over it, alpha(b) - alpha(a) with
         *  alpha = asin(mu), and per slot the angle from the surface point of
         *  an upward ray to the node (0 off such rays). */
        int m_shift_order = 0;
        bool m_diffuse_shift = false;
        std::vector<double> m_seg_dalpha;
        Eigen::VectorXd m_ground_dalpha;
        /** Harmonic k of a segment: the isotropic weights (m_iso_lo, m_iso_hi)
         *  with each sub-step's times cos(k d) and sin(k d), d its angle to
         *  the segment's end, and the segment's transmission times cos(k h)
         *  and sin(k h), h the segment's angle. */
        struct ShiftWeights {
            double lo_cos = 0.0;
            double lo_sin = 0.0;
            double hi_cos = 0.0;
            double hi_sin = 0.0;
            double turn_cos = 0.0;
            double turn_sin = 0.0;
        };
        /** [segment * (m_shift_order + 1) + k] */
        std::vector<ShiftWeights> m_shift_weights;
        /** Per sub-step its angle d to the end of the segment. */
        std::vector<double> m_sub_turn;
        /** Derivatives along the extinction at the t-th extinction altitude
         *  of segment s's layer: d_tau[t] of its optical depth and
         *  d_weights[t * (m_shift_order + 1) + k] of its m_shift_weights
         *  (both resized to m_ext_sets altitudes). */
        void
        segment_shift_derivatives(int s, std::vector<double>& d_tau,
                                  std::vector<ShiftWeights>& d_weights) const;
        /** set_diffuse_shift(): m_shift_tables[i] is m_tables with every
         *  sub-step's weight times d^(i + 1) */
        std::vector<std::vector<std::vector<double>>> m_shift_tables;
        void build_shift_weights();

        Solver m_solver = Solver::iterative;
        double m_tolerance = 1e-10;
        mutable std::atomic<long> m_applications{0};
        /** Per mode, [segment][kind][li] with ns = m_table_orders[m] orders
         *  and kinds (P lo, P hi) or, with num_stokes = 3, (P lo, P hi, R lo,
         *  R hi, T lo, T hi): sum over the segment's sub-steps of the
         *  lower/upper level weight times the angular function at the
         *  sub-step. */
        std::vector<std::vector<double>> m_tables;
        std::vector<int> m_table_orders;
        /** Per segment and mode, orders of the table actually used: those
         *  with a source at either bounding level. */
        std::vector<std::vector<int>> m_segment_orders;
        std::vector<double> m_iso_lo; /**< [segment] sum of lower weights */
        std::vector<double> m_iso_hi;
        /** set_derivatives(): m_derivative_tables[t] is m_tables with the
         *  weights c_q (1 - f_q) and c_q f_q replaced by their derivatives
         *  along the extinction at the layer's t-th extinction altitude
         *  (zero past the layer's count).  m_iso_derivative likewise for
         *  m_iso_lo and m_iso_hi, [(segment * m_ext_sets + t) * 2 + (0 lo,
         *  1 hi)], and m_seg_g [segment * m_ext_sets + t] is
         *  d tau_segment / d k_t. */
        bool m_derivatives = false;
        long m_build_count = 0;
        std::vector<std::vector<std::vector<double>>> m_derivative_tables;
        std::vector<double> m_iso_derivative;
        std::vector<double> m_seg_g;
        /** [level * L + l] masked ssa * (a1, b1 (column 0), b1 (column 1),
         *  a2, a3): entries of D, zero where build() would prune. */
        std::vector<std::array<double, 5>> m_source_coefficients;

        /** Per mode m, unknowns indexed
         *  (level * (L - m) + (l - m)) * S_m + s, then the surface rows.
         *  Active unknowns are sources; inactive ones are not, so their
         *  columns of K are zero and
         *  u_inactive = rhs_inactive + K_inactive,active u_active. */
        std::vector<std::vector<int>> m_active;
        std::vector<std::vector<int>> m_inactive;
        /** Factorisation of I - K_active,active (empty if nothing is
         *  active). */
        std::vector<Eigen::PartialPivLU<Eigen::MatrixXd>> m_lu;
        /** -K_inactive,active */
        std::vector<Eigen::MatrixXd> m_coupling;
    };
} // namespace sasktran2::curved_column
