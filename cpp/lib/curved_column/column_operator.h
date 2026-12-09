#pragma once

#include "legendre.h"
#include "ray_set.h"

#include <Eigen/Dense>

#include <cstddef>
#include <limits>
#include <memory>
#include <vector>

namespace sasktran2::curved_column {
    using RowMatrix =
        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

    /** Optical properties of one column at one wavelength, at the levels. */
    struct ColumnOptics {
        Eigen::VectorXd extinction; /**< [N] 1/m, linear in altitude */
        Eigen::VectorXd ssa;        /**< [N] */
        Eigen::MatrixXd legendre;   /**< [L, N] beta_l (a1_l), row 0 is 1 */
        /** [L, N] Greek coefficients a2, a3 and b1 (de Rooij-Hovenier, as
         *  stored by the atmosphere, b1 not negated).  Required with the
         *  shape of legendre when the operator has num_stokes = 3; ignored
         *  otherwise. */
        Eigen::MatrixXd a2;
        Eigen::MatrixXd a3;
        Eigen::MatrixXd b1;
        double albedo = 0.0; /**< Lambertian */
    };

    /** Diffuse field of one SZA column. */
    struct ColumnSolution {
        /** psi[m](level, (l - m) * S_m + s): moments of the diffuse radiance,
         *  S_m = ColumnOperator::num_components(m) Stokes components s (I, Q,
         *  U) per order.  psi_l^m = 1/2 int Pi_l^m(mu) (I, Q, U)^m(mu) dmu,
         *  with I and Q of mode m on cos(m phi) and U on sin(m phi). */
        std::vector<Eigen::MatrixXd> psi;
        /** Surface radiance from the reflected direct beam. */
        double ground_radiance_direct = 0.0;
        /** Surface radiance from diffuse illumination. */
        double ground_radiance_diffuse = 0.0;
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
     *  build() sweeps the rays, assembles (I - K) for every azimuthal mode and
     *  factorises it.  solve() forms the first-order forcing of each SZA
     *  column (exact scattering angle, column solar transmission) and
     *  back-substitutes all columns together.  Nothing in build() depends on
     *  the sun.
     *
     *  Port of _substeps, node_response, CurvedColumnSolver.__init__,
     *  first_order and solve_forcing in tools/curved_column/curved_column.py.
     *
     *  Polarisation (num_stokes = 3) follows discrete ordinates: with
     *  Pi_l = [[P, 0, 0], [0, R, -T], [0, -T, R]] (GeneralisedRecurrence) and
     *  B_l = [[a1, b1, 0], [b1, a2, 0], [0, 0, a3]], the source of mode m is
     *  ssa sum_l Pi_l^m(mu) B_l psi_l^m.  Mode 0 has no U (T = 0 there), so
     *  it carries (I, Q); the other modes carry (I, Q, U).  Extinction is
     *  unpolarised and the Lambertian surface depolarises.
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

        /** Throws std::invalid_argument if extinction, ssa or the legendre
         *  columns do not have one entry per level, legendre has no rows,
         *  or (num_stokes = 3) a2, a3 or b1 differ in shape from legendre;
         *  the previous build then stays in use.  If build() throws after
         *  that (e.g. out of memory), solve() throws until a build succeeds.
         */
        void build(const ColumnOptics& optics);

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
         *  source cap, plus the surface for m = 0.  The other moments add no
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
         *  d_optics has the fields of ColumnOptics: extinction and ssa with
         *  one entry per level, legendre (and with num_stokes = 3 a2, a3 and
         *  b1) with one column per level; rows past num_legendre() are
         *  ignored and missing rows (or an empty a2, a3 or b1) are zero.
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
         *  (psi, ground_radiance_direct and ground_radiance_diffuse of every
         *  column, shaped as solutions), sets gradient to the cotangent of
         *  the optics (extinction, ssa, albedo, and legendre, plus a2, a3
         *  and b1 with num_stokes = 3, with num_legendre() rows) and
         *  d_transmission to that of the transmission. */
        void
        solve_adjoint(const Eigen::Ref<const Eigen::VectorXd>& cos_sza,
                      const Eigen::Ref<const Eigen::MatrixXd>& transmission,
                      const std::vector<ColumnSolution>& solutions,
                      const std::vector<ColumnSolution>& cotangents,
                      ColumnOptics& gradient,
                      Eigen::MatrixXd& d_transmission) const;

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

        void build_substeps(const ColumnOptics& optics);
        void build_node_functions(int num_legendre);

        /** -(w / 2) Pi^T projection of node radiances, rad[slot,
         *  s * cols + k], onto the moments of mode m, plus the surface row
         *  for m = 0: rhs[core (+ 1), cols]. */
        void project(int m, const RowMatrix& radiance, int num_columns,
                     Eigen::MatrixXd& rhs) const;
        /** Transpose of project(). */
        void project_transpose(int m, const Eigen::MatrixXd& moments,
                               int num_columns, RowMatrix& radiance) const;
        /** u = (I - K_m)^{-1} rhs, and its transpose. */
        Eigen::MatrixXd apply_inverse(int m, const Eigen::MatrixXd& rhs) const;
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
                                        Eigen::MatrixXd& forcing) const;
        /** ssa a1_l T_k and ssa b1_l T_k at the levels, the sources of
         *  forcing: [N, 2 * cols * L] (b1 columns only with num_stokes = 3,
         *  otherwise [N, cols * L]). */
        Eigen::MatrixXd forcing_sources(
            const Eigen::VectorXd& ssa, const Eigen::MatrixXd& a1,
            const Eigen::MatrixXd& b1,
            const Eigen::Ref<const Eigen::MatrixXd>& transmission) const;

        /** Integrates sigma[(level * num_orders + li) * components + s, k]
         *  along every ray: radiance[slot, s * cols + k], starting from
         *  boundary(k) (I) at the surface nodes when boundary is not empty.
         *  With d_extinction, d_sigma or d_boundary (any may be null) also
         *  the tangent d_radiance.  radiance or d_radiance may be null. */
        void sweep(const SweepTerms& terms, const Eigen::MatrixXd& sigma,
                   const Eigen::RowVectorXd& boundary,
                   const Eigen::VectorXd* d_extinction,
                   const Eigen::MatrixXd* d_sigma,
                   const Eigen::RowVectorXd* d_boundary, RowMatrix* radiance,
                   RowMatrix* d_radiance) const;
        /** Transpose of the tangent of sweep(): from radiance_bar, adds to
         *  sigma_bar (if not null), boundary_bar (if not null and boundary is
         *  not empty) and extinction_bar.  radiance (if not null) receives
         *  the forward values. */
        void sweep_adjoint(
            const SweepTerms& terms, const Eigen::MatrixXd& sigma,
            const Eigen::RowVectorXd& boundary, const RowMatrix& radiance_bar,
            Eigen::MatrixXd* sigma_bar, Eigen::RowVectorXd* boundary_bar,
            Eigen::VectorXd& extinction_bar, RowMatrix* radiance) const;
        /** Number of orders of mode m that are sources (below the cap). */
        int num_source_orders(int m) const;

        const RaySet& m_rays;
        int m_num_stokes;
        double m_max_step;
        double m_max_dtau;
        int m_max_source_legendre = std::numeric_limits<int>::max();
        int m_min_legendre = 1;
        std::size_t m_assembly_bytes = std::size_t{16} << 20;
        std::vector<char> m_is_ground_out; /**< [node] */
        /** Nodes grouped by level: slot of each node, and the first slot of
         *  each level ([N + 1]).  Per-node arrays below are by slot. */
        std::vector<int> m_node_slot;
        std::vector<int> m_level_ptr;
        std::vector<int> m_slot_level;      /**< [slot] */
        Eigen::VectorXd m_slot_half_weight; /**< [slot] node weight / 2 */
        std::vector<int> m_ground_in_slot;  /**< [core ray] */
        /** [slot] core ray whose last inbound node this is, or -1 */
        std::vector<int> m_slot_ground_in;
        /** Slots in the order the sweep reaches them; nodes no ray reaches
         *  are left out. */
        std::vector<int> m_visit;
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
        double m_albedo = 0.0;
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
        /** Per sub-step q: altitude fraction f_q (dtau_q = ((1 - f_q) k_lo +
         *  f_q k_hi) dt), its weight c_q = exp(-tau_after) (1 - exp(-dtau_q))
         *  (lo = (1 - f) c, hi = f c) and dc_q / d dtau_q =
         *  exp(-tau_after - dtau_q). */
        std::vector<double> m_sub_frac;
        std::vector<double> m_sub_c;
        std::vector<double> m_sub_dc;
        Eigen::VectorXd m_extinction; /**< as built */

        RowMatrix m_response; /**< [slot, level] isotropic response H */
        Eigen::VectorXd m_ground_response; /**< [slot] GB */

        /** Per mode m, unknowns indexed
         *  (level * (L - m) + (l - m)) * S_m + s, surface last for m = 0.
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
