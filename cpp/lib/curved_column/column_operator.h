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

        const std::vector<double>& segment_transmission() const {
            return m_seg_trans;
        }

      private:
        void build_substeps(const ColumnOptics& optics);
        void build_node_functions(int num_legendre);

        const RaySet& m_rays;
        int m_num_stokes;
        double m_max_step;
        double m_max_dtau;
        int m_max_source_legendre = std::numeric_limits<int>::max();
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

        std::vector<int> m_seg_ptr;      /**< [segments + 1] */
        std::vector<double> m_seg_trans; /**< [segments] */
        std::vector<double> m_sub_mu;    /**< propagation cosine per sub-step */
        std::vector<double> m_sub_lo;    /**< weight on the lower level */
        std::vector<double> m_sub_hi;    /**< weight on the upper level */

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
