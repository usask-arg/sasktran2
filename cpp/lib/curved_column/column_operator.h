#pragma once

#include "ray_set.h"

#include <Eigen/Dense>

#include <vector>

namespace sasktran2::curved_column {
    /** Optical properties of one column at one wavelength, at the levels. */
    struct ColumnOptics {
        Eigen::VectorXd extinction; /**< [N] 1/m, linear in altitude */
        Eigen::VectorXd ssa;        /**< [N] */
        Eigen::MatrixXd legendre;   /**< [L, N] beta_l, row 0 is 1 */
        double albedo = 0.0;        /**< Lambertian */
    };

    /** Diffuse field of one SZA column. */
    struct ColumnSolution {
        /** psi[m](level, l - m): moments of the diffuse radiance. */
        std::vector<Eigen::MatrixXd> psi;
        /** Surface radiance from the reflected direct beam. */
        double ground_radiance_direct = 0.0;
        /** Surface radiance from diffuse illumination. */
        double ground_radiance_diffuse = 0.0;
    };

    /** Curved-column operator of one wavelength.
     *
     *  build() sweeps the rays, assembles (I - K) for every azimuthal mode and
     *  factorises it.  solve() forms the first-order forcing of one SZA column
     *  (exact scattering angle, column solar transmission) and
     *  back-substitutes.  Nothing in build() depends on the sun.
     *
     *  Port of _substeps, node_response, CurvedColumnSolver.__init__,
     *  first_order and solve_forcing in tools/curved_column/curved_column.py.
     *
     *  Lifetime and concurrency: the operator keeps a reference to the
     *  RaySet, which must outlive it (constructing from a temporary is
     *  deleted).  solve() is const and may be called concurrently on one
     *  operator; build() must not overlap solve() on the same operator.
     */
    class ColumnOperator {
      public:
        explicit ColumnOperator(const RaySet& rays, double max_step = 2000.0,
                                double max_dtau = 0.2);
        ColumnOperator(const RaySet&&, double = 2000.0, double = 0.2) = delete;

        /** Throws std::invalid_argument if extinction, ssa or the legendre
         *  columns do not have one entry per level, or legendre has no rows.
         */
        void build(const ColumnOptics& optics);

        /** Number of Legendre orders in use: one more than the highest order
         *  with a coefficient above 1e-12 at any level.  Also the number of
         *  azimuthal modes. */
        int num_legendre() const { return m_num_legendre; }

        /** transmission(j): direct-beam transmission to level j, 0 in shadow.
         *  Throws std::invalid_argument unless it has one entry per level.
         */
        void solve(double cos_sza,
                   const Eigen::Ref<const Eigen::VectorXd>& transmission,
                   ColumnSolution& solution) const;

        const std::vector<double>& segment_transmission() const {
            return m_seg_trans;
        }

      private:
        void build_substeps(const ColumnOptics& optics);

        const RaySet& m_rays;
        double m_max_step;
        double m_max_dtau;
        std::vector<char> m_is_ground_out; /**< [node] */
        std::vector<int> m_ground_in_core; /**< [node] core index or -1 */

        int m_num_legendre = 0;
        double m_albedo = 0.0;
        Eigen::VectorXd m_ssa;
        Eigen::MatrixXd m_legendre; /**< [num_legendre, N] */

        std::vector<int> m_seg_ptr;      /**< [segments + 1] */
        std::vector<double> m_seg_trans; /**< [segments] */
        std::vector<double> m_sub_mu;    /**< propagation cosine per sub-step */
        std::vector<double> m_sub_lo;    /**< weight on the lower level */
        std::vector<double> m_sub_hi;    /**< weight on the upper level */

        Eigen::MatrixXd m_response; /**< [node, level] isotropic response H */
        std::vector<double> m_ground_response; /**< [node] GB */
        std::vector<Eigen::PartialPivLU<Eigen::MatrixXd>> m_lu; /**< per m */
    };
} // namespace sasktran2::curved_column
