#pragma once

#include <Eigen/Dense>

#include <vector>

namespace sasktran2::curved_column {
    /** Geometry of the tangent-ray discretisation of one spherical column.
     *
     *  Port of build_rays() in tools/curved_column/curved_column.py without
     *  the optical parts.  Two ray families:
     *   - tangent ray i has impact parameter radii(i): inbound nodes at every
     *     level above i, a tangent node (mu = 0) on level i, outbound nodes at
     *     every level above i;
     *   - core ray c reaches the surface with zenith cosine core_mu(c):
     *     inbound nodes on every level down to the surface (ground_in), then a
     *     separate surface node (ground_out, no segment into it) and outbound
     *     nodes on every level.
     *  Segments are stored in sweep order: within a ray, seg_from()[s] equals
     *  seg_to()[s-1]; a segment whose seg_from differs starts a new ray.
     *  The topmost tangent ray (i = N-1) has no segments: its single TOA node
     *  (mu = 0) carries a quadrature weight but is never reached by a sweep,
     *  so its radiance is zero by construction (as in the Python reference).
     *  mu is the zenith cosine of the PROPAGATION direction.
     */
    class RaySet {
      public:
        /** tangent_stride k keeps the tangent rays i with i % k == 0 and
         *  the topmost one; k = 1 keeps all of them. */
        RaySet(double radius_ground, const Eigen::VectorXd& altitudes,
               int num_core, int tangent_stride = 1);

        int num_levels() const { return static_cast<int>(m_radii.size()); }
        int num_nodes() const { return static_cast<int>(m_node_level.size()); }
        int num_segments() const { return static_cast<int>(m_seg_from.size()); }
        int num_core() const { return static_cast<int>(m_core_mu.size()); }

        double radius_ground() const { return m_radius_ground; }
        /** Level altitudes above the surface, altitudes()(0) == 0. */
        const Eigen::VectorXd& altitudes() const { return m_altitudes; }
        const Eigen::VectorXd& radii() const { return m_radii; }

        /** Gauss-Legendre nodes/weights on (0, 1): surface zenith cosines. */
        const Eigen::VectorXd& core_mu() const { return m_core_mu; }
        const Eigen::VectorXd& core_weight() const { return m_core_weight; }

        const std::vector<int>& node_level() const { return m_node_level; }
        const std::vector<double>& node_mu() const { return m_node_mu; }
        /** Weight of the node in int_{-1}^{1} dmu at its level. */
        const std::vector<double>& node_weight() const { return m_node_weight; }
        const std::vector<std::vector<int>>& nodes_on_level() const {
            return m_nodes_on_level;
        }
        const std::vector<int>& ground_in() const { return m_ground_in; }
        const std::vector<int>& ground_out() const { return m_ground_out; }

        const std::vector<int>& seg_from() const { return m_seg_from; }
        const std::vector<int>& seg_to() const { return m_seg_to; }
        /** Lower level index of the layer the segment crosses. */
        const std::vector<int>& seg_layer() const { return m_seg_layer; }
        /** Signed distance from the tangent point at the two end nodes. */
        const std::vector<double>& seg_t_from() const { return m_seg_t_from; }
        const std::vector<double>& seg_t_to() const { return m_seg_t_to; }
        /** Impact parameter squared of the ray the segment belongs to. */
        const std::vector<double>& seg_p2() const { return m_seg_p2; }

      private:
        double m_radius_ground;
        Eigen::VectorXd m_altitudes;
        Eigen::VectorXd m_radii;
        Eigen::VectorXd m_core_mu;
        Eigen::VectorXd m_core_weight;
        std::vector<int> m_node_level;
        std::vector<double> m_node_mu;
        std::vector<double> m_node_weight;
        std::vector<std::vector<int>> m_nodes_on_level;
        std::vector<int> m_ground_in;
        std::vector<int> m_ground_out;
        std::vector<int> m_seg_from;
        std::vector<int> m_seg_to;
        std::vector<int> m_seg_layer;
        std::vector<double> m_seg_t_from;
        std::vector<double> m_seg_t_to;
        std::vector<double> m_seg_p2;
    };
} // namespace sasktran2::curved_column
