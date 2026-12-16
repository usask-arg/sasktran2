#include "ray_set.h"

#include "legendre.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace sasktran2::curved_column {
    RaySet::RaySet(double radius_ground, const Eigen::VectorXd& altitudes,
                   int num_core, int tangent_stride)
        : m_radius_ground(radius_ground), m_altitudes(altitudes) {
        const int n = static_cast<int>(altitudes.size());
        if (n < 2) {
            throw std::invalid_argument("RaySet needs at least two levels");
        }
        if (num_core < 1) {
            throw std::invalid_argument(
                "RaySet needs at least one core ray (num_core >= 1)");
        }
        if (tangent_stride < 1) {
            throw std::invalid_argument("RaySet needs tangent_stride >= 1");
        }
        if (altitudes(0) != 0.0) {
            throw std::invalid_argument("RaySet requires altitudes(0) == 0");
        }
        if (!(radius_ground > 0.0) || !std::isfinite(radius_ground)) {
            throw std::invalid_argument(
                "RaySet requires a finite, positive radius_ground");
        }
        for (int j = 1; j < n; ++j) {
            if (!(altitudes(j) > altitudes(j - 1))) {
                throw std::invalid_argument(
                    "RaySet requires strictly increasing, finite altitudes");
            }
        }
        m_radii = altitudes.array() + radius_ground;
        gauss_legendre_unit(num_core, m_core_mu, m_core_weight);
        m_nodes_on_level.resize(n);

        std::vector<std::vector<int>> tangent_nodes(n);
        std::vector<std::vector<std::pair<int, int>>> core_nodes(n);

        auto add_node = [&](int level, double mu) {
            m_node_level.push_back(level);
            m_node_mu.push_back(mu);
            const int index = static_cast<int>(m_node_level.size()) - 1;
            m_nodes_on_level[level].push_back(index);
            return index;
        };
        auto add_segment = [&](int from, int to, double t_from, double t_to,
                               double p2) {
            m_seg_from.push_back(from);
            m_seg_to.push_back(to);
            m_seg_layer.push_back(
                std::min(m_node_level[from], m_node_level[to]));
            m_seg_t_from.push_back(t_from);
            m_seg_t_to.push_back(t_to);
            m_seg_p2.push_back(p2);
        };

        // Tangent rays: tangent point exactly on level i.
        for (int i = 0; i < n; ++i) {
            if (i % tangent_stride != 0 && i != n - 1) {
                continue;
            }
            const double p2 = m_radii(i) * m_radii(i);
            auto t_of = [&](int j) {
                return std::sqrt(std::max(m_radii(j) * m_radii(j) - p2, 0.0));
            };
            int previous = -1;
            double t_previous = 0.0;
            for (int j = n - 1; j > i; --j) { // inbound
                const double t = -t_of(j);
                const int node = add_node(j, t / m_radii(j));
                tangent_nodes[j].push_back(node);
                if (previous >= 0) {
                    add_segment(previous, node, t_previous, t, p2);
                }
                previous = node;
                t_previous = t;
            }
            const int tangent = add_node(i, 0.0);
            tangent_nodes[i].push_back(tangent);
            if (previous >= 0) {
                add_segment(previous, tangent, t_previous, 0.0, p2);
            }
            previous = tangent;
            t_previous = 0.0;
            for (int j = i + 1; j < n; ++j) { // outbound
                const double t = t_of(j);
                const int node = add_node(j, t / m_radii(j));
                tangent_nodes[j].push_back(node);
                add_segment(previous, node, t_previous, t, p2);
                previous = node;
                t_previous = t;
            }
        }

        // Core rays: reach the surface, restart upward from a separate node.
        for (int c = 0; c < num_core; ++c) {
            const double p2 = radius_ground * radius_ground *
                              (1.0 - m_core_mu(c) * m_core_mu(c));
            auto t_of = [&](int j) {
                return std::sqrt(m_radii(j) * m_radii(j) - p2);
            };
            int previous = -1;
            double t_previous = 0.0;
            for (int j = n - 1; j >= 0; --j) { // inbound
                const double t = -t_of(j);
                const int node = add_node(j, t / m_radii(j));
                core_nodes[j].emplace_back(node, c);
                if (previous >= 0) {
                    add_segment(previous, node, t_previous, t, p2);
                }
                previous = node;
                t_previous = t;
            }
            m_ground_in.push_back(previous);
            previous = add_node(0, t_of(0) / m_radii(0));
            core_nodes[0].emplace_back(previous, c);
            m_ground_out.push_back(previous);
            t_previous = t_of(0);
            for (int j = 1; j < n; ++j) { // outbound
                const double t = t_of(j);
                const int node = add_node(j, t / m_radii(j));
                core_nodes[j].emplace_back(node, c);
                add_segment(previous, node, t_previous, t, p2);
                previous = node;
                t_previous = t;
            }
        }

        // Quadrature weights in mu at each level.
        m_node_weight.assign(m_node_level.size(), 0.0);
        for (int j = 0; j < n; ++j) {
            const double ratio = radius_ground / m_radii(j);
            for (const auto& [node, c] : core_nodes[j]) {
                m_node_weight[node] = m_core_weight(c) * ratio * ratio *
                                      m_core_mu(c) / std::abs(m_node_mu[node]);
            }
            std::vector<int> order = tangent_nodes[j];
            std::sort(order.begin(), order.end(), [&](int a, int b) {
                return m_node_mu[a] < m_node_mu[b];
            });
            for (size_t q = 0; q + 1 < order.size(); ++q) {
                const double half =
                    0.5 * (m_node_mu[order[q + 1]] - m_node_mu[order[q]]);
                m_node_weight[order[q]] += half;
                m_node_weight[order[q + 1]] += half;
            }
        }
    }
} // namespace sasktran2::curved_column
