#include "factory.h"

#include "column_operator.h"
#include "legendre.h"
#include "ray_set.h"

#include <sasktran2/atmosphere/atmosphere.h>
#include <sasktran2/config.h>
#include <sasktran2/geometry.h>
#include <sasktran2/grids.h>
#include <sasktran2/internal_common.h>
#include <sasktran2/raytracing.h>
#include <sasktran2/solartransmission.h>
#include <sasktran2/wavelength_block.h>

#include <Eigen/Sparse>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <utility>
#include <vector>

namespace sasktran2::curved_column {
    namespace {
        constexpr int kNumCore = 16;
        /** Longest sub-step along a segment [m].  Sub-steps also stay below
         *  ColumnOperator's optical-depth limit (0.2).  10 km instead of the
         *  operator's 2 km default changes limb multiple scatter by less
         *  than 0.01 % of itself and cuts the table build by 2 to 4 times;
         *  the source along long near-tangent segments is smooth. */
        constexpr double kMaxSubstep = 10000.0;
        /** Every second tangent ray: about a third less work per kernel
         *  application for about 0.1 % of the limb multiple scatter (against
         *  under 0.01 % with all of them, and 0.4 % for successive orders
         *  with 590 directions). */
        constexpr int kTangentStride = 2;
        constexpr double kPi = 3.14159265358979323846;
        /** Below this spread of cos(SZA) over the rays one column is used. */
        constexpr double kMinCosSzaSpread = 1e-10;
        /** Geometry2D: below this spread of horizontal angle [rad] over the
         *  rays one column is used. */
        constexpr double kMinAngleSpread = 1e-10;
        /** Ladder correction: finite-difference step of the sub-columns, in
         *  solar zenith angle (1D) or off the plane (2D) [rad]. */
        constexpr double kLadderStep = kPi / 180.0;
        /** Ladder correction: sub-columns per column (offsets -1, 0, +1). */
        constexpr int kLadderSub = 3;
        /** Shifted forcing: spacing in solar zenith angle of the solar
         *  transmissions its polynomials are fitted to [rad]. */
        constexpr double kForcingNodeStep = kPi / 180.0;
        /** Shifted forcing: largest solar zenith angle at the lowest point of
         *  a line of sight without a warning [rad].  Up to here degree 4 is
         *  within 0.5 % of the exact rotation in limb views; further round
         *  the transmission falls too steeply for a polynomial. */
        constexpr double kMaxForcingSza = 88.0 * kPi / 180.0;
        /** Diffuse rotation: solar zenith angle step of its central
         *  differences [rad]. */
        constexpr double kDiffuseShiftStep = kPi / 180.0;
        /** Diffuse rotation: highest degree of the forcing polynomials of
         *  the columns it differentiates (their forcing need not be as
         *  accurate as the solution's). */
        constexpr int kDiffuseForcingOrder = 2;

        /** The largest solar zenith angle at the lowest point (tangent point,
         *  ground or observer) of any ray [rad], 0 without rays.  The ends of
         *  a limb ray see the sun several degrees lower or higher. */
        double largest_sza_at_lowest_point(
            const std::vector<sasktran2::raytracing::TracedRay>& rays) {
            double smallest_cos = 1.0;
            for (const auto& ray : rays) {
                double lowest = std::numeric_limits<double>::infinity();
                double cos_sza = 1.0;
                for (const auto& layer : ray.layers) {
                    if (layer.entrance.radius() < lowest) {
                        lowest = layer.entrance.radius();
                        cos_sza = layer.cos_sza_entrance;
                    }
                    if (layer.exit.radius() < lowest) {
                        lowest = layer.exit.radius();
                        cos_sza = layer.cos_sza_exit;
                    }
                }
                smallest_cos = std::min(smallest_cos, cos_sza);
            }
            return std::acos(std::max(smallest_cos, -1.0));
        }

        /** Range in solar zenith angle either side of theta that a forcing
         *  polynomial is fitted over [rad].  Towards an overhead sun, where
         *  cos(SZA) hardly changes with the angle and the transmission is
         *  smooth, it widens to that of the longest flights (16 degrees), so
         *  that the polynomial is not extrapolated. */
        double forcing_half_width(int order, double theta) {
            const double x = std::cos(theta);
            return (0.5 + 1.5 * order) * (1.0 + 1.5 * x * x) * kPi / 180.0;
        }

        /** A least-squares polynomial in x = cos(SZA) about theta through
         *  values at the angles nodes: the coefficient of x^i is
         *  weights.row(i) . values + centre(i) * (value at theta), i = 0 ..
         *  order.  pinned: it passes through the value at theta; otherwise
         *  that value is not used (centre = 0).  The least-squares weights
         *  fall smoothly to zero at forcing_half_width() from theta, so the
         *  coefficients are smooth functions of theta. */
        void fit_forcing(const Eigen::VectorXd& nodes, double theta, int order,
                         bool pinned, Eigen::MatrixXd& weights,
                         Eigen::VectorXd& centre) {
            const double half_width = forcing_half_width(order, theta);
            const double x0 = std::cos(theta);
            const Eigen::ArrayXd offset = (nodes.array() - theta) / half_width;
            const Eigen::ArrayXd weight =
                (1.0 - offset.square()).max(0.0).pow(6.0);
            Eigen::ArrayXd x = nodes.array().cos() - x0;
            const double scale = (weight > 0.0).select(x.abs(), 0.0).maxCoeff();
            x /= scale;
            const int first = pinned ? 1 : 0;
            Eigen::MatrixXd basis(nodes.size(), order + 1 - first);
            for (int j = first; j <= order; ++j) {
                basis.col(j - first) = weight * x.pow(j);
            }
            const Eigen::MatrixXd inverse =
                basis.completeOrthogonalDecomposition().pseudoInverse() *
                weight.matrix().asDiagonal();
            // coefficients of ((x - x0) / scale)^j, then of x^i
            Eigen::MatrixXd local =
                Eigen::MatrixXd::Zero(order + 1, nodes.size());
            local.bottomRows(order + 1 - first) = inverse;
            Eigen::VectorXd local_centre = Eigen::VectorXd::Zero(order + 1);
            if (pinned) {
                local_centre = -local.rowwise().sum();
                local_centre(0) = 1.0;
            }
            weights.setZero(order + 1, nodes.size());
            centre.setZero(order + 1);
            for (int j = 0; j <= order; ++j) {
                double binomial = 1.0; // C(j, i)
                for (int i = j; i >= 0; --i) {
                    const double c =
                        binomial * std::pow(-x0, j - i) / std::pow(scale, j);
                    weights.row(i) += c * local.row(j);
                    centre(i) += c * local_centre(j);
                    binomial *= static_cast<double>(i) / (j - i + 1);
                }
            }
        }

        /** Ladder correction: the solar geometry of one solve column (a
         *  sub-column) and the two directions its gradient is taken along:
         *  the sub-column stencil (1D: away from the sun, 2D: off the
         *  plane) and, in 2D, along the plane (increasing horizontal
         *  angle).  cos and sin are of the direction's azimuth in the local
         *  solar frame (e_s, e_3 = up x e_s). */
        struct LadderPoint {
            double cot_sza = 0.0;
            double stencil_cos = 0.0;
            double stencil_sin = 0.0;
            double along_cos = 0.0;
            double along_sin = 0.0;
            /** arc length [rad] per radian of horizontal angle */
            double along_scale = 1.0;
            /** 1D: the sub-column lies past the subsolar point (signed SZA
             *  below zero).  Its field is kept in its column's solar frame,
             *  which is its own turned by pi: mode m times (-1)^m. */
            bool mirror = false;
            /** 1D: the sub-column is at the subsolar point, where cot(SZA)
             *  dF/dphi is replaced by its limit, d/dSZA of dF/dphi. */
            bool subsolar = false;
        };

        /** Where one traced layer samples the source table. */
        struct LayerSample {
            std::array<int, 2> alt_index{};
            std::array<double, 2> alt_weight{};
            int num_alt = 0;
            std::array<int, 2> sza_index{};
            std::array<double, 2> sza_weight{};
            int num_sza = 0;
            double mu = 0.0;  /**< propagation zenith cosine */
            double phi = 0.0; /**< propagation azimuth from the sunward
                                   horizontal */
            /** false for layers shorter than MINIMUM_SHELL_SIZE_M, which
             *  attenuate but have no source */
            bool source = true;
        };

        struct GroundSample {
            bool hit = false;
            int index = -1; /**< row of ThreadStorage::ground */
            /** Geometry2D horizontal weights of the ground point (spatial
             *  surfaces); empty in 1D */
            std::vector<std::pair<int, double>> surface_weights;
            std::array<int, 2> sza_index{};
            std::array<double, 2> sza_weight{};
            int num_sza = 0;
            double mu = 1.0;  /**< zenith cosine of the reflected direction */
            double phi = 0.0; /**< its propagation azimuth (as LayerSample) */
        };

        /** The surface BRDF (I -> I) as a cosine series in the azimuth
         *  difference, at the directions the operator and the lines of
         *  sight need (ColumnOptics::brdf, brdf_solar):
         *  brdf[m](c_out, c_in), brdf_solar[m](c_out, column), and
         *  los[m](i, c) = pi (1 + delta_m0) w_c mu_c rho_m(mu_c, mu_i), the
         *  weights of ground[m](c) in the diffuse radiance reflected into
         *  ground-hitting line of sight i (before cos(m phi_i)). */
        struct SurfaceExpansion {
            std::vector<Eigen::MatrixXd> brdf;
            std::vector<Eigen::MatrixXd> brdf_solar;
            std::vector<Eigen::MatrixXd> los;
        };

        /** table[column][m](level, (l - m) * S_m + s) */
        using Table = std::vector<std::vector<Eigen::MatrixXd>>;

        struct ThreadStorage {
            ColumnOptics optics;
            std::unique_ptr<ColumnOperator> op;
            std::vector<ColumnSolution> solutions;
            /** [level, beam] to the solar zenith angles m_beam_cos_sza: the
             *  solve columns, then the nodes of the forcing fits */
            Eigen::MatrixXd transmission;
            /** curved_column_forcing_order > 0: forcing_shift() of them */
            ColumnOperator::ForcingShift shift;
            /** coefficients[column][m](level, (l - m) * S_m + s) =
             *  (ssa B_l psi_l^m)_s, S_m = op->num_components(m) */
            Table coefficients;
            /** [ground line of sight, column]: diffuse radiance the surface
             *  reflects into the ground-hitting lines of sight */
            Eigen::MatrixXd ground;
            /** the BRDF expansion, and with derivatives its derivative along
             *  each surface parameter */
            SurfaceExpansion surface;
            std::vector<SurfaceExpansion> d_surface;
            /** azimuth nodes and their projection onto the cosine modes:
             *  rho_m = sum_j rho(phi_j) project(j, m) */
            Eigen::VectorXd azimuth;
            Eigen::MatrixXd project;
            int num_legendre = 0;
            int wavelength = -1; /**< of the current tables */
            /** and the atmosphere they are of: its instance, revision and
             *  number of derivatives (current_tables()) */
            std::uint64_t atmosphere_id = 0;
            std::uint64_t atmosphere_revision = 0;
            int atmosphere_num_deriv = -1;
            /** P, R and T at the line-of-sight cosines (NSTOKES = 3), or
             *  P alone (NSTOKES = 1) */
            std::unique_ptr<GeneralisedRecurrence> functions;
            std::unique_ptr<PbarRecurrence> recurrence;
            /** Ladder correction: coefficients of the sine modes, shaped as
             *  coefficients; empty without the ladder.  The line-of-sight
             *  source adds sin(m phi_true) times them, phi_true = -phi. */
            Table sine;
            /** JVP: tangents of coefficients and ground, zero if
             *  zero_tangent */
            Table d_coefficients;
            Eigen::MatrixXd d_ground;
            bool zero_tangent = false;
            /** Geometry2D: what a column's build needs again for its
             *  adjoint: the Legendre rows filled, the operator's minimum
             *  order count and the surface modes */
            int num_used = 1;
            int min_legendre = 1;
            int surface_modes = 1;
            /** Geometry2D Jacobian: the table derivatives of every (line of
             *  sight, Stokes) pair at this wavelength, [native, losidx *
             *  NSTOKES + s], computed by the first line of sight that needs
             *  them (under adjoint_lock) */
            mutable Eigen::MatrixXd jacobian;
            mutable bool jacobian_ready = false;
            /** What every adjoint at this wavelength shares, prepared by the
             *  first ray thread that needs it (under adjoint_lock) */
            mutable ColumnOperator::AdjointWork adjoint_work;
            std::unique_ptr<std::mutex> adjoint_lock =
                std::make_unique<std::mutex>();
        };

        /** Per ray thread: VJP cotangents of the tables, and in Jacobian
         *  mode (1D) the layers of the line of sight being integrated. */
        struct RayStorage {
            Table coefficient_bar;
            Eigen::MatrixXd ground_bar; /**< shaped as ThreadStorage::ground */
            std::vector<int> layer_index;
            std::vector<double> layer_od;
        };

        template <int NSTOKES>
        class CurvedColumnSource final : public SourceTermInterface<NSTOKES> {
          public:
            CurvedColumnSource(
                const sasktran2::raytracing::RayTracerBase& raytracer,
                const sasktran2::Geometry1D& geometry)
                : m_raytracer(&raytracer), m_geometry(geometry),
                  m_atmosphere_altitudes(geometry.altitude_grid().grid()) {
                if (geometry.coordinates().geometry_type() !=
                    sasktran2::geometrytype::spherical) {
                    throw std::invalid_argument(
                        "curved_column multiple scatter source requires "
                        "spherical geometry");
                }
            }
#ifdef SKTRAN_RUST_SUPPORT
            /** Geometry2D: one local column per in-plane horizontal angle,
             *  with the optics, solar transmission and surface there. */
            CurvedColumnSource(
                const sasktran2::raytracing::RustRayTracer2D& raytracer,
                const sasktran2::Geometry2D& geometry)
                : m_raytracer_2d(&raytracer), m_geometry(geometry),
                  m_geometry_2d(&geometry),
                  m_atmosphere_altitudes(geometry.altitude_grid().grid()) {
                if (geometry.coordinates().geometry_type() !=
                    sasktran2::geometrytype::spherical) {
                    throw std::invalid_argument(
                        "curved_column multiple scatter source requires "
                        "spherical geometry");
                }
            }
#endif

            void initialize_config(const sasktran2::Config& config) override {
                m_ladder_orders = config.curved_column_ladder_orders();
                if (m_ladder_orders > 0 && NSTOKES != 1) {
                    throw std::invalid_argument(
                        "curved_column_ladder_orders requires num_stokes = 1");
                }
                m_num_sub = m_ladder_orders > 0 ? kLadderSub : 1;
                m_forcing_order = config.curved_column_forcing_order();
                if (m_forcing_order < 0 ||
                    m_forcing_order > ColumnOperator::kMaxForcingOrder) {
                    throw std::invalid_argument(
                        "curved_column_forcing_order must be from 0 to 4");
                }
                if (m_forcing_order > 0 && m_geometry_2d != nullptr) {
                    throw std::invalid_argument(
                        "curved_column_forcing_order requires Geometry1D");
                }
                m_diffuse_rotation = config.curved_column_diffuse_rotation();
                if (m_diffuse_rotation && m_forcing_order == 0) {
                    throw std::invalid_argument(
                        "curved_column_diffuse_rotation requires "
                        "curved_column_forcing_order > 0");
                }
                if (m_forcing_order > 0 && m_ladder_orders > 0) {
                    throw std::invalid_argument(
                        "curved_column_forcing_order and "
                        "curved_column_ladder_orders cannot be combined: the "
                        "ladder already contains the forcing shift");
                }
                set_levels(config.curved_column_altitude_grid_m());
                m_config = &config;
                m_thread_storage.resize(config.num_threads());
                m_ray_storage.resize(config.num_threads());
                m_slot_locks.resize(config.num_threads());
                for (auto& lock : m_slot_locks) {
                    if (!lock) {
                        lock = std::make_unique<std::mutex>();
                    }
                }
            }

            void initialize_geometry(
                const sasktran2::viewinggeometry::InternalViewingGeometry&
                    internal_viewing) override;

            // Every check of the atmosphere belongs here, not in calculate():
            // calculate() runs inside the engine's wavelength-parallel loop,
            // where an escaping exception terminates the process (OpenMP) or
            // loses its message (Rust thread pool).  The engine has already
            // checked that extinction and ssa have one row per level.
            void initialize_atmosphere(
                const sasktran2::atmosphere::Atmosphere<NSTOKES>& atmosphere)
                override {
                const auto& surface = atmosphere.surface();
                if (m_geometry_2d == nullptr &&
                    surface.has_spatial_lambertian_albedo()) {
                    throw std::invalid_argument(
                        "curved_column multiple scatter source requires a "
                        "horizontally uniform surface albedo");
                }
                if (m_diffuse_rotation && atmosphere.num_deriv() > 0) {
                    throw std::invalid_argument(
                        "curved_column_diffuse_rotation does not support "
                        "derivatives; construct the atmosphere with "
                        "calculate_derivatives=False");
                }
                if (m_ladder_orders > 0 && atmosphere.num_deriv() > 0) {
                    throw std::invalid_argument(
                        "curved_column_ladder_orders does not support "
                        "derivatives; construct the atmosphere with "
                        "calculate_derivatives=False");
                }
                if (atmosphere.storage().leg_coeff.dimension(0) < 1) {
                    throw std::invalid_argument(
                        "curved_column multiple scatter source requires at "
                        "least one Legendre coefficient");
                }
                // Delta-M (Atmosphere::apply_delta_m_scaling) has divided the
                // stored moments by 1 - f; f >= 1 leaves nothing to scatter
                // diffusely.
                const auto& storage = atmosphere.storage();
                if (storage.applied_f_order > 0 &&
                    !(storage.f.array() < 1.0).all()) {
                    throw std::invalid_argument(
                        "curved_column multiple scatter source requires a "
                        "delta-M fraction f < 1");
                }
                m_atmosphere = &atmosphere;
            }

            void calculate(const sasktran2::WavelengthBlock<>& block,
                           int threadidx) override;

            // integrated_source() uses its own layer samples, not the
            // integrator's grid weights, in either geometry.
            bool supports_geometry_dimension(int dimension) const override {
                return dimension == (m_geometry_2d == nullptr ? 1 : 2);
            }

            // calculate() and the line-of-sight hooks use block.start and
            // lane 0 only.
            int maximum_wavelength_block_size() const override { return 1; }

            void integrated_source(
                const sasktran2::WavelengthBlock<>& block, int losidx,
                int layeridx, int wavel_threadidx, int threadidx,
                const sasktran2::raytracing::TracedLayer& layer,
                const sasktran2::raytracing::GridWeightStencilView&
                    entrance_weights,
                const sasktran2::raytracing::GridWeightStencilView&
                    exit_weights,
                const sasktran2::WavelengthBlockODView& shell_od,
                sasktran2::WavelengthBlockDual<NSTOKES>& block_source,
                typename SourceTermInterface<NSTOKES>::IntegrationDirection
                    direction) const override;

            void end_of_ray_source(const sasktran2::WavelengthBlock<>& block,
                                   int losidx, int wavel_threadidx,
                                   int threadidx,
                                   sasktran2::WavelengthBlockDual<NSTOKES>&
                                       block_source) const override;

            /** Jacobian mode: the derivatives of the tables, which depend
             *  on the whole atmosphere, enter here.  1D: through one adjoint
             *  per Stokes component, from the layers integrated_source
             *  recorded.  2D: from jacobian_2d(), which the first line of
             *  sight of a wavelength runs for all of them.  Nothing is
             *  attenuated after this hook. */
            void start_of_ray_source(const sasktran2::WavelengthBlock<>& block,
                                     int losidx, int wavel_threadidx,
                                     int threadidx,
                                     sasktran2::WavelengthBlockDual<NSTOKES>&
                                         block_source) const override;

            /** Every mode, except with the ladder or the diffuse rotation
             *  (no derivatives). */
            bool supports_linearization(
                sasktran2::LinearizationMode) const override {
                return m_ladder_orders == 0 && !m_diffuse_rotation;
            }

            void calculate_jvp(
                const sasktran2::WavelengthBlock<>& block, int threadidx,
                Eigen::Ref<const Eigen::VectorXd> native_tangent) override;

            void calculate_vjp(const sasktran2::WavelengthBlock<>& block,
                               int threadidx) override;

            void finalize_vjp(
                const sasktran2::WavelengthBlock<>& block, int threadidx,
                Eigen::Ref<Eigen::MatrixXd> native_gradient) const override;

            void integrated_source_jvp(
                int wavelength, int losidx, int layeridx, int wavel_threadidx,
                int threadidx, const sasktran2::raytracing::TracedLayer& layer,
                const sasktran2::raytracing::GridWeightStencilView&,
                const sasktran2::raytracing::GridWeightStencilView&,
                const sasktran2::WavelengthBlockODView& shell_od,
                Eigen::Ref<const Eigen::VectorXd> native_tangent,
                sasktran2::RadianceJVP<NSTOKES>& radiance) const override;

            void end_of_ray_source_jvp(
                int wavelength, int losidx, int wavel_threadidx, int threadidx,
                Eigen::Ref<const Eigen::VectorXd> native_tangent,
                sasktran2::RadianceJVP<NSTOKES>& radiance) const override;

            void start_of_ray_source_jvp(
                int, int, int, int, Eigen::Ref<const Eigen::VectorXd>,
                sasktran2::RadianceJVP<NSTOKES>&) const override {}

            void integrated_source_vjp(
                int wavelength, int losidx, int layeridx, int wavel_threadidx,
                int threadidx, const sasktran2::raytracing::TracedLayer& layer,
                const sasktran2::raytracing::GridWeightStencilView&,
                const sasktran2::raytracing::GridWeightStencilView&,
                const sasktran2::WavelengthBlockODView& shell_od,
                const Eigen::Vector<double, NSTOKES>& value_before,
                Eigen::Vector<double, NSTOKES>& cotangent,
                Eigen::Ref<Eigen::VectorXd> native_gradient) const override;

            void end_of_ray_source_vjp(
                int wavelength, int losidx, int wavel_threadidx, int threadidx,
                const Eigen::Vector<double, NSTOKES>& value_before,
                Eigen::Vector<double, NSTOKES>& cotangent,
                Eigen::Ref<Eigen::VectorXd> native_gradient) const override;

            void start_of_ray_source_vjp(
                int, int, int, int, const Eigen::Vector<double, NSTOKES>&,
                Eigen::Vector<double, NSTOKES>&,
                Eigen::Ref<Eigen::VectorXd>) const override {}

          private:
            Eigen::Matrix<double, NSTOKES, 1>
            source_value(const ThreadStorage& storage, const Table& table,
                         const LayerSample& sample) const;
            /** source_value() of table and of d_table (without the ladder's
             *  sine modes), sharing the angular functions. */
            void
            source_values(const ThreadStorage& storage, const Table& table,
                          const Table& d_table, const LayerSample& sample,
                          Eigen::Matrix<double, NSTOKES, 1>& value,
                          Eigen::Matrix<double, NSTOKES, 1>& d_value) const;
            /** Adds weight^T dJ/dtable at the sample to table_bar.  With
             *  only_column >= 0, table_bar has that column alone and the
             *  sample's other columns are skipped.  If value is not null it
             *  is set to source_value() of the coefficients. */
            void source_value_adjoint(
                const ThreadStorage& storage, const LayerSample& sample,
                const Eigen::Matrix<double, NSTOKES, 1>& weight,
                Table& table_bar, int only_column = -1,
                Eigen::Matrix<double, NSTOKES, 1>* value = nullptr) const;
            /** Calls visit(m, lm, components, p, r, t, cos(m phi), sin(m
             *  phi)) for every mode m of the sample's direction, with the
             *  angular functions of orders m .. num_legendre - 1 (r and t
             *  with NSTOKES = 3). */
            template <typename Visit>
            void visit_modes(const ThreadStorage& storage,
                             const LayerSample& sample, Visit&& visit) const;
            /** Mode m's term of source_value(), and of the sine modes'
             *  if sine is not null. */
            static void
            add_mode_value(const Table& table, const Table* sine,
                           const LayerSample& sample, int m, int lm,
                           int components, const double* p, const double* r,
                           const double* t, double cos_m, double sin_m,
                           Eigen::Matrix<double, NSTOKES, 1>& value);
            /** Mode m's term of source_value_adjoint(). */
            static void
            add_mode_adjoint(const LayerSample& sample, int m, int lm,
                             int components, const double* p, const double* r,
                             const double* t, double cos_m, double sin_m,
                             const Eigen::Matrix<double, NSTOKES, 1>& weight,
                             Table& table_bar, int only_column);
            /** The angular functions of storage.num_legendre orders. */
            static void prepare_functions(ThreadStorage& storage);
            /** Highest Legendre order (plus one) whose derivative is not
             *  zero at this wavelength anywhere in the atmosphere, at most
             *  num_used. */
            int derivative_orders(int wavelidx, int num_used) const;
            /** Legendre orders the operator optics have: those stored, or
             *  the delta-M order (the truncated phase matrix). */
            int num_used_orders() const;
            /** Moment c (a1, a2, a3, b1) of order l at location p as
             *  fill_optics() uses it (delta-M truncated), and its derivative
             *  along scattering group g. */
            double truncated_moment(int c, int l, int p, int wavelidx) const;
            double truncated_moment_derivative(int c, int l, int p,
                                               int wavelidx, int g) const;
            /** The forcing polynomials m_forcing_fit or m_diffuse_fit make
             *  of the transmission and the surface at the beams (as
             *  ThreadStorage), for num_modes surface modes: linear in either.
             *  An empty brdf_solar is a black surface. */
            ColumnOperator::ForcingShift
            forcing_shift(const std::vector<Eigen::MatrixXd>& fit,
                          const Eigen::MatrixXd& transmission,
                          const std::vector<Eigen::MatrixXd>& brdf_solar,
                          int num_modes) const;
            /** Transpose of its tangent for m_forcing_fit at the tables of
             *  storage. */
            void forcing_shift_adjoint(
                const ThreadStorage& storage,
                const ColumnOperator::ForcingShift& shift_bar,
                Eigen::MatrixXd& transmission_bar,
                std::vector<Eigen::MatrixXd>& brdf_solar_bar) const;
            /** Tangent of the optics and of the solar transmission along a
             *  native tangent; brdf_solar at every beam. */
            void optics_tangent(const ThreadStorage& storage, int wavelidx,
                                Eigen::Ref<const Eigen::VectorXd> tangent,
                                ColumnOptics& d_optics,
                                Eigen::MatrixXd& d_transmission) const;
            /** Pulls cotangents of the tables back to the native
             *  parameters, one set per column of native_gradient, adding to
             *  it.  The sets share one operator adjoint. */
            void
            table_adjoint(const ThreadStorage& storage, int wavelidx,
                          const std::vector<Table>& coefficient_bar,
                          const std::vector<Eigen::MatrixXd>& ground_bar,
                          Eigen::Ref<Eigen::MatrixXd> native_gradient) const;
            /** The BRDF expansion at this wavelength (deriv < 0), or that
             *  of its derivative along surface parameter deriv, for
             *  num_modes modes: expand_core() for every beam and
             *  expand_los(). */
            void expand_surface(ThreadStorage& storage, int wavelidx, int deriv,
                                int num_modes,
                                SurfaceExpansion& expansion) const;
            /** Azimuth nodes and their projection for num_modes modes. */
            void prepare_azimuth(ThreadStorage& storage, int num_modes) const;
            /** brdf (core x core) and brdf_solar (core x cos_sza.size()) of
             *  the surface at horizontal weights (empty: uniform). */
            void expand_core(const ThreadStorage& storage, int wavelidx,
                             int deriv, int num_modes,
                             const std::vector<std::pair<int, double>>& weights,
                             const Eigen::VectorXd& cos_sza,
                             std::vector<Eigen::MatrixXd>& brdf,
                             std::vector<Eigen::MatrixXd>& brdf_solar) const;
            /** los of SurfaceExpansion, each line of sight with the surface
             *  at its own ground point. */
            void expand_los(const ThreadStorage& storage, int wavelidx,
                            int deriv, int num_modes,
                            std::vector<Eigen::MatrixXd>& los) const;
            /** The levels (Config::curved_column_altitude_grid_m(), empty
             *  for the atmosphere's grid) and m_level_weights. */
            void set_levels(const std::vector<double>& altitude_grid_m);
            /** The atmosphere locations that make up level j, with their
             *  weights: its altitudes (m_level_weights) and, in 2D, the
             *  horizontal weights (null in 1D). */
            void level_locations(
                int j, const std::vector<std::pair<int, double>>* weights,
                std::vector<std::pair<int, double>>& locations) const;
            /** The same for altitude a of the atmosphere grid, the
             *  operator's extinction altitudes. */
            void altitude_locations(
                int a, const std::vector<std::pair<int, double>>* weights,
                std::vector<std::pair<int, double>>& locations) const;
            /** The operator optics from the atmosphere storage: the
             *  extinction on the atmosphere's altitude grid, the
             *  single-scatter albedo and moments at the levels, both
             *  interpolated in horizontal angle with weights (2D; null in
             *  1D).  Where a level takes several locations (between the
             *  atmosphere's altitudes, or in 2D) its ssa and moments are
             *  weighted by scattering, so that it scatters what the
             *  atmosphere there scatters. */
            void fill_optics(
                ColumnOptics& optics, int wavelidx, int num_used,
                const std::vector<std::pair<int, double>>* weights) const;
            /** calculate() into storage, whichever geometry and method. */
            void calculate_tables(ThreadStorage& storage, int wavelidx);
            /** calculate() for Geometry2D: one build per column.  With a
             *  native tangent also the tangents of the tables (JVP). */
            void calculate_2d(
                ThreadStorage& storage, int wavelidx, int num_used,
                const Eigen::Ref<const Eigen::VectorXd>* tangent = nullptr);
            /** Geometry2D: fills optics (with the surface) of column k and
             *  builds the operator on it, with derivative tables or not. */
            void build_column(const ThreadStorage& storage, int wavelidx, int k,
                              bool derivative_tables,
                              ColumnOptics& optics) const;
            /** Geometry2D: the surface parameters column k's BRDF depends
             *  on (a spatial albedo: the nodes in its weights). */
            std::vector<int> column_surface_derivatives(int k) const;
            /** Tangent of the optics fill_optics() makes with weights
             *  along a native tangent, without the surface. */
            void column_optics_tangent(
                const std::vector<std::pair<int, double>>* weights,
                int wavelidx, const ColumnOptics& optics,
                Eigen::Ref<const Eigen::VectorXd> tangent,
                ColumnOptics& d_optics) const;
            /** Adds the native cotangent of those optics (extinction, ssa
             *  and moments of gradient) to native. */
            void column_optics_adjoint(
                const std::vector<std::pair<int, double>>* weights,
                int wavelidx, const ColumnOptics& optics,
                const ColumnOptics& gradient,
                Eigen::Ref<Eigen::VectorXd> native) const;
            /** Geometry2D: pulls cotangents of column k's table (bars[g],
             *  per mode) and of its ground radiance (ground_bar.col(g), per
             *  ground line of sight) back to the native parameters, adding
             *  to native.col(g), through one adjoint of the operator, which
             *  must be built on optics (build_column with derivative
             *  tables).  work, if not null, is prepare_adjoint() of it.
             *  Leaves out the surface's direct term (surface_los_term). */
            void column_adjoint(
                const ThreadStorage& storage, int wavelidx, int k,
                const ColumnOptics& optics,
                const std::vector<ColumnSolution>& solution,
                const ColumnOperator::AdjointWork* work,
                const std::vector<const std::vector<Eigen::MatrixXd>*>& bars,
                const Eigen::MatrixXd& ground_bar,
                Eigen::Ref<Eigen::MatrixXd> native) const;
            /** sum_m cos(m phi_i) d_los[m].row(i) . ground[k][m] for
             *  surface parameter d: the derivative of ground(i, k) through
             *  the BRDF at line of sight i's own ground point. */
            double surface_los_term(const ThreadStorage& storage, int d, int i,
                                    int k) const;
            /** Geometry2D Jacobian: fills storage.jacobian. */
            void jacobian_2d(const ThreadStorage& storage, int wavelidx) const;
            /** calculate() with the ladder correction, 1D and 2D. */
            void calculate_ladder(ThreadStorage& storage, int wavelidx,
                                  int num_used);
            /** The streaming source E = -B F of the sub-columns of column k
             *  from the node radiance of every column (cosine and sine modes,
             *  [column][m](slot, sub-column)): source[m](slot, 2 * J) with
             *  the cosine sub-columns first. */
            void ladder_source(int k,
                               const std::vector<std::vector<RowMatrix>>& cos,
                               const std::vector<std::vector<RowMatrix>>& sin,
                               const std::vector<int>& legendre,
                               const Eigen::VectorXd& streaming,
                               std::vector<RowMatrix>& source) const;
            /** reflect() of sine-mode ground radiance: adds
             *  sin(m phi_true) los[m].row(i) . ground[k][m], phi_true = -phi */
            void reflect_sine(const std::vector<Eigen::MatrixXd>& los,
                              const std::vector<ColumnSolution>& solutions,
                              Eigen::MatrixXd& out) const;
            /** out(i, k) = sum_m cos(m phi_i) los[m].row(i) . ground[k][m]
             *  over the modes of the solutions, added to out */
            void reflect(const std::vector<Eigen::MatrixXd>& los,
                         const std::vector<ColumnSolution>& solutions,
                         Eigen::MatrixXd& out) const;
            /** The storage of thread threadidx for a calculation of
             *  wavelidx.  A wavelength's tables follow it from thread to
             *  thread: if another thread's slot holds them, the two slots
             *  are swapped.  The engines that share one pool of workers
             *  between their wavelengths (OrbitalPlaneEngine's groups) hand
             *  a wavelength to any worker, and otherwise every worker would
             *  keep a copy of the tables (and of the operator) and a later
             *  calculation could rarely reuse them (current_tables()).
             *
             *  Slots change hands only under m_slot_locks, as do the
             *  stamps (stamp_tables()).  A claimed slot is stamped with
             *  its thread's wavelength, or -1 if it is to be computed, and
             *  no other thread of the same calculation needs that
             *  wavelength, so no claimed slot is taken. */
            ThreadStorage& claim_storage(int threadidx, int wavelidx) {
                ThreadStorage& own = m_thread_storage[threadidx];
                {
                    std::lock_guard<std::mutex> lock(*m_slot_locks[threadidx]);
                    if (own.wavelength == wavelidx) {
                        return own;
                    }
                }
                const int num_slots = static_cast<int>(m_slot_locks.size());
                for (int slot = 0; slot < num_slots; ++slot) {
                    if (slot == threadidx) {
                        continue;
                    }
                    std::scoped_lock both(*m_slot_locks[threadidx],
                                          *m_slot_locks[slot]);
                    if (own.wavelength == wavelidx) {
                        return own; // swapped in by another thread
                    }
                    if (m_thread_storage[slot].wavelength == wavelidx) {
                        std::swap(own, m_thread_storage[slot]);
                        return own;
                    }
                }
                // no slot has the tables: compute them in this one
                stamp_tables(threadidx, -1);
                return own;
            }
            /** Stamps the slot's tables as those of wavelidx and the
             *  current atmosphere, or with -1 as of none. */
            void stamp_tables(int threadidx, int wavelidx) {
                std::lock_guard<std::mutex> own(*m_slot_locks[threadidx]);
                ThreadStorage& storage = m_thread_storage[threadidx];
                storage.wavelength = wavelidx;
                storage.atmosphere_id = m_atmosphere->instance_id();
                storage.atmosphere_revision = m_atmosphere->revision();
                storage.atmosphere_num_deriv = m_atmosphere->num_deriv();
            }
            /** True if the storage's tables are those of wavelidx and the
             *  current atmosphere: one whose native state is unchanged
             *  (Atmosphere::revision(), which users of the raw storage
             *  must advance with mark_changed()).  Revision 0 is never
             *  current: an atmosphere that is not tracked (raw storage
             *  changed in place) is recomputed, as for successive orders. */
            bool current_tables(const ThreadStorage& storage,
                                int wavelidx) const {
                return m_atmosphere->revision() != 0 &&
                       storage.wavelength == wavelidx &&
                       storage.atmosphere_id == m_atmosphere->instance_id() &&
                       storage.atmosphere_revision ==
                           m_atmosphere->revision() &&
                       storage.atmosphere_num_deriv ==
                           m_atmosphere->num_deriv();
            }
            void check_wavelength(const ThreadStorage& storage,
                                  int wavelidx) const {
                if (storage.wavelength != wavelidx) {
                    throw std::logic_error(
                        "curved_column source tables are for another "
                        "wavelength");
                }
            }
            /** Pads every column of table to max_legendre modes and
             *  orders with zeros: (l - m) * S_m + s puts the higher orders
             *  last. */
            static void pad_table(Table& table, int max_legendre,
                                  int num_levels) {
                for (auto& column : table) {
                    const int have = static_cast<int>(column.size());
                    column.resize(max_legendre);
                    for (int m = 0; m < max_legendre; ++m) {
                        const int components =
                            NSTOKES == 1 ? 1 : (m == 0 ? 2 : 3);
                        const int cols = (max_legendre - m) * components;
                        if (m >= have) {
                            column[m].setZero(num_levels, cols);
                        } else if (column[m].cols() < cols) {
                            const Eigen::Index old = column[m].cols();
                            column[m].conservativeResize(num_levels, cols);
                            column[m].rightCols(cols - old).setZero();
                        }
                    }
                }
            }
            static void zero_like(const Table& shape, Table& table) {
                table.resize(shape.size());
                for (size_t k = 0; k < shape.size(); ++k) {
                    table[k].resize(shape[k].size());
                    for (size_t m = 0; m < shape[k].size(); ++m) {
                        table[k][m].setZero(shape[k][m].rows(),
                                            shape[k][m].cols());
                    }
                }
            }

            const sasktran2::raytracing::RayTracerBase* m_raytracer = nullptr;
#ifdef SKTRAN_RUST_SUPPORT
            const sasktran2::raytracing::RustRayTracer2D* m_raytracer_2d =
                nullptr;
#endif
            const sasktran2::Geometry& m_geometry;
            /** null for Geometry1D */
            const sasktran2::Geometry2D* m_geometry_2d = nullptr;
            /** The atmosphere's altitude grid, the levels, and per level
             *  its (atmosphere altitude, weight) pairs: one (j, 1) each
             *  when the levels are the atmosphere's. */
            Eigen::VectorXd m_atmosphere_altitudes;
            Eigen::VectorXd m_altitudes;
            std::vector<std::vector<std::pair<int, double>>> m_level_weights;
            bool m_own_levels = false;
            const sasktran2::Config* m_config = nullptr;
            const sasktran2::atmosphere::Atmosphere<NSTOKES>* m_atmosphere =
                nullptr;

            std::unique_ptr<RaySet> m_rays;
            /** What the columns are interpolated in: cos(SZA) in 1D, the
             *  horizontal angle in 2D.  LayerSample and GroundSample
             *  sza_index and sza_weight are weights on it. */
            std::unique_ptr<sasktran2::grids::Grid> m_column_grid;
            /** cos(SZA) of each column */
            Eigen::VectorXd m_column_cos_sza;
            /** 2D: horizontal weights of each column's optics and surface */
            std::vector<std::vector<std::pair<int, double>>> m_column_weights;
            /** cos(SZA) of the beams, the solar zenith angles the direct
             *  sunlight is needed at: the solve columns (m_sub_cos_sza),
             *  then the nodes of the forcing fits. */
            Eigen::VectorXd m_beam_cos_sza;
            /** Rows: level + beam * num_levels.  Maps extinction on the
             *  atmosphere grid to optical depth toward the sun. */
            Eigen::SparseMatrix<double, Eigen::RowMajor> m_solar_matrix;
            std::vector<bool> m_solar_shadow;
            /** Ladder correction: orders, sub-columns per column (1 without
             *  the ladder), cos(SZA) of every solve column (column k, sub j
             *  at k * m_num_sub + j; m_column_cos_sza without the ladder),
             *  their LadderPoint, and (2D) the horizontal angle of each
             *  column. */
            int m_ladder_orders = 0;
            int m_num_sub = 1;
            /** Finite-rotation corrections
             *  (Config::curved_column_forcing_order and
             *  curved_column_diffuse_rotation).  With order > 0, per degree
             *  i the fits [beam, column] of the forcing polynomials through
             *  the column's own beam and the nodes near it (fit_forcing());
             *  with the diffuse rotation also those [beam, 3 column + j] of
             *  its columns at m_diffuse_sza + (j - 1) kDiffuseShiftStep. */
            int m_forcing_order = 0;
            bool m_diffuse_rotation = false;
            std::vector<Eigen::MatrixXd> m_forcing_fit;
            Eigen::VectorXd m_diffuse_sza;
            std::vector<Eigen::MatrixXd> m_diffuse_fit;
            Eigen::VectorXd m_sub_cos_sza;
            std::vector<LadderPoint> m_ladder_points;
            Eigen::VectorXd m_column_angle;
            std::vector<std::vector<LayerSample>> m_layer_samples;
            std::vector<GroundSample> m_ground_samples;
            /** Geometry2D: per line of sight, the matrix of its layers'
             *  optical depths as the source integrator builds it
             *  (construct_od_matrix), and the columns its source reaches */
            std::vector<Eigen::SparseMatrix<double, Eigen::RowMajor>>
                m_los_od_matrix;
            std::vector<std::vector<int>> m_ray_columns;
            /** losidx of each row of ThreadStorage::ground */
            std::vector<int> m_ground_los;
            std::vector<ThreadStorage> m_thread_storage;
            std::vector<std::unique_ptr<std::mutex>> m_slot_locks;
            mutable std::vector<RayStorage> m_ray_storage;
        };

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::initialize_geometry(
            const sasktran2::viewinggeometry::InternalViewingGeometry&
                internal_viewing) {
            // SourceTermInterface::flux only logs an error, so a flux request
            // would silently return no multiple scattering.
            if (!internal_viewing.flux_observers.empty()) {
                throw std::invalid_argument(
                    "curved_column multiple scatter source does not support "
                    "flux observers");
            }

            const auto& rays = internal_viewing.traced_rays;
            const Eigen::VectorXd& altitudes = m_altitudes;
            const int num_levels = static_cast<int>(altitudes.size());
            const auto& coordinates = m_geometry.coordinates();
            const double earth_radius = coordinates.earth_radius();
            const Eigen::Vector3d& sun = coordinates.sun_unit();

            // 1. Ray set.  RaySet wants altitudes above the surface.
            m_rays = std::make_unique<RaySet>(
                earth_radius + altitudes(0),
                (altitudes.array() - altitudes(0)).matrix(), kNumCore,
                kTangentStride);

            // 2. Columns.  num_do_sza of them over what the lines of sight
            //    see, linear in the column variable, and one where that
            //    range is empty or a point.
            const int num_sza = m_config->num_do_sza();
            Eigen::VectorXd column_values;
            // Geometry2D: unit vectors to the columns
            std::vector<Eigen::Vector3d> column_unit;
            if (m_geometry_2d == nullptr) {
                // cos(SZA), as DOSource::generate_sza_grid
                // (cpp/lib/sktran_disco/source_term/do_source.cpp:61-92),
                // except that rays which all see one cos(SZA) (a nadir view)
                // get one column at it instead of a grid with zero spacing,
                // and rays without layers (min > max) one column at the
                // reference point.
                const std::pair<double, double> min_max_cos_sza =
                    sasktran2::raytracing::min_max_cos_sza_of_all_rays(rays);
                const double cos_sza_spread =
                    min_max_cos_sza.second - min_max_cos_sza.first;
                if (num_sza == 1 || cos_sza_spread < 0.0) {
                    column_values.resize(1);
                    column_values(0) = coordinates.cos_sza_at_reference();
                } else if (cos_sza_spread < kMinCosSzaSpread) {
                    column_values.resize(1);
                    column_values(0) =
                        0.5 * (min_max_cos_sza.first + min_max_cos_sza.second);
                } else {
                    column_values = Eigen::ArrayXd::LinSpaced(
                        num_sza, min_max_cos_sza.first, min_max_cos_sza.second);
                }
                m_column_cos_sza = column_values;
                m_column_weights.clear();
            } else {
                // Horizontal angle in the plane of the 2D atmosphere, over
                // the layer ends and the ground points.  Every column has the
                // optics, surface and solar zenith angle of its own place.
                double lo = std::numeric_limits<double>::infinity();
                double hi = -lo;
                auto extend = [&](const sasktran2::Location& location) {
                    const double angle =
                        m_geometry_2d->horizontal_angle_at(location);
                    lo = std::min(lo, angle);
                    hi = std::max(hi, angle);
                };
                for (const auto& ray : rays) {
                    for (const auto& layer : ray.layers) {
                        extend(layer.entrance);
                        extend(layer.exit);
                    }
                    if (ray.ground_is_hit && ray.layers.empty()) {
                        extend(ray.observer_and_look.observer);
                    }
                }
                int count = num_sza;
                if (m_ladder_orders > 0) {
                    // the gradient along the plane needs neighbours, also
                    // when the lines of sight cross the plane
                    count = std::max(count, 3);
                    if (hi < lo) {
                        lo = 0.0;
                        hi = 0.0;
                    }
                    if (hi - lo < 2.0 * kLadderStep) {
                        const double middle = 0.5 * (lo + hi);
                        lo = middle - kLadderStep;
                        hi = middle + kLadderStep;
                    }
                }
                if (count == 1 || hi < lo) {
                    column_values.setZero(1); // the reference point
                } else if (hi - lo < kMinAngleSpread) {
                    column_values.setConstant(1, 0.5 * (lo + hi));
                } else {
                    column_values = Eigen::ArrayXd::LinSpaced(count, lo, hi);
                }
                const int num_columns = static_cast<int>(column_values.size());
                m_column_cos_sza.resize(num_columns);
                m_column_weights.resize(num_columns);
                column_unit.resize(num_columns);
                for (int k = 0; k < num_columns; ++k) {
                    column_unit[k] = coordinates.unit_vector_from_angles(
                        column_values(k), 0);
                    m_column_cos_sza(k) = column_unit[k].dot(sun);
                    sasktran2::Location location;
                    location.position =
                        (earth_radius + altitudes(0)) * column_unit[k];
                    m_geometry_2d->assign_horizontal_interpolation_weights(
                        location, m_column_weights[k]);
                }
            }
            m_column_grid = std::make_unique<sasktran2::grids::Grid>(
                Eigen::VectorXd(column_values),
                sasktran2::grids::gridspacing::constant,
                sasktran2::grids::outofbounds::extend,
                sasktran2::grids::interpolation::linear);
            const int num_columns = static_cast<int>(column_values.size());

            // 3. Solve columns: the columns themselves, or with the ladder
            //    kLadderSub sub-columns each at offsets -1, 0, +1 times
            //    kLadderStep: in solar zenith angle (1D, away from the sun)
            //    or rotated off the plane (2D).  Solve column c = k * J + j.
            const int num_sub = m_num_sub;
            const int num_solve = num_columns * num_sub;
            m_sub_cos_sza.resize(num_solve);
            m_ladder_points.assign(num_solve, LadderPoint{});
            m_column_angle = column_values;
            Eigen::Vector3d normal = Eigen::Vector3d::Zero();
            if (m_geometry_2d != nullptr) {
                normal = coordinates.reference_y().normalized();
            }
            std::vector<Eigen::Vector3d> sub_unit(num_solve);
            for (int k = 0; k < num_columns; ++k) {
                for (int j = 0; j < num_sub; ++j) {
                    const int c = k * num_sub + j;
                    const double offset =
                        num_sub == 1 ? 0.0 : (j - num_sub / 2) * kLadderStep;
                    LadderPoint& point = m_ladder_points[c];
                    if (m_geometry_2d == nullptr) {
                        // signed SZA along the column's great circle through
                        // the subsolar point: below zero is past it
                        const double sza =
                            std::acos(std::clamp(column_values(k), -1.0, 1.0)) +
                            offset;
                        m_sub_cos_sza(c) =
                            offset == 0.0 ? column_values(k) : std::cos(sza);
                        point.mirror = sza < 0.0;
                        if (std::abs(std::sin(sza)) < 1e-6) {
                            point.subsolar = true;
                        } else {
                            point.cot_sza = std::cos(sza) / std::sin(sza);
                        }
                        // increasing offset moves away from the sun, -e_s
                        point.stencil_cos = -1.0;
                        continue;
                    }
                    // P = cos(nu) U(alpha) + sin(nu) n
                    const Eigen::Vector3d& u = column_unit[k];
                    const double h = 1e-6;
                    const Eigen::Vector3d along =
                        (coordinates.unit_vector_from_angles(
                             column_values(k) + h, 0) -
                         coordinates.unit_vector_from_angles(
                             column_values(k) - h, 0))
                            .normalized();
                    const Eigen::Vector3d position =
                        (std::cos(offset) * u + std::sin(offset) * normal)
                            .normalized();
                    const Eigen::Vector3d off =
                        -std::sin(offset) * u + std::cos(offset) * normal;
                    sub_unit[c] = position;
                    const double cos_sza = position.dot(sun);
                    m_sub_cos_sza(c) = cos_sza;
                    const Eigen::Vector3d horizontal = sun - cos_sza * position;
                    const double sin_sza = horizontal.norm();
                    point.along_scale = std::cos(offset);
                    if (sin_sza < 1e-6) {
                        continue; // sun overhead: no solar frame
                    }
                    const Eigen::Vector3d e_s = horizontal / sin_sza;
                    const Eigen::Vector3d e_3 = position.cross(e_s);
                    point.cot_sza = cos_sza / sin_sza;
                    point.stencil_cos = off.dot(e_s);
                    point.stencil_sin = off.dot(e_3);
                    point.along_cos = along.dot(e_s);
                    point.along_sin = along.dot(e_3);
                }
            }

            // 3b. Finite-rotation corrections (1D, so without sub-columns):
            //     the forcing polynomials are fitted on a grid of solar
            //     zenith angles covering every fit.
            Eigen::VectorXd nodes;
            Eigen::VectorXd column_sza;
            if (m_forcing_order > 0 && m_geometry_2d == nullptr) {
                const double lowest_sun = largest_sza_at_lowest_point(rays);
                // the rays' angles are rounded: not at the limit itself
                if (lowest_sun > kMaxForcingSza + 1e-6) {
                    spdlog::warn(
                        "curved_column_forcing_order > 0 is not accurate for "
                        "solar zenith angles above {:.0f} degrees and can even "
                        "give negative multiple scatter; at the lowest point "
                        "of the lines of sight it is up to {:.2f} degrees",
                        kMaxForcingSza * 180.0 / kPi, lowest_sun * 180.0 / kPi);
                }
                column_sza = m_column_cos_sza.array().max(-1.0).min(1.0).acos();
                // The correction is evaluated at least two steps from an
                // overhead sun, where the solar azimuth is undefined; it is
                // smooth and small there.
                m_diffuse_sza = column_sza.array()
                                    .max(2.0 * kDiffuseShiftStep)
                                    .min(kPi - 2.0 * kDiffuseShiftStep);
                double lowest = kPi;
                double highest = 0.0;
                auto cover = [&](double theta) {
                    const double half_width =
                        forcing_half_width(m_forcing_order, theta);
                    lowest = std::min(lowest, theta - half_width);
                    highest = std::max(highest, theta + half_width);
                };
                for (int k = 0; k < num_columns; ++k) {
                    cover(column_sza(k));
                    if (m_diffuse_rotation) {
                        cover(m_diffuse_sza(k) - kDiffuseShiftStep);
                        cover(m_diffuse_sza(k) + kDiffuseShiftStep);
                    }
                }
                const int last_node =
                    static_cast<int>(std::lround(kPi / kForcingNodeStep));
                const int first = std::max(
                    0, static_cast<int>(std::floor(lowest / kForcingNodeStep)));
                const int last = std::min(
                    last_node,
                    static_cast<int>(std::ceil(highest / kForcingNodeStep)));
                nodes.resize(last - first + 1);
                for (Eigen::Index i = 0; i < nodes.size(); ++i) {
                    nodes(i) = (first + i) * kForcingNodeStep;
                }
            }
            const int num_nodes = static_cast<int>(nodes.size());
            m_beam_cos_sza.resize(num_solve + num_nodes);
            m_beam_cos_sza << m_sub_cos_sza, nodes.array().cos().matrix();

            // 4. Solar geometry matrix for the points (level j, beam c), as
            //    SolarTransmissionTable::initialize_geometry
            //    (cpp/lib/solar/solartransmissiontable.cpp:546-590).
            //    Row index is j + c * num_levels.
            const int num_beams = static_cast<int>(m_beam_cos_sza.size());
            const int num_points = num_levels * num_beams;
            m_solar_shadow.assign(num_points, false);
            std::vector<Eigen::Triplet<double>> triplets;
            sasktran2::viewinggeometry::ViewingRay ray_to_sun;
            ray_to_sun.look_away = sun;
            sasktran2::raytracing::TracedRay traced_ray;
            for (int i = 0; i < num_points; ++i) {
                const int level = i % num_levels;
                const int c = i / num_levels;
                if (m_geometry_2d == nullptr) {
                    // as AltitudeSZASourceLocationInterpolator::grid_location
                    ray_to_sun.observer.position =
                        coordinates.solar_coordinate_vector(
                            m_beam_cos_sza(c), 0.0, altitudes(level));
                } else {
                    ray_to_sun.observer.position =
                        (earth_radius + altitudes(level)) * sub_unit[c];
                }
                // straight rays to the sun, no refraction
#ifdef SKTRAN_RUST_SUPPORT
                if (m_raytracer_2d != nullptr) {
                    m_raytracer_2d->trace_ray_optical_depth(ray_to_sun,
                                                            traced_ray);
                } else
#endif
                {
                    m_raytracer->trace_ray(ray_to_sun, traced_ray, false);
                }
                if (traced_ray.ground_is_hit) {
                    m_solar_shadow[i] = true;
                    continue;
                }
                for (size_t l = 0; l < traced_ray.layers.size(); ++l) {
                    const auto weights = traced_ray.optical_depth_weights(l);
                    for (std::size_t q = 0; q < weights.size(); ++q) {
                        triplets.emplace_back(i, weights[q].first,
                                              weights[q].second);
                    }
                }
            }
            m_solar_matrix.resize(num_points, m_geometry.size());
            m_solar_matrix.setFromTriplets(triplets.begin(), triplets.end());

            // 4b. The fits of the forcing polynomials.
            if (num_nodes > 0) {
                const int num_sub_fits = m_diffuse_rotation ? 3 : 0;
                m_forcing_fit.assign(
                    m_forcing_order + 1,
                    Eigen::MatrixXd::Zero(num_beams, num_columns));
                const int sub_order =
                    std::min(m_forcing_order, kDiffuseForcingOrder);
                m_diffuse_fit.assign(
                    sub_order + 1, Eigen::MatrixXd::Zero(
                                       num_beams, num_sub_fits * num_columns));
                Eigen::MatrixXd weights;
                Eigen::VectorXd centre;
                for (int k = 0; k < num_columns; ++k) {
                    fit_forcing(nodes, column_sza(k), m_forcing_order, true,
                                weights, centre);
                    for (int i = 0; i <= m_forcing_order; ++i) {
                        m_forcing_fit[i](k, k) = centre(i);
                        m_forcing_fit[i].col(k).tail(num_nodes) =
                            weights.row(i).transpose();
                    }
                    for (int j = 0; j < num_sub_fits; ++j) {
                        fit_forcing(nodes,
                                    m_diffuse_sza(k) +
                                        (j - 1) * kDiffuseShiftStep,
                                    sub_order, false, weights, centre);
                        for (int i = 0; i <= sub_order; ++i) {
                            m_diffuse_fit[i].col(3 * k + j).tail(num_nodes) =
                                weights.row(i).transpose();
                        }
                    }
                }
            }

            // 5. One sample per traced layer, with the same layer-mean
            //    quantities as DOSourceDiffuseStorage::geometry_interpolator
            //    (do_source_diffuse_storage.cpp:119-131).  The levels need
            //    not be evenly spaced.  In 2D the columns are interpolated
            //    at the horizontal angle of the layer's midpoint.
            auto column_weights = [&](const sasktran2::Location& location,
                                      double cos_sza, std::array<int, 2>& index,
                                      std::array<double, 2>& weight, int& num) {
                const double value =
                    m_geometry_2d == nullptr
                        ? cos_sza
                        : m_geometry_2d->horizontal_angle_at(location);
                m_column_grid->calculate_interpolation_weights(value, index,
                                                               weight, num);
            };
            m_layer_samples.resize(rays.size());
            m_ground_samples.assign(rays.size(), GroundSample{});
            m_ground_los.clear();
            sasktran2::grids::AltitudeGrid altitude_grid(
                Eigen::VectorXd(altitudes),
                sasktran2::grids::gridspacing::variable,
                sasktran2::grids::outofbounds::extend,
                sasktran2::grids::interpolation::linear);
            for (size_t i = 0; i < rays.size(); ++i) {
                const auto& ray = rays[i];
                m_layer_samples[i].resize(ray.layers.size());
                for (size_t j = 0; j < ray.layers.size(); ++j) {
                    const auto& layer = ray.layers[j];
                    LayerSample& sample = m_layer_samples[i][j];
                    const double altitude =
                        (layer.entrance.radius() + layer.exit.radius()) / 2.0 -
                        earth_radius;
                    const double cos_sza =
                        (layer.cos_sza_entrance + layer.cos_sza_exit) / 2.0;
                    // Circular mean: at relative azimuth pi the two ends can
                    // be +pi - eps and -pi + eps, whose plain mean is ~0.
                    const double azimuth =
                        layer.saz_entrance +
                        0.5 * std::remainder(
                                  layer.saz_exit - layer.saz_entrance, 2 * kPi);
                    sample.source =
                        layer.layer_distance >= MINIMUM_SHELL_SIZE_M;
                    sample.mu = -(layer.entrance.cos_zenith_angle(
                                      layer.average_look_away) +
                                  layer.exit.cos_zenith_angle(
                                      layer.average_look_away)) /
                                2.0;
                    sample.phi = kPi - azimuth;
                    altitude_grid.calculate_interpolation_weights(
                        altitude, sample.alt_index, sample.alt_weight,
                        sample.num_alt);
                    sasktran2::Location middle;
                    middle.position =
                        0.5 * (layer.entrance.position + layer.exit.position);
                    column_weights(middle, cos_sza, sample.sza_index,
                                   sample.sza_weight, sample.num_sza);
                }
                if (ray.ground_is_hit) {
                    // layers[0].entrance is the surface point; a ray that
                    // starts on the surface has no layers and its observer
                    // is the surface point.
                    GroundSample& ground = m_ground_samples[i];
                    double ground_cos_sza = 0.0;
                    double azimuth = 0.0;
                    const sasktran2::Location& point =
                        ray.layers.empty() ? ray.observer_and_look.observer
                                           : ray.layers[0].entrance;
                    if (ray.layers.empty()) {
                        // as the ray tracer's solar azimuth: of the look
                        // direction from the sun's, about the local vertical
                        const Eigen::Vector3d up = point.position.normalized();
                        const Eigen::Vector3d& look =
                            ray.observer_and_look.look_away;
                        ground_cos_sza = up.dot(sun);
                        ground.mu = -up.dot(look);
                        const Eigen::Vector3d sun_h = sun - up * up.dot(sun);
                        const Eigen::Vector3d look_h = look - up * up.dot(look);
                        if (sun_h.norm() > 0.0 && look_h.norm() > 0.0) {
                            azimuth = std::atan2(up.cross(sun_h).dot(look_h),
                                                 sun_h.dot(look_h));
                        }
                    } else {
                        const auto& layer = ray.layers[0];
                        ground_cos_sza = layer.cos_sza_entrance;
                        ground.mu = -layer.entrance.cos_zenith_angle(
                            layer.average_look_away);
                        azimuth = layer.saz_entrance;
                    }
                    // a grazing line of sight still needs a finite BRDF
                    ground.mu = std::clamp(ground.mu, 1e-6, 1.0);
                    ground.phi = std::isfinite(azimuth) ? kPi - azimuth : 0.0;
                    ground.index = static_cast<int>(m_ground_los.size());
                    m_ground_los.push_back(static_cast<int>(i));
                    ground.hit = true;
                    column_weights(point, ground_cos_sza, ground.sza_index,
                                   ground.sza_weight, ground.num_sza);
                    if (m_geometry_2d != nullptr) {
                        m_geometry_2d->assign_horizontal_interpolation_weights(
                            point, ground.surface_weights);
                    }
                }
            }

            // 6. Geometry2D derivatives: the integrator's layer optical
            //    depths and the columns each line of sight reaches.
            m_los_od_matrix.clear();
            m_ray_columns.clear();
            if (m_geometry_2d != nullptr) {
                m_los_od_matrix.resize(rays.size());
                m_ray_columns.resize(rays.size());
                for (size_t i = 0; i < rays.size(); ++i) {
                    sasktran2::raytracing::construct_od_matrix(
                        rays[i], m_geometry, m_los_od_matrix[i]);
                    std::vector<int>& columns = m_ray_columns[i];
                    for (const LayerSample& sample : m_layer_samples[i]) {
                        if (!sample.source) {
                            continue;
                        }
                        for (int ks = 0; ks < sample.num_sza; ++ks) {
                            columns.push_back(sample.sza_index[ks]);
                        }
                    }
                    const GroundSample& ground = m_ground_samples[i];
                    for (int ks = 0; ground.hit && ks < ground.num_sza; ++ks) {
                        columns.push_back(ground.sza_index[ks]);
                    }
                    std::sort(columns.begin(), columns.end());
                    columns.erase(std::unique(columns.begin(), columns.end()),
                                  columns.end());
                }
            }

            // 7. Per-thread storage.
            for (auto& storage : m_thread_storage) {
                storage.op = std::make_unique<ColumnOperator>(*m_rays, NSTOKES,
                                                              kMaxSubstep);
                storage.op->set_max_source_legendre(m_config->num_do_streams());
                if (m_own_levels) {
                    storage.op->set_extinction_altitudes(
                        (m_atmosphere_altitudes.array() - altitudes(0))
                            .matrix());
                }
                storage.optics.extinction.resize(m_atmosphere_altitudes.size());
                storage.optics.ssa.resize(num_levels);
                storage.transmission.resize(num_levels, num_beams);
                storage.coefficients.resize(num_columns);
                storage.ground.setZero(
                    static_cast<Eigen::Index>(m_ground_los.size()),
                    num_columns);
                storage.wavelength = -1; // the tables are of the old geometry
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::calculate(
            const sasktran2::WavelengthBlock<>& block, int threadidx) {
            ThreadStorage& storage = claim_storage(threadidx, block.start);
            stamp_tables(threadidx, -1);
            calculate_tables(storage, block.start);
            stamp_tables(threadidx, block.start);
        }

        template <int NSTOKES>
        void
        CurvedColumnSource<NSTOKES>::calculate_tables(ThreadStorage& storage,
                                                      int wavelidx) {
            const auto& atmosphere = m_atmosphere->storage();
            const int num_levels = m_rays->num_levels();
            const int num_used = num_used_orders();
            storage.jacobian_ready = false;
            if (m_ladder_orders > 0) {
                calculate_ladder(storage, wavelidx, num_used);
                return;
            }
            if (m_geometry_2d != nullptr) {
                calculate_2d(storage, wavelidx, num_used);
                return;
            }
            ColumnOptics& optics = storage.optics;
            fill_optics(optics, wavelidx, num_used, nullptr);
            // The surface: modes past the Legendre orders meet no diffuse
            // field (the operator drops them).
            const auto& surface = m_atmosphere->surface();
            const int surface_modes =
                std::max(1, std::min(surface.max_azimuthal_order(), num_used));
            expand_surface(storage, wavelidx, -1, surface_modes,
                           storage.surface);
            optics.brdf = storage.surface.brdf;
            optics.brdf_solar = storage.surface.brdf_solar;
            for (auto& brdf_solar : optics.brdf_solar) {
                // then come the nodes of the forcing fits
                brdf_solar.conservativeResize(Eigen::NoChange,
                                              m_column_cos_sza.size());
            }
            storage.d_surface.resize(
                m_atmosphere->num_deriv() > 0 ? surface.num_deriv() : 0);
            for (size_t d = 0; d < storage.d_surface.size(); ++d) {
                expand_surface(storage, wavelidx, static_cast<int>(d),
                               surface_modes, storage.d_surface[d]);
            }

            // With derivatives, orders whose moments are zero but whose
            // derivatives are not must exist in the operator.
            storage.op->set_min_legendre(
                m_atmosphere->num_deriv() > 0
                    ? derivative_orders(wavelidx, num_used)
                    : 1);
            // tables for the derivative sweeps
            storage.op->set_derivatives(m_atmosphere->num_deriv() > 0);
            storage.op->set_forcing_shift_order(m_forcing_order);
            storage.op->set_diffuse_shift(m_diffuse_rotation);
            storage.op->build(optics);
            storage.num_legendre = storage.op->num_legendre();
            prepare_functions(storage);

            const Eigen::VectorXd solar_od =
                m_solar_matrix * atmosphere.total_extinction.col(wavelidx);
            const int num_columns = static_cast<int>(m_column_cos_sza.size());
            for (int k = 0; k < storage.transmission.cols(); ++k) {
                for (int j = 0; j < num_levels; ++j) {
                    const int row = j + k * num_levels;
                    storage.transmission(j, k) =
                        m_solar_shadow[row] ? 0.0 : std::exp(-solar_od(row));
                }
            }
            if (m_forcing_order > 0) {
                const int num_modes = storage.op->num_surface_modes();
                storage.shift =
                    forcing_shift(m_forcing_fit, storage.transmission,
                                  storage.surface.brdf_solar, num_modes);
                ColumnOperator::DiffuseShift diffuse;
                if (m_diffuse_rotation) {
                    diffuse.sza = m_diffuse_sza;
                    diffuse.step = kDiffuseShiftStep;
                    diffuse.forcing =
                        forcing_shift(m_diffuse_fit, storage.transmission,
                                      storage.surface.brdf_solar, num_modes);
                }
                storage.op->solve_shifted(
                    m_column_cos_sza, storage.shift, storage.solutions,
                    m_diffuse_rotation ? &diffuse : nullptr);
            } else {
                storage.op->solve(m_column_cos_sza, storage.transmission,
                                  storage.solutions);
            }
            storage.adjoint_work.build = -1;
            // c_l = ssa B_l psi_l, B_l = [[a1, b1, 0], [b1, a2, 0],
            // [0, 0, a3]]; mode 0 has no U.
            for (int k = 0; k < num_columns; ++k) {
                storage.coefficients[k].resize(storage.num_legendre);
                for (int m = 0; m < storage.num_legendre; ++m) {
                    apply_scattering(m, storage.num_legendre - m,
                                     storage.op->num_components(m), optics.ssa,
                                     optics, storage.solutions[k].psi[m],
                                     storage.coefficients[k][m]);
                }
            }
            storage.ground.setZero();
            reflect(storage.surface.los, storage.solutions, storage.ground);
        }

        template <int NSTOKES>
        int CurvedColumnSource<NSTOKES>::num_used_orders() const {
            const auto& atmosphere = m_atmosphere->storage();
            // leg_coeff(stack * l + s): a1 for NSTOKES = 1; a1, a2, a3, b1
            // for NSTOKES = 3
            constexpr int stack = NSTOKES == 1 ? 1 : 4;
            const int num_stored =
                static_cast<int>(atmosphere.leg_coeff.dimension(0)) / stack;
            // the truncated phase matrix of delta-M (fill_optics)
            const int delta_m_order = atmosphere.applied_f_order;
            return delta_m_order > 0 ? std::min(delta_m_order, num_stored)
                                     : num_stored;
        }

        template <int NSTOKES>
        double
        CurvedColumnSource<NSTOKES>::truncated_moment(int c, int l, int p,
                                                      int wavelidx) const {
            const auto& atmosphere = m_atmosphere->storage();
            constexpr int stack = NSTOKES == 1 ? 1 : 4;
            const double value =
                atmosphere.leg_coeff(stack * l + c, p, wavelidx);
            if (c == 3 || atmosphere.applied_f_order <= 0) {
                return value; // b1 is not truncated
            }
            const double f = atmosphere.f(p, wavelidx);
            return value - (2.0 * l + 1.0) * f / (1.0 - f);
        }

        template <int NSTOKES>
        double CurvedColumnSource<NSTOKES>::truncated_moment_derivative(
            int c, int l, int p, int wavelidx, int g) const {
            const auto& atmosphere = m_atmosphere->storage();
            constexpr int stack = NSTOKES == 1 ? 1 : 4;
            const double value =
                atmosphere.d_leg_coeff(stack * l + c, p, wavelidx, g);
            if (c == 3 || atmosphere.applied_f_order <= 0) {
                return value;
            }
            const double f = atmosphere.f(p, wavelidx);
            return value - (2.0 * l + 1.0) * atmosphere.d_f(p, wavelidx, g) /
                               ((1.0 - f) * (1.0 - f));
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::fill_optics(
            ColumnOptics& optics, int wavelidx, int num_used,
            const std::vector<std::pair<int, double>>* weights) const {
            const auto& atmosphere = m_atmosphere->storage();
            const int num_levels = m_rays->num_levels();
            constexpr int stack = NSTOKES == 1 ? 1 : 4;
            // With delta-M of order N (Atmosphere::apply_delta_m_scaling) the
            // storage holds the scaled extinction and single-scatter albedo
            // and the moments divided by 1 - f.  The diffuse field uses the
            // truncated phase matrix: orders below N with (2l + 1) f / (1 - f)
            // subtracted from a1, a2 and a3 (not b1), as discrete ordinates
            // (sktran_do_layerarray.cpp) and successive orders
            // (scattering_assembler.cpp) do.  The single-scatter source keeps
            // the full phase matrix (TMS).
            const int delta_m_order = atmosphere.applied_f_order;
            const int num_altitudes =
                static_cast<int>(m_atmosphere_altitudes.size());
            optics.extinction.resize(num_altitudes);
            optics.ssa.resize(num_levels);
            optics.legendre.resize(num_used, num_levels);
            if constexpr (NSTOKES == 3) {
                optics.a2.resize(num_used, num_levels);
                optics.a3.resize(num_used, num_levels);
                optics.b1.resize(num_used, num_levels);
            }
            // adds factor times the truncated moments at location p
            auto add_moments = [&](int j, int p, double factor) {
                const double f =
                    delta_m_order > 0 ? atmosphere.f(p, wavelidx) : 0.0;
                const double peak = f / (1.0 - f);
                for (int l = 0; l < num_used; ++l) {
                    const double removed = (2.0 * l + 1.0) * peak;
                    optics.legendre(l, j) +=
                        factor * (atmosphere.leg_coeff(stack * l, p, wavelidx) -
                                  removed);
                    if constexpr (NSTOKES == 3) {
                        optics.a2(l, j) +=
                            factor *
                            (atmosphere.leg_coeff(4 * l + 1, p, wavelidx) -
                             removed);
                        optics.a3(l, j) +=
                            factor *
                            (atmosphere.leg_coeff(4 * l + 2, p, wavelidx) -
                             removed);
                        optics.b1(l, j) += factor * atmosphere.leg_coeff(
                                                        4 * l + 3, p, wavelidx);
                    }
                }
            };
            optics.legendre.setZero();
            if constexpr (NSTOKES == 3) {
                optics.a2.setZero();
                optics.a3.setZero();
                optics.b1.setZero();
            }
            std::vector<std::pair<int, double>> locations;
            // extinction linear in horizontal angle
            for (int a = 0; a < num_altitudes; ++a) {
                altitude_locations(a, weights, locations);
                double extinction = 0.0;
                for (const auto& [p, w] : locations) {
                    extinction += w * atmosphere.total_extinction(p, wavelidx);
                }
                optics.extinction(a) = extinction;
            }
            for (int j = 0; j < num_levels; ++j) {
                level_locations(j, weights, locations);
                if (locations.size() == 1 && locations[0].second == 1.0) {
                    const int p = locations[0].first;
                    optics.ssa(j) = atmosphere.ssa(p, wavelidx);
                    add_moments(j, p, 1.0);
                    continue;
                }
                // the single-scatter albedo and the moments weighted by
                // scattering
                double extinction = 0.0;
                double scattering = 0.0;
                double ssa = 0.0;
                for (const auto& [p, w] : locations) {
                    const double e = atmosphere.total_extinction(p, wavelidx);
                    extinction += w * e;
                    scattering += w * e * atmosphere.ssa(p, wavelidx);
                    ssa += w * atmosphere.ssa(p, wavelidx);
                }
                optics.ssa(j) =
                    extinction > 0.0 ? scattering / extinction : ssa;
                for (const auto& [p, w] : locations) {
                    const double factor =
                        scattering > 0.0
                            ? w * atmosphere.total_extinction(p, wavelidx) *
                                  atmosphere.ssa(p, wavelidx) / scattering
                            : w;
                    add_moments(j, p, factor);
                }
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::set_levels(
            const std::vector<double>& altitude_grid_m) {
            const Eigen::VectorXd& atmosphere = m_atmosphere_altitudes;
            const int n = static_cast<int>(atmosphere.size());
            m_own_levels = !altitude_grid_m.empty();
            if (!m_own_levels) {
                m_altitudes = atmosphere;
                m_level_weights.resize(n);
                for (int j = 0; j < n; ++j) {
                    m_level_weights[j].assign(1, {j, 1.0});
                }
                return;
            }
            const int num_levels = static_cast<int>(altitude_grid_m.size());
            // within this of the atmosphere's ends [m] counts as at them
            constexpr double slack = 1e-3;
            if (num_levels < 2 ||
                std::abs(altitude_grid_m.front() - atmosphere(0)) > slack ||
                std::abs(altitude_grid_m.back() - atmosphere(n - 1)) > slack) {
                throw std::invalid_argument(
                    "curved_column_altitude_grid_m must run from the "
                    "atmosphere's lowest altitude to its highest");
            }
            m_altitudes = Eigen::Map<const Eigen::VectorXd>(
                altitude_grid_m.data(), num_levels);
            m_altitudes(0) = atmosphere(0);
            m_altitudes(num_levels - 1) = atmosphere(n - 1);
            for (int j = 1; j < num_levels; ++j) {
                if (!(m_altitudes(j) > m_altitudes(j - 1))) {
                    throw std::invalid_argument(
                        "curved_column_altitude_grid_m must be strictly "
                        "increasing");
                }
            }
            // linear in altitude between the atmosphere's altitudes, as
            // the atmosphere is
            m_level_weights.assign(num_levels, {});
            int a = 0;
            for (int j = 0; j < num_levels; ++j) {
                const double z = m_altitudes(j);
                while (a + 2 < n && atmosphere(a + 1) <= z) {
                    ++a;
                }
                const double f = std::clamp(
                    (z - atmosphere(a)) / (atmosphere(a + 1) - atmosphere(a)),
                    0.0, 1.0);
                if (f < 1.0) {
                    m_level_weights[j].emplace_back(a, 1.0 - f);
                }
                if (f > 0.0) {
                    m_level_weights[j].emplace_back(a + 1, f);
                }
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::level_locations(
            int j, const std::vector<std::pair<int, double>>* weights,
            std::vector<std::pair<int, double>>& locations) const {
            locations.clear();
            for (const auto& [a, v] : m_level_weights[j]) {
                if (weights == nullptr) {
                    locations.emplace_back(a, v);
                    continue;
                }
                for (const auto& [h, w] : *weights) {
                    locations.emplace_back(m_geometry_2d->location_index(a, h),
                                           v * w);
                }
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::altitude_locations(
            int a, const std::vector<std::pair<int, double>>* weights,
            std::vector<std::pair<int, double>>& locations) const {
            locations.clear();
            if (weights == nullptr) {
                locations.emplace_back(a, 1.0);
                return;
            }
            for (const auto& [h, w] : *weights) {
                locations.emplace_back(m_geometry_2d->location_index(a, h), w);
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::calculate_2d(
            ThreadStorage& storage, int wavelidx, int num_used,
            const Eigen::Ref<const Eigen::VectorXd>* tangent) {
            const auto& atmosphere = m_atmosphere->storage();
            const int num_levels = m_rays->num_levels();
            const int num_columns = static_cast<int>(m_column_cos_sza.size());
            const bool derivatives = m_atmosphere->num_deriv() > 0;
            ColumnOptics& optics = storage.optics;

            const auto& surface = m_atmosphere->surface();
            storage.num_used = num_used;
            storage.surface_modes =
                std::max(1, std::min(surface.max_azimuthal_order(), num_used));
            // With derivatives, orders whose moments are zero but whose
            // derivatives are not must exist in every column.
            storage.min_legendre =
                derivatives ? derivative_orders(wavelidx, num_used) : 1;
            prepare_azimuth(storage, storage.surface_modes);
            expand_los(storage, wavelidx, -1, storage.surface_modes,
                       storage.surface.los);
            // the BRDF at the lines of sight's ground points along each
            // surface parameter; the columns' own are expanded as needed
            storage.d_surface.resize(derivatives ? surface.num_deriv() : 0);
            for (size_t d = 0; d < storage.d_surface.size(); ++d) {
                storage.d_surface[d].brdf.clear();
                storage.d_surface[d].brdf_solar.clear();
                expand_los(storage, wavelidx, static_cast<int>(d),
                           storage.surface_modes, storage.d_surface[d].los);
            }

            const Eigen::VectorXd solar_od =
                m_solar_matrix * atmosphere.total_extinction.col(wavelidx);
            for (int k = 0; k < num_columns; ++k) {
                for (int j = 0; j < num_levels; ++j) {
                    const int row = j + k * num_levels;
                    storage.transmission(j, k) =
                        m_solar_shadow[row] ? 0.0 : std::exp(-solar_od(row));
                }
            }

            // JVP: tangents of the transmission (exp(-M extinction)) and of
            // the lines of sight's BRDF
            Eigen::MatrixXd d_transmission;
            std::vector<Eigen::MatrixXd> d_los;
            const int surface_start = m_atmosphere->surface_deriv_start_index();
            if (tangent != nullptr) {
                const int num_locations =
                    static_cast<int>(atmosphere.total_extinction.rows());
                const Eigen::VectorXd d_od =
                    m_solar_matrix * tangent->head(num_locations);
                d_transmission.resize(num_levels, num_columns);
                for (int k = 0; k < num_columns; ++k) {
                    for (int j = 0; j < num_levels; ++j) {
                        d_transmission(j, k) = -storage.transmission(j, k) *
                                               d_od(j + k * num_levels);
                    }
                }
                for (size_t d = 0; d < storage.d_surface.size(); ++d) {
                    const double direction =
                        (*tangent)(surface_start + static_cast<int>(d));
                    if (direction == 0.0) {
                        continue;
                    }
                    const auto& los = storage.d_surface[d].los;
                    if (d_los.empty()) {
                        d_los.assign(los.size(),
                                     Eigen::MatrixXd::Zero(los[0].rows(),
                                                           los[0].cols()));
                    }
                    for (size_t m = 0; m < los.size(); ++m) {
                        d_los[m] += direction * los[m];
                    }
                }
            }

            // One build per column, each with the optics, surface and
            // sun of its own place.
            storage.solutions.resize(num_columns);
            std::vector<ColumnSolution> d_solutions(tangent ? num_columns : 0);
            storage.d_coefficients.resize(tangent ? num_columns : 0);
            int max_legendre = 1;
            for (int k = 0; k < num_columns; ++k) {
                build_column(storage, wavelidx, k, tangent != nullptr, optics);
                const int num_legendre = storage.op->num_legendre();
                storage.op->solve(m_column_cos_sza(k),
                                  storage.transmission.col(k),
                                  storage.solutions[k]);
                storage.coefficients[k].resize(num_legendre);
                for (int m = 0; m < num_legendre; ++m) {
                    apply_scattering(m, num_legendre - m,
                                     storage.op->num_components(m), optics.ssa,
                                     optics, storage.solutions[k].psi[m],
                                     storage.coefficients[k][m]);
                }
                max_legendre = std::max(max_legendre, num_legendre);
                if (tangent == nullptr) {
                    continue;
                }
                ColumnOptics d_optics;
                column_optics_tangent(&m_column_weights[k], wavelidx, optics,
                                      *tangent, d_optics);
                for (int d : column_surface_derivatives(k)) {
                    const double direction = (*tangent)(surface_start + d);
                    if (direction == 0.0) {
                        continue;
                    }
                    std::vector<Eigen::MatrixXd> brdf;
                    std::vector<Eigen::MatrixXd> brdf_solar;
                    expand_core(storage, wavelidx, d, storage.surface_modes,
                                m_column_weights[k],
                                Eigen::VectorXd(m_column_cos_sza.segment(k, 1)),
                                brdf, brdf_solar);
                    if (d_optics.brdf.empty()) {
                        d_optics.brdf.assign(
                            brdf.size(), Eigen::MatrixXd::Zero(brdf[0].rows(),
                                                               brdf[0].cols()));
                        d_optics.brdf_solar.assign(
                            brdf_solar.size(),
                            Eigen::MatrixXd::Zero(brdf_solar[0].rows(),
                                                  brdf_solar[0].cols()));
                    }
                    for (size_t m = 0; m < brdf.size(); ++m) {
                        d_optics.brdf[m] += direction * brdf[m];
                        d_optics.brdf_solar[m] += direction * brdf_solar[m];
                    }
                }
                const std::vector<ColumnSolution> solution{
                    storage.solutions[k]};
                std::vector<ColumnSolution> d_solution;
                storage.op->solve_tangent(
                    m_column_cos_sza.segment(k, 1), storage.transmission.col(k),
                    solution, d_optics, d_transmission.col(k), d_solution);
                d_solutions[k] = std::move(d_solution[0]);
                // dc = dD psi + D dpsi
                storage.d_coefficients[k].resize(num_legendre);
                for (int m = 0; m < num_legendre; ++m) {
                    const int lm = num_legendre - m;
                    const int components = storage.op->num_components(m);
                    Eigen::MatrixXd& dc = storage.d_coefficients[k][m];
                    apply_scattering(m, lm, components, d_optics.ssa, optics,
                                     storage.solutions[k].psi[m], dc);
                    apply_scattering(m, lm, components, optics.ssa, d_optics,
                                     storage.solutions[k].psi[m], dc, true);
                    apply_scattering(m, lm, components, optics.ssa, optics,
                                     d_solutions[k].psi[m], dc, true);
                }
            }
            // Columns with fewer orders get zero coefficients for the rest.
            pad_table(storage.coefficients, max_legendre, num_levels);
            pad_table(storage.d_coefficients, max_legendre, num_levels);
            storage.num_legendre = max_legendre;
            prepare_functions(storage);
            storage.adjoint_work.build = -1;
            // every pass builds each column again: the last column's
            // tables would only hold memory until then
            storage.op->release_tables();
            storage.ground.setZero();
            reflect(storage.surface.los, storage.solutions, storage.ground);
            if (tangent != nullptr) {
                // d ground = los d_ground + d_los ground
                storage.d_ground.setZero(storage.ground.rows(),
                                         storage.ground.cols());
                reflect(storage.surface.los, d_solutions, storage.d_ground);
                if (!d_los.empty()) {
                    reflect(d_los, storage.solutions, storage.d_ground);
                }
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::build_column(
            const ThreadStorage& storage, int wavelidx, int k,
            bool derivative_tables, ColumnOptics& optics) const {
            fill_optics(optics, wavelidx, storage.num_used,
                        &m_column_weights[k]);
            expand_core(storage, wavelidx, -1, storage.surface_modes,
                        m_column_weights[k],
                        Eigen::VectorXd(m_column_cos_sza.segment(k, 1)),
                        optics.brdf, optics.brdf_solar);
            storage.op->set_min_legendre(storage.min_legendre);
            storage.op->set_derivatives(derivative_tables);
            storage.op->build(optics);
        }

        template <int NSTOKES>
        std::vector<int>
        CurvedColumnSource<NSTOKES>::column_surface_derivatives(int k) const {
            const auto& surface = m_atmosphere->surface();
            std::vector<int> result;
            if (m_atmosphere->num_deriv() == 0) {
                return result;
            }
            if (!surface.has_spatial_lambertian_albedo()) {
                for (int d = 0; d < surface.num_deriv(); ++d) {
                    result.push_back(d);
                }
                return result;
            }
            for (const auto& [h, w] : m_column_weights[k]) {
                if (w != 0.0) {
                    result.push_back(h);
                }
            }
            std::sort(result.begin(), result.end());
            result.erase(std::unique(result.begin(), result.end()),
                         result.end());
            return result;
        }

        // Level j of fill_optics() with locations p and weights w (e and s
        // the extinction and ssa at p, L_p its truncated moments):
        //   E = sum w e, S = sum w e s, ssa = S / E (E = 0: sum w s),
        //   A = sum a_p L_p, a_p = w e s / S (S = 0: w),
        // or with one location of weight 1 its ssa and moments; and the
        // extinction at altitude a the sum of w e over its locations.
        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::column_optics_tangent(
            const std::vector<std::pair<int, double>>* weights, int wavelidx,
            const ColumnOptics& optics,
            Eigen::Ref<const Eigen::VectorXd> tangent,
            ColumnOptics& d_optics) const {
            const auto& atmosphere = m_atmosphere->storage();
            const int num_levels = m_rays->num_levels();
            const int num_altitudes =
                static_cast<int>(m_atmosphere_altitudes.size());
            const int rows = static_cast<int>(optics.legendre.rows());
            constexpr int stack = NSTOKES == 1 ? 1 : 4;
            const int num_locations =
                static_cast<int>(atmosphere.total_extinction.rows());
            const int ssa_start = m_atmosphere->ssa_deriv_start_index();
            const int scat_start = m_atmosphere->scat_deriv_start_index();
            const int num_groups = m_atmosphere->num_scattering_deriv_groups();
            std::array<Eigen::MatrixXd*, 4> moments{};
            d_optics.extinction.setZero(num_altitudes);
            d_optics.ssa.setZero(num_levels);
            d_optics.legendre.setZero(rows, num_levels);
            moments[0] = &d_optics.legendre;
            if constexpr (NSTOKES == 3) {
                d_optics.a2.setZero(rows, num_levels);
                d_optics.a3.setZero(rows, num_levels);
                d_optics.b1.setZero(rows, num_levels);
                moments[1] = &d_optics.a2;
                moments[2] = &d_optics.a3;
                moments[3] = &d_optics.b1;
            }
            d_optics.brdf.clear();
            d_optics.brdf_solar.clear();
            std::vector<std::pair<int, double>> locations;
            for (int a = 0; a < num_altitudes; ++a) {
                altitude_locations(a, weights, locations);
                for (const auto& [p, w] : locations) {
                    d_optics.extinction(a) += w * tangent(p);
                }
            }
            // a times the moments' derivatives along the scattering groups
            auto add_moments = [&](int j, int p, double a, double da) {
                for (int c = 0; c < stack; ++c) {
                    Eigen::MatrixXd& d_moment = *moments[c];
                    for (int l = 0; l < rows; ++l) {
                        double value =
                            da != 0.0 ? da * truncated_moment(c, l, p, wavelidx)
                                      : 0.0;
                        for (int g = 0; g < num_groups; ++g) {
                            const double direction =
                                tangent(scat_start + g * num_locations + p);
                            if (direction != 0.0) {
                                value += a * direction *
                                         truncated_moment_derivative(
                                             c, l, p, wavelidx, g);
                            }
                        }
                        d_moment(l, j) += value;
                    }
                }
            };
            for (int j = 0; j < num_levels; ++j) {
                level_locations(j, weights, locations);
                if (locations.size() == 1 && locations[0].second == 1.0) {
                    const int p = locations[0].first;
                    d_optics.ssa(j) = tangent(ssa_start + p);
                    add_moments(j, p, 1.0, 0.0);
                    continue;
                }
                double extinction = 0.0;
                double scattering = 0.0;
                double d_extinction = 0.0;
                double d_scattering = 0.0;
                double d_ssa_sum = 0.0;
                for (const auto& [p, w] : locations) {
                    const double e = atmosphere.total_extinction(p, wavelidx);
                    const double s = atmosphere.ssa(p, wavelidx);
                    const double de = tangent(p);
                    const double ds = tangent(ssa_start + p);
                    extinction += w * e;
                    scattering += w * e * s;
                    d_extinction += w * de;
                    d_scattering += w * (de * s + e * ds);
                    d_ssa_sum += w * ds;
                }
                d_optics.ssa(j) =
                    extinction > 0.0
                        ? (d_scattering - optics.ssa(j) * d_extinction) /
                              extinction
                        : d_ssa_sum;
                for (const auto& [p, w] : locations) {
                    const double e = atmosphere.total_extinction(p, wavelidx);
                    const double s = atmosphere.ssa(p, wavelidx);
                    double a = w;
                    double da = 0.0;
                    if (scattering > 0.0) {
                        a = w * e * s / scattering;
                        da =
                            (w * (tangent(p) * s + e * tangent(ssa_start + p)) -
                             a * d_scattering) /
                            scattering;
                    }
                    add_moments(j, p, a, da);
                }
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::column_optics_adjoint(
            const std::vector<std::pair<int, double>>* weights, int wavelidx,
            const ColumnOptics& optics, const ColumnOptics& gradient,
            Eigen::Ref<Eigen::VectorXd> native) const {
            const auto& atmosphere = m_atmosphere->storage();
            const int num_levels = m_rays->num_levels();
            const int num_altitudes =
                static_cast<int>(m_atmosphere_altitudes.size());
            const int rows = static_cast<int>(gradient.legendre.rows());
            constexpr int stack = NSTOKES == 1 ? 1 : 4;
            const int num_locations =
                static_cast<int>(atmosphere.total_extinction.rows());
            const int ssa_start = m_atmosphere->ssa_deriv_start_index();
            const int scat_start = m_atmosphere->scat_deriv_start_index();
            const int num_groups = m_atmosphere->num_scattering_deriv_groups();
            std::array<const Eigen::MatrixXd*, 4> moments_bar{};
            moments_bar[0] = &gradient.legendre;
            if constexpr (NSTOKES == 3) {
                moments_bar[1] = &gradient.a2;
                moments_bar[2] = &gradient.a3;
                moments_bar[3] = &gradient.b1;
            }
            std::vector<std::pair<int, double>> locations;
            for (int a = 0; a < num_altitudes; ++a) {
                altitude_locations(a, weights, locations);
                for (const auto& [p, w] : locations) {
                    native(p) += w * gradient.extinction(a);
                }
            }
            // a times the moments' cotangent to the scattering groups;
            // returns the cotangent of a
            auto moments_adjoint = [&](int j, int p, double a) {
                double a_bar = 0.0;
                for (int c = 0; c < stack; ++c) {
                    const Eigen::MatrixXd& bar = *moments_bar[c];
                    for (int l = 0; l < rows; ++l) {
                        const double value = bar(l, j);
                        if (value == 0.0) {
                            continue;
                        }
                        a_bar += value * truncated_moment(c, l, p, wavelidx);
                        for (int g = 0; g < num_groups; ++g) {
                            native(scat_start + g * num_locations + p) +=
                                a * value *
                                truncated_moment_derivative(c, l, p, wavelidx,
                                                            g);
                        }
                    }
                }
                return a_bar;
            };
            for (int j = 0; j < num_levels; ++j) {
                level_locations(j, weights, locations);
                if (locations.size() == 1 && locations[0].second == 1.0) {
                    const int p = locations[0].first;
                    native(ssa_start + p) += gradient.ssa(j);
                    moments_adjoint(j, p, 1.0);
                    continue;
                }
                double extinction = 0.0;
                double scattering = 0.0;
                for (const auto& [p, w] : locations) {
                    const double e = atmosphere.total_extinction(p, wavelidx);
                    extinction += w * e;
                    scattering += w * e * atmosphere.ssa(p, wavelidx);
                }
                // cotangents of d_extinction, d_scattering and d_ssa_sum in
                // column_optics_tangent()
                double extinction_bar = 0.0;
                double scattering_bar = 0.0;
                double ssa_sum_bar = 0.0;
                if (extinction > 0.0) {
                    scattering_bar += gradient.ssa(j) / extinction;
                    extinction_bar -=
                        optics.ssa(j) * gradient.ssa(j) / extinction;
                } else {
                    ssa_sum_bar = gradient.ssa(j);
                }
                for (const auto& [p, w] : locations) {
                    const double e = atmosphere.total_extinction(p, wavelidx);
                    const double s = atmosphere.ssa(p, wavelidx);
                    const double a =
                        scattering > 0.0 ? w * e * s / scattering : w;
                    const double a_bar = moments_adjoint(j, p, a);
                    if (scattering > 0.0) {
                        // da = (w (de s + e ds) - a dS) / S
                        native(p) += a_bar * w * s / scattering;
                        native(ssa_start + p) += a_bar * w * e / scattering;
                        scattering_bar -= a * a_bar / scattering;
                    }
                }
                for (const auto& [p, w] : locations) {
                    const double e = atmosphere.total_extinction(p, wavelidx);
                    const double s = atmosphere.ssa(p, wavelidx);
                    native(p) += w * (extinction_bar + s * scattering_bar);
                    native(ssa_start + p) +=
                        w * (e * scattering_bar + ssa_sum_bar);
                }
            }
        }

        template <int NSTOKES>
        double CurvedColumnSource<NSTOKES>::surface_los_term(
            const ThreadStorage& storage, int d, int i, int k) const {
            const auto& los = storage.d_surface[d].los;
            const auto& ground = storage.solutions[k].ground;
            const double phi = m_ground_samples[m_ground_los[i]].phi;
            double total = 0.0;
            for (size_t m = 0; m < std::min(ground.size(), los.size()); ++m) {
                total += std::cos(m * phi) * los[m].row(i).dot(ground[m]);
            }
            return total;
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::column_adjoint(
            const ThreadStorage& storage, int wavelidx, int k,
            const ColumnOptics& optics,
            const std::vector<ColumnSolution>& solution,
            const ColumnOperator::AdjointWork* work,
            const std::vector<const std::vector<Eigen::MatrixXd>*>& bars,
            const Eigen::MatrixXd& ground_bar,
            Eigen::Ref<Eigen::MatrixXd> native) const {
            const ColumnOperator& op = *storage.op;
            const int num_levels = m_rays->num_levels();
            const int num_legendre = op.num_legendre();
            const int num_los = static_cast<int>(m_ground_los.size());
            const int sets = static_cast<int>(bars.size());
            if (static_cast<int>(solution[0].psi.size()) != num_legendre) {
                throw std::logic_error(
                    "curved_column: a column's adjoint build has other "
                    "Legendre orders than its forward build");
            }
            // c = D psi with D = ssa B_l symmetric: psi_bar = D c_bar
            std::vector<ColumnOptics> table_gradient(sets);
            std::vector<std::vector<ColumnSolution>> cotangents(
                sets, std::vector<ColumnSolution>(1));
            for (int g = 0; g < sets; ++g) {
                ColumnOptics& gradient = table_gradient[g];
                gradient.ssa.setZero(num_levels);
                gradient.legendre.setZero(num_legendre, num_levels);
                if constexpr (NSTOKES == 3) {
                    gradient.a2.setZero(num_legendre, num_levels);
                    gradient.a3.setZero(num_legendre, num_levels);
                    gradient.b1.setZero(num_legendre, num_levels);
                }
                ColumnSolution& cotangent = cotangents[g][0];
                cotangent.psi.resize(num_legendre);
                for (int m = 0; m < num_legendre; ++m) {
                    const int lm = num_legendre - m;
                    const int components = op.num_components(m);
                    // the padded table: this column's orders come first
                    const Eigen::MatrixXd bar =
                        (*bars[g])[m].leftCols(lm * components);
                    if (bar.isZero(0.0)) {
                        cotangent.psi[m].setZero(num_levels, lm * components);
                        continue;
                    }
                    apply_scattering(m, lm, components, optics.ssa, optics, bar,
                                     cotangent.psi[m]);
                    scattering_gradient(m, lm, components, optics.ssa, optics,
                                        solution[0].psi[m], bar, gradient);
                }
                const auto& ground = solution[0].ground;
                cotangent.ground.resize(ground.size());
                for (size_t m = 0; m < ground.size(); ++m) {
                    cotangent.ground[m].setZero(ground[m].size());
                }
                for (int i = 0; i < num_los; ++i) {
                    const double bar = ground_bar(i, g);
                    if (bar == 0.0) {
                        continue;
                    }
                    const double phi = m_ground_samples[m_ground_los[i]].phi;
                    for (size_t m = 0; m < ground.size(); ++m) {
                        cotangent.ground[m] +=
                            (std::cos(m * phi) * bar) *
                            storage.surface.los[m].row(i).transpose();
                    }
                }
            }
            std::vector<ColumnOptics> gradients;
            std::vector<Eigen::MatrixXd> transmission_bar;
            op.solve_adjoint(m_column_cos_sza.segment(k, 1),
                             storage.transmission.col(k), solution, cotangents,
                             gradients, transmission_bar, work);

            // the column's BRDF along each surface parameter it depends on
            const std::vector<int> surface_derivatives =
                column_surface_derivatives(k);
            std::vector<std::vector<Eigen::MatrixXd>> d_brdf(
                surface_derivatives.size());
            std::vector<std::vector<Eigen::MatrixXd>> d_brdf_solar(
                surface_derivatives.size());
            if (!optics.brdf.empty()) {
                for (size_t i = 0; i < surface_derivatives.size(); ++i) {
                    expand_core(storage, wavelidx, surface_derivatives[i],
                                storage.surface_modes, m_column_weights[k],
                                Eigen::VectorXd(m_column_cos_sza.segment(k, 1)),
                                d_brdf[i], d_brdf_solar[i]);
                }
            }

            const int num_locations = static_cast<int>(
                m_atmosphere->storage().total_extinction.rows());
            const int surface_start = m_atmosphere->surface_deriv_start_index();
            const auto solar_rows =
                m_solar_matrix.middleRows(k * num_levels, num_levels);
            Eigen::VectorXd od_bar(num_levels);
            for (int g = 0; g < sets; ++g) {
                ColumnOptics& gradient = gradients[g];
                auto column = native.col(g);
                gradient.ssa += table_gradient[g].ssa;
                gradient.legendre += table_gradient[g].legendre;
                if constexpr (NSTOKES == 3) {
                    gradient.a2 += table_gradient[g].a2;
                    gradient.a3 += table_gradient[g].a3;
                    gradient.b1 += table_gradient[g].b1;
                }
                column_optics_adjoint(&m_column_weights[k], wavelidx, optics,
                                      gradient, column);
                // transmission = exp(-M extinction)
                for (int j = 0; j < num_levels; ++j) {
                    od_bar(j) =
                        -storage.transmission(j, k) * transmission_bar[g](j, 0);
                }
                column.head(num_locations) += solar_rows.transpose() * od_bar;
                for (size_t i = 0; i < surface_derivatives.size(); ++i) {
                    double total = 0.0;
                    for (size_t m = 0;
                         m < std::min(gradient.brdf.size(), d_brdf[i].size());
                         ++m) {
                        total +=
                            gradient.brdf[m].cwiseProduct(d_brdf[i][m]).sum() +
                            gradient.brdf_solar[m]
                                .cwiseProduct(d_brdf_solar[i][m])
                                .sum();
                    }
                    column(surface_start + surface_derivatives[i]) += total;
                }
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::calculate_ladder(
            ThreadStorage& storage, int wavelidx, int num_used) {
            const auto& atmosphere = m_atmosphere->storage();
            const int num_levels = m_rays->num_levels();
            const int num_columns = static_cast<int>(m_column_cos_sza.size());
            const int J = m_num_sub;
            const int center = J / 2;
            const bool two_d = m_geometry_2d != nullptr;
            // 1D: one operator for every column; 2D: one per column
            const int num_groups = two_d ? num_columns : 1;
            const int group_size = two_d ? 1 : num_columns;
            ColumnOptics& optics = storage.optics;

            const auto& surface = m_atmosphere->surface();
            const int surface_modes =
                std::max(1, std::min(surface.max_azimuthal_order(), num_used));
            prepare_azimuth(storage, surface_modes);
            expand_los(storage, wavelidx, -1, surface_modes,
                       storage.surface.los);
            storage.d_surface.clear();

            const Eigen::VectorXd solar_od =
                m_solar_matrix * atmosphere.total_extinction.col(wavelidx);
            for (int c = 0; c < num_columns * J; ++c) {
                for (int j = 0; j < num_levels; ++j) {
                    const int row = j + c * num_levels;
                    storage.transmission(j, c) =
                        m_solar_shadow[row] ? 0.0 : std::exp(-solar_od(row));
                }
            }

            storage.op->set_min_legendre(1);
            storage.op->set_derivatives(false);
            static const std::vector<std::pair<int, double>> uniform;
            std::vector<ColumnOptics> group_optics(num_groups);
            // Streaming carries mode m to m +- 1 between scatterings, so
            // order n of the ladder passes through modes up to n / 2 above
            // the highest that scatters (0 -> 1 -> 0 for an isotropic phase
            // function at second order).  Keep them, with zero moments.
            const int extra_modes = m_ladder_orders / 2;
            auto build = [&](int g) {
                fill_optics(optics, wavelidx, num_used,
                            two_d ? &m_column_weights[g] : nullptr);
                expand_core(storage, wavelidx, -1, surface_modes,
                            two_d ? m_column_weights[g] : uniform,
                            Eigen::VectorXd(m_sub_cos_sza.segment(
                                g * group_size * J, group_size * J)),
                            optics.brdf, optics.brdf_solar);
                if (extra_modes > 0) {
                    int active = 1;
                    for (int l = 0; l < optics.legendre.rows(); ++l) {
                        if (optics.legendre.row(l).cwiseAbs().maxCoeff() >
                            1e-12) {
                            active = l + 1;
                        }
                    }
                    const int want = active + extra_modes;
                    const auto have = static_cast<int>(optics.legendre.rows());
                    if (have < want) {
                        optics.legendre.conservativeResize(
                            want, optics.legendre.cols());
                        optics.legendre.bottomRows(want - have).setZero();
                    }
                    storage.op->set_min_legendre(want);
                }
                storage.op->build(optics);
            };

            // Zeroth order: column forcing.  Node radiance per column
            // [k][m](slot, sub-column), cosine and sine modes.
            using Field = std::vector<std::vector<RowMatrix>>;
            Field base(num_columns);
            Field cos_field;
            Field sin_field(num_columns);
            std::vector<int> legendre(num_columns);
            std::vector<ColumnSolution> zeroth(num_columns);
            std::vector<ColumnSolution> delta_cos(num_columns);
            std::vector<ColumnSolution> delta_sin(num_columns);
            std::vector<ColumnSolution> solutions;
            std::vector<RowMatrix> radiance;
            for (int g = 0; g < num_groups; ++g) {
                build(g);
                group_optics[g] = optics;
                const int first = g * group_size * J;
                storage.op->solve_column_forcing(
                    m_sub_cos_sza.segment(first, group_size * J),
                    storage.transmission.middleCols(first, group_size * J),
                    solutions, &radiance);
                const int num_legendre = storage.op->num_legendre();
                for (int i = 0; i < group_size; ++i) {
                    const int k = g * group_size + i;
                    legendre[k] = num_legendre;
                    zeroth[k] = solutions[i * J + center];
                    base[k].resize(num_legendre);
                    sin_field[k].resize(num_legendre);
                    for (int m = 0; m < num_legendre; ++m) {
                        base[k][m] = radiance[m].middleCols(i * J, J);
                        sin_field[k][m].setZero(base[k][m].rows(), J);
                        for (int j = 0; j < J; ++j) {
                            if (m % 2 == 1 &&
                                m_ladder_points[k * J + j].mirror) {
                                base[k][m].col(j) *= -1.0;
                            }
                        }
                    }
                }
            }
            cos_field = base;

            // Orders: E = -B F, swept and solved with the same operator,
            // F <- F0 + the field of E (main spec 3.7).
            const Eigen::VectorXd streaming = storage.op->slot_streaming();
            std::vector<std::vector<RowMatrix>> source(num_columns);
            for (int order = 0; order < m_ladder_orders; ++order) {
                for (int k = 0; k < num_columns; ++k) {
                    ladder_source(k, cos_field, sin_field, legendre, streaming,
                                  source[k]);
                }
                for (int g = 0; g < num_groups; ++g) {
                    if (num_groups > 1) {
                        build(g); // 2D: the operators are not kept
                    }
                    const int k0 = g * group_size;
                    const int num_legendre = legendre[k0];
                    const int width = 2 * J;
                    std::vector<RowMatrix> stacked(num_legendre);
                    for (int m = 0; m < num_legendre; ++m) {
                        stacked[m].resize(streaming.size(), group_size * width);
                        for (int i = 0; i < group_size; ++i) {
                            stacked[m].middleCols(i * width, width) =
                                source[k0 + i][m];
                        }
                    }
                    storage.op->solve_node_source(stacked, solutions,
                                                  &radiance);
                    for (int i = 0; i < group_size; ++i) {
                        const int k = k0 + i;
                        delta_cos[k] = solutions[i * width + center];
                        delta_sin[k] = solutions[i * width + J + center];
                        for (int m = 0; m < num_legendre; ++m) {
                            cos_field[k][m] =
                                base[k][m] +
                                radiance[m].middleCols(i * width, J);
                            sin_field[k][m] =
                                radiance[m].middleCols(i * width + J, J);
                        }
                    }
                }
            }

            // Tables: zeroth order plus the correction, sine modes apart.
            int max_legendre = 1;
            for (int k = 0; k < num_columns; ++k) {
                const ColumnOptics& o = group_optics[two_d ? k : 0];
                const int num_legendre = legendre[k];
                storage.coefficients[k].resize(num_legendre);
                storage.sine.resize(num_columns);
                storage.sine[k].resize(num_legendre);
                for (int m = 0; m < num_legendre; ++m) {
                    apply_scattering(m, num_legendre - m, 1, o.ssa, o,
                                     zeroth[k].psi[m],
                                     storage.coefficients[k][m]);
                    apply_scattering(m, num_legendre - m, 1, o.ssa, o,
                                     delta_cos[k].psi[m],
                                     storage.coefficients[k][m], true);
                    apply_scattering(m, num_legendre - m, 1, o.ssa, o,
                                     delta_sin[k].psi[m], storage.sine[k][m]);
                }
                max_legendre = std::max(max_legendre, num_legendre);
            }
            auto pad = [&](Table& table) {
                for (auto& column : table) {
                    const int have = static_cast<int>(column.size());
                    column.resize(max_legendre);
                    for (int m = 0; m < max_legendre; ++m) {
                        const int cols = max_legendre - m;
                        if (m >= have) {
                            column[m].setZero(num_levels, cols);
                        } else if (column[m].cols() < cols) {
                            const Eigen::Index old = column[m].cols();
                            column[m].conservativeResize(num_levels, cols);
                            column[m].rightCols(cols - old).setZero();
                        }
                    }
                }
            };
            pad(storage.coefficients);
            pad(storage.sine);
            storage.num_legendre = max_legendre;
            prepare_functions(storage);
            storage.adjoint_work.build = -1;
            storage.ground.setZero();
            reflect(storage.surface.los, zeroth, storage.ground);
            reflect(storage.surface.los, delta_cos, storage.ground);
            reflect_sine(storage.surface.los, delta_sin, storage.ground);
        }

        namespace {
            /** acc += w cos(phi) X and acc += w sin(phi) X for a field X of
             *  cosine (c) and sine (s) modes; modes past acc's are dropped,
             *  cos(-phi) = cos(phi) and sin(-phi) = -sin(phi) fold m = 0. */
            void add_times_cos(const std::vector<Eigen::VectorXd>& xc,
                               const std::vector<Eigen::VectorXd>& xs, double w,
                               std::vector<Eigen::VectorXd>& ac,
                               std::vector<Eigen::VectorXd>& as) {
                if (w == 0.0) {
                    return;
                }
                const int modes = static_cast<int>(ac.size());
                const double h = 0.5 * w;
                for (int m = 0; m < modes; ++m) {
                    // cos(m phi) cos(phi) = (cos((m+1) phi) + cos((m-1) phi))/2
                    if (m + 1 < modes) {
                        ac[m + 1] += h * xc[m];
                    }
                    const int lower = std::abs(m - 1);
                    if (lower < modes) {
                        ac[lower] += h * xc[m];
                    }
                    if (m == 0) {
                        continue;
                    }
                    // sin(m phi) cos(phi) = (sin((m+1) phi) + sin((m-1) phi))/2
                    if (m + 1 < modes) {
                        as[m + 1] += h * xs[m];
                    }
                    if (m - 1 >= 1) {
                        as[m - 1] += h * xs[m];
                    }
                }
            }

            void add_times_sin(const std::vector<Eigen::VectorXd>& xc,
                               const std::vector<Eigen::VectorXd>& xs, double w,
                               std::vector<Eigen::VectorXd>& ac,
                               std::vector<Eigen::VectorXd>& as) {
                if (w == 0.0) {
                    return;
                }
                const int modes = static_cast<int>(ac.size());
                const double h = 0.5 * w;
                for (int m = 0; m < modes; ++m) {
                    // cos(m phi) sin(phi) = (sin((m+1) phi) - sin((m-1) phi))/2
                    if (m + 1 < modes) {
                        as[m + 1] += h * xc[m];
                    }
                    if (m - 1 >= 1) {
                        as[m - 1] -= h * xc[m];
                    } else if (m == 0 && modes > 1) {
                        as[1] += h * xc[0]; // -sin(-phi) = sin(phi)
                    }
                    if (m == 0) {
                        continue;
                    }
                    // sin(m phi) sin(phi) = (cos((m-1) phi) - cos((m+1) phi))/2
                    ac[m - 1] += h * xs[m];
                    if (m + 1 < modes) {
                        ac[m + 1] -= h * xs[m];
                    }
                }
            }
        } // namespace

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::ladder_source(
            int k, const std::vector<std::vector<RowMatrix>>& cos,
            const std::vector<std::vector<RowMatrix>>& sin,
            const std::vector<int>& legendre, const Eigen::VectorXd& streaming,
            std::vector<RowMatrix>& source) const {
            const int modes = legendre[k];
            const int J = m_num_sub;
            const int num_columns = static_cast<int>(cos.size());
            const Eigen::Index slots = streaming.size();
            source.assign(modes, RowMatrix::Zero(slots, 2 * J));
            // column kk's mode m, sub-column j (zero past its modes)
            auto value = [&](const std::vector<std::vector<RowMatrix>>& field,
                             int kk, int m, int j) -> Eigen::VectorXd {
                if (m >= legendre[kk]) {
                    return Eigen::VectorXd::Zero(slots);
                }
                return field[kk][m].col(j);
            };
            // three-point derivative over offsets -1, 0, +1, one-sided at
            // the ends, step h
            auto stencil = [&](const Eigen::VectorXd& f0,
                               const Eigen::VectorXd& f1,
                               const Eigen::VectorXd& f2, int at,
                               double h) -> Eigen::VectorXd {
                if (at == 0) {
                    return (-3.0 * f0 + 4.0 * f1 - f2) / (2.0 * h);
                }
                if (at == 1) {
                    return (f2 - f0) / (2.0 * h);
                }
                return (3.0 * f2 - 4.0 * f1 + f0) / (2.0 * h);
            };
            // derivative along the plane (2D) per radian of horizontal angle
            auto along = [&](const std::vector<std::vector<RowMatrix>>& field,
                             int m, int j) -> Eigen::VectorXd {
                if (m_geometry_2d == nullptr || num_columns < 2) {
                    return Eigen::VectorXd::Zero(slots);
                }
                const Eigen::VectorXd& a = m_column_angle;
                if (num_columns == 2) {
                    return (value(field, 1, m, j) - value(field, 0, m, j)) /
                           (a(1) - a(0));
                }
                // evenly spaced columns
                const double h =
                    (a(num_columns - 1) - a(0)) / (num_columns - 1);
                const int mid = std::clamp(k, 1, num_columns - 2);
                return stencil(value(field, mid - 1, m, j),
                               value(field, mid, m, j),
                               value(field, mid + 1, m, j), k - mid + 1, h);
            };
            std::vector<Eigen::VectorXd> fc(modes), fs(modes), dc(modes),
                ds(modes), ac(modes), as(modes), gc(modes), gs(modes);
            for (int j = 0; j < J; ++j) {
                const LadderPoint& point = m_ladder_points[k * J + j];
                for (int m = 0; m < modes; ++m) {
                    ac[m].setZero(slots);
                    as[m].setZero(slots);
                }
                // along the sub-column stencil
                for (int m = 0; m < modes; ++m) {
                    if (J == 1) {
                        dc[m].setZero(slots);
                        ds[m].setZero(slots);
                        continue;
                    }
                    dc[m] = stencil(cos[k][m].col(0), cos[k][m].col(1),
                                    cos[k][m].col(2), j, kLadderStep);
                    ds[m] = stencil(sin[k][m].col(0), sin[k][m].col(1),
                                    sin[k][m].col(2), j, kLadderStep);
                }
                add_times_cos(dc, ds, point.stencil_cos, ac, as);
                add_times_sin(dc, ds, point.stencil_sin, ac, as);
                // along the plane
                if (m_geometry_2d != nullptr) {
                    for (int m = 0; m < modes; ++m) {
                        dc[m] = along(cos, m, j) / point.along_scale;
                        ds[m] = along(sin, m, j) / point.along_scale;
                    }
                    add_times_cos(dc, ds, point.along_cos, ac, as);
                    add_times_sin(dc, ds, point.along_sin, ac, as);
                }
                // rotation of e_s: sin(phi) cot(SZA) dF/dphi.  At the
                // subsolar point dF/dphi vanishes and the product is its
                // derivative in SZA.
                for (int m = 0; m < modes; ++m) {
                    if (point.subsolar) {
                        gc[m] = m * stencil(sin[k][m].col(0), sin[k][m].col(1),
                                            sin[k][m].col(2), j, kLadderStep);
                        gs[m] = -m * stencil(cos[k][m].col(0), cos[k][m].col(1),
                                             cos[k][m].col(2), j, kLadderStep);
                    } else {
                        gc[m] = m * sin[k][m].col(j);
                        gs[m] = -m * cos[k][m].col(j);
                    }
                }
                add_times_sin(gc, gs, point.subsolar ? 1.0 : point.cot_sza, ac,
                              as);
                for (int m = 0; m < modes; ++m) {
                    source[m].col(j) = -(streaming.array() * ac[m].array());
                    if (m > 0) {
                        source[m].col(J + j) =
                            -(streaming.array() * as[m].array());
                    }
                }
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::reflect_sine(
            const std::vector<Eigen::MatrixXd>& los,
            const std::vector<ColumnSolution>& solutions,
            Eigen::MatrixXd& out) const {
            const int num_los = static_cast<int>(m_ground_los.size());
            for (size_t k = 0; k < solutions.size(); ++k) {
                const auto& ground = solutions[k].ground;
                const size_t modes = std::min(ground.size(), los.size());
                for (size_t m = 1; m < modes; ++m) {
                    const Eigen::VectorXd values = los[m] * ground[m];
                    for (int i = 0; i < num_los; ++i) {
                        const double phi =
                            m_ground_samples[m_ground_los[i]].phi;
                        out(i, k) -= std::sin(m * phi) * values(i);
                    }
                }
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::expand_surface(
            ThreadStorage& storage, int wavelidx, int deriv, int num_modes,
            SurfaceExpansion& expansion) const {
            prepare_azimuth(storage, num_modes);
            static const std::vector<std::pair<int, double>> uniform;
            expand_core(storage, wavelidx, deriv, num_modes, uniform,
                        m_beam_cos_sza, expansion.brdf, expansion.brdf_solar);
            expand_los(storage, wavelidx, deriv, num_modes, expansion.los);
        }

        // rho_m = (2 - delta_m0) / pi int_0^pi rho(dphi) cos(m dphi) ddphi by
        // Gauss-Legendre in dphi (discrete ordinates uses 512 nodes,
        // sktran_do_surface.h); a surface with one mode does not depend on
        // the azimuth and is sampled once.
        template <int NSTOKES>
        void
        CurvedColumnSource<NSTOKES>::prepare_azimuth(ThreadStorage& storage,
                                                     int num_modes) const {
            const auto& surface = m_atmosphere->surface();
            const int nodes = surface.max_azimuthal_order() == 1
                                  ? 1
                                  : std::max(128, 2 * num_modes + 16);
            if (storage.project.cols() == num_modes &&
                storage.azimuth.size() == nodes) {
                return;
            }
            if (nodes == 1) {
                storage.azimuth.setZero(1);
                storage.project.setOnes(1, num_modes);
                return;
            }
            Eigen::VectorXd weights;
            gauss_legendre_unit(nodes, storage.azimuth, weights);
            storage.azimuth *= kPi;
            storage.project.resize(nodes, num_modes);
            for (int j = 0; j < nodes; ++j) {
                for (int m = 0; m < num_modes; ++m) {
                    storage.project(j, m) = weights(j) * (m == 0 ? 1.0 : 2.0) *
                                            std::cos(m * storage.azimuth(j));
                }
            }
        }

        namespace {
            /** modes = rho_m(mu_in, mu_out) of the surface at horizontal
             *  weights (empty: uniform), deriv < 0 for the BRDF itself */
            template <int NSTOKES>
            void
            brdf_modes(const sasktran2::atmosphere::Surface<NSTOKES>& surface,
                       int wavelidx, int deriv,
                       const std::vector<std::pair<int, double>>& weights,
                       const Eigen::VectorXd& azimuth,
                       const Eigen::MatrixXd& project, double mu_in,
                       double mu_out, Eigen::RowVectorXd& samples,
                       Eigen::RowVectorXd& modes) {
                samples.resize(azimuth.size());
                for (Eigen::Index j = 0; j < azimuth.size(); ++j) {
                    if (weights.empty()) {
                        samples(j) =
                            deriv < 0 ? surface.brdf(wavelidx, mu_in, mu_out,
                                                     azimuth(j))(0, 0)
                                      : surface.d_brdf(wavelidx, mu_in, mu_out,
                                                       azimuth(j), deriv)(0, 0);
                    } else {
                        samples(j) =
                            deriv < 0 ? surface.brdf(wavelidx, mu_in, mu_out,
                                                     azimuth(j), weights)(0, 0)
                                      : surface.d_brdf(wavelidx, mu_in, mu_out,
                                                       azimuth(j), deriv,
                                                       weights)(0, 0);
                    }
                }
                modes.noalias() = samples * project;
            }
        } // namespace

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::expand_core(
            const ThreadStorage& storage, int wavelidx, int deriv,
            int num_modes, const std::vector<std::pair<int, double>>& weights,
            const Eigen::VectorXd& cos_sza, std::vector<Eigen::MatrixXd>& brdf,
            std::vector<Eigen::MatrixXd>& brdf_solar) const {
            const auto& surface = m_atmosphere->surface();
            Eigen::RowVectorXd samples;
            Eigen::RowVectorXd modes(num_modes);
            auto expand = [&](double mu_in, double mu_out) {
                brdf_modes(surface, wavelidx, deriv, weights, storage.azimuth,
                           storage.project, mu_in, mu_out, samples, modes);
            };
            const int core = m_rays->num_core();
            const Eigen::VectorXd& core_mu = m_rays->core_mu();
            const int num_columns = static_cast<int>(cos_sza.size());
            brdf.assign(num_modes, Eigen::MatrixXd(core, core));
            brdf_solar.assign(num_modes, Eigen::MatrixXd(core, num_columns));
            for (int out = 0; out < core; ++out) {
                for (int in = 0; in < core; ++in) {
                    expand(core_mu(in), core_mu(out));
                    for (int m = 0; m < num_modes; ++m) {
                        brdf[m](out, in) = modes(m);
                    }
                }
                for (int k = 0; k < num_columns; ++k) {
                    // the direct beam is zero below the horizon; keep the
                    // BRDF finite there
                    expand(std::max(cos_sza(k), 1e-6), core_mu(out));
                    for (int m = 0; m < num_modes; ++m) {
                        brdf_solar[m](out, k) = modes(m);
                    }
                }
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::expand_los(
            const ThreadStorage& storage, int wavelidx, int deriv,
            int num_modes, std::vector<Eigen::MatrixXd>& los) const {
            const auto& surface = m_atmosphere->surface();
            Eigen::RowVectorXd samples;
            Eigen::RowVectorXd modes(num_modes);
            const int core = m_rays->num_core();
            const Eigen::VectorXd& core_mu = m_rays->core_mu();
            const int num_los = static_cast<int>(m_ground_los.size());
            los.assign(num_modes, Eigen::MatrixXd(num_los, core));
            for (int i = 0; i < num_los; ++i) {
                const GroundSample& ground = m_ground_samples[m_ground_los[i]];
                for (int c = 0; c < core; ++c) {
                    brdf_modes(surface, wavelidx, deriv, ground.surface_weights,
                               storage.azimuth, storage.project, core_mu(c),
                               ground.mu, samples, modes);
                    const double flux =
                        kPi * m_rays->core_weight()(c) * core_mu(c);
                    for (int m = 0; m < num_modes; ++m) {
                        los[m](i, c) = (m == 0 ? 2.0 : 1.0) * flux * modes(m);
                    }
                }
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::reflect(
            const std::vector<Eigen::MatrixXd>& los,
            const std::vector<ColumnSolution>& solutions,
            Eigen::MatrixXd& out) const {
            const int num_los = static_cast<int>(m_ground_los.size());
            for (size_t k = 0; k < solutions.size(); ++k) {
                const auto& ground = solutions[k].ground;
                const size_t modes = std::min(ground.size(), los.size());
                for (size_t m = 0; m < modes; ++m) {
                    const Eigen::VectorXd values = los[m] * ground[m];
                    for (int i = 0; i < num_los; ++i) {
                        const double phi =
                            m_ground_samples[m_ground_los[i]].phi;
                        out(i, k) += std::cos(m * phi) * values(i);
                    }
                }
            }
        }

        // J = sum_m sum_l Pi_l^m(mu) c_l^m(z, sza), with I and Q on
        // cos(m phi) and U on -sin(m phi), c linear in altitude and in
        // cos(SZA).  Pi_l = [[P, 0, 0], [0, R, -T], [0, -T, R]].
        //
        // The modes' azimuth is saz - pi: phi = pi - saz runs the other way.
        // Discrete ordinates puts its modes on cos(m saz) and sin(m saz)
        // (do_source_diffuse_storage.cpp); the curved column's are those
        // times (-1)^m, cos(m (saz - pi)) and sin(m (saz - pi)) = -sin(m phi).
        // I and Q cannot tell the direction apart, U can: with +sin(m phi)
        // U has the wrong sign off the principal plane
        // (test_vector_matches_discrete_ordinates_in_the_plane_parallel_limit).
        template <int NSTOKES>
        void
        CurvedColumnSource<NSTOKES>::prepare_functions(ThreadStorage& storage) {
            if constexpr (NSTOKES == 3) {
                if (!storage.functions ||
                    storage.functions->max_legendre() < storage.num_legendre) {
                    storage.functions = std::make_unique<GeneralisedRecurrence>(
                        storage.num_legendre);
                }
            } else {
                if (!storage.recurrence ||
                    storage.recurrence->max_legendre() < storage.num_legendre) {
                    storage.recurrence =
                        std::make_unique<PbarRecurrence>(storage.num_legendre);
                }
            }
        }

        template <int NSTOKES>
        template <typename Visit>
        void
        CurvedColumnSource<NSTOKES>::visit_modes(const ThreadStorage& storage,
                                                 const LayerSample& sample,
                                                 Visit&& visit) const {
            const int num_legendre = storage.num_legendre;
            // p, r and t of one mode, on the stack for the usual orders
            constexpr int kStack = 64;
            const int size = std::max(num_legendre, kStack);
            double stack[3 * kStack];
            std::vector<double> heap;
            double* p = stack;
            if (num_legendre > kStack) {
                heap.resize(3 * static_cast<size_t>(size));
                p = heap.data();
            }
            double* r = p + size;
            double* t = r + size;
            // cos(m phi) and sin(m phi) by rotation
            const double cos_1 = std::cos(sample.phi);
            const double sin_1 = std::sin(sample.phi);
            double cos_m = 1.0;
            double sin_m = 0.0;
            const double sine =
                std::sqrt(std::max(0.0, 1.0 - sample.mu * sample.mu));
            double power = 1.0; // sine^m
            for (int m = 0; m < num_legendre; ++m) {
                const int lm = num_legendre - m;
                if constexpr (NSTOKES == 1) {
                    storage.recurrence->evaluate_sectoral(num_legendre, m,
                                                          sample.mu, power, p);
                    visit(m, lm, 1, p, r, t, cos_m, sin_m);
                } else {
                    storage.functions->evaluate(num_legendre, m, sample.mu, p,
                                                r, t);
                    visit(m, lm, storage.op->num_components(m), p, r, t, cos_m,
                          sin_m);
                }
                power *= sine;
                const double next = cos_m * cos_1 - sin_m * sin_1;
                sin_m = sin_m * cos_1 + cos_m * sin_1;
                cos_m = next;
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::add_mode_value(
            const Table& table, const Table* sine, const LayerSample& sample,
            int m, int lm, int components, const double* p, const double* r,
            const double* t, double cos_m, double sin_m,
            Eigen::Matrix<double, NSTOKES, 1>& value) {
            // the coefficients c(level, li * components + s) of the sample's
            // two levels side by side (a single one twice, weighted once)
            using Pair = Eigen::Array2d;
            const int upper = sample.num_alt - 1;
            const Pair alt_weight(sample.alt_weight[0],
                                  upper > 0 ? sample.alt_weight[upper] : 0.0);
            auto levels = [&](const Eigen::MatrixXd& c) {
                return [lower = c.data() + sample.alt_index[0],
                        higher = c.data() + sample.alt_index[upper],
                        rows = c.rows()](int col) {
                    return Pair(lower[col * rows], higher[col * rows]);
                };
            };
            if constexpr (NSTOKES == 1) {
                // sum over the sample's columns and levels of c(level, .) . p
                auto mode_sum = [&](const Table& source) {
                    double mode = 0.0;
                    for (int ks = 0; ks < sample.num_sza; ++ks) {
                        const auto c = levels(source[sample.sza_index[ks]][m]);
                        Pair dot = Pair::Zero();
                        for (int li = 0; li < lm; ++li) {
                            dot += p[li] * c(li);
                        }
                        mode +=
                            sample.sza_weight[ks] * (alt_weight * dot).sum();
                    }
                    return mode;
                };
                value(0) += cos_m * mode_sum(table);
                if (sine != nullptr) {
                    // sin(m phi_true), phi_true = -phi
                    value(0) -= sin_m * mode_sum(*sine);
                }
            } else {
                Eigen::Vector3d mode = Eigen::Vector3d::Zero();
                for (int ks = 0; ks < sample.num_sza; ++ks) {
                    const auto c = levels(table[sample.sza_index[ks]][m]);
                    Pair i = Pair::Zero();
                    Pair q = Pair::Zero();
                    Pair u = Pair::Zero();
                    for (int li = 0; li < lm; ++li) {
                        const int col = li * components;
                        const Pair cq = c(col + 1);
                        i += p[li] * c(col);
                        q += r[li] * cq;
                        u -= t[li] * cq;
                        if (components == 3) {
                            const Pair cu = c(col + 2);
                            q -= t[li] * cu;
                            u += r[li] * cu;
                        }
                    }
                    const Pair weight = sample.sza_weight[ks] * alt_weight;
                    mode(0) += (weight * i).sum();
                    mode(1) += (weight * q).sum();
                    mode(2) += (weight * u).sum();
                }
                value(0) += cos_m * mode(0);
                value(1) += cos_m * mode(1);
                value(2) -= sin_m * mode(2);
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::add_mode_adjoint(
            const LayerSample& sample, int m, int lm, int components,
            const double* p, const double* r, const double* t, double cos_m,
            double sin_m, const Eigen::Matrix<double, NSTOKES, 1>& weight,
            Table& table_bar, int only_column) {
            // the table of column ks, or null to skip it
            auto column_bar = [&](int ks) -> Eigen::MatrixXd* {
                const int k = sample.sza_index[ks];
                if (only_column < 0) {
                    return &table_bar[k][m];
                }
                return k == only_column ? &table_bar[0][m] : nullptr;
            };
            if constexpr (NSTOKES == 1) {
                const double mode_bar = cos_m * weight(0);
                for (int ks = 0; ks < sample.num_sza; ++ks) {
                    Eigen::MatrixXd* bar = column_bar(ks);
                    if (bar == nullptr) {
                        continue;
                    }
                    const Eigen::Index rows = bar->rows();
                    for (int ka = 0; ka < sample.num_alt; ++ka) {
                        double* row = bar->data() + sample.alt_index[ka];
                        const double w = sample.sza_weight[ks] *
                                         sample.alt_weight[ka] * mode_bar;
                        for (int li = 0; li < lm; ++li) {
                            row[li * rows] += w * p[li];
                        }
                    }
                }
            } else {
                // cotangents of the mode sums in add_mode_value()
                const double bar_i = cos_m * weight(0);
                const double bar_q = cos_m * weight(1);
                const double bar_u = -sin_m * weight(2);
                for (int ks = 0; ks < sample.num_sza; ++ks) {
                    Eigen::MatrixXd* bar = column_bar(ks);
                    if (bar == nullptr) {
                        continue;
                    }
                    const Eigen::Index rows = bar->rows();
                    for (int ka = 0; ka < sample.num_alt; ++ka) {
                        const double w =
                            sample.sza_weight[ks] * sample.alt_weight[ka];
                        const double wi = w * bar_i;
                        const double wq = w * bar_q;
                        const double wu = w * bar_u;
                        double* row = bar->data() + sample.alt_index[ka];
                        for (int li = 0; li < lm; ++li) {
                            row[0] += wi * p[li];
                            row[rows] += wq * r[li] - wu * t[li];
                            if (components == 3) {
                                row[2 * rows] += wu * r[li] - wq * t[li];
                            }
                            row += components * rows;
                        }
                    }
                }
            }
        }

        template <int NSTOKES>
        Eigen::Matrix<double, NSTOKES, 1>
        CurvedColumnSource<NSTOKES>::source_value(
            const ThreadStorage& storage, const Table& table,
            const LayerSample& sample) const {
            Eigen::Matrix<double, NSTOKES, 1> value;
            value.setZero();
            const Table* sine = storage.sine.empty() ? nullptr : &storage.sine;
            visit_modes(storage, sample,
                        [&](int m, int lm, int components, const double* p,
                            const double* r, const double* t, double cos_m,
                            double sin_m) {
                            add_mode_value(table, sine, sample, m, lm,
                                           components, p, r, t, cos_m, sin_m,
                                           value);
                        });
            return value;
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::source_values(
            const ThreadStorage& storage, const Table& table,
            const Table& d_table, const LayerSample& sample,
            Eigen::Matrix<double, NSTOKES, 1>& value,
            Eigen::Matrix<double, NSTOKES, 1>& d_value) const {
            value.setZero();
            d_value.setZero();
            const Table* sine = storage.sine.empty() ? nullptr : &storage.sine;
            visit_modes(
                storage, sample,
                [&](int m, int lm, int components, const double* p,
                    const double* r, const double* t, double cos_m,
                    double sin_m) {
                    add_mode_value(table, sine, sample, m, lm, components, p, r,
                                   t, cos_m, sin_m, value);
                    add_mode_value(d_table, nullptr, sample, m, lm, components,
                                   p, r, t, cos_m, sin_m, d_value);
                });
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::source_value_adjoint(
            const ThreadStorage& storage, const LayerSample& sample,
            const Eigen::Matrix<double, NSTOKES, 1>& weight, Table& table_bar,
            int only_column, Eigen::Matrix<double, NSTOKES, 1>* value) const {
            if (value != nullptr) {
                value->setZero();
            }
            const Table* sine = storage.sine.empty() ? nullptr : &storage.sine;
            visit_modes(storage, sample,
                        [&](int m, int lm, int components, const double* p,
                            const double* r, const double* t, double cos_m,
                            double sin_m) {
                            if (value != nullptr) {
                                add_mode_value(storage.coefficients, sine,
                                               sample, m, lm, components, p, r,
                                               t, cos_m, sin_m, *value);
                            }
                            add_mode_adjoint(sample, m, lm, components, p, r, t,
                                             cos_m, sin_m, weight, table_bar,
                                             only_column);
                        });
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::integrated_source(
            const sasktran2::WavelengthBlock<>&, int losidx, int layeridx,
            int wavel_threadidx, int threadidx,
            const sasktran2::raytracing::TracedLayer& layer,
            const sasktran2::raytracing::GridWeightStencilView&,
            const sasktran2::raytracing::GridWeightStencilView&,
            const sasktran2::WavelengthBlockODView& shell_od,
            sasktran2::WavelengthBlockDual<NSTOKES>& block_source,
            typename SourceTermInterface<NSTOKES>::IntegrationDirection) const {
            sasktran2::WavelengthBlockLaneDualView<NSTOKES> source(block_source,
                                                                   0);
            const bool jacobian = source.derivative_size() > 0;
            if (jacobian && m_geometry_2d == nullptr) {
                // every layer attenuates, with or without a source
                RayStorage& ray = m_ray_storage.at(threadidx);
                ray.layer_index.push_back(
                    layer.layer_distance < MINIMUM_SHELL_SIZE_M ? -1
                                                                : layeridx);
                ray.layer_od.push_back(shell_od.od(0));
            }
            if (layer.layer_distance < MINIMUM_SHELL_SIZE_M) {
                return;
            }
            const ThreadStorage& storage = m_thread_storage[wavel_threadidx];
            // The table already contains the single scatter albedo.
            const Eigen::Matrix<double, NSTOKES, 1> value =
                source_value(storage, storage.coefficients,
                             m_layer_samples[losidx][layeridx]);
            const double attenuation = shell_od.exp_minus_od(0);
            source.value += (1.0 - attenuation) * value;
            if (jacobian) {
                // d(1 - exp(-od)) = exp(-od) d od; the tables' derivatives
                // are added in start_of_ray_source
                for (auto it = shell_od.derivative_iterator(); it; ++it) {
                    source.deriv.col(it.index()) +=
                        (it.value() * attenuation) * value;
                }
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::end_of_ray_source(
            const sasktran2::WavelengthBlock<>&, int losidx,
            int wavel_threadidx, int threadidx,
            sasktran2::WavelengthBlockDual<NSTOKES>& block_source) const {
            sasktran2::WavelengthBlockLaneDualView<NSTOKES> source(block_source,
                                                                   0);
            if (source.derivative_size() > 0) {
                // a new line of sight starts here
                RayStorage& ray = m_ray_storage.at(threadidx);
                ray.layer_index.clear();
                ray.layer_od.clear();
            }
            const GroundSample& ground = m_ground_samples[losidx];
            if (!ground.hit) {
                return;
            }
            const ThreadStorage& storage = m_thread_storage[wavel_threadidx];
            for (int ks = 0; ks < ground.num_sza; ++ks) {
                source.value(0) +=
                    ground.sza_weight[ks] *
                    storage.ground(ground.index, ground.sza_index[ks]);
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::start_of_ray_source(
            const sasktran2::WavelengthBlock<>& block, int losidx,
            int wavel_threadidx, int threadidx,
            sasktran2::WavelengthBlockDual<NSTOKES>& block_source) const {
            sasktran2::WavelengthBlockLaneDualView<NSTOKES> source(block_source,
                                                                   0);
            if (source.derivative_size() == 0) {
                return;
            }
            const ThreadStorage& storage = m_thread_storage[wavel_threadidx];
            check_wavelength(storage, block.start);
            if (m_geometry_2d != nullptr) {
                // every line of sight at once (jacobian_2d)
                {
                    std::lock_guard<std::mutex> lock(*storage.adjoint_lock);
                    if (!storage.jacobian_ready) {
                        jacobian_2d(storage, block.start);
                        storage.jacobian_ready = true;
                    }
                }
                if (storage.jacobian.rows() != source.derivative_size()) {
                    throw std::logic_error(
                        "curved_column: derivative size differs from the "
                        "atmosphere's");
                }
                source.deriv +=
                    storage.jacobian.middleCols(losidx * NSTOKES, NSTOKES)
                        .transpose();
                return;
            }
            RayStorage& ray = m_ray_storage.at(threadidx);
            // Layers were integrated from the far end towards the observer:
            // the source of layer i reaches the observer through the layers
            // after it.
            const int num_layers = static_cast<int>(ray.layer_od.size());
            std::vector<double> factor(num_layers);
            double after = 0.0;
            for (int i = num_layers - 1; i >= 0; --i) {
                factor[i] = std::exp(-after) * (-std::expm1(-ray.layer_od[i]));
                after += ray.layer_od[i];
            }
            const GroundSample& ground = m_ground_samples[losidx];
            // one cotangent set per Stokes component, solved together
            std::vector<Table> coefficient_bar(NSTOKES);
            std::vector<Eigen::MatrixXd> ground_bar(NSTOKES);
            for (int s = 0; s < NSTOKES; ++s) {
                zero_like(storage.coefficients, coefficient_bar[s]);
                ground_bar[s].setZero(storage.ground.rows(),
                                      storage.ground.cols());
                Eigen::Matrix<double, NSTOKES, 1> weight;
                for (int i = 0; i < num_layers; ++i) {
                    if (ray.layer_index[i] < 0) {
                        continue;
                    }
                    weight.setZero();
                    weight(s) = factor[i];
                    source_value_adjoint(
                        storage, m_layer_samples[losidx][ray.layer_index[i]],
                        weight, coefficient_bar[s]);
                }
                if (s == 0 && ground.hit) {
                    for (int ks = 0; ks < ground.num_sza; ++ks) {
                        ground_bar[s](ground.index, ground.sza_index[ks]) +=
                            std::exp(-after) * ground.sza_weight[ks];
                    }
                }
            }
            Eigen::MatrixXd gradient =
                Eigen::MatrixXd::Zero(source.derivative_size(), NSTOKES);
            table_adjoint(storage, block.start, coefficient_bar, ground_bar,
                          gradient);
            source.deriv += gradient.transpose();
            ray.layer_index.clear();
            ray.layer_od.clear();
        }

        template <int NSTOKES>
        int CurvedColumnSource<NSTOKES>::derivative_orders(int wavelidx,
                                                           int num_used) const {
            const auto& storage = m_atmosphere->storage();
            const int num_groups = m_atmosphere->num_scattering_deriv_groups();
            // every location: the levels in 1D, levels and horizontal
            // positions in 2D
            const int num_locations =
                static_cast<int>(storage.total_extinction.rows());
            constexpr int stack = NSTOKES == 1 ? 1 : 4;
            if (num_groups == 0 ||
                storage.d_leg_coeff.dimension(3) < num_groups) {
                return 1;
            }
            if (storage.applied_f_order > 0) {
                // d f changes every truncated order
                for (int g = 0; g < num_groups; ++g) {
                    for (int j = 0; j < num_locations; ++j) {
                        if (storage.d_f(j, wavelidx, g) != 0.0) {
                            return num_used;
                        }
                    }
                }
            }
            const int rows = std::min<int>(
                num_used, storage.d_leg_coeff.dimension(0) / stack);
            int orders = 1;
            for (int g = 0; g < num_groups; ++g) {
                for (int j = 0; j < num_locations; ++j) {
                    for (int l = rows - 1; l >= orders; --l) {
                        bool nonzero = false;
                        for (int c = 0; c < stack; ++c) {
                            nonzero = nonzero ||
                                      storage.d_leg_coeff(stack * l + c, j,
                                                          wavelidx, g) != 0.0;
                        }
                        if (nonzero) {
                            orders = l + 1;
                            break;
                        }
                    }
                }
            }
            return orders;
        }

        template <int NSTOKES>
        ColumnOperator::ForcingShift CurvedColumnSource<NSTOKES>::forcing_shift(
            const std::vector<Eigen::MatrixXd>& fit,
            const Eigen::MatrixXd& transmission,
            const std::vector<Eigen::MatrixXd>& brdf_solar,
            int num_modes) const {
            const int num_core = m_rays->num_core();
            ColumnOperator::ForcingShift shift;
            shift.transmission.reserve(fit.size());
            for (const Eigen::MatrixXd& weights : fit) {
                shift.transmission.emplace_back(transmission * weights);
            }
            shift.ground.assign(
                num_modes,
                Eigen::MatrixXd::Zero(fit.size() * num_core, fit[0].cols()));
            const Eigen::VectorXd beam =
                m_beam_cos_sza.array().max(0.0) *
                transmission.row(0).transpose().array();
            for (int m = 0;
                 m < std::min(num_modes, static_cast<int>(brdf_solar.size()));
                 ++m) {
                // the sun's propagation azimuth is pi
                const Eigen::MatrixXd reflected = (m % 2 == 0 ? 1.0 : -1.0) *
                                                  brdf_solar[m] *
                                                  beam.asDiagonal();
                for (size_t i = 0; i < fit.size(); ++i) {
                    shift.ground[m]
                        .middleRows(i * num_core, num_core)
                        .noalias() = reflected * fit[i];
                }
            }
            return shift;
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::forcing_shift_adjoint(
            const ThreadStorage& storage,
            const ColumnOperator::ForcingShift& shift_bar,
            Eigen::MatrixXd& transmission_bar,
            std::vector<Eigen::MatrixXd>& brdf_solar_bar) const {
            const int num_core = m_rays->num_core();
            const Eigen::MatrixXd& transmission = storage.transmission;
            transmission_bar.setZero(transmission.rows(), transmission.cols());
            for (size_t i = 0; i < m_forcing_fit.size(); ++i) {
                transmission_bar.noalias() +=
                    shift_bar.transmission[i] * m_forcing_fit[i].transpose();
            }
            brdf_solar_bar.resize(shift_bar.ground.size());
            for (size_t m = 0; m < shift_bar.ground.size(); ++m) {
                Eigen::MatrixXd reflected_bar =
                    Eigen::MatrixXd::Zero(num_core, transmission.cols());
                for (size_t i = 0; i < m_forcing_fit.size(); ++i) {
                    reflected_bar.noalias() +=
                        shift_bar.ground[m].middleRows(i * num_core, num_core) *
                        m_forcing_fit[i].transpose();
                }
                const Eigen::RowVectorXd mu0 =
                    (m % 2 == 0 ? 1.0 : -1.0) *
                    m_beam_cos_sza.cwiseMax(0.0).transpose();
                transmission_bar.row(0) += storage.surface.brdf_solar[m]
                                               .cwiseProduct(reflected_bar)
                                               .colwise()
                                               .sum()
                                               .cwiseProduct(mu0);
                brdf_solar_bar[m] =
                    reflected_bar *
                    mu0.cwiseProduct(transmission.row(0)).asDiagonal();
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::optics_tangent(
            const ThreadStorage& storage, int wavelidx,
            Eigen::Ref<const Eigen::VectorXd> tangent, ColumnOptics& d_optics,
            Eigen::MatrixXd& d_transmission) const {
            const int num_levels = m_rays->num_levels();
            column_optics_tangent(nullptr, wavelidx, storage.optics, tangent,
                                  d_optics);
            d_optics.brdf.clear();
            d_optics.brdf_solar.clear();
            const int surface_start = m_atmosphere->surface_deriv_start_index();
            for (size_t d = 0; d < storage.d_surface.size(); ++d) {
                const double direction =
                    tangent(surface_start + static_cast<int>(d));
                if (direction == 0.0) {
                    continue;
                }
                const SurfaceExpansion& expansion = storage.d_surface[d];
                if (d_optics.brdf.empty()) {
                    d_optics.brdf = expansion.brdf;
                    d_optics.brdf_solar = expansion.brdf_solar;
                    for (auto& values : d_optics.brdf) {
                        values *= direction;
                    }
                    for (auto& values : d_optics.brdf_solar) {
                        values *= direction;
                    }
                    continue;
                }
                for (size_t m = 0; m < expansion.brdf.size(); ++m) {
                    d_optics.brdf[m] += direction * expansion.brdf[m];
                    d_optics.brdf_solar[m] +=
                        direction * expansion.brdf_solar[m];
                }
            }
            // transmission = exp(-M extinction), zero in shadow; in 1D the
            // atmosphere's locations are its altitudes
            const Eigen::VectorXd d_od = m_solar_matrix * d_optics.extinction;
            const int num_beams = static_cast<int>(storage.transmission.cols());
            d_transmission.resize(num_levels, num_beams);
            for (int k = 0; k < num_beams; ++k) {
                for (int j = 0; j < num_levels; ++j) {
                    d_transmission(j, k) =
                        -storage.transmission(j, k) * d_od(j + k * num_levels);
                }
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::table_adjoint(
            const ThreadStorage& storage, int wavelidx,
            const std::vector<Table>& coefficient_bar,
            const std::vector<Eigen::MatrixXd>& ground_bar,
            Eigen::Ref<Eigen::MatrixXd> native_gradient) const {
            const int num_los = static_cast<int>(m_ground_los.size());
            const int num_levels = m_rays->num_levels();
            const int num_columns = static_cast<int>(storage.solutions.size());
            const int num_legendre = storage.num_legendre;
            const int groups = static_cast<int>(coefficient_bar.size());
            const ColumnOptics& optics = storage.optics;
            {
                // every line of sight at this wavelength shares the work
                std::lock_guard<std::mutex> lock(*storage.adjoint_lock);
                if (storage.adjoint_work.build == storage.op->build_count()) {
                    // prepared
                } else if (m_forcing_order > 0) {
                    storage.op->prepare_shifted_adjoint(m_column_cos_sza,
                                                        storage.solutions,
                                                        storage.adjoint_work);
                } else {
                    storage.op->prepare_adjoint(
                        m_column_cos_sza, storage.transmission,
                        storage.solutions, storage.adjoint_work);
                }
            }

            // c = D psi with D = ssa B_l symmetric: psi_bar = D c_bar
            std::vector<ColumnOptics> table_gradient(groups);
            std::vector<std::vector<ColumnSolution>> cotangents(groups);
            for (int g = 0; g < groups; ++g) {
                table_gradient[g].ssa.setZero(num_levels);
                table_gradient[g].legendre.setZero(num_legendre, num_levels);
                if constexpr (NSTOKES == 3) {
                    table_gradient[g].a2.setZero(num_legendre, num_levels);
                    table_gradient[g].a3.setZero(num_legendre, num_levels);
                    table_gradient[g].b1.setZero(num_legendre, num_levels);
                }
                cotangents[g].resize(num_columns);
                for (int k = 0; k < num_columns; ++k) {
                    ColumnSolution& cotangent = cotangents[g][k];
                    cotangent.psi.resize(num_legendre);
                    for (int m = 0; m < num_legendre; ++m) {
                        const int lm = num_legendre - m;
                        const int components = storage.op->num_components(m);
                        const Eigen::MatrixXd& bar = coefficient_bar[g][k][m];
                        if (bar.isZero(0.0)) {
                            // columns the line of sight does not reach
                            cotangent.psi[m].setZero(num_levels,
                                                     lm * components);
                            continue;
                        }
                        apply_scattering(m, lm, components, optics.ssa, optics,
                                         bar, cotangent.psi[m]);
                        scattering_gradient(m, lm, components, optics.ssa,
                                            optics, storage.solutions[k].psi[m],
                                            bar, table_gradient[g]);
                    }
                    // ground(i, k) = sum_m cos(m phi_i) los[m].row(i) .
                    // ground[k][m]; a line of sight reaches few (i, k)
                    const auto& ground = storage.solutions[k].ground;
                    cotangent.ground.resize(ground.size());
                    for (size_t m = 0; m < ground.size(); ++m) {
                        cotangent.ground[m].setZero(ground[m].size());
                    }
                    for (int i = 0; i < num_los; ++i) {
                        const double bar = ground_bar[g](i, k);
                        if (bar == 0.0) {
                            continue;
                        }
                        const double phi =
                            m_ground_samples[m_ground_los[i]].phi;
                        for (size_t m = 0; m < ground.size(); ++m) {
                            cotangent.ground[m] +=
                                (std::cos(m * phi) * bar) *
                                storage.surface.los[m].row(i).transpose();
                        }
                    }
                }
            }
            std::vector<ColumnOptics> gradients;
            std::vector<Eigen::MatrixXd> transmission_bar;
            if (m_forcing_order > 0) {
                std::vector<ColumnOperator::ForcingShift> shift_bar;
                storage.op->solve_shifted_adjoint(
                    m_column_cos_sza, storage.shift, storage.solutions,
                    cotangents, gradients, shift_bar, &storage.adjoint_work);
                transmission_bar.resize(groups);
                for (int g = 0; g < groups; ++g) {
                    forcing_shift_adjoint(storage, shift_bar[g],
                                          transmission_bar[g],
                                          gradients[g].brdf_solar);
                }
            } else {
                storage.op->solve_adjoint(
                    m_column_cos_sza, storage.transmission, storage.solutions,
                    cotangents, gradients, transmission_bar,
                    &storage.adjoint_work);
            }

            const int num_beams = static_cast<int>(storage.transmission.cols());
            Eigen::VectorXd od_bar(num_levels * num_beams);
            for (int g = 0; g < groups; ++g) {
                ColumnOptics& gradient = gradients[g];
                auto native = native_gradient.col(g);
                gradient.ssa += table_gradient[g].ssa;
                gradient.legendre += table_gradient[g].legendre;
                if constexpr (NSTOKES == 3) {
                    gradient.a2 += table_gradient[g].a2;
                    gradient.a3 += table_gradient[g].a3;
                    gradient.b1 += table_gradient[g].b1;
                }

                // transmission = exp(-M extinction)
                for (int k = 0; k < num_beams; ++k) {
                    for (int j = 0; j < num_levels; ++j) {
                        od_bar(j + k * num_levels) =
                            -storage.transmission(j, k) *
                            transmission_bar[g](j, k);
                    }
                }
                gradient.extinction.noalias() +=
                    m_solar_matrix.transpose() * od_bar;

                column_optics_adjoint(nullptr, wavelidx, optics, gradient,
                                      native);
                for (size_t d = 0; d < storage.d_surface.size(); ++d) {
                    const SurfaceExpansion& expansion = storage.d_surface[d];
                    double total = 0.0;
                    for (size_t m = 0; m < std::min(gradient.brdf.size(),
                                                    expansion.brdf.size());
                         ++m) {
                        total += gradient.brdf[m]
                                     .cwiseProduct(expansion.brdf[m])
                                     .sum() +
                                 gradient.brdf_solar[m]
                                     .cwiseProduct(expansion.brdf_solar[m])
                                     .sum();
                    }
                    // ground_bar . (d_los reflected ground)
                    for (int k = 0; k < num_columns; ++k) {
                        const auto& ground = storage.solutions[k].ground;
                        for (int i = 0; i < num_los; ++i) {
                            const double bar = ground_bar[g](i, k);
                            if (bar == 0.0) {
                                continue;
                            }
                            const double phi =
                                m_ground_samples[m_ground_los[i]].phi;
                            for (size_t m = 0;
                                 m <
                                 std::min(ground.size(), expansion.los.size());
                                 ++m) {
                                total += std::cos(m * phi) * bar *
                                         expansion.los[m].row(i).dot(ground[m]);
                            }
                        }
                    }
                    native(m_atmosphere->surface_deriv_start_index() +
                           static_cast<int>(d)) += total;
                }
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::calculate_jvp(
            const sasktran2::WavelengthBlock<>& block, int threadidx,
            Eigen::Ref<const Eigen::VectorXd> native_tangent) {
            if (native_tangent.isZero(0.0)) {
                // The tangent tables are zero: only the forward, reused if
                // current.  A linearization prepares its value so.
                ThreadStorage& storage = claim_storage(threadidx, block.start);
                if (!current_tables(storage, block.start)) {
                    calculate(block, threadidx);
                }
                zero_like(storage.coefficients, storage.d_coefficients);
                storage.d_ground.setZero(storage.ground.rows(),
                                         storage.ground.cols());
                storage.zero_tangent = true;
                return;
            }
            if (m_geometry_2d != nullptr && m_ladder_orders == 0) {
                // one pass: each column's tangent needs its own build
                ThreadStorage& storage = claim_storage(threadidx, block.start);
                stamp_tables(threadidx, -1);
                storage.jacobian_ready = false;
                storage.zero_tangent = false;
                calculate_2d(storage, block.start, num_used_orders(),
                             &native_tangent);
                stamp_tables(threadidx, block.start);
                return;
            }
            calculate(block, threadidx);
            ThreadStorage& storage = m_thread_storage[threadidx];
            storage.zero_tangent = false;
            ColumnOptics d_optics;
            Eigen::MatrixXd d_transmission;
            optics_tangent(storage, block.start, native_tangent, d_optics,
                           d_transmission);
            std::vector<ColumnSolution> d_solutions;
            if (m_forcing_order > 0) {
                const int num_modes = storage.op->num_surface_modes();
                ColumnOperator::ForcingShift d_shift =
                    forcing_shift(m_forcing_fit, d_transmission,
                                  storage.surface.brdf_solar, num_modes);
                const ColumnOperator::ForcingShift d_surface =
                    forcing_shift(m_forcing_fit, storage.transmission,
                                  d_optics.brdf_solar, num_modes);
                for (int m = 0; m < num_modes; ++m) {
                    d_shift.ground[m] += d_surface.ground[m];
                }
                d_optics.brdf_solar.clear();
                storage.op->solve_shifted_tangent(
                    m_column_cos_sza, storage.shift, storage.solutions,
                    d_optics, d_shift, d_solutions);
            } else {
                storage.op->solve_tangent(
                    m_column_cos_sza, storage.transmission, storage.solutions,
                    d_optics, d_transmission, d_solutions);
            }
            // dc = dD psi + D dpsi
            const int num_columns = static_cast<int>(storage.solutions.size());
            storage.d_coefficients.resize(num_columns);
            for (int k = 0; k < num_columns; ++k) {
                storage.d_coefficients[k].resize(storage.num_legendre);
                for (int m = 0; m < storage.num_legendre; ++m) {
                    const int lm = storage.num_legendre - m;
                    const int components = storage.op->num_components(m);
                    Eigen::MatrixXd& dc = storage.d_coefficients[k][m];
                    apply_scattering(m, lm, components, d_optics.ssa,
                                     storage.optics,
                                     storage.solutions[k].psi[m], dc);
                    apply_scattering(m, lm, components, storage.optics.ssa,
                                     d_optics, storage.solutions[k].psi[m], dc,
                                     true);
                    apply_scattering(m, lm, components, storage.optics.ssa,
                                     storage.optics, d_solutions[k].psi[m], dc,
                                     true);
                }
            }
            // d ground = los d_ground + d_los ground
            storage.d_ground.setZero(storage.ground.rows(),
                                     storage.ground.cols());
            reflect(storage.surface.los, d_solutions, storage.d_ground);
            const int surface_start = m_atmosphere->surface_deriv_start_index();
            for (size_t d = 0; d < storage.d_surface.size(); ++d) {
                const double direction =
                    native_tangent(surface_start + static_cast<int>(d));
                if (direction == 0.0) {
                    continue;
                }
                Eigen::MatrixXd d_ground = Eigen::MatrixXd::Zero(
                    storage.ground.rows(), storage.ground.cols());
                reflect(storage.d_surface[d].los, storage.solutions, d_ground);
                storage.d_ground += direction * d_ground;
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::calculate_vjp(
            const sasktran2::WavelengthBlock<>& block, int threadidx) {
            // The forward tables are reused if a calculation of this
            // wavelength and atmosphere state left them (a VJP after the
            // radiance of its linearization).  The adjoint does not change
            // them: finalize_vjp() rebuilds only the operator.
            const ThreadStorage& storage =
                claim_storage(threadidx, block.start);
            if (!current_tables(storage, block.start)) {
                calculate(block, threadidx);
            }
            const int last =
                std::min<int>(threadidx + m_config->num_source_threads(),
                              static_cast<int>(m_ray_storage.size()));
            for (int thread = threadidx; thread < last; ++thread) {
                zero_like(storage.coefficients,
                          m_ray_storage[thread].coefficient_bar);
                m_ray_storage[thread].ground_bar.setZero(storage.ground.rows(),
                                                         storage.ground.cols());
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::finalize_vjp(
            const sasktran2::WavelengthBlock<>& block, int threadidx,
            Eigen::Ref<Eigen::MatrixXd> native_gradient) const {
            const ThreadStorage& storage = m_thread_storage[threadidx];
            check_wavelength(storage, block.start);
            const int last =
                std::min<int>(threadidx + m_config->num_source_threads(),
                              static_cast<int>(m_ray_storage.size()));
            // the ray threads' cotangents, freed as they are summed:
            // calculate_vjp() sizes them again
            Table coefficient_bar =
                std::move(m_ray_storage[threadidx].coefficient_bar);
            Eigen::MatrixXd ground_bar =
                std::move(m_ray_storage[threadidx].ground_bar);
            for (int thread = threadidx + 1; thread < last; ++thread) {
                RayStorage& ray = m_ray_storage[thread];
                for (size_t k = 0; k < coefficient_bar.size(); ++k) {
                    for (size_t m = 0; m < coefficient_bar[k].size(); ++m) {
                        coefficient_bar[k][m] += ray.coefficient_bar[k][m];
                    }
                }
                ground_bar += ray.ground_bar;
                ray.coefficient_bar = Table();
                ray.ground_bar.resize(0, 0);
            }
            if (m_geometry_2d == nullptr) {
                table_adjoint(storage, block.start, {coefficient_bar},
                              {ground_bar}, native_gradient.leftCols(1));
                return;
            }
            // Geometry2D: one rebuild and adjoint per column the lines of
            // sight reached
            const int surface_start = m_atmosphere->surface_deriv_start_index();
            const int num_los = static_cast<int>(m_ground_los.size());
            const int num_columns = static_cast<int>(storage.solutions.size());
            for (size_t d = 0; d < storage.d_surface.size(); ++d) {
                double total = 0.0;
                for (int k = 0; k < num_columns; ++k) {
                    for (int i = 0; i < num_los; ++i) {
                        if (ground_bar(i, k) != 0.0) {
                            total += ground_bar(i, k) *
                                     surface_los_term(
                                         storage, static_cast<int>(d), i, k);
                        }
                    }
                }
                native_gradient(surface_start + static_cast<int>(d), 0) +=
                    total;
            }
            ColumnOptics optics;
            for (int k = 0; k < num_columns; ++k) {
                bool reached = !ground_bar.col(k).isZero(0.0);
                for (const auto& bar : coefficient_bar[k]) {
                    reached = reached || !bar.isZero(0.0);
                }
                if (!reached) {
                    continue;
                }
                build_column(storage, block.start, k, true, optics);
                const std::vector<ColumnSolution> solution{
                    storage.solutions[k]};
                column_adjoint(storage, block.start, k, optics, solution,
                               nullptr, {&coefficient_bar[k]},
                               Eigen::MatrixXd(ground_bar.col(k)),
                               native_gradient.leftCols(1));
            }
            storage.op->release_tables();
        }

        template <int NSTOKES>
        void
        CurvedColumnSource<NSTOKES>::jacobian_2d(const ThreadStorage& storage,
                                                 int wavelidx) const {
            const auto& atmosphere = m_atmosphere->storage();
            const int num_rays = static_cast<int>(m_layer_samples.size());
            const int num_deriv = m_atmosphere->num_deriv();
            const int num_columns = static_cast<int>(storage.solutions.size());
            const int num_los = static_cast<int>(m_ground_los.size());
            const int surface_start = m_atmosphere->surface_deriv_start_index();
            storage.jacobian.setZero(num_deriv, num_rays * NSTOKES);

            // The source of layer i reaches the observer through the layers
            // after it (integrated from the far end), with the integrator's
            // optical depths.
            std::vector<std::vector<double>> factor(num_rays);
            std::vector<double> ground_factor(num_rays);
            for (int r = 0; r < num_rays; ++r) {
                const Eigen::VectorXd od =
                    m_los_od_matrix[r] *
                    atmosphere.total_extinction.col(wavelidx);
                const int num_layers = static_cast<int>(od.size());
                factor[r].resize(num_layers);
                double after = 0.0;
                for (int i = num_layers - 1; i >= 0; --i) {
                    factor[r][i] = std::exp(-after) * (-std::expm1(-od(i)));
                    after += od(i);
                }
                ground_factor[r] = std::exp(-after);
            }

            // the surface's direct term: the BRDF at the ground point
            for (int r = 0; r < num_rays; ++r) {
                const GroundSample& ground = m_ground_samples[r];
                if (!ground.hit) {
                    continue;
                }
                for (size_t d = 0; d < storage.d_surface.size(); ++d) {
                    double total = 0.0;
                    for (int ks = 0; ks < ground.num_sza; ++ks) {
                        total += ground.sza_weight[ks] *
                                 surface_los_term(storage, static_cast<int>(d),
                                                  ground.index,
                                                  ground.sza_index[ks]);
                    }
                    storage.jacobian(surface_start + static_cast<int>(d),
                                     r * NSTOKES) += ground_factor[r] * total;
                }
            }

            // Per column, the (line of sight, Stokes) pairs that reach it,
            // through one build and its adjoint in chunks of sets.
            constexpr int kChunk = 8 * NSTOKES;
            ColumnOptics optics;
            for (int k = 0; k < num_columns; ++k) {
                std::vector<int> sets; // r * NSTOKES + s
                for (int r = 0; r < num_rays; ++r) {
                    const auto& columns = m_ray_columns[r];
                    if (std::binary_search(columns.begin(), columns.end(), k)) {
                        for (int s = 0; s < NSTOKES; ++s) {
                            sets.push_back(r * NSTOKES + s);
                        }
                    }
                }
                if (sets.empty()) {
                    continue;
                }
                build_column(storage, wavelidx, k, true, optics);
                const std::vector<ColumnSolution> solution{
                    storage.solutions[k]};
                ColumnOperator::AdjointWork work;
                storage.op->prepare_adjoint(m_column_cos_sza.segment(k, 1),
                                            storage.transmission.col(k),
                                            solution, work);
                const int num_sets = static_cast<int>(sets.size());
                for (int first = 0; first < num_sets; first += kChunk) {
                    const int count = std::min(kChunk, num_sets - first);
                    std::vector<Table> bars(count);
                    std::vector<const std::vector<Eigen::MatrixXd>*> bar_modes(
                        count);
                    Eigen::MatrixXd ground_bar =
                        Eigen::MatrixXd::Zero(num_los, count);
                    for (int c = 0; c < count; ++c) {
                        const int r = sets[first + c] / NSTOKES;
                        const int s = sets[first + c] % NSTOKES;
                        bars[c].resize(1);
                        bars[c][0].resize(storage.coefficients[k].size());
                        for (size_t m = 0; m < bars[c][0].size(); ++m) {
                            bars[c][0][m].setZero(
                                storage.coefficients[k][m].rows(),
                                storage.coefficients[k][m].cols());
                        }
                        Eigen::Matrix<double, NSTOKES, 1> weight;
                        for (size_t i = 0; i < m_layer_samples[r].size(); ++i) {
                            const LayerSample& sample = m_layer_samples[r][i];
                            if (!sample.source) {
                                continue;
                            }
                            weight.setZero();
                            weight(s) = factor[r][i];
                            source_value_adjoint(storage, sample, weight,
                                                 bars[c], k);
                        }
                        const GroundSample& ground = m_ground_samples[r];
                        if (s == 0 && ground.hit) {
                            for (int ks = 0; ks < ground.num_sza; ++ks) {
                                if (ground.sza_index[ks] == k) {
                                    ground_bar(ground.index, c) +=
                                        ground_factor[r] *
                                        ground.sza_weight[ks];
                                }
                            }
                        }
                        bar_modes[c] = &bars[c][0];
                    }
                    Eigen::MatrixXd native =
                        Eigen::MatrixXd::Zero(num_deriv, count);
                    column_adjoint(storage, wavelidx, k, optics, solution,
                                   &work, bar_modes, ground_bar, native);
                    for (int c = 0; c < count; ++c) {
                        storage.jacobian.col(sets[first + c]) += native.col(c);
                    }
                }
            }
            storage.op->release_tables();
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::integrated_source_jvp(
            int wavelength, int losidx, int layeridx, int wavel_threadidx, int,
            const sasktran2::raytracing::TracedLayer& layer,
            const sasktran2::raytracing::GridWeightStencilView&,
            const sasktran2::raytracing::GridWeightStencilView&,
            const sasktran2::WavelengthBlockODView& shell_od,
            Eigen::Ref<const Eigen::VectorXd> native_tangent,
            sasktran2::RadianceJVP<NSTOKES>& radiance) const {
            if (layer.layer_distance < MINIMUM_SHELL_SIZE_M) {
                return;
            }
            const ThreadStorage& storage = m_thread_storage[wavel_threadidx];
            check_wavelength(storage, wavelength);
            const LayerSample& sample = m_layer_samples[losidx][layeridx];
            Eigen::Matrix<double, NSTOKES, 1> value;
            Eigen::Matrix<double, NSTOKES, 1> d_value;
            if (storage.zero_tangent) {
                // a linearization's value: the tangent tables are zero
                value = source_value(storage, storage.coefficients, sample);
                d_value.setZero();
            } else {
                source_values(storage, storage.coefficients,
                              storage.d_coefficients, sample, value, d_value);
            }
            double od_jvp = 0.0;
            for (auto it = shell_od.derivative_iterator(); it; ++it) {
                od_jvp += it.value() * native_tangent(it.index());
            }
            const double attenuation = shell_od.exp_minus_od(0);
            radiance.value += (1.0 - attenuation) * value;
            radiance.jvp +=
                attenuation * od_jvp * value + (1.0 - attenuation) * d_value;
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::end_of_ray_source_jvp(
            int wavelength, int losidx, int wavel_threadidx, int,
            Eigen::Ref<const Eigen::VectorXd>,
            sasktran2::RadianceJVP<NSTOKES>& radiance) const {
            const GroundSample& ground = m_ground_samples[losidx];
            if (!ground.hit) {
                return;
            }
            const ThreadStorage& storage = m_thread_storage[wavel_threadidx];
            check_wavelength(storage, wavelength);
            for (int ks = 0; ks < ground.num_sza; ++ks) {
                const int k = ground.sza_index[ks];
                radiance.value(0) +=
                    ground.sza_weight[ks] * storage.ground(ground.index, k);
                radiance.jvp(0) +=
                    ground.sza_weight[ks] * storage.d_ground(ground.index, k);
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::integrated_source_vjp(
            int wavelength, int losidx, int layeridx, int wavel_threadidx,
            int threadidx, const sasktran2::raytracing::TracedLayer& layer,
            const sasktran2::raytracing::GridWeightStencilView&,
            const sasktran2::raytracing::GridWeightStencilView&,
            const sasktran2::WavelengthBlockODView& shell_od,
            const Eigen::Vector<double, NSTOKES>&,
            Eigen::Vector<double, NSTOKES>& cotangent,
            Eigen::Ref<Eigen::VectorXd> native_gradient) const {
            if (layer.layer_distance < MINIMUM_SHELL_SIZE_M) {
                return;
            }
            const ThreadStorage& storage = m_thread_storage[wavel_threadidx];
            check_wavelength(storage, wavelength);
            const LayerSample& sample = m_layer_samples[losidx][layeridx];
            const double attenuation = shell_od.exp_minus_od(0);
            // the tables; the source is additive, so cotangent is unchanged
            Eigen::Matrix<double, NSTOKES, 1> value;
            source_value_adjoint(
                storage, sample, (1.0 - attenuation) * cotangent,
                m_ray_storage.at(threadidx).coefficient_bar, -1, &value);
            // the layer's own optical depth: d(1 - exp(-od)) = exp(-od) d od
            const double od_bar = attenuation * cotangent.dot(value);
            for (auto it = shell_od.derivative_iterator(); it; ++it) {
                native_gradient(it.index()) += it.value() * od_bar;
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::end_of_ray_source_vjp(
            int wavelength, int losidx, int wavel_threadidx, int threadidx,
            const Eigen::Vector<double, NSTOKES>&,
            Eigen::Vector<double, NSTOKES>& cotangent,
            Eigen::Ref<Eigen::VectorXd>) const {
            const GroundSample& ground = m_ground_samples[losidx];
            if (!ground.hit) {
                return;
            }
            check_wavelength(m_thread_storage[wavel_threadidx], wavelength);
            Eigen::MatrixXd& ground_bar =
                m_ray_storage.at(threadidx).ground_bar;
            for (int ks = 0; ks < ground.num_sza; ++ks) {
                ground_bar(ground.index, ground.sza_index[ks]) +=
                    ground.sza_weight[ks] * cotangent(0);
            }
        }
    } // namespace

    template <int NSTOKES>
    std::unique_ptr<SourceTermInterface<NSTOKES>> make_curved_column_source(
        const sasktran2::raytracing::RayTracerBase& raytracer,
        const sasktran2::Geometry1D& geometry) {
        return std::make_unique<CurvedColumnSource<NSTOKES>>(raytracer,
                                                             geometry);
    }

    template std::unique_ptr<SourceTermInterface<1>>
    make_curved_column_source<1>(const sasktran2::raytracing::RayTracerBase&,
                                 const sasktran2::Geometry1D&);
    template std::unique_ptr<SourceTermInterface<3>>
    make_curved_column_source<3>(const sasktran2::raytracing::RayTracerBase&,
                                 const sasktran2::Geometry1D&);

#ifdef SKTRAN_RUST_SUPPORT
    template <int NSTOKES>
    std::unique_ptr<SourceTermInterface<NSTOKES>> make_curved_column_source_2d(
        const sasktran2::raytracing::RustRayTracer2D& raytracer,
        const sasktran2::Geometry2D& geometry) {
        return std::make_unique<CurvedColumnSource<NSTOKES>>(raytracer,
                                                             geometry);
    }

    template std::unique_ptr<SourceTermInterface<1>>
    make_curved_column_source_2d<1>(
        const sasktran2::raytracing::RustRayTracer2D&,
        const sasktran2::Geometry2D&);
    template std::unique_ptr<SourceTermInterface<3>>
    make_curved_column_source_2d<3>(
        const sasktran2::raytracing::RustRayTracer2D&,
        const sasktran2::Geometry2D&);
#endif
} // namespace sasktran2::curved_column
