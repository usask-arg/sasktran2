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

#include <algorithm>
#include <array>
#include <cmath>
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
        };

        struct GroundSample {
            bool hit = false;
            int index = -1; /**< row of ThreadStorage::ground */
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
            Eigen::MatrixXd transmission; /**< [level, column] */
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
            /** P, R and T at the line-of-sight cosines (NSTOKES = 3) */
            std::unique_ptr<GeneralisedRecurrence> functions;
            /** JVP: tangents of coefficients and ground */
            Table d_coefficients;
            Eigen::MatrixXd d_ground;
            /** What every adjoint at this wavelength shares, prepared by the
             *  first ray thread that needs it (under adjoint_lock) */
            mutable ColumnOperator::AdjointWork adjoint_work;
            std::unique_ptr<std::mutex> adjoint_lock =
                std::make_unique<std::mutex>();
        };

        /** Per ray thread: VJP cotangents of the tables, and in Jacobian
         *  mode the layers of the line of sight being integrated. */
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
                : m_raytracer(raytracer), m_geometry(geometry) {
                if (geometry.coordinates().geometry_type() !=
                    sasktran2::geometrytype::spherical) {
                    throw std::invalid_argument(
                        "curved_column multiple scatter source requires "
                        "spherical geometry");
                }
            }

            void initialize_config(const sasktran2::Config& config) override {
                m_config = &config;
                m_thread_storage.resize(config.num_threads());
                m_ray_storage.resize(config.num_threads());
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
                if (surface.has_spatial_lambertian_albedo()) {
                    throw std::invalid_argument(
                        "curved_column multiple scatter source requires a "
                        "horizontally uniform surface albedo");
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
             *  on the whole atmosphere, enter here through one adjoint per
             *  Stokes component, from the layers integrated_source recorded.
             *  Nothing is attenuated after this hook. */
            void start_of_ray_source(const sasktran2::WavelengthBlock<>& block,
                                     int losidx, int wavel_threadidx,
                                     int threadidx,
                                     sasktran2::WavelengthBlockDual<NSTOKES>&
                                         block_source) const override;

            bool supports_linearization(
                sasktran2::LinearizationMode) const override {
                return true;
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
            /** Adds weight^T dJ/dtable at the sample to table_bar. */
            void source_value_adjoint(
                const ThreadStorage& storage, const LayerSample& sample,
                const Eigen::Matrix<double, NSTOKES, 1>& weight,
                Table& table_bar) const;
            /** Highest Legendre order (plus one) whose derivative is not
             *  zero at this wavelength, at most num_used. */
            int derivative_orders(int wavelidx, int num_used) const;
            /** Tangent of the optics and of the solar transmission along a
             *  native tangent. */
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
             *  num_modes modes. */
            void expand_surface(ThreadStorage& storage, int wavelidx, int deriv,
                                int num_modes,
                                SurfaceExpansion& expansion) const;
            /** out(i, k) = sum_m cos(m phi_i) los[m].row(i) . ground[k][m]
             *  over the modes of the solutions, added to out */
            void reflect(const std::vector<Eigen::MatrixXd>& los,
                         const std::vector<ColumnSolution>& solutions,
                         Eigen::MatrixXd& out) const;
            void check_wavelength(const ThreadStorage& storage,
                                  int wavelidx) const {
                if (storage.wavelength != wavelidx) {
                    throw std::logic_error(
                        "curved_column source tables are for another "
                        "wavelength");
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

            const sasktran2::raytracing::RayTracerBase& m_raytracer;
            const sasktran2::Geometry1D& m_geometry;
            const sasktran2::Config* m_config = nullptr;
            const sasktran2::atmosphere::Atmosphere<NSTOKES>* m_atmosphere =
                nullptr;

            std::unique_ptr<RaySet> m_rays;
            std::unique_ptr<sasktran2::grids::Grid> m_sza_grid;
            /** Rows: level + column * num_levels.  Maps extinction on the
             *  atmosphere grid to optical depth toward the sun. */
            Eigen::MatrixXd m_solar_matrix;
            std::vector<bool> m_solar_shadow;
            std::vector<std::vector<LayerSample>> m_layer_samples;
            std::vector<GroundSample> m_ground_samples;
            /** losidx of each row of ThreadStorage::ground */
            std::vector<int> m_ground_los;
            std::vector<ThreadStorage> m_thread_storage;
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
            const Eigen::VectorXd altitudes = m_geometry.altitude_grid().grid();
            const int num_levels = static_cast<int>(altitudes.size());
            const double earth_radius = m_geometry.coordinates().earth_radius();

            // 1. Ray set.  RaySet wants altitudes above the surface.
            m_rays = std::make_unique<RaySet>(
                earth_radius + altitudes(0),
                (altitudes.array() - altitudes(0)).matrix(), kNumCore,
                kTangentStride);

            // 2. SZA grid, as DOSource::generate_sza_grid
            //    (cpp/lib/sktran_disco/source_term/do_source.cpp:61-92),
            //    except that rays which all see one cos(SZA) (a nadir view)
            //    get one column at it instead of a grid with zero spacing,
            //    and rays without layers (min > max) one column at the
            //    reference point.
            const std::pair<double, double> min_max_cos_sza =
                sasktran2::raytracing::min_max_cos_sza_of_all_rays(rays);
            const double cos_sza_spread =
                min_max_cos_sza.second - min_max_cos_sza.first;
            const int num_sza = m_config->num_do_sza();
            Eigen::VectorXd cos_sza_values;
            if (num_sza == 1 || cos_sza_spread < 0.0) {
                cos_sza_values.resize(1);
                cos_sza_values(0) =
                    m_geometry.coordinates().cos_sza_at_reference();
            } else if (cos_sza_spread < kMinCosSzaSpread) {
                cos_sza_values.resize(1);
                cos_sza_values(0) =
                    0.5 * (min_max_cos_sza.first + min_max_cos_sza.second);
            } else {
                cos_sza_values = Eigen::ArrayXd::LinSpaced(
                    num_sza, min_max_cos_sza.first, min_max_cos_sza.second);
            }
            m_sza_grid = std::make_unique<sasktran2::grids::Grid>(
                Eigen::VectorXd(cos_sza_values),
                sasktran2::grids::gridspacing::constant,
                sasktran2::grids::outofbounds::extend,
                sasktran2::grids::interpolation::linear);

            // 3. Solar geometry matrix for the points (level j, column k), as
            //    SolarTransmissionTable::initialize_geometry
            //    (cpp/lib/solar/solartransmissiontable.cpp:546-590).
            //    AltitudeSZASourceLocationInterpolator::grid_location runs
            //    altitude-fastest, so row index is j + k * num_levels.
            sasktran2::grids::AltitudeSZASourceLocationInterpolator locations(
                sasktran2::grids::AltitudeGrid(
                    Eigen::VectorXd(altitudes),
                    sasktran2::grids::gridspacing::variable,
                    sasktran2::grids::outofbounds::extend,
                    sasktran2::grids::interpolation::linear),
                sasktran2::grids::Grid(
                    Eigen::VectorXd(cos_sza_values),
                    sasktran2::grids::gridspacing::constant,
                    sasktran2::grids::outofbounds::extend,
                    sasktran2::grids::interpolation::linear));
            const int num_points = locations.num_interior_points();
            m_solar_matrix.setZero(num_points, m_geometry.size());
            m_solar_shadow.assign(num_points, false);
            sasktran2::viewinggeometry::ViewingRay ray_to_sun;
            ray_to_sun.look_away = m_geometry.coordinates().sun_unit();
            sasktran2::raytracing::TracedRay traced_ray;
            for (int i = 0; i < num_points; ++i) {
                ray_to_sun.observer.position =
                    locations.grid_location(m_geometry.coordinates(), i);
                // straight rays to the sun, no refraction
                m_raytracer.trace_ray(ray_to_sun, traced_ray, false);
                if (traced_ray.ground_is_hit) {
                    m_solar_shadow[i] = true;
                } else {
                    sasktran2::solartransmission::assign_dense_matrix_column(
                        i, traced_ray, m_solar_matrix);
                }
            }

            // 4. One sample per traced layer, with the same layer-mean
            //    quantities as DOSourceDiffuseStorage::geometry_interpolator
            //    (do_source_diffuse_storage.cpp:119-131).  The levels need
            //    not be evenly spaced.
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
                    sample.mu = -(layer.entrance.cos_zenith_angle(
                                      layer.average_look_away) +
                                  layer.exit.cos_zenith_angle(
                                      layer.average_look_away)) /
                                2.0;
                    sample.phi = kPi - azimuth;
                    altitude_grid.calculate_interpolation_weights(
                        altitude, sample.alt_index, sample.alt_weight,
                        sample.num_alt);
                    m_sza_grid->calculate_interpolation_weights(
                        cos_sza, sample.sza_index, sample.sza_weight,
                        sample.num_sza);
                }
                if (ray.ground_is_hit) {
                    // layers[0].entrance is the surface point; a ray that
                    // starts on the surface has no layers and its observer
                    // is the surface point.
                    GroundSample& ground = m_ground_samples[i];
                    double ground_cos_sza = 0.0;
                    double azimuth = 0.0;
                    if (ray.layers.empty()) {
                        // as the ray tracer's solar azimuth: of the look
                        // direction from the sun's, about the local vertical
                        const Eigen::Vector3d up =
                            ray.observer_and_look.observer.position
                                .normalized();
                        const Eigen::Vector3d& sun =
                            m_geometry.coordinates().sun_unit();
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
                    m_sza_grid->calculate_interpolation_weights(
                        ground_cos_sza, ground.sza_index, ground.sza_weight,
                        ground.num_sza);
                }
            }

            // 5. Per-thread storage.
            const int num_columns = static_cast<int>(m_sza_grid->grid().size());
            for (auto& storage : m_thread_storage) {
                storage.op = std::make_unique<ColumnOperator>(*m_rays, NSTOKES,
                                                              kMaxSubstep);
                storage.op->set_max_source_legendre(m_config->num_do_streams());
                storage.optics.extinction.resize(num_levels);
                storage.optics.ssa.resize(num_levels);
                storage.transmission.resize(num_levels, num_columns);
                storage.coefficients.resize(num_columns);
                storage.ground.setZero(
                    static_cast<Eigen::Index>(m_ground_los.size()),
                    num_columns);
            }
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::calculate(
            const sasktran2::WavelengthBlock<>& block, int threadidx) {
            const int wavelidx = block.start;
            ThreadStorage& storage = m_thread_storage[threadidx];
            const auto& atmosphere = m_atmosphere->storage();
            const int num_levels = m_rays->num_levels();
            // leg_coeff(stack * l + s): a1 for NSTOKES = 1; a1, a2, a3, b1
            // for NSTOKES = 3
            constexpr int stack = NSTOKES == 1 ? 1 : 4;
            const int num_stored =
                static_cast<int>(atmosphere.leg_coeff.dimension(0)) / stack;

            // With delta-M of order N (Atmosphere::apply_delta_m_scaling) the
            // storage holds the scaled extinction and single-scatter albedo
            // and the moments divided by 1 - f.  The diffuse field uses the
            // truncated phase matrix: orders below N with (2l + 1) f / (1 - f)
            // subtracted from a1, a2 and a3 (not b1), as discrete ordinates
            // (sktran_do_layerarray.cpp) and successive orders
            // (scattering_assembler.cpp) do.  The single-scatter source keeps
            // the full phase matrix (TMS).
            const int delta_m_order = atmosphere.applied_f_order;
            const int num_used = delta_m_order > 0
                                     ? std::min(delta_m_order, num_stored)
                                     : num_stored;
            ColumnOptics& optics = storage.optics;
            optics.legendre.resize(num_used, num_levels);
            if constexpr (NSTOKES == 3) {
                optics.a2.resize(num_used, num_levels);
                optics.a3.resize(num_used, num_levels);
                optics.b1.resize(num_used, num_levels);
            }
            for (int j = 0; j < num_levels; ++j) {
                optics.extinction(j) = atmosphere.total_extinction(j, wavelidx);
                optics.ssa(j) = atmosphere.ssa(j, wavelidx);
                const double f =
                    delta_m_order > 0 ? atmosphere.f(j, wavelidx) : 0.0;
                const double peak = f / (1.0 - f);
                for (int l = 0; l < num_used; ++l) {
                    const double removed = (2.0 * l + 1.0) * peak;
                    optics.legendre(l, j) =
                        atmosphere.leg_coeff(stack * l, j, wavelidx) - removed;
                    if constexpr (NSTOKES == 3) {
                        optics.a2(l, j) =
                            atmosphere.leg_coeff(4 * l + 1, j, wavelidx) -
                            removed;
                        optics.a3(l, j) =
                            atmosphere.leg_coeff(4 * l + 2, j, wavelidx) -
                            removed;
                        optics.b1(l, j) =
                            atmosphere.leg_coeff(4 * l + 3, j, wavelidx);
                    }
                }
            }
            // The surface: modes past the Legendre orders meet no diffuse
            // field (the operator drops them).
            const auto& surface = m_atmosphere->surface();
            const int surface_modes =
                std::max(1, std::min(surface.max_azimuthal_order(), num_used));
            expand_surface(storage, wavelidx, -1, surface_modes,
                           storage.surface);
            optics.brdf = storage.surface.brdf;
            optics.brdf_solar = storage.surface.brdf_solar;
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
            storage.op->build(optics);
            storage.num_legendre = storage.op->num_legendre();
            if constexpr (NSTOKES == 3) {
                if (!storage.functions ||
                    storage.functions->max_legendre() < storage.num_legendre) {
                    storage.functions = std::make_unique<GeneralisedRecurrence>(
                        storage.num_legendre);
                }
            }

            const Eigen::VectorXd solar_od =
                m_solar_matrix * atmosphere.total_extinction.col(wavelidx);
            const int num_columns = static_cast<int>(m_sza_grid->grid().size());
            for (int k = 0; k < num_columns; ++k) {
                for (int j = 0; j < num_levels; ++j) {
                    const int row = j + k * num_levels;
                    storage.transmission(j, k) =
                        m_solar_shadow[row] ? 0.0 : std::exp(-solar_od(row));
                }
            }
            storage.op->solve(m_sza_grid->grid(), storage.transmission,
                              storage.solutions);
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
            storage.wavelength = wavelidx;
        }

        // rho_m = (2 - delta_m0) / pi int_0^pi rho(dphi) cos(m dphi) ddphi by
        // Gauss-Legendre in dphi (discrete ordinates uses 512 nodes,
        // sktran_do_surface.h); a surface with one mode does not depend on
        // the azimuth and is sampled once.
        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::expand_surface(
            ThreadStorage& storage, int wavelidx, int deriv, int num_modes,
            SurfaceExpansion& expansion) const {
            const auto& surface = m_atmosphere->surface();
            const int nodes = surface.max_azimuthal_order() == 1
                                  ? 1
                                  : std::max(128, 2 * num_modes + 16);
            if (storage.project.cols() != num_modes ||
                storage.azimuth.size() != nodes) {
                if (nodes == 1) {
                    storage.azimuth.setZero(1);
                    storage.project.setOnes(1, num_modes);
                } else {
                    Eigen::VectorXd weights;
                    gauss_legendre_unit(nodes, storage.azimuth, weights);
                    storage.azimuth *= kPi;
                    storage.project.resize(nodes, num_modes);
                    for (int j = 0; j < nodes; ++j) {
                        for (int m = 0; m < num_modes; ++m) {
                            storage.project(j, m) =
                                weights(j) * (m == 0 ? 1.0 : 2.0) *
                                std::cos(m * storage.azimuth(j));
                        }
                    }
                }
            }
            const Eigen::VectorXd& azimuth = storage.azimuth;
            Eigen::RowVectorXd samples(azimuth.size());
            Eigen::RowVectorXd modes(num_modes);
            // modes of rho(mu_in, mu_out, .)
            auto expand = [&](double mu_in, double mu_out) {
                for (Eigen::Index j = 0; j < azimuth.size(); ++j) {
                    samples(j) = deriv < 0
                                     ? surface.brdf(wavelidx, mu_in, mu_out,
                                                    azimuth(j))(0, 0)
                                     : surface.d_brdf(wavelidx, mu_in, mu_out,
                                                      azimuth(j), deriv)(0, 0);
                }
                modes.noalias() = samples * storage.project;
            };
            const int core = m_rays->num_core();
            const Eigen::VectorXd& core_mu = m_rays->core_mu();
            const Eigen::VectorXd& cos_sza = m_sza_grid->grid();
            const int num_columns = static_cast<int>(cos_sza.size());
            const int num_los = static_cast<int>(m_ground_los.size());
            expansion.brdf.assign(num_modes, Eigen::MatrixXd(core, core));
            expansion.brdf_solar.assign(num_modes,
                                        Eigen::MatrixXd(core, num_columns));
            expansion.los.assign(num_modes, Eigen::MatrixXd(num_los, core));
            for (int out = 0; out < core; ++out) {
                for (int in = 0; in < core; ++in) {
                    expand(core_mu(in), core_mu(out));
                    for (int m = 0; m < num_modes; ++m) {
                        expansion.brdf[m](out, in) = modes(m);
                    }
                }
                for (int k = 0; k < num_columns; ++k) {
                    // the direct beam is zero below the horizon; keep the
                    // BRDF finite there
                    expand(std::max(cos_sza(k), 1e-6), core_mu(out));
                    for (int m = 0; m < num_modes; ++m) {
                        expansion.brdf_solar[m](out, k) = modes(m);
                    }
                }
            }
            for (int i = 0; i < num_los; ++i) {
                const double mu_out = m_ground_samples[m_ground_los[i]].mu;
                for (int c = 0; c < core; ++c) {
                    expand(core_mu(c), mu_out);
                    const double flux =
                        kPi * m_rays->core_weight()(c) * core_mu(c);
                    for (int m = 0; m < num_modes; ++m) {
                        expansion.los[m](i, c) =
                            (m == 0 ? 2.0 : 1.0) * flux * modes(m);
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
        Eigen::Matrix<double, NSTOKES, 1>
        CurvedColumnSource<NSTOKES>::source_value(
            const ThreadStorage& storage, const Table& table,
            const LayerSample& sample) const {
            const int num_legendre = storage.num_legendre;
            Eigen::Matrix<double, NSTOKES, 1> value;
            value.setZero();
            if constexpr (NSTOKES == 1) {
                Eigen::VectorXd p(num_legendre);
                for (int m = 0; m < num_legendre; ++m) {
                    const int lm = num_legendre - m;
                    pbar(num_legendre, m, sample.mu, p.head(lm));
                    double mode = 0.0;
                    for (int ks = 0; ks < sample.num_sza; ++ks) {
                        const Eigen::MatrixXd& c =
                            table[sample.sza_index[ks]][m];
                        for (int ka = 0; ka < sample.num_alt; ++ka) {
                            mode += sample.sza_weight[ks] *
                                    sample.alt_weight[ka] *
                                    c.row(sample.alt_index[ka]).dot(p.head(lm));
                        }
                    }
                    value(0) += std::cos(m * sample.phi) * mode;
                }
            } else {
                std::vector<double> p(num_legendre);
                std::vector<double> r(num_legendre);
                std::vector<double> t(num_legendre);
                for (int m = 0; m < num_legendre; ++m) {
                    const int lm = num_legendre - m;
                    const int components = storage.op->num_components(m);
                    storage.functions->evaluate(num_legendre, m, sample.mu,
                                                p.data(), r.data(), t.data());
                    Eigen::Vector3d mode = Eigen::Vector3d::Zero();
                    for (int ks = 0; ks < sample.num_sza; ++ks) {
                        const Eigen::MatrixXd& c =
                            table[sample.sza_index[ks]][m];
                        for (int ka = 0; ka < sample.num_alt; ++ka) {
                            const double weight =
                                sample.sza_weight[ks] * sample.alt_weight[ka];
                            const auto row = c.row(sample.alt_index[ka]);
                            for (int li = 0; li < lm; ++li) {
                                const int col = li * components;
                                const double ci = row(col);
                                const double cq = row(col + 1);
                                const double cu =
                                    components == 3 ? row(col + 2) : 0.0;
                                mode(0) += weight * p[li] * ci;
                                mode(1) += weight * (r[li] * cq - t[li] * cu);
                                mode(2) += weight * (r[li] * cu - t[li] * cq);
                            }
                        }
                    }
                    const double cos_m = std::cos(m * sample.phi);
                    value(0) += cos_m * mode(0);
                    value(1) += cos_m * mode(1);
                    value(2) -= std::sin(m * sample.phi) * mode(2);
                }
            }
            return value;
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::source_value_adjoint(
            const ThreadStorage& storage, const LayerSample& sample,
            const Eigen::Matrix<double, NSTOKES, 1>& weight,
            Table& table_bar) const {
            const int num_legendre = storage.num_legendre;
            if constexpr (NSTOKES == 1) {
                Eigen::VectorXd p(num_legendre);
                for (int m = 0; m < num_legendre; ++m) {
                    const int lm = num_legendre - m;
                    pbar(num_legendre, m, sample.mu, p.head(lm));
                    const double mode_bar =
                        std::cos(m * sample.phi) * weight(0);
                    for (int ks = 0; ks < sample.num_sza; ++ks) {
                        Eigen::MatrixXd& c_bar =
                            table_bar[sample.sza_index[ks]][m];
                        for (int ka = 0; ka < sample.num_alt; ++ka) {
                            c_bar.row(sample.alt_index[ka]) +=
                                (sample.sza_weight[ks] * sample.alt_weight[ka] *
                                 mode_bar) *
                                p.head(lm).transpose();
                        }
                    }
                }
            } else {
                std::vector<double> p(num_legendre);
                std::vector<double> r(num_legendre);
                std::vector<double> t(num_legendre);
                for (int m = 0; m < num_legendre; ++m) {
                    const int lm = num_legendre - m;
                    const int components = storage.op->num_components(m);
                    storage.functions->evaluate(num_legendre, m, sample.mu,
                                                p.data(), r.data(), t.data());
                    // cotangents of the mode sums in source_value()
                    const double cos_m = std::cos(m * sample.phi);
                    const double bar_i = cos_m * weight(0);
                    const double bar_q = cos_m * weight(1);
                    const double bar_u = -std::sin(m * sample.phi) * weight(2);
                    for (int ks = 0; ks < sample.num_sza; ++ks) {
                        Eigen::MatrixXd& c_bar =
                            table_bar[sample.sza_index[ks]][m];
                        for (int ka = 0; ka < sample.num_alt; ++ka) {
                            const double w =
                                sample.sza_weight[ks] * sample.alt_weight[ka];
                            auto row = c_bar.row(sample.alt_index[ka]);
                            for (int li = 0; li < lm; ++li) {
                                const int col = li * components;
                                row(col) += w * p[li] * bar_i;
                                row(col + 1) +=
                                    w * (r[li] * bar_q - t[li] * bar_u);
                                if (components == 3) {
                                    row(col + 2) +=
                                        w * (r[li] * bar_u - t[li] * bar_q);
                                }
                            }
                        }
                    }
                }
            }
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
            if (jacobian) {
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
            const int num_levels = m_rays->num_levels();
            constexpr int stack = NSTOKES == 1 ? 1 : 4;
            if (num_groups == 0 ||
                storage.d_leg_coeff.dimension(3) < num_groups) {
                return 1;
            }
            if (storage.applied_f_order > 0) {
                // d f changes every truncated order
                for (int g = 0; g < num_groups; ++g) {
                    for (int j = 0; j < num_levels; ++j) {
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
                for (int j = 0; j < num_levels; ++j) {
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
        void CurvedColumnSource<NSTOKES>::optics_tangent(
            const ThreadStorage& storage, int wavelidx,
            Eigen::Ref<const Eigen::VectorXd> tangent, ColumnOptics& d_optics,
            Eigen::MatrixXd& d_transmission) const {
            const auto& atmosphere = m_atmosphere->storage();
            const int num_levels = m_rays->num_levels();
            const int rows = static_cast<int>(storage.optics.legendre.rows());
            constexpr int stack = NSTOKES == 1 ? 1 : 4;
            d_optics.extinction = tangent.head(num_levels);
            d_optics.ssa = tangent.segment(
                m_atmosphere->ssa_deriv_start_index(), num_levels);
            d_optics.legendre.setZero(rows, num_levels);
            if constexpr (NSTOKES == 3) {
                d_optics.a2.setZero(rows, num_levels);
                d_optics.a3.setZero(rows, num_levels);
                d_optics.b1.setZero(rows, num_levels);
            }
            const bool delta_m = atmosphere.applied_f_order > 0;
            const int scat_start = m_atmosphere->scat_deriv_start_index();
            for (int g = 0; g < m_atmosphere->num_scattering_deriv_groups();
                 ++g) {
                for (int j = 0; j < num_levels; ++j) {
                    const double direction =
                        tangent(scat_start + g * num_levels + j);
                    if (direction == 0.0) {
                        continue;
                    }
                    // moments - (2l + 1) f / (1 - f) (a1, a2, a3)
                    const double f = delta_m ? atmosphere.f(j, wavelidx) : 0.0;
                    const double peak = delta_m
                                            ? atmosphere.d_f(j, wavelidx, g) /
                                                  ((1.0 - f) * (1.0 - f))
                                            : 0.0;
                    for (int l = 0; l < rows; ++l) {
                        const double removed = (2.0 * l + 1.0) * peak;
                        d_optics.legendre(l, j) +=
                            direction *
                            (atmosphere.d_leg_coeff(stack * l, j, wavelidx, g) -
                             removed);
                        if constexpr (NSTOKES == 3) {
                            d_optics.a2(l, j) +=
                                direction * (atmosphere.d_leg_coeff(
                                                 4 * l + 1, j, wavelidx, g) -
                                             removed);
                            d_optics.a3(l, j) +=
                                direction * (atmosphere.d_leg_coeff(
                                                 4 * l + 2, j, wavelidx, g) -
                                             removed);
                            d_optics.b1(l, j) +=
                                direction * atmosphere.d_leg_coeff(4 * l + 3, j,
                                                                   wavelidx, g);
                        }
                    }
                }
            }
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
            // transmission = exp(-M extinction), zero in shadow
            const Eigen::VectorXd d_od = m_solar_matrix * d_optics.extinction;
            const int num_columns =
                static_cast<int>(storage.transmission.cols());
            d_transmission.resize(num_levels, num_columns);
            for (int k = 0; k < num_columns; ++k) {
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
            const auto& atmosphere = m_atmosphere->storage();
            const int num_los = static_cast<int>(m_ground_los.size());
            const int num_levels = m_rays->num_levels();
            const int num_columns = static_cast<int>(storage.solutions.size());
            const int num_legendre = storage.num_legendre;
            const int groups = static_cast<int>(coefficient_bar.size());
            const ColumnOptics& optics = storage.optics;
            {
                // every line of sight at this wavelength shares the work
                std::lock_guard<std::mutex> lock(*storage.adjoint_lock);
                if (storage.adjoint_work.build != storage.op->build_count()) {
                    storage.op->prepare_adjoint(
                        m_sza_grid->grid(), storage.transmission,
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
            storage.op->solve_adjoint(m_sza_grid->grid(), storage.transmission,
                                      storage.solutions, cotangents, gradients,
                                      transmission_bar, &storage.adjoint_work);

            constexpr int stack = NSTOKES == 1 ? 1 : 4;
            const bool delta_m = atmosphere.applied_f_order > 0;
            const int scat_start = m_atmosphere->scat_deriv_start_index();
            Eigen::VectorXd od_bar(num_levels * num_columns);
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
                for (int k = 0; k < num_columns; ++k) {
                    for (int j = 0; j < num_levels; ++j) {
                        od_bar(j + k * num_levels) =
                            -storage.transmission(j, k) *
                            transmission_bar[g](j, k);
                    }
                }
                gradient.extinction.noalias() +=
                    m_solar_matrix.transpose() * od_bar;

                native.head(num_levels) += gradient.extinction;
                native.segment(m_atmosphere->ssa_deriv_start_index(),
                               num_levels) += gradient.ssa;
                for (int d = 0; d < m_atmosphere->num_scattering_deriv_groups();
                     ++d) {
                    for (int j = 0; j < num_levels; ++j) {
                        const double f =
                            delta_m ? atmosphere.f(j, wavelidx) : 0.0;
                        const double peak =
                            delta_m ? atmosphere.d_f(j, wavelidx, d) /
                                          ((1.0 - f) * (1.0 - f))
                                    : 0.0;
                        double total = 0.0;
                        for (int l = 0; l < num_legendre; ++l) {
                            const double removed = (2.0 * l + 1.0) * peak;
                            total += gradient.legendre(l, j) *
                                     (atmosphere.d_leg_coeff(stack * l, j,
                                                             wavelidx, d) -
                                      removed);
                            if constexpr (NSTOKES == 3) {
                                total +=
                                    gradient.a2(l, j) *
                                        (atmosphere.d_leg_coeff(4 * l + 1, j,
                                                                wavelidx, d) -
                                         removed) +
                                    gradient.a3(l, j) *
                                        (atmosphere.d_leg_coeff(4 * l + 2, j,
                                                                wavelidx, d) -
                                         removed) +
                                    gradient.b1(l, j) *
                                        atmosphere.d_leg_coeff(4 * l + 3, j,
                                                               wavelidx, d);
                            }
                        }
                        native(scat_start + d * num_levels + j) += total;
                    }
                }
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
            calculate(block, threadidx);
            ThreadStorage& storage = m_thread_storage[threadidx];
            ColumnOptics d_optics;
            Eigen::MatrixXd d_transmission;
            optics_tangent(storage, block.start, native_tangent, d_optics,
                           d_transmission);
            std::vector<ColumnSolution> d_solutions;
            storage.op->solve_tangent(m_sza_grid->grid(), storage.transmission,
                                      storage.solutions, d_optics,
                                      d_transmission, d_solutions);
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
            calculate(block, threadidx);
            const ThreadStorage& storage = m_thread_storage[threadidx];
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
            Table coefficient_bar = m_ray_storage[threadidx].coefficient_bar;
            Eigen::MatrixXd ground_bar = m_ray_storage[threadidx].ground_bar;
            for (int thread = threadidx + 1; thread < last; ++thread) {
                const RayStorage& ray = m_ray_storage[thread];
                for (size_t k = 0; k < coefficient_bar.size(); ++k) {
                    for (size_t m = 0; m < coefficient_bar[k].size(); ++m) {
                        coefficient_bar[k][m] += ray.coefficient_bar[k][m];
                    }
                }
                ground_bar += ray.ground_bar;
            }
            table_adjoint(storage, block.start, {coefficient_bar}, {ground_bar},
                          native_gradient.leftCols(1));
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
            const Eigen::Matrix<double, NSTOKES, 1> value =
                source_value(storage, storage.coefficients, sample);
            const Eigen::Matrix<double, NSTOKES, 1> d_value =
                source_value(storage, storage.d_coefficients, sample);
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
            // the layer's own optical depth: d(1 - exp(-od)) = exp(-od) d od
            const double od_bar =
                attenuation * cotangent.dot(source_value(
                                  storage, storage.coefficients, sample));
            for (auto it = shell_od.derivative_iterator(); it; ++it) {
                native_gradient(it.index()) += it.value() * od_bar;
            }
            // the tables; the source is additive, so cotangent is unchanged
            source_value_adjoint(storage, sample,
                                 (1.0 - attenuation) * cotangent,
                                 m_ray_storage.at(threadidx).coefficient_bar);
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
} // namespace sasktran2::curved_column
