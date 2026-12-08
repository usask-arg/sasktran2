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
#include <stdexcept>
#include <utility>
#include <vector>

namespace sasktran2::curved_column {
    namespace {
        constexpr int kNumCore = 16;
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
            std::array<int, 2> sza_index{};
            std::array<double, 2> sza_weight{};
            int num_sza = 0;
        };

        struct ThreadStorage {
            ColumnOptics optics;
            std::unique_ptr<ColumnOperator> op;
            std::vector<ColumnSolution> solutions;
            Eigen::MatrixXd transmission; /**< [level, column] */
            /** coefficients[column][m](level, (l - m) * S_m + s) =
             *  (ssa B_l psi_l^m)_s, S_m = op->num_components(m) */
            std::vector<std::vector<Eigen::MatrixXd>> coefficients;
            Eigen::VectorXd ground; /**< [column] diffuse surface radiance */
            int num_legendre = 0;
            /** P, R and T at the line-of-sight cosines (NSTOKES = 3) */
            std::unique_ptr<GeneralisedRecurrence> functions;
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
            }

            void initialize_geometry(
                const sasktran2::viewinggeometry::InternalViewingGeometry&
                    internal_viewing) override;

            // Derivative requests are rejected in Python
            // (Engine.calculate_radiance) and through supports_linearization;
            // an atmosphere that merely carries derivative mappings is fine
            // for a radiance-only calculation.
            //
            // Every check of the atmosphere belongs here, not in calculate():
            // calculate() runs inside the engine's wavelength-parallel loop,
            // where an escaping exception terminates the process (OpenMP) or
            // loses its message (Rust thread pool).  The engine has already
            // checked that extinction and ssa have one row per level.
            void initialize_atmosphere(
                const sasktran2::atmosphere::Atmosphere<NSTOKES>& atmosphere)
                override {
                const auto& surface = atmosphere.surface();
                if (surface.max_azimuthal_order() != 1) {
                    throw std::invalid_argument(
                        "curved_column multiple scatter source requires a "
                        "Lambertian surface");
                }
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

            void start_of_ray_source(
                const sasktran2::WavelengthBlock<>&, int, int, int,
                sasktran2::WavelengthBlockDual<NSTOKES>&) const override {}

            bool supports_linearization(
                sasktran2::LinearizationMode) const override {
                return false;
            }

          private:
            Eigen::Matrix<double, NSTOKES, 1>
            source_value(const ThreadStorage& storage,
                         const LayerSample& sample) const;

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
            std::vector<ThreadStorage> m_thread_storage;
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
                (altitudes.array() - altitudes(0)).matrix(), kNumCore);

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
                    const double ground_cos_sza =
                        ray.layers.empty()
                            ? ray.observer_and_look.observer.position
                                  .normalized()
                                  .dot(m_geometry.coordinates().sun_unit())
                            : ray.layers[0].cos_sza_entrance;
                    GroundSample& ground = m_ground_samples[i];
                    ground.hit = true;
                    m_sza_grid->calculate_interpolation_weights(
                        ground_cos_sza, ground.sza_index, ground.sza_weight,
                        ground.num_sza);
                }
            }

            // 5. Per-thread storage.
            const int num_columns = static_cast<int>(m_sza_grid->grid().size());
            for (auto& storage : m_thread_storage) {
                storage.op = std::make_unique<ColumnOperator>(*m_rays, NSTOKES);
                storage.op->set_max_source_legendre(m_config->num_do_streams());
                storage.optics.extinction.resize(num_levels);
                storage.optics.ssa.resize(num_levels);
                storage.transmission.resize(num_levels, num_columns);
                storage.coefficients.resize(num_columns);
                storage.ground.setZero(num_columns);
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
            // Lambertian albedo = pi * BRDF (Surface::brdf,
            // cpp/include/sasktran2/atmosphere/surface.h:432); the surface
            // type was checked in initialize_atmosphere.
            storage.optics.albedo = kPi * m_atmosphere->surface().brdf(
                                              wavelidx, 1.0, 1.0, 0.0)(0, 0);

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
            // c_l = ssa B_l psi_l, B_l = [[a1, b1, 0], [b1, a2, 0],
            // [0, 0, a3]]; mode 0 has no U.
            for (int k = 0; k < num_columns; ++k) {
                storage.coefficients[k].resize(storage.num_legendre);
                for (int m = 0; m < storage.num_legendre; ++m) {
                    const Eigen::MatrixXd& psi = storage.solutions[k].psi[m];
                    Eigen::MatrixXd& c = storage.coefficients[k][m];
                    c.resize(psi.rows(), psi.cols());
                    const int components = storage.op->num_components(m);
                    const int lm = storage.num_legendre - m;
                    for (int j = 0; j < num_levels; ++j) {
                        const double ssa = optics.ssa(j);
                        for (int li = 0; li < lm; ++li) {
                            const int l = m + li;
                            const int col = li * components;
                            if (components == 1) {
                                c(j, col) =
                                    ssa * optics.legendre(l, j) * psi(j, col);
                                continue;
                            }
                            const double psi_i = psi(j, col);
                            const double psi_q = psi(j, col + 1);
                            c(j, col) = ssa * (optics.legendre(l, j) * psi_i +
                                               optics.b1(l, j) * psi_q);
                            c(j, col + 1) = ssa * (optics.b1(l, j) * psi_i +
                                                   optics.a2(l, j) * psi_q);
                            if (components == 3) {
                                c(j, col + 2) =
                                    ssa * optics.a3(l, j) * psi(j, col + 2);
                            }
                        }
                    }
                }
                storage.ground(k) =
                    storage.solutions[k].ground_radiance_diffuse;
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
            const ThreadStorage& storage, const LayerSample& sample) const {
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
                            storage.coefficients[sample.sza_index[ks]][m];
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
                            storage.coefficients[sample.sza_index[ks]][m];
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
        void CurvedColumnSource<NSTOKES>::integrated_source(
            const sasktran2::WavelengthBlock<>&, int losidx, int layeridx,
            int wavel_threadidx, int,
            const sasktran2::raytracing::TracedLayer& layer,
            const sasktran2::raytracing::GridWeightStencilView&,
            const sasktran2::raytracing::GridWeightStencilView&,
            const sasktran2::WavelengthBlockODView& shell_od,
            sasktran2::WavelengthBlockDual<NSTOKES>& block_source,
            typename SourceTermInterface<NSTOKES>::IntegrationDirection) const {
            if (layer.layer_distance < MINIMUM_SHELL_SIZE_M) {
                return;
            }
            sasktran2::WavelengthBlockLaneDualView<NSTOKES> source(block_source,
                                                                   0);
            // The table already contains the single scatter albedo.
            source.value += (1.0 - shell_od.exp_minus_od(0)) *
                            source_value(m_thread_storage[wavel_threadidx],
                                         m_layer_samples[losidx][layeridx]);
        }

        template <int NSTOKES>
        void CurvedColumnSource<NSTOKES>::end_of_ray_source(
            const sasktran2::WavelengthBlock<>&, int losidx,
            int wavel_threadidx, int,
            sasktran2::WavelengthBlockDual<NSTOKES>& block_source) const {
            const GroundSample& ground = m_ground_samples[losidx];
            if (!ground.hit) {
                return;
            }
            sasktran2::WavelengthBlockLaneDualView<NSTOKES> source(block_source,
                                                                   0);
            const ThreadStorage& storage = m_thread_storage[wavel_threadidx];
            for (int ks = 0; ks < ground.num_sza; ++ks) {
                source.value(0) += ground.sza_weight[ks] *
                                   storage.ground(ground.sza_index[ks]);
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
