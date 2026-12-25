#pragma once

#include <limits>
#include <utility>
#include <vector>

#include <spdlog/spdlog.h>

namespace sasktran_disco {
    template <int NSTOKES, int CNSTR> class PersistentConfiguration;
}

namespace sasktran2 {

    namespace detail {
        enum class BandedLUBackend { lapack = 0, unblocked = 1 };
        class RuntimeBackendTuner;
    } // namespace detail

    /** User Configuration object for the SASKTRAN2 model, all values have
     * default options.
     */
    class Config {

      public:
        /** Enum determining the type of single scatter source used within the
         * model.
         *
         * 'exact' causes solar rays to be traced for each integration point
         * along the line of sight
         *
         * 'solartable' creates a solar transmission table at a set of grid
         * points and interpolates it to the line-of-sight integration points.
         *
         * 'discrete_ordinates' Lets the discrete ordinates solution include the
         * single scatter term.  Only has an effect in Plane Parallel or
         * PseudoSpherical geometry where the multiple scatter source is also
         * discrete_ordinates
         *
         * 'none' Removes the single scatter source from the integration.
         *
         */
        enum class SingleScatterSource {
            exact = 0,
            solartable = 1,
            discrete_ordinates = 2,
            none = 3
        };

        /** Enum determining the type of multiple scatter source to be included
         * within the model.
         *
         *  'discrete_ordinates' Uses the discrete ordinates method to calculate
         * the multiple scatter source.
         *
         *  'successive_orders_legacy' uses the legacy successive orders of
         * scattering implementation.
         *
         *  'twostream' Uses the two-stream approximation.
         *
         *  'none' Removes the multiple scatter source from the calculation.
         *
         *  'successive_orders' uses the successive orders of scattering
         * implementation.
         *
         *  'curved_column' solves the diffuse field of each solar zenith angle
         * column on straight rays of constant impact parameter, sharing one
         * operator between all columns: spherical shells, independent
         * solar-zenith-angle columns (coupled only by
         * curved_column_ladder_orders).  In Geometry2D the columns lie along
         * the plane, each with the optics, surface and solar zenith angle of
         * its place.  num_do_sza sets the number of columns; with 1, limb
         * rays are off by several percent of the multiple-scatter signal, so
         * use 5 or more.  num_do_streams caps the Legendre orders that
         * scatter the diffuse field again (higher orders still enter the
         * first scattering and the last scattering towards the observer);
         * cost grows about as the fourth power of the orders that do.  With
         * delta-M scaling (applied when more moments are stored than
         * num_do_streams) it is the truncation order instead: the diffuse
         * field uses the scaled optics and only the orders below it.
         * NSTOKES = 3 solves for (I, Q, U) with the full Greek
         * coefficients, at several times the cost of NSTOKES = 1.
         * Supports any BRDF, weighting functions and the native JVP and VJP
         * (not with the ladder); the weighting functions take one adjoint per
         * line of sight and Stokes component.  Rejects non-spherical geometry
         * and flux observers.  Ignores
         * solar_refraction and multiple_scatter_refraction: its diffuse rays
         * and solar paths are straight (the single-scatter source still applies
         * solar_refraction).
         *
         */
        enum class MultipleScatterSource {
            discrete_ordinates = 0,
            successive_orders_legacy = 1,
            twostream = 2,
            none = 3,
            successive_orders = 4,
            curved_column = 5
        };

        /** Enum that determines the accuracy of the weighting function solution
         * within the model.  The exact effect of each level is determined
         * primarily by the source functions included, however as a rough rule
         * of thumb:
         *
         *  'full` Includes all effects of the weighting function calculation so
         * that the weighting function is exact to machine precision
         *
         *  'reduced' Allows source terms to neglect hard to calculate weighting
         * function contributions to improve computational speed.
         *
         *
         *  'limited' Includes only core effects of the weighting function,
         * typically just direct line of sight terms and no multiple scatter
         *
         */
        enum class WeightingFunctionPrecision {
            full = 0,
            reduced = 1,
            limited = 2
        };

        /** Enum determining the type of occulation source to include within the
         * model.
         *
         *  'standard' Assumes that each ray looks directly at the sun,
         * including a source of 1 at the end of each LOS that does not
         * intersect the ground.
         *
         *  'none' Removes the occultation source.
         */
        enum class OccultationSource { standard = 0, none = 1 };

        /** Enum determining the type of emission source to include within the
         * model.
         *
         *  'standard' Uses the emission source defined in the atmosphere
         * grid storage class. Assuming it is the plank function
         *
         *  'none' Removes the emission source.
         *
         *  'discrete_ordinates' Lets the discrete ordinates solution include
         * the emission term. Only has an effect in Plane Parallel or
         * PseudoSpherical geometry where the multiple scatter source is also
         * discrete_ordinates
         *
         * 'volume_emission_rate' Uses the emission source defined in the
         * atmosphere grid storage class as a volume emission rate per
         * steradian. With twostream multiple scattering, includes scattering
         * and surface reflection of the emitted radiation.
         *
         * 'twostream' Solves thermal emission and its scattering with the
         * dedicated two-stream solver, interpreting the source as a Planck
         * function.
         */
        enum class EmissionSource {
            standard = 0,
            none = 1,
            discrete_ordinates = 2,
            volume_emission_rate = 3,
            twostream = 4
        };

        /** Enum determining what basis to return back the Stokes vectors
         * components in
         *
         *   'standard' Is the implicit basis defined by most textbooks where
         * the implicit meridian plane (formed ) through the propagation
         * direction and z-axis is the plane of reference for the stokes
         * parameters
         *
         *   'solar' Is a special case of standard, where the solar direction is
         * assumed to be in in the z-axis
         *
         *   'observer' Defines the reference plane by the plane spanned by the
         * look vector and observer position
         *
         */
        enum class StokesBasis { standard = 0, solar = 1, observer = 2 };

        /** Enum determining how to multithread the calculation.
         *
         *    'wavelength' is the default which disables all parallelization
         * except for things over the wavelength dimension
         *
         *     'source' Allows each source term to do their own parallelization
         * one wavelength at a time
         *
         */
        enum class ThreadingModel { wavelength = 0, source = 1 };

        /** Enum determining the level of input validation to perform
         *
         *     'strict' Performs all input validation checks
         *
         *     'standard' Performs a reduced set of input validation checks
         *
         *     'disabled' Disables all input validation checks
         *
         */
        enum class InputValidationMode {
            strict = 0,
            standard = 1,
            disabled = 2
        };

        /** Enum determining how to calculate the single scatter phase function
         *
         *      'from_legendre' Calculates the single scatter phase function
         * from the legendre coefficients and the
         * config.num_singlescatter_moments option
         *
         *      'user' Allows the user to provide a custom phase function inside
         * the Atmosphere class
         *
         */
        enum class SingleScatterPhaseMode { from_legendre = 0, user = 1 };

        enum class FluxType {
            upwelling = 0,
            downwelling = 1,
            actinic = 2,
            divergence = 3
        };

        Config();

        /**
         *
         * @return The number of threads used for the calculation
         */
        int num_threads() const { return m_nthreads; }

        /**
         * @brief The number of threads to use over the wavelength dimension
         *
         * @return int
         */
        int num_wavelength_threads() const {
            if (m_threading_model == ThreadingModel::wavelength) {
                return num_threads();
            } else {
                return 1;
            }
        }

        /** Requested number of contiguous wavelengths processed together. The
         * engine reduces this to the capacity supported by all active sources
         * and observers. A value of one processes one wavelength per block. */
        int wavelength_batch_size() const { return m_wavelength_batch_size; }

        void set_wavelength_batch_size(int batch_size) {
            m_wavelength_batch_size = batch_size;
        }

        /**
         * @brief The number of threads to use in calculation of the sources at
         * each wavelength
         *
         * @return int
         */
        int num_source_threads() const {
            if (m_threading_model == ThreadingModel::source) {
                return num_threads();
            } else {
                return 1;
            }
        }

        /** Sets the maximum number of threads used in the calculation.
         *
         * @param nthreads
         */
        void set_num_threads(int nthreads) { m_nthreads = nthreads; }

        /**
         *
         * @return The number of stokes parameters to calculate
         */
        int num_stokes() const { return m_nstokes; }

        /** Sets the number of stokes parameters to calculate, currently only 1
         * and 3 are supported.
         *
         * @param nstokes
         */
        void set_num_stokes(int nstokes) { m_nstokes = nstokes; }

        /**
         *
         * @return The type of single scatter source to include
         */
        SingleScatterSource single_scatter_source() const {
            return m_single_scatter_source;
        }
        /** Sets the type of single scatter source to include
         *
         * @param source
         */
        void set_single_scatter_source(SingleScatterSource source) {
            m_single_scatter_source = source;
        }

        /**
         *
         * @return The type of multiple scatter source to include
         */
        MultipleScatterSource multiple_scatter_source() const {
            return m_multiple_scatter_source;
        }
        /** Sets the type of multiple scatter source to include
         *
         * @param source
         */
        void set_multiple_scatter_source(MultipleScatterSource source) {
            m_multiple_scatter_source = source;
        }

        /**
         *
         * @return The type of occultation source to include
         */
        OccultationSource occultation_source() const {
            return m_occultation_source;
        }

        /** Sets the type of occultation source to include
         *
         * @param source
         */
        void set_occultation_source(OccultationSource source) {
            m_occultation_source = source;
        }

        /**
         *
         * @return The type of emission source to include
         */
        EmissionSource emission_source() const { return m_emission_source; }

        /** Sets the type of emission source to include
         *
         * @param source
         */
        void set_emission_source(EmissionSource source) {
            m_emission_source = source;
        }

        /**
         * @brief The level of input validation to perform
         *
         * @return InputValidationMode
         */
        InputValidationMode input_validation_mode() const {
            return m_input_validation_mode;
        }

        /**
         * @brief Set the level of input validation to perform
         *
         * @param mode
         */
        void set_input_validation_mode(InputValidationMode mode) {
            m_input_validation_mode = mode;
        }

        /**
         *
         * @return The number of DO streams (full space) to use in the
         * calculation
         */
        int num_do_streams() const { return m_ndostreams; }

        /** Sets the number of DO streams to use in the calculation.  Only used
         * when multiple scatter is activated. Applies to both the DO and HR
         * multiple scattering sources.
         *
         * @param nstr
         */
        void set_num_do_streams(int nstr) { m_ndostreams = nstr; }

        /**
         *
         * @return The number of legendre moments to include in the single
         * scatter calculation
         */
        int num_singlescatter_moments() const {
            return m_nsinglescatter_moments;
        }

        /**
         *
         * @param moments The number of legendre moments to use in the single
         * scatter calculation
         */
        void set_num_singlescatter_moments(int moments) {
            m_nsinglescatter_moments = moments;
        }

        /**
         *
         * @return True if delta-m scaling is enabled
         */
        bool apply_delta_scaling() const { return m_apply_delta_scaling; }

        /**
         *
         * @param scale Set to true to enable delta scaling
         */
        void set_apply_delta_scaling(bool scale) {
            m_apply_delta_scaling = scale;
        }

        /**
         *
         * @return
         */
        int num_do_sza() const { return m_ndosza; }

        /** Sets the number of SZA's to use in the DO solution.  For plane
         * parallel this should always be 1. For spherical mode typically 2 is
         * sufficient for nadir applications, more may be necessary for limb
         * viewing geometry.
         *
         * @param nsza
         */
        void set_num_do_sza(int nsza) { m_ndosza = nsza; }

        /**
         * @brief
         *
         * @return int
         */
        int num_do_forced_azimuth() const { return m_do_forced_azimuth; }

        /**
         * @brief Set the number of forzed azimuth terms in the DO solution
         *
         * @param n
         */
        void set_num_do_forced_azimuth(int n) { m_do_forced_azimuth = n; }

        /**
         * @brief Perform backpropogation for relevant terms in the DO solution,
         * only valid for plane parallel/pesudo spherical geometry
         */
        bool do_backprop() const { return m_do_backprop; }

        /**
         * @brief Set
         *
         * @param backprop
         */
        void set_do_backprop(bool backprop) { m_do_backprop = backprop; }

        /**
         *
         * @return True if the weighting function calculation is enabled
         */
        bool wf_enabled() const { return m_enable_wfs; }

        /** Enables/disables the calculation of weighting functions
         *
         * @param enable
         */
        void set_wf_enabled(bool enable) { m_enable_wfs = enable; }

        /**
         *
         * @return The number of spherical iterations used in the Discrete
         * Ordinates source (Not currently used)
         */
        int num_do_spherical_iterations() const {
            return m_ndosphericaliterations;
        }

        /** Sets the number of spherical iterations used in the discrete
         * ordinates source (not currently used)
         *
         * @param n
         */
        void set_num_do_spherical_iterations(int n) {
            m_ndosphericaliterations = n;
        }

        /**
         *
         * @return The number of spherical iterations inside the HR source
         */
        int num_hr_spherical_iterations() const {
            return m_hr_nspherical_iterations;
        }

        /** Sets the number of spherical iterations used in the HR source
         *
         * @param n
         */
        void set_num_hr_spherical_iterations(int n) {
            m_hr_nspherical_iterations = n;
        }

        /** Relative residual tolerance for the C++ successive-orders source.
         * Set both tolerances to zero to use a fixed iteration count. */
        double successive_orders_relative_tolerance() const {
            return m_successive_orders_relative_tolerance;
        }
        void set_successive_orders_relative_tolerance(double tolerance) {
            m_successive_orders_relative_tolerance = tolerance;
        }

        /** Absolute residual tolerance for the C++ successive-orders source. */
        double successive_orders_absolute_tolerance() const {
            return m_successive_orders_absolute_tolerance;
        }
        void set_successive_orders_absolute_tolerance(double tolerance) {
            m_successive_orders_absolute_tolerance = tolerance;
        }

        /** Anderson history depth. Zero selects damped Picard iteration. */
        int successive_orders_anderson_depth() const {
            return m_successive_orders_anderson_depth;
        }
        void set_successive_orders_anderson_depth(int depth) {
            m_successive_orders_anderson_depth = depth;
        }

        /** Ladder orders of the curved-column source: 0 (the default)
         *  solves independent columns with exact-angle forcing; n > 0 uses
         *  column forcing plus n orders of the horizontal-transport
         *  correction (docs/specs/2026-12-09-curved-column-2d-ladder-
         *  design.md, section 4).  Scalar only, without derivatives. */
        int curved_column_ladder_orders() const {
            return m_curved_column_ladder_orders;
        }
        void set_curved_column_ladder_orders(int orders) {
            m_curved_column_ladder_orders = orders;
        }

        /** Forcing order of the curved-column source (experimental): 0 (the
         *  default) uses each column's solar transmission for every emitter
         *  of the first-order forcing; 1 to 4 gives every emitter its own
         *  solar zenith angle, with the transmission a polynomial of that
         *  degree in its cosine about each column (docs/specs/2026-12-16-
         *  curved-column-shifted-forcing-design.md).  Geometry1D only, not
         *  with curved_column_ladder_orders. */
        int curved_column_forcing_order() const {
            return m_curved_column_forcing_order;
        }
        void set_curved_column_forcing_order(int order) {
            m_curved_column_forcing_order = order;
        }

        /** Whether the curved-column source also gives the emitters of the
         *  diffuse field their own solar zenith angle and azimuth, to second
         *  order in the angle the ray turns from emitter to receiving node
         *  (experimental, default false).  Radiance only.  Requires
         *  curved_column_forcing_order > 0 and shares its restrictions. */
        bool curved_column_diffuse_rotation() const {
            return m_curved_column_diffuse_rotation;
        }
        void set_curved_column_diffuse_rotation(bool rotation) {
            m_curved_column_diffuse_rotation = rotation;
        }

        /** Levels of the curved-column source in metres: the altitudes its
         *  diffuse field is solved at and interpolated from.  Empty (the
         *  default) uses the atmosphere's altitude grid.  Otherwise strictly
         *  increasing from the atmosphere's lowest altitude to its highest;
         *  the optical depth between the levels still comes from the
         *  extinction on the atmosphere's grid. */
        const std::vector<double>& curved_column_altitude_grid_m() const {
            return m_curved_column_altitude_grid_m;
        }
        void
        set_curved_column_altitude_grid_m(std::vector<double> altitude_grid_m) {
            m_curved_column_altitude_grid_m = std::move(altitude_grid_m);
        }

        /** Fixed-point damping in the interval (0, 1]. */
        double successive_orders_damping() const {
            return m_successive_orders_damping;
        }
        void set_successive_orders_damping(double damping) {
            m_successive_orders_damping = damping;
        }

        /** Prefer the horizon-fitted incoming quadrature for successive
         * orders. It is selected automatically for spherical Geometry1D and
         * Geometry2D with at least six incoming nodes and no diffuse-ray
         * refraction. Unsupported configurations fall back to Lebedev.
         * Disable this option to force the legacy Lebedev rule. */
        bool successive_orders_reduced_horizon_quadrature() const {
            return m_successive_orders_reduced_horizon_quadrature;
        }
        void set_successive_orders_reduced_horizon_quadrature(bool enabled) {
            m_successive_orders_reduced_horizon_quadrature = enabled;
        }

        /** Restore the legacy successive-orders source interpolation: one
         * globally oriented angular grid shared by every source point and
         * bilinear observer-LOS interpolation. By default spherical geometries
         * align each source column's angular grid with its local solar frame
         * and Geometry2D interpolates the observer-LOS source cubically in
         * horizontal angle when at least four horizontal source columns
         * exist, the solar zenith angle is below 90 degrees at every column
         * of the stencil and the absolute stencil weights sum to at most 2;
         * otherwise bilinearly. The weight bound can only reject stencils on
         * non-uniform explicit column grids; uniform grids always meet it. */
        bool successive_orders_legacy_interpolation() const {
            return m_successive_orders_legacy_interpolation;
        }
        void set_successive_orders_legacy_interpolation(bool enabled) {
            m_successive_orders_legacy_interpolation = enabled;
        }

        /** Explicit source altitude grid in metres. An empty grid selects the
         * source's default atmosphere-derived grid. */
        const std::vector<double>& successive_orders_altitude_grid_m() const {
            return m_successive_orders_altitude_grid_m;
        }
        void set_successive_orders_altitude_grid_m(
            std::vector<double> altitude_grid_m) {
            m_successive_orders_altitude_grid_m = std::move(altitude_grid_m);
        }

        /** Explicit horizontal-angle source grid for Geometry2D successive
         * orders, in radians. An empty grid selects the evenly spaced grid
         * controlled by num_do_sza(). */
        const std::vector<double>&
        successive_orders_horizontal_angle_grid_radians() const {
            return m_successive_orders_horizontal_angle_grid_radians;
        }
        void set_successive_orders_horizontal_angle_grid_radians(
            std::vector<double> horizontal_angle_grid_radians) {
            m_successive_orders_horizontal_angle_grid_radians =
                std::move(horizontal_angle_grid_radians);
        }

        /**
         *
         * @return The number of incoming points at each diffuse point in the HR
         * source
         */
        int num_hr_incoming() const { return m_hr_nincoming; }

        /** Sets the number of incoming points at each diffuse point in the HR
         * source
         *
         * @param n
         */
        void set_num_hr_incoming(int n) { m_hr_nincoming = n; }

        /**
         *
         * @return The number of outgoing directions at each diffuse point in
         * the HR source
         */
        int num_hr_outgoing() const { return m_hr_noutgoing; }

        /** Sets the number of outgoing directions at each diffuse point in the
         * HR source
         *
         * @param n
         */
        void set_num_hr_outgoing(int n) { m_hr_noutgoing = n; }

        /**
         *
         * @return  True if the HR source is to be initialized by the DO source
         */
        bool initialize_hr_with_do() const {
            return m_initialize_hr_with_do_solution;
        }

        /** Set to True if the HR source is to be intialized by the DO source
         *
         * @param init
         */
        void set_initialize_hr_with_do(bool init) {
            m_initialize_hr_with_do_solution = init;
        }

        /**
         * @return True if the line of sight rays should be refracted.
         *
         */
        bool los_refraction() const { return m_los_refraction; }

        /**
         * @brief Set to true to enable refraction on the LOS rays
         *
         * @param refraction
         */
        void set_los_refraction(bool refraction) {
            m_los_refraction = refraction;
        }

        /** Maximum nominal tangent altitude for LOS refraction. Rays above
         * this altitude are traced straight. Infinity preserves refraction on
         * every LOS and is the default. */
        double los_refraction_max_tangent_altitude_m() const {
            return m_los_refraction_max_tangent_altitude_m;
        }

        void set_los_refraction_max_tangent_altitude_m(double altitude_m) {
            m_los_refraction_max_tangent_altitude_m = altitude_m;
        }

        /**
         * @return True if the solar rays should be refracted.
         */
        bool solar_refraction() const { return m_solar_refraction; }

        /**
         * @brief Set to true to enable refraction on the solar rays
         *
         * @param refraction
         */
        void set_solar_refraction(bool refraction) {
            m_solar_refraction = refraction;
        }

        /**
         * @return True if multiple scatter rays should be refracted
         */
        bool multiple_scatter_refraction() const { return m_ms_refraction; }

        /**
         * @brief Set to true to enable refraction on the multiple scatter rays
         *
         * @param refraction
         */
        void set_multiple_scatter_refraction(bool refraction) {
            m_ms_refraction = refraction;
        }

        /**
         *
         * @return The precision of the Weighting Function calculation
         */
        WeightingFunctionPrecision wf_precision() const {
            return m_wf_precision;
        }

        /** Sets the precision of the weighting function calculation
         *
         * @param precision
         */
        void set_wf_precision(WeightingFunctionPrecision precision) {
            m_wf_precision = precision;
        }

        /**
         *
         * @return The reference basis for the Stokes vectors
         */
        StokesBasis stokes_basis() const { return m_stokes_basis; }

        /**
         * @brief Set the stokes basis
         *
         * @param basis
         */
        void set_stokes_basis(StokesBasis basis) { m_stokes_basis = basis; }

        /**
         * @brief The single scatter phase mode
         *
         * @return SingleScatterPhaseMode
         */
        SingleScatterPhaseMode singlescatter_phasemode() const {
            return m_singlescatter_phasemode;
        }

        /**
         * @brief Set the single scatter phase mode
         *
         * @param mode
         */
        void set_singlescatter_phasemode(SingleScatterPhaseMode mode) {
            m_singlescatter_phasemode = mode;
        }

        /**
         * @brief The threading model to use
         *
         * @return ThreadingModel
         */
        ThreadingModel threading_model() const { return m_threading_model; }

        /**
         * @brief Set the threading model
         *
         * @param model
         */
        void set_threading_model(ThreadingModel model) {
            m_threading_model = model;
        }

        /**
         *
         * @return Then number of points (per diffuse profile) that we calculate
         * the incoming signal on.  Can be set to -1 to use all the points
         */
        int num_hr_full_incoming_points() const {
            return m_hr_num_incoming_points;
        }

        /** Sets the number of points (per diffuse profile) that we calculate
         * the incoming signal at. Can be set to -1 to use all the points.
         *
         * @param points
         */
        void set_num_hr_full_incoming_points(int points) {
            m_hr_num_incoming_points = points;
        }

        /**
         * @brief
         *
         * @return true
         * @return false
         */
        bool output_los_optical_depth() const {
            return m_output_los_optical_depth;
        }

        /**
         * @brief Sets diagnostic los_optical_depth output to be on or off
         *
         * @param output
         */
        void set_output_los_optical_depth(bool output) {
            m_output_los_optical_depth = output;
        }

        /**
         * @brief Get the current log level
         *
         * @return spdlog::level::level_enum The current log level
         */
        spdlog::level::level_enum log_level() const { return m_log_level; }

        /**
         * @brief Set the log level for spdlog
         *
         * @param level The log level to set
         */
        void set_log_level(spdlog::level::level_enum level) {
            m_log_level = level;
            spdlog::set_level(level);
        }

        /**
         * @brief Get the flux types object
         *
         * @return const std::vector<FluxType>&
         */
        const std::vector<FluxType>& get_flux_types() const {
            return m_flux_types;
        }

        /**
         * @brief Set the flux types to calculate
         *
         * @param flux_types
         */
        void set_flux_types(const std::vector<FluxType>& flux_types) {
            m_flux_types = flux_types;
        }

        /**
         * @brief Validates that the config is valid
         *
         */
        void validate_config() const;

        /**
         * @brief Validates config settings that depend on geometry type
         *
         * @param geotype The geometry type being used
         */
        void validate_config_geometry(int geotype) const;

      private:
        friend class detail::RuntimeBackendTuner;
        template <int NSTOKES, int CNSTR>
        friend class ::sasktran_disco::PersistentConfiguration;

        struct RuntimeBackends {
            detail::BandedLUBackend do_banded_lu =
                detail::BandedLUBackend::lapack;
        };

        detail::BandedLUBackend do_banded_lu_backend() const {
            return m_runtime_backends.do_banded_lu;
        }

        // TODO: Refactor these into individual source configs?

        int m_nthreads;
        int m_wavelength_batch_size;
        int m_nstokes;
        int m_ndostreams;
        int m_ndosza;
        int m_ndosphericaliterations;

        int m_do_forced_azimuth;

        bool m_do_backprop;

        int m_nsinglescatter_moments;

        int m_hr_nincoming;
        int m_hr_noutgoing;

        int m_hr_nspherical_iterations;
        int m_hr_num_incoming_points;

        double m_successive_orders_relative_tolerance = 1.0e-6;
        double m_successive_orders_absolute_tolerance = 1.0e-12;
        int m_successive_orders_anderson_depth = 3;
        int m_curved_column_ladder_orders = 0;
        int m_curved_column_forcing_order = 0;
        bool m_curved_column_diffuse_rotation = false;
        std::vector<double> m_curved_column_altitude_grid_m;
        double m_successive_orders_damping = 1.0;
        bool m_successive_orders_reduced_horizon_quadrature = true;
        bool m_successive_orders_legacy_interpolation = false;
        std::vector<double> m_successive_orders_altitude_grid_m;
        std::vector<double> m_successive_orders_horizontal_angle_grid_radians;

        bool m_apply_delta_scaling;

        bool m_enable_wfs;

        bool m_los_refraction;
        double m_los_refraction_max_tangent_altitude_m =
            std::numeric_limits<double>::infinity();
        bool m_solar_refraction;
        bool m_ms_refraction;

        std::vector<FluxType> m_flux_types;

        SingleScatterSource m_single_scatter_source;
        MultipleScatterSource m_multiple_scatter_source;
        OccultationSource m_occultation_source;
        EmissionSource m_emission_source;

        WeightingFunctionPrecision m_wf_precision;

        InputValidationMode m_input_validation_mode;

        StokesBasis m_stokes_basis;

        ThreadingModel m_threading_model;

        RuntimeBackends m_runtime_backends;

        SingleScatterPhaseMode m_singlescatter_phasemode;

        bool m_initialize_hr_with_do_solution;

        // Diagnostic output control
        bool m_output_los_optical_depth;

        // Logging configuration
        spdlog::level::level_enum m_log_level;
    };
} // namespace sasktran2
