#include <sasktran2/config.h>
#include <sasktran2/validation/validation.h>

#include <cmath>

namespace sasktran2 {
    Config::Config()
        : m_nthreads(1), m_wavelength_batch_size(1), m_nstokes(1),
          m_ndostreams(16), m_enable_wfs(true), m_apply_delta_scaling(false),
          m_los_refraction(false), m_ms_refraction(false),
          m_solar_refraction(false),
          m_wf_precision(WeightingFunctionPrecision::full),
          m_nsinglescatter_moments(16), m_ndosza(1),
          m_ndosphericaliterations(0), m_hr_nincoming(110), m_hr_noutgoing(110),
          m_hr_nspherical_iterations(50), m_hr_num_incoming_points(-1),
          m_do_forced_azimuth(-1), m_do_backprop(false),
          m_singlescatter_phasemode(SingleScatterPhaseMode::from_legendre),
          m_threading_model(ThreadingModel::wavelength),
          m_initialize_hr_with_do_solution(false),
          m_output_los_optical_depth(false),
          m_input_validation_mode(InputValidationMode::strict),
          m_log_level(spdlog::level::warn) {
        set_multiple_scatter_source(MultipleScatterSource::none);
        set_single_scatter_source(SingleScatterSource::exact);
        set_occultation_source(OccultationSource::none);
        set_emission_source(EmissionSource::none);
        set_stokes_basis(StokesBasis::standard);

        // Set initial log level
        spdlog::set_level(m_log_level);

        m_flux_types.push_back(FluxType::upwelling);
        m_flux_types.push_back(FluxType::downwelling);
    }

    void Config::validate_config() const {
        if (input_validation_mode() == InputValidationMode::disabled) {
            return;
        }
        // Check that the number of stokes is valid
        if (m_nstokes != 1 && m_nstokes != 3) {
            spdlog::critical("Invalid number of stokes: {}, must be 1 or 3",
                             m_nstokes);

            sasktran2::validation::throw_configuration_error();
        }

        // Check that the number of threads is valid
        if (m_nthreads < 1) {
            spdlog::critical(
                "Invalid number of threads: {}, must be at least 1",
                m_nthreads);

            sasktran2::validation::throw_configuration_error();
        }

        if (m_wavelength_batch_size < 1) {
            spdlog::critical("Invalid wavelength batch size: {}, must be at "
                             "least 1",
                             m_wavelength_batch_size);
            sasktran2::validation::throw_configuration_error();
        }

        if (std::isnan(m_los_refraction_max_tangent_altitude_m) ||
            m_los_refraction_max_tangent_altitude_m < 0) {
            spdlog::critical(
                "Invalid maximum LOS refraction tangent altitude: {}, must "
                "be non-negative or infinity",
                m_los_refraction_max_tangent_altitude_m);
            sasktran2::validation::throw_configuration_error();
        }

        // Check that the number of streams is valid
        if (m_ndostreams < 2) {
            spdlog::critical(
                "Invalid number of streams: {}, must be at least 2",
                m_ndostreams);

            sasktran2::validation::throw_configuration_error();
        }

#ifndef SKTRAN_RUST_SUPPORT
        if (m_ndostreams > 40) {
            spdlog::critical(
                "Invalid number of streams: {}, must be less than 40. Compile "
                "with rust support enabled to use more streams.",
                m_ndostreams);

            sasktran2::validation::throw_configuration_error();
        }
#endif

        if (m_ndostreams % 2 != 0) {
            spdlog::critical("Invalid number of streams: {}, must be even",
                             m_ndostreams);

            sasktran2::validation::throw_configuration_error();
        }

        // Check that the number of single scatter moments is valid
        if (m_nsinglescatter_moments < 1) {
            spdlog::critical("Invalid number of single scatter moments: {}, "
                             "must be at least 1",
                             m_nsinglescatter_moments);

            sasktran2::validation::throw_configuration_error();
        }

        // curved_column uses num_streams only to cap the orders that scatter
        // more than once, so fewer stored moments than streams loses nothing;
        // delta-M scaling (which needs them) is rejected below.
        if (m_nsinglescatter_moments < m_ndostreams &&
            m_multiple_scatter_source != MultipleScatterSource::none &&
            m_multiple_scatter_source != MultipleScatterSource::curved_column &&
            (m_single_scatter_source !=
             SingleScatterSource::discrete_ordinates)) {
            spdlog::critical("Invalid number of single scatter moments: {}, "
                             "must be at least the number of streams, {}",
                             m_nsinglescatter_moments, m_ndostreams);

            sasktran2::validation::throw_configuration_error();
        }

        // Very num sza
        if (m_ndosza < 1) {
            spdlog::critical("Invalid number of dosza: {}, must be at least 1",
                             m_ndosza);

            sasktran2::validation::throw_configuration_error();
        }

        // Special twostream options
        if (m_multiple_scatter_source == MultipleScatterSource::twostream) {
            if (m_ndostreams != 2) {
                spdlog::critical("Invalid number of streams: {}, must be 2 for "
                                 "twostream multiple scatter source",
                                 m_ndostreams);
                sasktran2::validation::throw_configuration_error();
            }
        }

        // Special curved column options
        if (m_multiple_scatter_source == MultipleScatterSource::curved_column) {
            if (m_nstokes != 1) {
                spdlog::critical("multiple_scatter_source=curved_column "
                                 "requires num_stokes = 1, got {}",
                                 m_nstokes);
                sasktran2::validation::throw_configuration_error();
            }
            if (m_apply_delta_scaling) {
                spdlog::critical("multiple_scatter_source=curved_column does "
                                 "not support delta_m_scaling");
                sasktran2::validation::throw_configuration_error();
            }
        }

        // Validation for discrete_ordinates emission source
        if (m_emission_source == EmissionSource::discrete_ordinates) {
            if (m_single_scatter_source !=
                SingleScatterSource::discrete_ordinates) {
                spdlog::critical("emission_source=discrete_ordinates requires "
                                 "single_scatter_source=discrete_ordinates");
                sasktran2::validation::throw_configuration_error();
            }
            if (m_multiple_scatter_source !=
                MultipleScatterSource::discrete_ordinates) {
                spdlog::critical("emission_source=discrete_ordinates requires "
                                 "multiple_scatter_source=discrete_ordinates");
                sasktran2::validation::throw_configuration_error();
            }
        }
    }

    void Config::validate_config_geometry(int geotype) const {
        if (input_validation_mode() == InputValidationMode::disabled) {
            return;
        }

        if (m_multiple_scatter_source == MultipleScatterSource::curved_column &&
            geotype != 2) {
            spdlog::critical("multiple_scatter_source=curved_column requires "
                             "spherical geometry");
            sasktran2::validation::throw_configuration_error();
        }

        // emission_source=discrete_ordinates only works with plane parallel or
        // spherical geometry (pseudospherical is treated as plane parallel for
        // DO purposes)
        if (m_emission_source == EmissionSource::discrete_ordinates) {
            // geotype values: 0=planeparallel, 1=pseudospherical, 2=spherical,
            // 3=ellipsoidal
            if (geotype != 0 && geotype != 1 && geotype != 2) {
                spdlog::critical(
                    "emission_source=discrete_ordinates requires plane "
                    "parallel, pseudospherical, or spherical geometry");
                sasktran2::validation::throw_configuration_error();
            }
        }
    }

} // namespace sasktran2
