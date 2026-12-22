use crate::prelude::*;
use pyo3::prelude::*;
use sasktran2_rs::bindings::config;

#[pyclass(eq, eq_int)]
#[derive(PartialEq, Clone)]
pub enum MultipleScatterSource {
    DiscreteOrdinates = 0,
    SuccessiveOrdersLegacy = 1,
    TwoStream = 2,
    NoSource = 3,
    SuccessiveOrders = 4,
    CurvedColumn = 5,
}

#[pyclass(eq, eq_int)]
#[derive(PartialEq, Clone)]
pub enum SingleScatterSource {
    NoSource,
    Exact,
    Table,
    DiscreteOrdinates,
}

#[pyclass(eq, eq_int)]
#[derive(PartialEq, Clone)]
pub enum OccultationSource {
    NoSource,
    Standard,
}

#[pyclass(eq, eq_int)]
#[derive(PartialEq, Clone)]
pub enum EmissionSource {
    NoSource,
    Standard,
    DiscreteOrdinates,
    VolumeEmissionRate,
    TwoStream,
}

#[pyclass(eq, eq_int)]
#[derive(PartialEq, Clone)]
pub enum StokesBasis {
    Standard,
    Solar,
    Observer,
}

#[pyclass(eq, eq_int)]
#[derive(PartialEq, Clone)]
pub enum ThreadingModel {
    Wavelength,
    Source,
}

#[pyclass(eq, eq_int)]
#[derive(PartialEq, Clone)]
pub enum InputValidationMode {
    Strict,
    Standard,
    Disabled,
}

#[pyclass(eq, eq_int)]
#[derive(PartialEq, Clone)]
pub enum ThreadingLib {
    Rayon,
    OpenMP,
}

#[pyclass(eq, eq_int)]
#[derive(PartialEq, Clone)]
pub enum SpectralGridMode {
    Monochromatic = 0,                 // Delta function sampling
    AtmosphereIntegratedLineShape = 1, // Lineshape is specified for each grid point, atmosphere optical
    EngineIntegratedLineShape = 2,
}

#[pyclass(eq, eq_int)]
#[derive(PartialEq, Clone)]
pub enum FluxType {
    Upwelling = 0,
    Downwelling = 1,
    Actinic = 2,
    Divergence = 3,
}

#[pyclass(eq, eq_int)]
#[derive(PartialEq, Clone)]
pub enum LogLevel {
    Trace,
    Debug,
    Info,
    Warn,
    Error,
    Critical,
    Off,
}

#[pyclass(unsendable)]
pub struct PyConfig {
    pub config: config::Config,
}

#[pymethods]
impl PyConfig {
    #[new]
    fn new() -> Self {
        let config = config::Config::new();
        Self { config }
    }

    #[getter]
    fn get_multiple_scatter_source(&self) -> MultipleScatterSource {
        match self.config.multiple_scatter_source().unwrap() {
            config::MultipleScatterSource::DiscreteOrdinates => {
                MultipleScatterSource::DiscreteOrdinates
            }
            config::MultipleScatterSource::SuccessiveOrdersLegacy => {
                MultipleScatterSource::SuccessiveOrdersLegacy
            }
            config::MultipleScatterSource::TwoStream => MultipleScatterSource::TwoStream,
            config::MultipleScatterSource::None => MultipleScatterSource::NoSource,
            config::MultipleScatterSource::SuccessiveOrders => {
                MultipleScatterSource::SuccessiveOrders
            }
            config::MultipleScatterSource::CurvedColumn => {
                MultipleScatterSource::CurvedColumn
            }
        }
    }

    #[setter]
    fn set_multiple_scatter_source(
        &mut self,
        source: PyRef<'_, MultipleScatterSource>,
    ) -> PyResult<()> {
        let source = match *source {
            MultipleScatterSource::DiscreteOrdinates => {
                config::MultipleScatterSource::DiscreteOrdinates
            }
            MultipleScatterSource::SuccessiveOrdersLegacy => {
                config::MultipleScatterSource::SuccessiveOrdersLegacy
            }
            MultipleScatterSource::TwoStream => config::MultipleScatterSource::TwoStream,
            MultipleScatterSource::NoSource => config::MultipleScatterSource::None,
            MultipleScatterSource::SuccessiveOrders => {
                config::MultipleScatterSource::SuccessiveOrders
            }
            MultipleScatterSource::CurvedColumn => {
                config::MultipleScatterSource::CurvedColumn
            }
        };
        self.config
            .with_multiple_scatter_source(source)
            .into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn get_num_threads(&self) -> PyResult<usize> {
        self.config.num_threads().into_pyresult()
    }

    #[setter]
    fn set_num_threads(&mut self, num_threads: usize) -> PyResult<()> {
        self.config.with_num_threads(num_threads).into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn wavelength_batch_size(&self) -> PyResult<usize> {
        self.config.wavelength_batch_size().into_pyresult()
    }

    #[setter]
    fn set_wavelength_batch_size(&mut self, batch_size: usize) -> PyResult<()> {
        self.config
            .with_wavelength_batch_size(batch_size)
            .into_pyresult()?;
        Ok(())
    }

    #[getter]
    fn threading_model(&self) -> PyResult<ThreadingModel> {
        let model = self.config.threading_model().into_pyresult()?;
        match model {
            config::ThreadingModel::Wavelength => Ok(ThreadingModel::Wavelength),
            config::ThreadingModel::Source => Ok(ThreadingModel::Source),
        }
    }

    #[setter]
    fn set_threading_model(&mut self, model: PyRef<'_, ThreadingModel>) -> PyResult<()> {
        let model = match *model {
            ThreadingModel::Wavelength => config::ThreadingModel::Wavelength,
            ThreadingModel::Source => config::ThreadingModel::Source,
        };
        self.config.with_threading_model(model).into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn spectral_grid_mode(&self) -> PyResult<SpectralGridMode> {
        let mode = self.config.spectral_grid_mode();
        match mode {
            config::SpectralGridMode::Monochromatic => Ok(SpectralGridMode::Monochromatic),
            config::SpectralGridMode::AtmosphereIntegratedLineShape => {
                Ok(SpectralGridMode::AtmosphereIntegratedLineShape)
            }
            config::SpectralGridMode::EngineIntegratedLineShape => {
                Ok(SpectralGridMode::EngineIntegratedLineShape)
            }
        }
    }

    #[setter]
    fn set_spectral_grid_mode(&mut self, mode: PyRef<'_, SpectralGridMode>) -> PyResult<()> {
        let mode = match *mode {
            SpectralGridMode::Monochromatic => config::SpectralGridMode::Monochromatic,
            SpectralGridMode::AtmosphereIntegratedLineShape => {
                config::SpectralGridMode::AtmosphereIntegratedLineShape
            }
            SpectralGridMode::EngineIntegratedLineShape => {
                config::SpectralGridMode::EngineIntegratedLineShape
            }
        };

        self.config.with_spectral_grid_mode(mode).into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn get_input_validation_mode(&self) -> PyResult<InputValidationMode> {
        let mode = self.config.input_validation_mode().into_pyresult()?;
        match mode {
            config::InputValidationMode::Strict => Ok(InputValidationMode::Strict),
            config::InputValidationMode::Standard => Ok(InputValidationMode::Standard),
            config::InputValidationMode::Disabled => Ok(InputValidationMode::Disabled),
        }
    }

    #[setter]
    fn set_input_validation_mode(&mut self, mode: PyRef<'_, InputValidationMode>) -> PyResult<()> {
        let mode = match *mode {
            InputValidationMode::Strict => config::InputValidationMode::Strict,
            InputValidationMode::Standard => config::InputValidationMode::Standard,
            InputValidationMode::Disabled => config::InputValidationMode::Disabled,
        };
        self.config
            .with_input_validation_mode(mode)
            .into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn get_num_stokes(&self) -> PyResult<usize> {
        self.config.num_stokes().into_pyresult()
    }

    #[setter]
    fn set_num_stokes(&mut self, num_stokes: usize) -> PyResult<()> {
        self.config.with_num_stokes(num_stokes).into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn get_single_scatter_source(&self) -> PyResult<SingleScatterSource> {
        let source = self.config.single_scatter_source().into_pyresult()?;

        match source {
            config::SingleScatterSource::Exact => Ok(SingleScatterSource::Exact),
            config::SingleScatterSource::SolarTable => Ok(SingleScatterSource::Table),
            config::SingleScatterSource::DiscreteOrdinates => {
                Ok(SingleScatterSource::DiscreteOrdinates)
            }
            config::SingleScatterSource::None => Ok(SingleScatterSource::NoSource),
        }
    }

    #[setter]
    fn set_single_scatter_source(
        &mut self,
        source: PyRef<'_, SingleScatterSource>,
    ) -> PyResult<()> {
        let source = match *source {
            SingleScatterSource::Exact => config::SingleScatterSource::Exact,
            SingleScatterSource::Table => config::SingleScatterSource::SolarTable,
            SingleScatterSource::DiscreteOrdinates => {
                config::SingleScatterSource::DiscreteOrdinates
            }
            SingleScatterSource::NoSource => config::SingleScatterSource::None,
        };
        self.config
            .with_single_scatter_source(source)
            .into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn get_occultation_source(&self) -> PyResult<OccultationSource> {
        let source = self.config.occultation_source().into_pyresult()?;

        match source {
            config::OccultationSource::Standard => Ok(OccultationSource::Standard),
            config::OccultationSource::None => Ok(OccultationSource::NoSource),
        }
    }

    #[setter]
    fn set_occultation_source(&mut self, source: PyRef<'_, OccultationSource>) -> PyResult<()> {
        let source = match *source {
            OccultationSource::Standard => config::OccultationSource::Standard,
            OccultationSource::NoSource => config::OccultationSource::None,
        };
        self.config
            .with_occultation_source(source)
            .into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn get_emission_source(&self) -> PyResult<EmissionSource> {
        let source = self.config.emission_source().into_pyresult()?;

        match source {
            config::EmissionSource::Standard => Ok(EmissionSource::Standard),
            config::EmissionSource::None => Ok(EmissionSource::NoSource),
            config::EmissionSource::DiscreteOrdinates => Ok(EmissionSource::DiscreteOrdinates),
            config::EmissionSource::VolumeEmissionRate => Ok(EmissionSource::VolumeEmissionRate),
            config::EmissionSource::TwoStream => Ok(EmissionSource::TwoStream),
        }
    }

    #[setter]
    fn set_emission_source(&mut self, source: PyRef<'_, EmissionSource>) -> PyResult<()> {
        let source = match *source {
            EmissionSource::Standard => config::EmissionSource::Standard,
            EmissionSource::NoSource => config::EmissionSource::None,
            EmissionSource::DiscreteOrdinates => config::EmissionSource::DiscreteOrdinates,
            EmissionSource::VolumeEmissionRate => config::EmissionSource::VolumeEmissionRate,
            EmissionSource::TwoStream => config::EmissionSource::TwoStream,
        };
        self.config.with_emission_source(source).into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn get_stokes_basis(&self) -> PyResult<StokesBasis> {
        let basis = self.config.stokes_basis().into_pyresult()?;

        match basis {
            config::StokesBasis::Standard => Ok(StokesBasis::Standard),
            config::StokesBasis::Solar => Ok(StokesBasis::Solar),
            config::StokesBasis::Observer => Ok(StokesBasis::Observer),
        }
    }

    #[setter]
    fn set_stokes_basis(&mut self, basis: PyRef<'_, StokesBasis>) -> PyResult<()> {
        let basis = match *basis {
            StokesBasis::Standard => config::StokesBasis::Standard,
            StokesBasis::Solar => config::StokesBasis::Solar,
            StokesBasis::Observer => config::StokesBasis::Observer,
        };
        self.config.with_stokes_basis(basis).into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn delta_m_scaling(&self) -> PyResult<bool> {
        self.config.delta_m_scaling().into_pyresult()
    }

    #[setter]
    fn set_delta_m_scaling(&mut self, delta_m_scaling: bool) -> PyResult<()> {
        self.config
            .with_delta_m_scaling(delta_m_scaling)
            .into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn los_refraction(&self) -> PyResult<bool> {
        self.config.los_refraction().into_pyresult()
    }

    #[setter]
    fn set_los_refraction(&mut self, los_refraction: bool) -> PyResult<()> {
        self.config
            .with_los_refraction(los_refraction)
            .into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn los_refraction_max_tangent_altitude_m(&self) -> PyResult<f64> {
        self.config
            .los_refraction_max_tangent_altitude_m()
            .into_pyresult()
    }

    #[setter]
    fn set_los_refraction_max_tangent_altitude_m(&mut self, altitude_m: f64) -> PyResult<()> {
        self.config
            .with_los_refraction_max_tangent_altitude_m(altitude_m)
            .into_pyresult()?;
        Ok(())
    }

    #[getter]
    fn get_output_los_optical_depth(&self) -> PyResult<bool> {
        self.config.output_los_optical_depth().into_pyresult()
    }

    #[setter]
    fn set_output_los_optical_depth(&mut self, output_los_optical_depth: bool) -> PyResult<()> {
        self.config
            .with_output_los_optical_depth(output_los_optical_depth)
            .into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn get_solar_refraction(&self) -> PyResult<bool> {
        self.config.solar_refraction().into_pyresult()
    }

    #[setter]
    fn set_solar_refraction(&mut self, solar_refraction: bool) -> PyResult<()> {
        self.config
            .with_solar_refraction(solar_refraction)
            .into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn get_multiple_scatter_refraction(&self) -> PyResult<bool> {
        self.config.multiple_scatter_refraction().into_pyresult()
    }

    #[setter]
    fn set_multiple_scatter_refraction(
        &mut self,
        multiple_scatter_refraction: bool,
    ) -> PyResult<()> {
        self.config
            .with_multiple_scatter_refraction(multiple_scatter_refraction)
            .into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn get_num_sza(&self) -> PyResult<usize> {
        self.config.num_sza().into_pyresult()
    }

    #[setter]
    fn set_num_sza(&mut self, num_sza: usize) -> PyResult<()> {
        self.config.with_num_sza(num_sza).into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn get_num_successive_orders_iterations(&self) -> PyResult<usize> {
        self.config
            .num_successive_orders_iterations()
            .into_pyresult()
    }

    #[setter]
    fn set_num_successive_orders_iterations(&mut self, num_iterations: usize) -> PyResult<()> {
        self.config
            .with_num_successive_orders_iterations(num_iterations)
            .into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn successive_orders_relative_tolerance(&self) -> PyResult<f64> {
        self.config
            .successive_orders_relative_tolerance()
            .into_pyresult()
    }

    #[setter]
    fn set_successive_orders_relative_tolerance(&mut self, tolerance: f64) -> PyResult<()> {
        self.config
            .with_successive_orders_relative_tolerance(tolerance)
            .into_pyresult()?;
        Ok(())
    }

    #[getter]
    fn successive_orders_absolute_tolerance(&self) -> PyResult<f64> {
        self.config
            .successive_orders_absolute_tolerance()
            .into_pyresult()
    }

    #[setter]
    fn set_successive_orders_absolute_tolerance(&mut self, tolerance: f64) -> PyResult<()> {
        self.config
            .with_successive_orders_absolute_tolerance(tolerance)
            .into_pyresult()?;
        Ok(())
    }

    #[getter]
    fn successive_orders_anderson_depth(&self) -> PyResult<usize> {
        self.config
            .successive_orders_anderson_depth()
            .into_pyresult()
    }

    #[setter]
    fn set_successive_orders_anderson_depth(&mut self, depth: usize) -> PyResult<()> {
        self.config
            .with_successive_orders_anderson_depth(depth)
            .into_pyresult()?;
        Ok(())
    }

    #[getter]
    fn curved_column_ladder_orders(&self) -> PyResult<usize> {
        self.config.curved_column_ladder_orders().into_pyresult()
    }

    #[setter]
    fn set_curved_column_ladder_orders(&mut self, orders: usize) -> PyResult<()> {
        self.config
            .with_curved_column_ladder_orders(orders)
            .into_pyresult()?;
        Ok(())
    }

    #[getter]
    fn curved_column_forcing_order(&self) -> PyResult<usize> {
        self.config.curved_column_forcing_order().into_pyresult()
    }

    #[setter]
    fn set_curved_column_forcing_order(&mut self, order: usize) -> PyResult<()> {
        self.config
            .with_curved_column_forcing_order(order)
            .into_pyresult()?;
        Ok(())
    }

    #[getter]
    fn curved_column_diffuse_rotation(&self) -> PyResult<bool> {
        self.config.curved_column_diffuse_rotation().into_pyresult()
    }

    #[setter]
    fn set_curved_column_diffuse_rotation(&mut self, rotation: bool) -> PyResult<()> {
        self.config
            .with_curved_column_diffuse_rotation(rotation)
            .into_pyresult()?;
        Ok(())
    }

    #[getter]
    fn curved_column_altitude_grid_m(&self) -> PyResult<Option<Vec<f64>>> {
        let altitude_grid_m = self
            .config
            .curved_column_altitude_grid_m()
            .into_pyresult()?;
        Ok((!altitude_grid_m.is_empty()).then_some(altitude_grid_m))
    }

    #[setter]
    fn set_curved_column_altitude_grid_m(
        &mut self,
        altitude_grid_m: Option<Vec<f64>>,
    ) -> PyResult<()> {
        self.config
            .with_curved_column_altitude_grid_m(altitude_grid_m.as_deref().unwrap_or_default())
            .into_pyresult()?;
        Ok(())
    }

    #[getter]
    fn successive_orders_damping(&self) -> PyResult<f64> {
        self.config.successive_orders_damping().into_pyresult()
    }

    #[setter]
    fn set_successive_orders_damping(&mut self, damping: f64) -> PyResult<()> {
        self.config
            .with_successive_orders_damping(damping)
            .into_pyresult()?;
        Ok(())
    }

    #[getter]
    fn successive_orders_reduced_horizon_quadrature(&self) -> PyResult<bool> {
        self.config
            .successive_orders_reduced_horizon_quadrature()
            .into_pyresult()
    }

    #[setter]
    fn set_successive_orders_reduced_horizon_quadrature(&mut self, enabled: bool) -> PyResult<()> {
        self.config
            .with_successive_orders_reduced_horizon_quadrature(enabled)
            .into_pyresult()?;
        Ok(())
    }

    #[getter]
    fn successive_orders_legacy_interpolation(&self) -> PyResult<bool> {
        self.config
            .successive_orders_legacy_interpolation()
            .into_pyresult()
    }

    #[setter]
    fn set_successive_orders_legacy_interpolation(&mut self, enabled: bool) -> PyResult<()> {
        self.config
            .with_successive_orders_legacy_interpolation(enabled)
            .into_pyresult()?;
        Ok(())
    }

    #[getter]
    fn successive_orders_altitude_grid_m(&self) -> PyResult<Option<Vec<f64>>> {
        let altitude_grid_m = self
            .config
            .successive_orders_altitude_grid_m()
            .into_pyresult()?;
        Ok((!altitude_grid_m.is_empty()).then_some(altitude_grid_m))
    }

    #[setter]
    fn set_successive_orders_altitude_grid_m(
        &mut self,
        altitude_grid_m: Option<Vec<f64>>,
    ) -> PyResult<()> {
        self.config
            .with_successive_orders_altitude_grid_m(altitude_grid_m.as_deref().unwrap_or_default())
            .into_pyresult()?;
        Ok(())
    }

    #[getter]
    fn successive_orders_horizontal_angle_grid_radians(&self) -> PyResult<Option<Vec<f64>>> {
        let horizontal_angle_grid_radians = self
            .config
            .successive_orders_horizontal_angle_grid_radians()
            .into_pyresult()?;
        Ok((!horizontal_angle_grid_radians.is_empty()).then_some(horizontal_angle_grid_radians))
    }

    #[setter]
    fn set_successive_orders_horizontal_angle_grid_radians(
        &mut self,
        horizontal_angle_grid_radians: Option<Vec<f64>>,
    ) -> PyResult<()> {
        self.config
            .with_successive_orders_horizontal_angle_grid_radians(
                horizontal_angle_grid_radians.as_deref().unwrap_or_default(),
            )
            .into_pyresult()?;
        Ok(())
    }

    #[getter]
    fn init_successive_orders_with_discrete_ordinates(&self) -> PyResult<bool> {
        self.config
            .init_successive_orders_with_discrete_ordinates()
            .into_pyresult()
    }

    #[setter]
    fn set_init_successive_orders_with_discrete_ordinates(&mut self, init: bool) -> PyResult<()> {
        self.config
            .with_init_successive_orders_with_discrete_ordinates(init)
            .into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn get_num_streams(&self) -> PyResult<usize> {
        self.config.num_streams().into_pyresult()
    }

    #[setter]
    fn set_num_streams(&mut self, num_streams: usize) -> PyResult<()> {
        self.config.with_num_streams(num_streams).into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn get_num_forced_azimuth(&self) -> PyResult<usize> {
        self.config.num_forced_azimuth().into_pyresult()
    }

    #[setter]
    fn set_num_forced_azimuth(&mut self, num_forced_azimuth: usize) -> PyResult<()> {
        self.config
            .with_num_forced_azimuth(num_forced_azimuth)
            .into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn get_do_backprop(&self) -> PyResult<bool> {
        self.config.do_backprop().into_pyresult()
    }

    #[setter]
    fn set_do_backprop(&mut self, do_backprop: bool) -> PyResult<()> {
        self.config.with_do_backprop(do_backprop).into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn get_num_successive_orders_points(&self) -> PyResult<usize> {
        self.config.num_successive_orders_points().into_pyresult()
    }

    #[setter]
    fn set_num_successive_orders_points(&mut self, num_points: usize) -> PyResult<()> {
        self.config
            .with_num_successive_orders_points(num_points)
            .into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn get_num_singlescatter_moments(&self) -> PyResult<usize> {
        self.config.num_singlescatter_moments().into_pyresult()
    }

    #[setter]
    fn set_num_singlescatter_moments(&mut self, num_moments: usize) -> PyResult<()> {
        self.config
            .with_num_singlescatter_moments(num_moments)
            .into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn get_num_successive_orders_incoming(&self) -> PyResult<usize> {
        self.config.num_successive_orders_incoming().into_pyresult()
    }

    #[setter]
    fn set_num_successive_orders_incoming(&mut self, num_incoming: usize) -> PyResult<()> {
        self.config
            .with_num_successive_orders_incoming(num_incoming)
            .into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn get_num_successive_orders_outgoing(&self) -> PyResult<usize> {
        self.config.num_successive_orders_outgoing().into_pyresult()
    }

    #[setter]
    fn set_num_successive_orders_outgoing(&mut self, num_outgoing: usize) -> PyResult<()> {
        self.config
            .with_num_successive_orders_outgoing(num_outgoing)
            .into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn get_threading_lib(&self) -> PyResult<ThreadingLib> {
        let lib = self.config.threading_lib();
        match lib {
            config::ThreadingLib::Rayon => Ok(ThreadingLib::Rayon),
            config::ThreadingLib::OpenMP => Ok(ThreadingLib::OpenMP),
        }
    }

    #[setter]
    fn set_threading_lib(&mut self, lib: PyRef<'_, ThreadingLib>) -> PyResult<()> {
        let lib = match *lib {
            ThreadingLib::Rayon => config::ThreadingLib::Rayon,
            ThreadingLib::OpenMP => config::ThreadingLib::OpenMP,
        };
        self.config.with_threading_lib(lib).into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn get_log_level(&self) -> PyResult<LogLevel> {
        let level = self.config.log_level().into_pyresult()?;

        match level {
            config::LogLevel::Trace => Ok(LogLevel::Trace),
            config::LogLevel::Debug => Ok(LogLevel::Debug),
            config::LogLevel::Info => Ok(LogLevel::Info),
            config::LogLevel::Warn => Ok(LogLevel::Warn),
            config::LogLevel::Error => Ok(LogLevel::Error),
            config::LogLevel::Critical => Ok(LogLevel::Critical),
            config::LogLevel::Off => Ok(LogLevel::Off),
        }
    }

    #[setter]
    fn set_log_level(&mut self, level: PyRef<'_, LogLevel>) -> PyResult<()> {
        let level = match *level {
            LogLevel::Trace => config::LogLevel::Trace,
            LogLevel::Debug => config::LogLevel::Debug,
            LogLevel::Info => config::LogLevel::Info,
            LogLevel::Warn => config::LogLevel::Warn,
            LogLevel::Error => config::LogLevel::Error,
            LogLevel::Critical => config::LogLevel::Critical,
            LogLevel::Off => config::LogLevel::Off,
        };
        self.config.with_log_level(level).into_pyresult()?;

        Ok(())
    }

    #[getter]
    fn get_flux_types(&self) -> PyResult<Vec<FluxType>> {
        let flux_types = self.config.get_flux_types().into_pyresult()?;
        let flux_types = flux_types
            .iter()
            .map(|flux_type| match flux_type {
                config::FluxType::Upwelling => FluxType::Upwelling,
                config::FluxType::Downwelling => FluxType::Downwelling,
                config::FluxType::Actinic => FluxType::Actinic,
                config::FluxType::Divergence => FluxType::Divergence,
            })
            .collect::<Vec<_>>();

        Ok(flux_types)
    }

    #[setter]
    fn set_flux_types(&mut self, flux_types: Vec<FluxType>) -> PyResult<()> {
        let flux_types = flux_types
            .iter()
            .map(|flux_type| match flux_type {
                FluxType::Upwelling => config::FluxType::Upwelling,
                FluxType::Downwelling => config::FluxType::Downwelling,
                FluxType::Actinic => config::FluxType::Actinic,
                FluxType::Divergence => config::FluxType::Divergence,
            })
            .collect::<Vec<_>>();

        self.config
            .with_flux_types(flux_types.as_slice())
            .into_pyresult()?;

        Ok(())
    }
}
