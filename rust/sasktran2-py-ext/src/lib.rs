pub mod prelude;

mod accel;
mod atmosphere;
mod brdf;
mod common;
mod config;
mod constituent;
mod continuum;
mod derivative_mapping;
mod engine;
mod geodetic;
mod geometry;
mod optical;
mod orbital;
mod output;
mod photchem;
mod pyrebasis;
mod viewing_geometry;

use pyo3::prelude::*;

#[pymodule]
fn _core_rust(m: &Bound<'_, PyModule>) -> PyResult<()> {
    // Constituents
    m.add_class::<constituent::emission::PyThermalEmission>()?;
    m.add_class::<constituent::rayleigh::PyRayleigh>()?;
    m.add_class::<constituent::vmr_alt_absorber::PyVMRAltitudeAbsorber>()?;
    m.add_class::<constituent::vmr_absorber_2d::PyVMRAbsorber2D>()?;
    m.add_class::<constituent::number_density_scatterer::PyNumberDensityScatterer>()?;
    m.add_class::<constituent::number_density_scatterer::PyNumberDensityScatterer2D>()?;
    m.add_class::<constituent::gaussian_height_extinction::PyGaussianHeightExtinction>()?;
    m.add_class::<constituent::manual::PyManual>()?;
    m.add_class::<constituent::volume_emission_rate::PyMonochromaticVolumeEmissionRate>()?;
    m.add_class::<constituent::line_list_volume_emission_rate::PyLineListVolumeEmissionRate>()?;
    m.add_class::<constituent::population_emission_rate::PyPopulationEmissionRate>()?;
    m.add_class::<constituent::o2_band_emission_rate::PyO2BandEmissionRate>()?;

    // Optical databases
    m.add_class::<optical::xsec_dbase::AbsorberDatabaseDim1>()?;
    m.add_class::<optical::xsec_dbase::AbsorberDatabaseDim2>()?;
    m.add_class::<optical::xsec_dbase::AbsorberDatabaseDim3>()?;
    m.add_class::<optical::scat_dbase::PyScatteringDatabaseDim1>()?;
    m.add_class::<optical::scat_dbase::PyScatteringDatabaseDim2>()?;
    m.add_class::<optical::scat_dbase::PyScatteringDatabaseDim3>()?;
    m.add_class::<optical::scat_dbase::PyScatteringDatabaseDim4>()?;

    // Optical properties
    m.add_class::<optical::line_absorber::PyLineAbsorber>()?;
    m.add_class::<optical::line_absorber::LineDatabaseType>()?;
    m.add_class::<optical::xsec_absorber::PyXsecAbsorber>()?;

    // Optical quantity wrappers
    m.add_class::<optical::optical_quantities::PyOpticalQuantities>()?;

    // Configuration opbject
    m.add_class::<config::MultipleScatterSource>()?;
    m.add_class::<config::SingleScatterSource>()?;
    m.add_class::<config::SingleScatterSource>()?;
    m.add_class::<config::OccultationSource>()?;
    m.add_class::<config::EmissionSource>()?;
    m.add_class::<config::StokesBasis>()?;
    m.add_class::<config::ThreadingModel>()?;
    m.add_class::<config::InputValidationMode>()?;
    m.add_class::<config::ThreadingLib>()?;
    m.add_class::<config::SpectralGridMode>()?;
    m.add_class::<config::LogLevel>()?;
    m.add_class::<config::PyConfig>()?;
    m.add_class::<config::FluxType>()?;

    // Geometry objects
    m.add_class::<geometry::PyGeometry1D>()?;
    m.add_class::<geometry::PyGeometry2D>()?;
    m.add_class::<orbital::PyOrbitalPlaneGeometry>()?;
    m.add_class::<geometry::GeometryType>()?;
    m.add_class::<geometry::InterpolationMethod>()?;

    // Viewing geometry objects
    m.add_class::<viewing_geometry::PyGroundViewingSolar>()?;
    m.add_class::<viewing_geometry::PyTangentAltitude>()?;
    m.add_class::<viewing_geometry::PyTangentAltitudeSolar>()?;
    m.add_class::<viewing_geometry::PySolarAnglesObserverLocation>()?;
    m.add_class::<viewing_geometry::PyFluxObserverSolar>()?;
    m.add_class::<viewing_geometry::PyViewingGeometry>()?;
    m.add_class::<orbital::PyOrbitalPlaneViewingGeometry>()?;
    m.add_class::<output::PyJvpOutput>()?;
    m.add_class::<output::PyVjpOutput>()?;

    // Engine
    m.add_class::<engine::PyEngine>()?;
    m.add_class::<orbital::PyOrbitalPlaneEngine>()?;
    m.add_function(wrap_pyfunction!(orbital::orbital_group_reference_data, m)?)?;
    m.add_function(wrap_pyfunction!(orbital::orbital_ciddor_index, m)?)?;

    // Atmosphere objects
    m.add_class::<atmosphere::PyAtmosphereStorage>()?;
    m.add_class::<atmosphere::PyAtmosphereStorageView>()?;
    m.add_class::<atmosphere::PyAtmosphere>()?;

    // BRDFs
    m.add_class::<brdf::PyLambertian>()?;
    m.add_class::<brdf::PyKokhanovsky>()?;
    m.add_class::<brdf::PyMODIS>()?;

    // Mie
    m.add_class::<optical::mie::PyMieIntegrator>()?;
    m.add_class::<optical::mie::PyMieOutput>()?;
    m.add_class::<optical::mie::PyMie>()?;
    m.add_function(wrap_pyfunction!(optical::mie::integrate_mie_ensemble, m)?)?;

    // Geodetic
    m.add_class::<geodetic::PyGeodetic>()?;

    // Wigner
    m.add_class::<accel::wigner::WignerD>()?;
    m.add_function(wrap_pyfunction!(accel::greek::compute_greek_coefficients, m)?)?;

    // Information functions
    m.add_function(wrap_pyfunction!(common::openmp_support_enabled, m)?)?;
    m.add_function(wrap_pyfunction!(common::lto_test, m)?)?;
    m.add_function(wrap_pyfunction!(continuum::mt_ckd_py, m)?)?;
    m.add_function(wrap_pyfunction!(continuum::mt_ckd_linearized_py, m)?)?;

    // rebasis
    m.add_class::<pyrebasis::basis::PyBasis>()?;
    m.add_class::<pyrebasis::grid::PyGrid>()?;

    // Photochemistry
    m.add_class::<photchem::yankovsky::PyYankovsky>()?;

    Ok(())
}
