use numpy::*;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyAny, PyDict};

use sasktran2_rs::constituent::traits::Constituent;
use sasktran2_rs::constituent::types::gaussian_height_extinction::GaussianHeightExtinction as GaussianHeightExtinctionCore;

use crate::constituent::atmo_storage::AtmosphereStorage;
use crate::constituent::number_density_scatterer::{extract_array_dict, parse_out_of_bounds_mode};
use crate::optical::optical_property::PyOpticalProperty;

#[pyclass]
pub struct PyGaussianHeightExtinction {
    inner: GaussianHeightExtinctionCore<PyOpticalProperty>,
    optical_property: Py<PyAny>,
}

impl PyGaussianHeightExtinction {
    fn with_python_optics<R>(
        &mut self,
        atmo: Bound<'_, PyAny>,
        f: impl FnOnce(
            &GaussianHeightExtinctionCore<PyOpticalProperty>,
            &mut AtmosphereStorage,
        ) -> anyhow::Result<R>,
    ) -> PyResult<R> {
        let mut rust_atmo = AtmosphereStorage::new(&atmo)?;
        let aux_names = self.inner.aux_inputs().keys().cloned().collect();
        let py_optical = PyOpticalProperty::new_with_aux_names(
            self.optical_property.clone_ref(atmo.py()),
            atmo.into(),
            aux_names,
        );

        self.inner.with_optical_property(py_optical);
        let result = f(&self.inner, &mut rust_atmo);
        self.inner.with_no_optical_property();
        result.map_err(|e| PyValueError::new_err(e.to_string()))
    }
}

#[pymethods]
impl PyGaussianHeightExtinction {
    #[new]
    #[pyo3(signature = (
        optical_property,
        altitudes_m,
        height_m,
        width_fwhm_m,
        vertical_optical_depth,
        out_of_bounds_mode = "zero",
        **kwargs
    ))]
    fn new<'py>(
        optical_property: Bound<'py, PyAny>,
        altitudes_m: PyReadonlyArray1<'py, f64>,
        height_m: f64,
        width_fwhm_m: f64,
        vertical_optical_depth: f64,
        out_of_bounds_mode: Option<&str>,
        kwargs: Option<&Bound<'py, PyDict>>,
    ) -> PyResult<Self> {
        let mut inner = GaussianHeightExtinctionCore::new(
            altitudes_m.as_array().to_owned(),
            height_m,
            width_fwhm_m,
            vertical_optical_depth,
        )
        .map_err(|e| PyValueError::new_err(e.to_string()))?
        .with_interp_mode(parse_out_of_bounds_mode(out_of_bounds_mode)?);
        inner.set_aux_inputs(extract_array_dict(kwargs)?);

        Ok(Self {
            inner,
            optical_property: optical_property.into(),
        })
    }

    #[getter]
    fn get_altitudes_m<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        self.inner.altitudes().to_pyarray(py)
    }

    /// Number density on the source altitude grid [m^-3], None until the
    /// reference cross section has been set
    #[getter]
    fn get_number_density<'py>(&self, py: Python<'py>) -> Option<Bound<'py, PyArray1<f64>>> {
        self.inner
            .number_density()
            .map(|number_density| number_density.to_pyarray(py))
    }

    #[setter]
    fn set_aux_inputs(&mut self, kwargs: Option<&Bound<'_, PyDict>>) -> PyResult<()> {
        self.inner.set_aux_inputs(extract_array_dict(kwargs)?);
        Ok(())
    }

    fn set_profile(
        &mut self,
        height_m: f64,
        width_fwhm_m: f64,
        vertical_optical_depth: f64,
    ) -> PyResult<()> {
        self.inner
            .set_profile(height_m, width_fwhm_m, vertical_optical_depth)
            .map_err(|e| PyValueError::new_err(e.to_string()))
    }

    #[pyo3(signature = (cross_section, d_cross_section = None))]
    fn set_reference_cross_section(
        &mut self,
        cross_section: PyReadonlyArray1<f64>,
        d_cross_section: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<()> {
        self.inner
            .set_reference_cross_section(
                cross_section.as_array().to_owned(),
                extract_array_dict(d_cross_section)?,
            )
            .map_err(|e| PyValueError::new_err(e.to_string()))
    }

    fn add_to_atmosphere(&mut self, atmo: Bound<'_, PyAny>) -> PyResult<()> {
        // Inside Atmosphere.internal_object register_derivative always follows
        // add_to_atmosphere on the same state, so the forward optical
        // quantities can be reused; without derivatives nothing would consume them.
        let calculate_derivatives = atmo
            .getattr("calculate_derivatives")
            .and_then(|value| value.extract::<bool>())
            .unwrap_or(false);
        self.inner.set_cache_forward_optics(calculate_derivatives);
        self.with_python_optics(atmo, |inner, storage| inner.add_to_atmosphere(storage))
    }

    fn register_derivative(&mut self, atmo: Bound<'_, PyAny>, name: &str) -> PyResult<()> {
        self.with_python_optics(atmo, |inner, storage| {
            inner.register_derivatives(storage, name)
        })
    }
}
