use crate::atmosphere::*;
use crate::constituent::traits::*;
use crate::interpolation::linear::linear_interpolating_matrix;
use crate::optical::storage::OpticalQuantities;
use crate::optical::traits::*;
use crate::prelude::*;
use std::sync::Mutex;

use anyhow::{Result, anyhow};
use ndarray::{CowArray, Ix1, Ix3, ShapeBuilder};
use rayon::iter::{IndexedParallelIterator, IntoParallelIterator, ParallelIterator};
use rayon::slice::ParallelSliceMut;

/// A scalar parameter that the number density profile depends on, with the
/// profile's derivative with respect to it on the scatterer's density grid.
///
/// When a scatterer has density parameters they replace the default
/// per-altitude density derivative: each parameter produces one derivative
/// mapping named `wf_{constituent}_{name}` with output dimension
/// `{constituent}_{name}`.
pub struct DensityParameter {
    pub name: String,
    pub d_number_density: Array1<f64>,
}

pub struct NumberDensityScatterer<T>
where
    T: OpticalProperty,
{
    pub number_density: Array1<f64>,
    pub altitudes: Array1<f64>,
    pub optical_property: Option<T>,
    pub aux_inputs: HashMap<String, Array1<f64>>,
    pub vertical_deriv_factor: Array1<f64>,
    pub d_vertical_deriv_factor: HashMap<String, Array1<f64>>,
    pub wf_name: String,
    density_parameters: Option<Vec<DensityParameter>>,
    interp_mode: crate::interpolation::OutOfBoundsMode,
    native_grid: bool,
    cache_forward_optics: bool,
    forward_optics: Mutex<Option<OpticalQuantities>>,
}

enum ScattererAuxInputs<'a> {
    Native(&'a HashMap<String, Array1<f64>>),
    Interpolated(HashMap<String, Array1<f64>>),
}

impl AuxOpticalInputs for ScattererAuxInputs<'_> {
    fn get_parameter(&self, name: &str) -> Option<CowArray<'_, f64, Ix1>> {
        let inputs = match self {
            ScattererAuxInputs::Native(inputs) => inputs,
            ScattererAuxInputs::Interpolated(inputs) => inputs,
        };
        inputs
            .get(name)
            .map(|parameter| CowArray::from(parameter.view()))
    }
}

impl<T> NumberDensityScatterer<T>
where
    T: OpticalProperty,
{
    pub fn new(altitudes: Array1<f64>, number_density: Array1<f64>) -> Self {
        let vertical_deriv_factor = Array1::ones(number_density.len());

        NumberDensityScatterer {
            number_density,
            altitudes,
            optical_property: None,
            aux_inputs: HashMap::new(),
            vertical_deriv_factor,
            d_vertical_deriv_factor: HashMap::new(),
            wf_name: "number_density".to_string(),
            density_parameters: None,
            interp_mode: crate::interpolation::OutOfBoundsMode::Zero,
            native_grid: false,
            cache_forward_optics: false,
            forward_optics: Mutex::new(None),
        }
    }

    pub fn new_native(number_density: Array1<f64>) -> Self {
        let vertical_deriv_factor = Array1::ones(number_density.len());

        NumberDensityScatterer {
            number_density,
            altitudes: Array1::zeros(0),
            optical_property: None,
            aux_inputs: HashMap::new(),
            vertical_deriv_factor,
            d_vertical_deriv_factor: HashMap::new(),
            wf_name: "number_density".to_string(),
            density_parameters: None,
            interp_mode: crate::interpolation::OutOfBoundsMode::Zero,
            native_grid: true,
            cache_forward_optics: false,
            forward_optics: Mutex::new(None),
        }
    }

    pub fn with_optical_property(&mut self, optical_property: T) -> &mut Self {
        self.optical_property = Some(optical_property);
        self
    }

    pub fn with_no_optical_property(&mut self) -> &mut Self {
        self.optical_property = None;
        self
    }

    pub fn with_interp_mode(mut self, interp_mode: crate::interpolation::OutOfBoundsMode) -> Self {
        self.interp_mode = interp_mode;
        self
    }

    pub fn set_aux_inputs(&mut self, aux_inputs: HashMap<String, Array1<f64>>) {
        self.aux_inputs = aux_inputs;
        // Cached optics were computed from the previous inputs
        self.take_forward_optics();
    }

    pub fn set_vertical_deriv_factor(&mut self, vertical_deriv_factor: Array1<f64>) {
        self.vertical_deriv_factor = vertical_deriv_factor;
    }

    pub fn set_d_vertical_deriv_factor(
        &mut self,
        d_vertical_deriv_factor: HashMap<String, Array1<f64>>,
    ) {
        self.d_vertical_deriv_factor = d_vertical_deriv_factor;
    }

    pub fn set_wf_name(&mut self, wf_name: String) {
        self.wf_name = wf_name;
    }

    /// Replaces the per-altitude density derivative with derivatives with
    /// respect to scalar profile parameters. `None` restores the default.
    pub fn set_density_parameters(&mut self, density_parameters: Option<Vec<DensityParameter>>) {
        self.density_parameters = density_parameters;
    }

    pub fn density_parameters(&self) -> Option<&[DensityParameter]> {
        self.density_parameters.as_deref()
    }

    /// When enabled, `add_to_atmosphere` keeps its optical quantities and the
    /// next `register_derivatives` reuses them instead of evaluating the
    /// optical property again. Only enable this when every
    /// `register_derivatives` call follows an `add_to_atmosphere` on the same
    /// atmosphere state, as in `Atmosphere.internal_object`. Changing the aux
    /// inputs drops the cached optics; the optical property may be swapped
    /// between the two calls only for an equivalent one (the Python bindings
    /// attach a fresh wrapper of the same object for each call).
    pub fn set_cache_forward_optics(&mut self, enabled: bool) {
        self.cache_forward_optics = enabled;
        if !enabled {
            self.take_forward_optics();
        }
    }

    fn take_forward_optics(&self) -> Option<OpticalQuantities> {
        self.forward_optics
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
            .take()
    }

    fn store_forward_optics(&self, optical_quants: OpticalQuantities) {
        *self
            .forward_optics
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner()) = Some(optical_quants);
    }

    /// Suffix of the mapping that holds the per-unit-density optical terms
    fn base_density_name(&self) -> &str {
        match self.density_parameters.as_deref() {
            Some([first, ..]) => &first.name,
            _ => &self.wf_name,
        }
    }

    fn interpolation_matrix<S>(&self, target_altitudes: &ArrayBase<S, Ix1>) -> Option<Array2<f64>>
    where
        S: Data<Elem = f64>,
    {
        if self.native_grid {
            None
        } else {
            Some(linear_interpolating_matrix(
                &self.altitudes,
                target_altitudes,
                self.interp_mode,
            ))
        }
    }

    fn validate_spatial_values(
        &self,
        values: &Array1<f64>,
        num_locations: usize,
        name: &str,
    ) -> Result<()> {
        let expected_len = if self.native_grid {
            num_locations
        } else {
            self.altitudes.len()
        };
        anyhow::ensure!(
            values.len() == expected_len,
            "{name} spatial dimension ({}) does not match expected size ({expected_len})",
            values.len()
        );
        Ok(())
    }

    fn spatial_values<'a>(
        &self,
        values: &'a Array1<f64>,
        interp_matrix: Option<&Array2<f64>>,
        num_locations: usize,
        name: &str,
    ) -> Result<CowArray<'a, f64, Ix1>> {
        self.validate_spatial_values(values, num_locations, name)?;
        if let Some(interp_matrix) = interp_matrix {
            Ok(CowArray::from(interp_matrix.dot(values)))
        } else {
            Ok(CowArray::from(values.view()))
        }
    }

    fn spatial_aux_inputs(
        &self,
        interp_matrix: Option<&Array2<f64>>,
        num_locations: usize,
    ) -> Result<ScattererAuxInputs<'_>> {
        if let Some(interp_matrix) = interp_matrix {
            Ok(ScattererAuxInputs::Interpolated(
                self.aux_inputs
                    .iter()
                    .map(|(key, values)| {
                        self.validate_spatial_values(values, num_locations, key)?;
                        Ok((key.clone(), interp_matrix.dot(values)))
                    })
                    .collect::<Result<_>>()?,
            ))
        } else {
            for (key, values) in &self.aux_inputs {
                self.validate_spatial_values(values, num_locations, key)?;
            }
            Ok(ScattererAuxInputs::Native(&self.aux_inputs))
        }
    }
}

// Phase-function moments are visited once per (location, wavelength) column,
// and each column is short (one entry per moment), so per-column ndarray view
// construction costs more than the arithmetic. Every phase-function array here
// has a contiguous moment axis: optical properties store
// [location, wavelength, moment] and the atmosphere [moment, location,
// wavelength] in column-major order. The helpers below address columns as
// plain slices of that memory, copying only an array in an unexpected layout.

/// Most wavelengths per parallel work item when visiting phase-function columns
const PHASE_WAVELENGTH_TILE: usize = 16;
/// Locations per block within a work item; with the wavelength tile this
/// keeps both the location-major and moment-major arrays cache local
const PHASE_LOCATION_TILE: usize = 16;

/// Read access to contiguous moment columns by (location, wavelength)
struct MomentColumns<'a> {
    data: &'a [f64],
    location_stride: usize,
    wavelength_stride: usize,
    num_moments: usize,
    num_locations: usize,
    num_wavelengths: usize,
}

impl<'a> MomentColumns<'a> {
    /// From a [location, wavelength, moment] array in standard layout
    fn location_major(array: &'a CowArray<'_, f64, Ix3>) -> Self {
        let (num_locations, num_wavelengths, num_moments) = array.dim();
        MomentColumns {
            data: array
                .as_slice()
                .expect("location-major moments must be in standard layout"),
            location_stride: num_wavelengths * num_moments,
            wavelength_stride: num_moments,
            num_moments,
            num_locations,
            num_wavelengths,
        }
    }

    /// From a [moment, location, wavelength] array in column-major layout
    fn moment_major(array: &'a CowArray<'_, f64, Ix3>) -> Self {
        let (num_moments, num_locations, num_wavelengths) = array.dim();
        MomentColumns {
            data: array
                .as_slice_memory_order()
                .expect("moment-major moments must be column-major"),
            location_stride: num_moments,
            wavelength_stride: num_moments * num_locations,
            num_moments,
            num_locations,
            num_wavelengths,
        }
    }

    /// Errors unless the columns cover a [moment, location, wavelength]
    /// target of dimension `target_dim`; iterating mismatched columns would
    /// otherwise silently truncate
    fn ensure_matches(&self, name: &str, target_dim: (usize, usize, usize)) -> Result<()> {
        let dim = (self.num_moments, self.num_locations, self.num_wavelengths);
        anyhow::ensure!(
            dim == target_dim,
            "{name} phase moments have shape (moment, location, wavelength) {dim:?}, expected \
             {target_dim:?}"
        );
        Ok(())
    }

    #[inline]
    fn column(&self, location: usize, wavelength: usize) -> &'a [f64] {
        let start = location * self.location_stride + wavelength * self.wavelength_stride;
        &self.data[start..start + self.num_moments]
    }
}

/// Wavelengths per parallel work item, reduced from [`PHASE_WAVELENGTH_TILE`]
/// when there are too few wavelengths to give every thread a full tile
fn phase_wavelength_tile(num_wavelengths: usize, num_threads: usize) -> usize {
    (num_wavelengths / num_threads.max(1)).clamp(1, PHASE_WAVELENGTH_TILE)
}

fn is_column_major(array: &ArrayView3<'_, f64>) -> bool {
    array.view().reversed_axes().is_standard_layout()
}

/// A [moment, location, wavelength] array in column-major layout, borrowed
/// when it already is
fn moment_major<'a>(array: ArrayView3<'a, f64>) -> CowArray<'a, f64, Ix3> {
    if is_column_major(&array) {
        CowArray::from(array)
    } else {
        let mut owned = Array3::zeros(array.raw_dim().f());
        owned.assign(&array);
        CowArray::from(owned)
    }
}

/// Calls `f(location, wavelength, column)` for every moment column of `target`
/// ([moment, location, wavelength]), in parallel over wavelength tiles. When
/// `cell_values` ([location, wavelength]) is given the value `f` returns is
/// stored there.
fn for_each_phase_column<F>(
    target: &mut ArrayViewMut3<'_, f64>,
    cell_values: Option<&mut ArrayViewMut2<'_, f64>>,
    f: F,
) where
    F: Fn(usize, usize, &mut [f64]) -> f64 + Sync,
{
    if !is_column_major(&target.view()) {
        let mut owned = Array3::zeros(target.raw_dim().f());
        owned.assign(target);
        for_each_phase_column(&mut owned.view_mut(), cell_values, f);
        target.assign(&owned);
        return;
    }

    let (num_moments, num_locations, num_wavelengths) = target.dim();
    if let Some(values) = cell_values.as_ref() {
        assert_eq!(values.dim(), (num_locations, num_wavelengths));
    }
    if num_moments == 0 || num_locations == 0 || num_wavelengths == 0 {
        return;
    }
    let wavelength_stride = num_moments * num_locations;
    let wavelength_tile = phase_wavelength_tile(num_wavelengths, rayon::current_num_threads());
    let data = target
        .as_slice_memory_order_mut()
        .expect("column-major array is contiguous");

    let visit = |tile: usize, data: &mut [f64], mut values: Option<ArrayViewMut2<'_, f64>>| {
        let wavelength_start = tile * wavelength_tile;
        let tile_wavelengths = data.len() / wavelength_stride;
        for location_start in (0..num_locations).step_by(PHASE_LOCATION_TILE) {
            let location_end = (location_start + PHASE_LOCATION_TILE).min(num_locations);
            for local_wavelength in 0..tile_wavelengths {
                let slab = &mut data[local_wavelength * wavelength_stride
                    ..(local_wavelength + 1) * wavelength_stride];
                for location in location_start..location_end {
                    let column = &mut slab[location * num_moments..(location + 1) * num_moments];
                    let value = f(location, wavelength_start + local_wavelength, column);
                    if let Some(values) = values.as_mut() {
                        values[[location, local_wavelength]] = value;
                    }
                }
            }
        }
    };

    let tiles = data.par_chunks_mut(wavelength_tile * wavelength_stride);
    match cell_values {
        Some(values) => tiles
            .zip(
                values
                    .axis_chunks_iter_mut(Axis(1), wavelength_tile)
                    .into_par_iter(),
            )
            .enumerate()
            .for_each(|(tile, (data, values))| visit(tile, data, Some(values))),
        None => tiles
            .enumerate()
            .for_each(|(tile, data)| visit(tile, data, None)),
    }
}

/// Copies the optical terms of a scatterer derivative mapping
fn copy_scatterer_mapping(
    target: &mut DerivMappingView<'_>,
    source: &DerivMappingView<'_>,
) -> Result<()> {
    target.d_extinction.assign(&source.d_extinction);
    target.d_ssa.assign(&source.d_ssa);
    target
        .d_legendre
        .as_mut()
        .ok_or_else(|| anyhow!("Target mapping missing d_legendre"))?
        .assign(
            source
                .d_legendre
                .as_ref()
                .ok_or_else(|| anyhow!("Source mapping missing d_legendre"))?,
        );
    target
        .scat_factor
        .as_mut()
        .ok_or_else(|| anyhow!("Target mapping missing scat_factor"))?
        .assign(
            source
                .scat_factor
                .as_ref()
                .ok_or_else(|| anyhow!("Source mapping missing scat_factor"))?,
        );
    Ok(())
}

fn scale_native_scatterer_derivative(
    mapping: &mut DerivMappingView<'_>,
    scale: &Array1<f64>,
) -> Result<()> {
    anyhow::ensure!(
        mapping.d_extinction.nrows() == scale.len(),
        "Native derivative scale length ({}) does not match atmosphere ({})",
        scale.len(),
        mapping.d_extinction.nrows()
    );
    let scat_factor = mapping
        .scat_factor
        .as_mut()
        .ok_or_else(|| anyhow!("Scatterer derivative mapping missing scat_factor"))?;

    Zip::from(mapping.d_extinction.rows_mut())
        .and(mapping.d_ssa.rows_mut())
        .and(scat_factor.rows_mut())
        .and(scale)
        .for_each(|mut d_extinction, mut d_ssa, mut scat_factor, scale| {
            d_extinction *= *scale;
            d_ssa *= *scale;
            scat_factor *= *scale;
        });

    Ok(())
}

impl<T> Constituent for NumberDensityScatterer<T>
where
    T: OpticalProperty,
{
    fn add_to_atmosphere(&self, storage: &mut impl AtmosphereStorageAccess) -> Result<()> {
        let (inputs, outputs) = storage.split_inputs_outputs();

        let num_locations = inputs.altitude_m().len();
        let interp_matrix = self.interpolation_matrix(&inputs.altitude_m());
        let interp_numden = self.spatial_values(
            &self.number_density,
            interp_matrix.as_ref(),
            num_locations,
            "Number density",
        )?;
        let aux_inputs = self.spatial_aux_inputs(interp_matrix.as_ref(), num_locations)?;

        let optical_prop = self
            .optical_property
            .as_ref()
            .ok_or_else(|| anyhow!("Optical property not set"))?;

        let optical_quants = optical_prop.optical_quantities(inputs, &aux_inputs)?;
        let legendre = optical_quants.legendre.as_ref().ok_or_else(|| {
            anyhow!("Scattering optical property did not provide legendre coefficients")
        })?;

        let mut outputs = outputs.mut_view();
        let optical_legendre = legendre.as_standard_layout();
        let optical_columns = MomentColumns::location_major(&optical_legendre);
        optical_columns.ensure_matches("Optical property", outputs.legendre.dim())?;

        let thread_pool = crate::threading::thread_pool()?;

        thread_pool.install(|| {
            Zip::from(outputs.total_extinction.axis_iter_mut(Axis(1)))
                .and(outputs.ssa.axis_iter_mut(Axis(1)))
                .and(optical_quants.cross_section.axis_iter(Axis(1)))
                .and(optical_quants.ssa.axis_iter(Axis(1)))
                .par_for_each(
                    |mut output_extinction_col,
                     mut output_ssa_col,
                     species_ext_col,
                     species_scat_col| {
                        Zip::from(&mut output_extinction_col)
                            .and(&mut output_ssa_col)
                            .and(&species_ext_col)
                            .and(&species_scat_col)
                            .and(&interp_numden)
                            .for_each(
                                |output_extinction, output_ssa, species_ext, species_scat, nd| {
                                    *output_extinction += species_ext * nd;
                                    *output_ssa += species_scat * nd;
                                },
                            );
                    },
                );

            for_each_phase_column(
                &mut outputs.legendre,
                None,
                |location, wavelength, column| {
                    let weight =
                        optical_quants.ssa[[location, wavelength]] * interp_numden[location];
                    for (output_legendre, optical_legendre) in column
                        .iter_mut()
                        .zip(optical_columns.column(location, wavelength))
                    {
                        *output_legendre += weight * optical_legendre;
                    }
                    0.0
                },
            );
        });

        if self.cache_forward_optics {
            self.store_forward_optics(optical_quants);
        }

        Ok(())
    }

    fn register_derivatives(
        &self,
        storage: &mut impl AtmosphereStorageAccess,
        constituent_name: &str,
    ) -> Result<()> {
        let (inputs, outputs, deriv_generator) = storage.split_inputs_outputs_deriv();
        let outputs = outputs.view();

        let num_locations = inputs.altitude_m().len();
        let interp_matrix = self.interpolation_matrix(&inputs.altitude_m());
        let interp_numden = self.spatial_values(
            &self.number_density,
            interp_matrix.as_ref(),
            num_locations,
            "Number density",
        )?;
        let aux_inputs = self.spatial_aux_inputs(interp_matrix.as_ref(), num_locations)?;

        let optical_prop = self
            .optical_property
            .as_ref()
            .ok_or_else(|| anyhow!("Optical property not set"))?;

        let num_wavelengths = outputs.total_extinction.ncols();
        let cached_quants = self
            .take_forward_optics()
            .filter(|quants| quants.cross_section.dim() == (num_locations, num_wavelengths));
        let (optical_quants, optical_derivs) = match cached_quants {
            Some(quants) => (
                quants,
                optical_prop.optical_derivatives(inputs, &aux_inputs)?,
            ),
            // Values and derivatives in one pass, so properties that share
            // intermediates compute them once.
            None => optical_prop.optical_quantities_and_derivatives(inputs, &aux_inputs)?,
        };
        let optical_legendre = optical_quants.legendre.as_ref().ok_or_else(|| {
            anyhow!("Scattering optical property did not provide legendre coefficients")
        })?;
        let optical_legendre = optical_legendre.as_standard_layout();
        let optical_columns = MomentColumns::location_major(&optical_legendre);
        let output_legendre = moment_major(outputs.legendre.view());
        let output_columns = MomentColumns::moment_major(&output_legendre);
        let moment_dim = output_legendre.dim();
        optical_columns.ensure_matches("Optical property", moment_dim)?;

        if let Some(parameters) = self.density_parameters.as_ref() {
            anyhow::ensure!(
                !parameters.is_empty(),
                "Density parameters were set but the list is empty"
            );
            for parameter in parameters {
                self.validate_spatial_values(
                    &parameter.d_number_density,
                    num_locations,
                    &parameter.name,
                )?;
            }
        }

        // At zero total scattering, normalized SSA/phase derivatives cannot
        // represent the directional addition of a scattering species. Silently
        // substituting zero for the singular factors loses the source derivative.
        // Reject only active parameters that can add scattering: zero-opacity
        // wavelengths and locations outside the profile's support remain valid.
        let active_source: Vec<bool> = match self.density_parameters.as_ref() {
            // Lengths were validated against the density grid above
            Some(parameters) => (0..parameters[0].d_number_density.len())
                .map(|idx| {
                    parameters
                        .iter()
                        .any(|parameter| parameter.d_number_density[idx] != 0.0)
                })
                .collect(),
            None => self
                .vertical_deriv_factor
                .iter()
                .map(|&factor| factor != 0.0)
                .collect(),
        };
        let active_density_parameter: Vec<bool> = match interp_matrix.as_ref() {
            Some(matrix) => matrix
                .rows()
                .into_iter()
                .map(|row| {
                    row.iter()
                        .zip(active_source.iter())
                        .any(|(&weight, &active)| weight != 0.0 && active)
                })
                .collect(),
            None => active_source,
        };
        for ((location, wavelength), &species_scattering) in optical_quants.ssa.indexed_iter() {
            if active_density_parameter[location]
                && species_scattering > 0.0
                && outputs.ssa[[location, wavelength]]
                    * outputs.total_extinction[[location, wavelength]]
                    == 0.0
            {
                let names = match self.density_parameters.as_deref() {
                    Some(parameters) => parameters
                        .iter()
                        .map(|parameter| format!("wf_{constituent_name}_{}", parameter.name))
                        .collect::<Vec<_>>()
                        .join(", "),
                    None => format!("wf_{constituent_name}_{}", self.wf_name),
                };
                anyhow::bail!(
                    "Cannot compute {names}: total scattering is zero at native location \
                     {location}, wavelength index {wavelength}, but the density can add \
                     scattering there. Include nonzero physical background scattering, use a \
                     positive starting density, or set calculate_derivatives=False for a \
                     forward-only calculation."
                );
            }
        }
        let thread_pool = crate::threading::thread_pool()?;

        let mut species_ssa = optical_quants.ssa.clone();
        Zip::from(&mut species_ssa)
            .and(&optical_quants.cross_section)
            .for_each(|ssa, ext| {
                *ssa /= *ext;
                if !ssa.is_finite() {
                    *ssa = 1.0;
                }
            });

        let wf_name = format!("wf_{constituent_name}_{}", self.base_density_name());
        let mut deriv_mapping = deriv_generator
            .get_derivative_mapping(&wf_name)
            .with_scatterer();
        {
            let mut mapping = deriv_mapping.mut_view();
            let d_legendre = mapping
                .d_legendre
                .as_mut()
                .ok_or_else(|| anyhow!("Scatterer derivative mapping missing d_legendre"))?;
            let scat_factor = mapping
                .scat_factor
                .as_mut()
                .ok_or_else(|| anyhow!("Scatterer derivative mapping missing scat_factor"))?;
            anyhow::ensure!(
                d_legendre.dim() == moment_dim,
                "Derivative mapping phase moments do not match the atmosphere"
            );

            thread_pool.install(|| {
                Zip::from(mapping.d_extinction.axis_iter_mut(Axis(1)))
                    .and(scat_factor.axis_iter_mut(Axis(1)))
                    .and(optical_quants.cross_section.axis_iter(Axis(1)))
                    .and(species_ssa.axis_iter(Axis(1)))
                    .and(outputs.ssa.axis_iter(Axis(1)))
                    .and(outputs.total_extinction.axis_iter(Axis(1)))
                    .par_for_each(
                        |mut d_extinction_col,
                         mut scat_factor_col,
                         species_ext_col,
                         species_ssa_col,
                         total_ssa_col,
                         total_ext_col| {
                            Zip::from(&mut d_extinction_col)
                                .and(&mut scat_factor_col)
                                .and(&species_ext_col)
                                .and(&species_ssa_col)
                                .and(&total_ssa_col)
                                .and(&total_ext_col)
                                .for_each(
                                    |d_extinction,
                                     scat_factor,
                                     species_ext,
                                     species_ssa_val,
                                     total_ssa,
                                     total_ext| {
                                        *d_extinction += *species_ext;
                                        let total_scattering = total_ssa * total_ext;
                                        if total_scattering > 0.0 {
                                            *scat_factor +=
                                                species_ssa_val * species_ext / total_scattering;
                                        }
                                    },
                                );
                        },
                    );

                Zip::from(mapping.d_ssa.axis_iter_mut(Axis(1)))
                    .and(optical_quants.cross_section.axis_iter(Axis(1)))
                    .and(species_ssa.axis_iter(Axis(1)))
                    .and(outputs.ssa.axis_iter(Axis(1)))
                    .and(outputs.total_extinction.axis_iter(Axis(1)))
                    .par_for_each(
                        |mut d_ssa_col,
                         species_ext_col,
                         species_ssa_col,
                         total_ssa_col,
                         total_ext_col| {
                            Zip::from(&mut d_ssa_col)
                                .and(&species_ext_col)
                                .and(&species_ssa_col)
                                .and(&total_ssa_col)
                                .and(&total_ext_col)
                                .for_each(
                                    |d_ssa, species_ext, species_ssa_val, total_ssa, total_ext| {
                                        if *total_ext > 0.0 {
                                            *d_ssa += species_ext * (species_ssa_val - total_ssa)
                                                / total_ext;
                                        }
                                    },
                                );
                        },
                    );

                for_each_phase_column(d_legendre, None, |location, wavelength, column| {
                    for ((d_legendre, optical_legendre), output_legendre) in column
                        .iter_mut()
                        .zip(optical_columns.column(location, wavelength))
                        .zip(output_columns.column(location, wavelength))
                    {
                        *d_legendre += optical_legendre - output_legendre;
                    }
                    0.0
                });
            });
        }

        // For extinction-normalized profiles, n_source = extinction_source * v_source.
        // An optical input changes both sigma(aux_native) and v(aux_source).
        // These two chain-rule terms have different spatial interpolation weights,
        // so accumulate a separate density-conversion mapping into the same output.
        let conversion_on_native_grid = self.native_grid || self.altitudes == inputs.altitude_m();
        for (key, d_vertical) in &self.d_vertical_deriv_factor {
            if conversion_on_native_grid {
                // The terms share spatial weights and can use one phase
                // derivative group when source and native grids coincide.
                continue;
            }
            let assign_name = format!("wf_{constituent_name}_{key}");
            let mapping_name = format!("{assign_name}_density_conversion");
            let mut conversion = deriv_generator
                .get_derivative_mapping(&mapping_name)
                .with_scatterer();
            copy_scatterer_mapping(&mut conversion.mut_view(), &deriv_mapping.mut_view())?;
            let d_number_density = &self.number_density * d_vertical / &self.vertical_deriv_factor;
            if let Some(interp_matrix) = interp_matrix.as_ref() {
                let mut interpolator = interp_matrix.clone();
                Zip::from(interpolator.columns_mut())
                    .and(&d_number_density)
                    .for_each(|mut column, factor| column *= *factor);
                conversion.set_interpolator(&interpolator);
                conversion.set_interp_dim(&format!("{constituent_name}_altitude"));
            } else {
                scale_native_scatterer_derivative(&mut conversion.mut_view(), &d_number_density)?;
                conversion.set_interp_dim("location");
            }
            conversion.set_assign_name(&assign_name);
        }

        if let Some(parameters) = self.density_parameters.as_ref() {
            // Every parameter changes only the density, so all mappings share
            // the per-unit-density optical terms of the base mapping and
            // differ only in their (location x 1) interpolator.
            for (idx, parameter) in parameters.iter().enumerate() {
                let interpolator = match interp_matrix.as_ref() {
                    Some(interp_matrix) => interp_matrix.dot(&parameter.d_number_density),
                    None => parameter.d_number_density.clone(),
                }
                .insert_axis(Axis(1));
                let interp_dim = format!("{constituent_name}_{}", parameter.name);

                if idx == 0 {
                    deriv_mapping.set_interpolator(&interpolator);
                    deriv_mapping.set_interp_dim(&interp_dim);
                    continue;
                }
                let mapping_name = format!("wf_{constituent_name}_{}", parameter.name);
                let mut parameter_mapping = deriv_generator
                    .get_derivative_mapping(&mapping_name)
                    .with_scatterer();
                copy_scatterer_mapping(
                    &mut parameter_mapping.mut_view(),
                    &deriv_mapping.mut_view(),
                )?;
                parameter_mapping.set_interpolator(&interpolator);
                parameter_mapping.set_interp_dim(&interp_dim);
            }
        } else if let Some(interp_matrix) = interp_matrix.as_ref() {
            let mut density_interpolator = interp_matrix.clone();
            Zip::from(density_interpolator.columns_mut())
                .and(&self.vertical_deriv_factor)
                .for_each(|mut col, factor| {
                    col *= *factor;
                });
            deriv_mapping.set_interpolator(&density_interpolator);
            deriv_mapping.set_interp_dim(&format!("{constituent_name}_altitude"));
        } else {
            let mut mapping = deriv_mapping.mut_view();
            scale_native_scatterer_derivative(&mut mapping, &self.vertical_deriv_factor)?;
            deriv_mapping.set_interp_dim("location");
        }

        for (key, val) in optical_derivs.iter() {
            let native_state_parameter = !self.aux_inputs.contains_key(key)
                && !self.d_vertical_deriv_factor.contains_key(key)
                && matches!(
                    key.as_str(),
                    "temperature_k" | "pressure_pa" | "specific_humidity"
                );
            if native_state_parameter {
                let enabled = match key.as_str() {
                    "temperature_k" => inputs.calculate_temperature_derivative(),
                    "pressure_pa" => inputs.calculate_pressure_derivative(),
                    "specific_humidity" => inputs.calculate_specific_humidity_derivative(),
                    _ => unreachable!(),
                };
                if !enabled {
                    continue;
                }
            }
            let mapping_name = format!("wf_{constituent_name}_{key}");
            let mut deriv_mapping = deriv_generator
                .get_derivative_mapping(&mapping_name)
                .with_scatterer();
            {
                let mut mapping = deriv_mapping.mut_view();
                let d_legendre = mapping
                    .d_legendre
                    .as_mut()
                    .ok_or_else(|| anyhow!("Scatterer derivative mapping missing d_legendre"))?;
                let scat_factor = mapping
                    .scat_factor
                    .as_mut()
                    .ok_or_else(|| anyhow!("Scatterer derivative mapping missing scat_factor"))?;
                let val_legendre = val.legendre.as_ref().ok_or_else(|| {
                    anyhow!("Scattering derivative did not provide legendre coefficients")
                })?;

                thread_pool.install(|| {
                    Zip::from(mapping.d_extinction.axis_iter_mut(Axis(1)))
                        .and(val.cross_section.axis_iter(Axis(1)))
                        .par_for_each(|mut d_extinction_col, val_cross_section_col| {
                            d_extinction_col += &val_cross_section_col;
                        });

                    Zip::from(mapping.d_ssa.axis_iter_mut(Axis(1)))
                        .and(val.ssa.axis_iter(Axis(1)))
                        .and(val.cross_section.axis_iter(Axis(1)))
                        .and(species_ssa.axis_iter(Axis(1)))
                        .and(optical_quants.cross_section.axis_iter(Axis(1)))
                        .par_for_each(
                            |mut d_ssa_col,
                             val_ssa_col,
                             val_cross_section_col,
                             species_ssa_col,
                             species_ext_col| {
                                Zip::from(&mut d_ssa_col)
                                    .and(&val_ssa_col)
                                    .and(&val_cross_section_col)
                                    .and(&species_ssa_col)
                                    .and(&species_ext_col)
                                    .for_each(
                                        |d_ssa, d_scat, d_ext, species_ssa_val, species_ext| {
                                            // A line scatterer can have exactly zero opacity
                                            // outside its spectral support. Its albedo has
                                            // no derivative there; avoid forming 0 / 0.
                                            if *species_ext > 0.0 {
                                                *d_ssa += (d_scat - d_ext * species_ssa_val)
                                                    / species_ext;
                                            }
                                        },
                                    );
                            },
                        );
                });

                if conversion_on_native_grid
                    && let Some(d_vertical) = self.d_vertical_deriv_factor.get(key)
                {
                    for (location, mut row) in
                        mapping.d_extinction.rows_mut().into_iter().enumerate()
                    {
                        row.scaled_add(
                            d_vertical[location] / self.vertical_deriv_factor[location],
                            &optical_quants.cross_section.row(location),
                        );
                    }
                }

                let val_legendre = val_legendre.as_standard_layout();
                let val_columns = MomentColumns::location_major(&val_legendre);
                val_columns.ensure_matches(&format!("{key} derivative"), moment_dim)?;
                anyhow::ensure!(
                    d_legendre.dim() == moment_dim,
                    "Derivative mapping phase moments do not match the atmosphere"
                );

                let d_extinction = &mapping.d_extinction;
                let d_ssa = &mapping.d_ssa;
                thread_pool.install(|| {
                    // One pass per phase-function column: add the property's
                    // own derivative, weight the phase change by the relative
                    // change in scattering, then normalize. Reads d_ssa
                    // before it is converted to total-albedo space below.
                    for_each_phase_column(
                        d_legendre,
                        Some(scat_factor),
                        |location, wavelength, column| {
                            let species_ssa_val = species_ssa[[location, wavelength]];
                            let species_ext = optical_quants.cross_section[[location, wavelength]];
                            let factor = if species_ext > 0.0 && species_ssa_val > 0.0 {
                                d_ssa[[location, wavelength]] / species_ssa_val
                                    + d_extinction[[location, wavelength]] / species_ext
                            } else {
                                // A species with no scattering contributes no phase
                                // weighting, including at a hard line-wing cutoff.
                                0.0
                            };

                            let mut norm_factor = f64::NEG_INFINITY;
                            for (((d_legendre, val_legendre), optical_legendre), output_legendre) in
                                column
                                    .iter_mut()
                                    .zip(val_columns.column(location, wavelength))
                                    .zip(optical_columns.column(location, wavelength))
                                    .zip(output_columns.column(location, wavelength))
                            {
                                *d_legendre += val_legendre;
                                *d_legendre += (optical_legendre - output_legendre) * factor;
                                norm_factor = norm_factor.max(*d_legendre);
                            }
                            if norm_factor == 0.0 {
                                norm_factor = 1.0;
                            }
                            for d_legendre in column.iter_mut() {
                                *d_legendre /= norm_factor;
                            }

                            let total_scattering = outputs.ssa[[location, wavelength]]
                                * outputs.total_extinction[[location, wavelength]];
                            if total_scattering > 0.0 {
                                species_ssa_val * species_ext / total_scattering * norm_factor
                            } else {
                                0.0
                            }
                        },
                    );
                });

                thread_pool.install(|| {
                    Zip::from(mapping.d_ssa.axis_iter_mut(Axis(1)))
                        .and(mapping.d_extinction.axis_iter(Axis(1)))
                        .and(species_ssa.axis_iter(Axis(1)))
                        .and(optical_quants.cross_section.axis_iter(Axis(1)))
                        .and(outputs.ssa.axis_iter(Axis(1)))
                        .and(outputs.total_extinction.axis_iter(Axis(1)))
                        .par_for_each(
                            |mut d_ssa_col,
                             d_ext_col,
                             species_ssa_col,
                             species_ext_col,
                             total_ssa_col,
                             total_ext_col| {
                                Zip::from(&mut d_ssa_col)
                                    .and(&d_ext_col)
                                    .and(&species_ssa_col)
                                    .and(&species_ext_col)
                                    .and(&total_ssa_col)
                                    .and(&total_ext_col)
                                    .for_each(
                                        |d_ssa,
                                         d_ext,
                                         species_ssa_val,
                                         species_ext,
                                         total_ssa,
                                         total_ext| {
                                            *d_ssa *= species_ext;
                                            *d_ssa += d_ext * (species_ssa_val - total_ssa);
                                            if *total_ext > 0.0 {
                                                *d_ssa /= total_ext;
                                            } else {
                                                *d_ssa = 0.0;
                                            }
                                        },
                                    );
                            },
                        );
                });
            }

            if native_state_parameter {
                // Without an auxiliary override, the optical property reads
                // temperature/pressure/humidity directly on the atmosphere
                // grid. Its derivative must not be resampled to the density
                // profile grid and contributes to the shared state Jacobian.
                let mut mapping = deriv_mapping.mut_view();
                scale_native_scatterer_derivative(&mut mapping, &interp_numden.to_owned())?;
                // The atmosphere finalizer selects native 2D or altitude-only
                // state topology from assign_name, as for VMR absorbers.
                deriv_mapping.set_interp_dim("altitude");
                deriv_mapping.set_assign_name(&format!("wf_{key}"));
            } else if let Some(interp_matrix) = interp_matrix.as_ref() {
                let mut optical_interpolator = interp_matrix.clone();
                // d(n_native * sigma(aux_native))/d(aux_source) at fixed density.
                Zip::from(optical_interpolator.rows_mut())
                    .and(&interp_numden)
                    .for_each(|mut row, number_density| {
                        row *= *number_density;
                    });
                deriv_mapping.set_interpolator(&optical_interpolator);
                deriv_mapping.set_interp_dim(&format!("{constituent_name}_altitude"));
            } else {
                let mut mapping = deriv_mapping.mut_view();
                scale_native_scatterer_derivative(&mut mapping, &self.number_density)?;
                deriv_mapping.set_interp_dim("location");
            }
        }

        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn phase_columns_are_visited_once_for_any_tiling() {
        for num_threads in [1, 3, 8] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(num_threads)
                .build()
                .unwrap();
            for num_wavelengths in [1, 10, 16, 17, 50] {
                let mut target = Array3::<f64>::zeros((2, 20, num_wavelengths).f());
                let mut values = Array2::<f64>::zeros((20, num_wavelengths).f());
                pool.install(|| {
                    for_each_phase_column(
                        &mut target.view_mut(),
                        Some(&mut values.view_mut()),
                        |location, wavelength, column| {
                            let value = (1 + location + 100 * wavelength) as f64;
                            column.iter_mut().for_each(|c| *c += value);
                            value
                        },
                    )
                });
                for ((location, wavelength), &value) in values.indexed_iter() {
                    let expected = (1 + location + 100 * wavelength) as f64;
                    assert_eq!(value, expected);
                    assert_eq!(target[[0, location, wavelength]], expected);
                    assert_eq!(target[[1, location, wavelength]], expected);
                }
            }
        }
    }

    #[test]
    fn phase_tiles_keep_threads_busy() {
        assert_eq!(phase_wavelength_tile(10, 1), 10);
        assert_eq!(phase_wavelength_tile(200, 1), PHASE_WAVELENGTH_TILE);
        assert_eq!(phase_wavelength_tile(16, 8), 2);
        assert_eq!(phase_wavelength_tile(10, 24), 1);
    }
}
