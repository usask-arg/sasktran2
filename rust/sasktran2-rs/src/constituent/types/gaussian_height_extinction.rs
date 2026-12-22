use crate::atmosphere::*;
use crate::constituent::traits::*;
use crate::constituent::types::number_density_scatterer::{
    DensityParameter, NumberDensityScatterer,
};
use crate::optical::traits::*;
use crate::prelude::*;

use anyhow::Result;

/// Names of the profile parameters, used for both the derivative mapping
/// suffix (`wf_{constituent}_{name}`) and the output dimension
/// (`{constituent}_{name}`).
pub const HEIGHT_PARAMETER: &str = "height_m";
pub const WIDTH_PARAMETER: &str = "width_fwhm_m";
pub const OPTICAL_DEPTH_PARAMETER: &str = "vertical_optical_depth";

/// A scatterer whose extinction at a reference wavelength is a gaussian in
/// altitude, normalized to a vertical optical depth.
///
/// On the source altitude grid z the number density is
///
///   n(z) = tau * g(z) / G / sigma_ref(z),
///   g(z) = exp(-4 ln2 (z - h)^2 / w^2),  G = trapz(g, z)
///
/// where sigma_ref is the extinction cross section at the reference
/// wavelength. The profile is evaluated by a wrapped [`NumberDensityScatterer`]
/// so the optical-property handling and auxiliary-input derivatives are shared
/// with that constituent; this type replaces its per-altitude density
/// derivative with the three scalar profile parameters h, w and tau.
pub struct GaussianHeightExtinction<T>
where
    T: OpticalProperty,
{
    height_m: f64,
    width_fwhm_m: f64,
    vertical_optical_depth: f64,
    /// None until [`Self::set_reference_cross_section`] is called; the profile
    /// is undefined before then
    reference_cross_section: Option<Array1<f64>>,
    d_reference_cross_section: HashMap<String, Array1<f64>>,
    scatterer: NumberDensityScatterer<T>,
}

/// The gaussian is set to exactly zero where it is below this fraction of its
/// largest value on the grid. Far in the tail it would otherwise underflow,
/// leaving levels where the scattering is zero or subnormal but its derivatives
/// are not, which cannot be linearized. This is far below double precision
/// relative to the profile, and far above the smallest normal double.
const GAUSSIAN_TAIL_CUTOFF: f64 = 1e-100;

/// Trapezoidal integral of y over x
fn trapezoid(y: &Array1<f64>, x: &Array1<f64>) -> f64 {
    y.windows(2)
        .into_iter()
        .zip(x.windows(2))
        .map(|(y, x)| 0.5 * (y[0] + y[1]) * (x[1] - x[0]))
        .sum()
}

impl<T> GaussianHeightExtinction<T>
where
    T: OpticalProperty,
{
    /// Creates the constituent. The density profile is computed once the
    /// reference cross section is set with [`Self::set_reference_cross_section`];
    /// until then the constituent cannot be added to an atmosphere.
    pub fn new(
        altitudes: Array1<f64>,
        height_m: f64,
        width_fwhm_m: f64,
        vertical_optical_depth: f64,
    ) -> Result<Self> {
        anyhow::ensure!(
            altitudes.len() >= 2 && altitudes.windows(2).into_iter().all(|z| z[1] > z[0]),
            "altitudes_m must have at least two strictly increasing values"
        );
        validate_parameters(height_m, width_fwhm_m, vertical_optical_depth)?;
        let num_altitudes = altitudes.len();
        Ok(GaussianHeightExtinction {
            height_m,
            width_fwhm_m,
            vertical_optical_depth,
            reference_cross_section: None,
            d_reference_cross_section: HashMap::new(),
            scatterer: NumberDensityScatterer::new(altitudes, Array1::zeros(num_altitudes)),
        })
    }

    pub fn with_interp_mode(mut self, interp_mode: crate::interpolation::OutOfBoundsMode) -> Self {
        self.scatterer = self.scatterer.with_interp_mode(interp_mode);
        self
    }

    /// The reference cross section is kept; set it again if the new optical
    /// property differs from the one it was computed with
    pub fn with_optical_property(&mut self, optical_property: T) -> &mut Self {
        self.scatterer.with_optical_property(optical_property);
        self
    }

    pub fn with_no_optical_property(&mut self) -> &mut Self {
        self.scatterer.with_no_optical_property();
        self
    }

    /// See [`NumberDensityScatterer::set_cache_forward_optics`]
    pub fn set_cache_forward_optics(&mut self, enabled: bool) {
        self.scatterer.set_cache_forward_optics(enabled);
    }

    pub fn altitudes(&self) -> &Array1<f64> {
        &self.scatterer.altitudes
    }

    pub fn aux_inputs(&self) -> &HashMap<String, Array1<f64>> {
        &self.scatterer.aux_inputs
    }

    /// Number density on the source altitude grid, once the reference cross
    /// section has been set
    pub fn number_density(&self) -> Option<&Array1<f64>> {
        self.reference_cross_section
            .as_ref()
            .map(|_| &self.scatterer.number_density)
    }

    pub fn height_m(&self) -> f64 {
        self.height_m
    }

    pub fn width_fwhm_m(&self) -> f64 {
        self.width_fwhm_m
    }

    pub fn vertical_optical_depth(&self) -> f64 {
        self.vertical_optical_depth
    }

    /// Also clears the reference cross section, which depends on the aux
    /// inputs; set it again before the next calculation
    pub fn set_aux_inputs(&mut self, aux_inputs: HashMap<String, Array1<f64>>) {
        self.scatterer.set_aux_inputs(aux_inputs);
        self.clear_reference_cross_section();
    }

    fn clear_reference_cross_section(&mut self) {
        self.reference_cross_section = None;
        self.d_reference_cross_section.clear();
    }

    /// Sets the three profile parameters and recomputes the density profile.
    /// On error the previous parameters and profile are kept.
    pub fn set_profile(
        &mut self,
        height_m: f64,
        width_fwhm_m: f64,
        vertical_optical_depth: f64,
    ) -> Result<()> {
        validate_parameters(height_m, width_fwhm_m, vertical_optical_depth)?;
        let previous = (
            self.height_m,
            self.width_fwhm_m,
            self.vertical_optical_depth,
        );
        self.height_m = height_m;
        self.width_fwhm_m = width_fwhm_m;
        self.vertical_optical_depth = vertical_optical_depth;
        self.update_profile().inspect_err(|_| {
            (
                self.height_m,
                self.width_fwhm_m,
                self.vertical_optical_depth,
            ) = previous;
        })
    }

    /// Sets the extinction cross section at the reference wavelength on the
    /// source altitude grid, and its derivatives with respect to auxiliary
    /// optical inputs (e.g. particle size), then recomputes the density profile.
    /// On error the previous cross section and profile are kept.
    pub fn set_reference_cross_section(
        &mut self,
        cross_section: Array1<f64>,
        d_cross_section: HashMap<String, Array1<f64>>,
    ) -> Result<()> {
        let num_altitudes = self.scatterer.altitudes.len();
        anyhow::ensure!(
            cross_section.len() == num_altitudes,
            "Reference cross section length ({}) does not match length of altitudes ({num_altitudes})",
            cross_section.len()
        );
        for (key, value) in &d_cross_section {
            anyhow::ensure!(
                value.len() == num_altitudes,
                "Reference cross section derivative {key} length ({}) does not match length of \
                 altitudes ({num_altitudes})",
                value.len()
            );
        }
        anyhow::ensure!(
            cross_section.iter().all(|xs| xs.is_finite() && *xs > 0.0),
            "The reference cross section must be positive and finite at every altitude, the \
             profile is normalized by it"
        );
        let previous_cross_section = self.reference_cross_section.replace(cross_section);
        let previous_derivative =
            std::mem::replace(&mut self.d_reference_cross_section, d_cross_section);
        self.update_profile().inspect_err(|_| {
            self.reference_cross_section = previous_cross_section;
            self.d_reference_cross_section = previous_derivative;
        })
    }

    /// Recomputes the number density and its parameter derivatives on the source grid.
    /// This is O(num_altitudes) and is called after every state change so the
    /// wrapped scatterer is always consistent with the parameters. Nothing is
    /// changed on error.
    fn update_profile(&mut self) -> Result<()> {
        let Some(reference_cross_section) = self.reference_cross_section.as_ref() else {
            return Ok(());
        };
        let altitudes = &self.scatterer.altitudes;
        let num_altitudes = altitudes.len();

        let h = self.height_m;
        let w = self.width_fwhm_m;
        let tau = self.vertical_optical_depth;
        let c = 4.0 * std::f64::consts::LN_2 / (w * w);

        // Unnormalized gaussian and its partials
        let mut gaussian = Array1::zeros(num_altitudes);
        let mut d_gaussian_d_height = Array1::zeros(num_altitudes);
        let mut d_gaussian_d_width = Array1::zeros(num_altitudes);
        let min_exponent = altitudes
            .iter()
            .map(|z| c * (z - h) * (z - h))
            .fold(f64::INFINITY, f64::min);
        let max_exponent = min_exponent - GAUSSIAN_TAIL_CUTOFF.ln();
        for i in 0..num_altitudes {
            let dz = altitudes[i] - h;
            let exponent = c * dz * dz;
            if exponent > max_exponent {
                continue;
            }
            let g = (-exponent).exp();
            gaussian[i] = g;
            d_gaussian_d_height[i] = g * 2.0 * c * dz;
            d_gaussian_d_width[i] = g * 2.0 * c * dz * dz / w;
        }

        let gaussian_integral = trapezoid(&gaussian, altitudes);
        anyhow::ensure!(
            gaussian_integral.is_finite() && gaussian_integral > 0.0,
            "The gaussian profile (height {h} m, FWHM {w} m) has no area on the altitude grid; \
             it must overlap the grid to be normalized to a vertical optical depth"
        );
        // Normalizing by G contributes -g * (dG/dp) / G to each partial
        let height_shift = trapezoid(&d_gaussian_d_height, altitudes) / gaussian_integral;
        let width_shift = trapezoid(&d_gaussian_d_width, altitudes) / gaussian_integral;

        let mut number_density = Array1::zeros(num_altitudes);
        let mut d_height = Array1::zeros(num_altitudes);
        let mut d_width = Array1::zeros(num_altitudes);
        let mut d_tau = Array1::zeros(num_altitudes);
        let mut vertical_deriv_factor = Array1::zeros(num_altitudes);
        for i in 0..num_altitudes {
            let g = gaussian[i];
            let inv_xs = 1.0 / reference_cross_section[i];
            // number density per unit vertical optical depth
            let per_tau = inv_xs / gaussian_integral;
            let outer = tau * per_tau;
            number_density[i] = g * outer;
            d_height[i] = outer * (d_gaussian_d_height[i] - g * height_shift);
            d_width[i] = outer * (d_gaussian_d_width[i] - g * width_shift);
            d_tau[i] = g * per_tau;
            vertical_deriv_factor[i] = inv_xs;
        }

        // n is proportional to 1/sigma_ref; d(1/x)/dp = -(dx/dp) / x^2
        let d_vertical_deriv_factor = self
            .d_reference_cross_section
            .iter()
            .map(|(key, d_xs)| {
                let mut d_vdf = d_xs.clone();
                Zip::from(&mut d_vdf)
                    .and(&vertical_deriv_factor)
                    .for_each(|d, vdf| *d *= -vdf * vdf);
                (key.clone(), d_vdf)
            })
            .collect();

        self.scatterer.number_density = number_density;
        self.scatterer
            .set_vertical_deriv_factor(vertical_deriv_factor);
        self.scatterer
            .set_d_vertical_deriv_factor(d_vertical_deriv_factor);
        self.scatterer.set_density_parameters(Some(vec![
            DensityParameter {
                name: HEIGHT_PARAMETER.to_string(),
                d_number_density: d_height,
            },
            DensityParameter {
                name: WIDTH_PARAMETER.to_string(),
                d_number_density: d_width,
            },
            DensityParameter {
                name: OPTICAL_DEPTH_PARAMETER.to_string(),
                d_number_density: d_tau,
            },
        ]));
        Ok(())
    }

    fn ensure_profile(&self) -> Result<()> {
        anyhow::ensure!(
            self.reference_cross_section.is_some(),
            "The reference cross section must be set before the gaussian profile is used"
        );
        Ok(())
    }
}

fn validate_parameters(
    height_m: f64,
    width_fwhm_m: f64,
    vertical_optical_depth: f64,
) -> Result<()> {
    anyhow::ensure!(
        height_m.is_finite(),
        "height_m must be finite, got {height_m}"
    );
    anyhow::ensure!(
        // Only w^2 enters the profile, so negative widths are allowed
        width_fwhm_m.is_finite() && width_fwhm_m != 0.0,
        "width_fwhm_m must be nonzero and finite, got {width_fwhm_m}"
    );
    anyhow::ensure!(
        vertical_optical_depth.is_finite(),
        "vertical_optical_depth must be finite, got {vertical_optical_depth}"
    );
    Ok(())
}

impl<T> Constituent for GaussianHeightExtinction<T>
where
    T: OpticalProperty,
{
    fn add_to_atmosphere(&self, storage: &mut impl AtmosphereStorageAccess) -> Result<()> {
        self.ensure_profile()?;
        self.scatterer.add_to_atmosphere(storage)
    }

    fn register_derivatives(
        &self,
        storage: &mut impl AtmosphereStorageAccess,
        constituent_name: &str,
    ) -> Result<()> {
        self.ensure_profile()?;
        self.scatterer
            .register_derivatives(storage, constituent_name)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct NoOptics;

    impl OpticalProperty for NoOptics {
        fn optical_quantities_emplace(
            &self,
            _inputs: &dyn crate::atmosphere::StorageInputs,
            _aux_inputs: &dyn AuxOpticalInputs,
            _optical_quantities: &mut crate::optical::storage::OpticalQuantities,
        ) -> Result<()> {
            unreachable!()
        }

        fn optical_derivatives_emplace(
            &self,
            _inputs: &dyn crate::atmosphere::StorageInputs,
            _aux_inputs: &dyn AuxOpticalInputs,
            _d_optical_quantities: &mut HashMap<String, crate::optical::storage::OpticalQuantities>,
        ) -> Result<()> {
            unreachable!()
        }

        fn is_scatterer(&self) -> bool {
            true
        }
    }

    fn profile(h: f64, w: f64, tau: f64, xs: &Array1<f64>) -> GaussianHeightExtinction<NoOptics> {
        let altitudes = Array1::linspace(0.0, 60000.0, 61);
        let mut constituent = GaussianHeightExtinction::new(altitudes, h, w, tau).unwrap();
        constituent
            .set_reference_cross_section(xs.clone(), HashMap::new())
            .unwrap();
        constituent
    }

    #[test]
    fn profile_integrates_to_vertical_optical_depth() {
        let xs = Array1::linspace(1e-12, 3e-12, 61);
        let constituent = profile(12500.0, 5000.0, 0.25, &xs);
        let extinction = constituent.number_density().unwrap() * &xs;
        let od = trapezoid(&extinction, constituent.altitudes());
        assert!((od - 0.25).abs() < 1e-14, "{od}");
    }

    #[test]
    fn parameter_derivatives_match_finite_differences() {
        let xs = Array1::linspace(1e-12, 3e-12, 61);
        let (h, w, tau) = (12500.0, 5000.0, 0.25);
        let base = profile(h, w, tau, &xs);
        let params = base.scatterer.density_parameters().unwrap();

        let cases = [
            (HEIGHT_PARAMETER, (1.0, 0.0, 0.0)),
            (WIDTH_PARAMETER, (0.0, 1.0, 0.0)),
            (OPTICAL_DEPTH_PARAMETER, (0.0, 0.0, 1e-6)),
        ];
        for (name, (dh, dw, dtau)) in cases {
            let step = dh + dw + dtau;
            let above = profile(h + dh, w + dw, tau + dtau, &xs);
            let below = profile(h - dh, w - dw, tau - dtau, &xs);
            let numeric =
                (above.number_density().unwrap() - below.number_density().unwrap()) / (2.0 * step);
            let analytic = &params
                .iter()
                .find(|p| p.name == name)
                .unwrap()
                .d_number_density;
            let scale = analytic.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
            for (a, n) in analytic.iter().zip(numeric.iter()) {
                assert!((a - n).abs() <= 1e-6 * scale, "{name}: {a} vs {n}");
            }
        }
    }

    #[test]
    fn profile_is_unset_until_reference_cross_section() {
        let altitudes = Array1::linspace(0.0, 60000.0, 61);
        let constituent =
            GaussianHeightExtinction::<NoOptics>::new(altitudes, 12500.0, 5000.0, 0.25).unwrap();
        assert!(constituent.number_density().is_none());
    }

    #[test]
    fn invalid_profiles_are_rejected_and_state_kept() {
        let xs = Array1::linspace(1e-12, 3e-12, 61);
        let mut constituent = profile(12500.0, 5000.0, 0.25, &xs);
        let before = constituent.number_density().unwrap().clone();

        // Zero width, and a gaussian entirely above the grid (no area)
        assert!(constituent.set_profile(12500.0, 0.0, 0.25).is_err());
        assert!(constituent.set_profile(400000.0, 1000.0, 0.25).is_err());
        // Non-positive reference cross section
        let mut bad_xs = xs.clone();
        bad_xs[10] = 0.0;
        assert!(
            constituent
                .set_reference_cross_section(bad_xs, HashMap::new())
                .is_err()
        );

        assert_eq!(constituent.height_m(), 12500.0);
        assert_eq!(constituent.width_fwhm_m(), 5000.0);
        assert_eq!(constituent.number_density().unwrap(), &before);

        // Grids that cannot be integrated in order
        let descending = Array1::linspace(60000.0, 0.0, 61);
        assert!(
            GaussianHeightExtinction::<NoOptics>::new(descending, 12500.0, 5000.0, 0.25).is_err()
        );
        let single = Array1::from_vec(vec![12500.0]);
        assert!(GaussianHeightExtinction::<NoOptics>::new(single, 12500.0, 5000.0, 0.25).is_err());
    }

    #[test]
    fn negligible_tail_is_exactly_zero() {
        let xs = Array1::from_elem(61, 1e-12);
        let constituent = profile(10000.0, 3000.0, 0.1, &xs);
        let number_density = constituent.number_density().unwrap();
        let peak = number_density.iter().cloned().fold(0.0, f64::max);
        let parameters = constituent.scatterer.density_parameters().unwrap();

        assert_eq!(number_density[60], 0.0);
        for (i, &n) in number_density.iter().enumerate() {
            if n == 0.0 {
                assert!(parameters.iter().all(|p| p.d_number_density[i] == 0.0));
            } else {
                assert!(n > 0.5 * GAUSSIAN_TAIL_CUTOFF * peak);
            }
        }
    }

    #[test]
    fn negative_width_matches_positive_width() {
        let xs = Array1::linspace(1e-12, 3e-12, 61);
        let positive = profile(12500.0, 5000.0, 0.25, &xs);
        let negative = profile(12500.0, -5000.0, 0.25, &xs);
        assert_eq!(positive.number_density(), negative.number_density());
    }

    #[test]
    fn aux_inputs_clear_the_reference_cross_section() {
        let xs = Array1::linspace(1e-12, 3e-12, 61);
        let mut constituent = profile(12500.0, 5000.0, 0.25, &xs);
        constituent.set_aux_inputs(HashMap::new());
        assert!(constituent.number_density().is_none());
        assert!(constituent.set_profile(20000.0, 5000.0, 0.25).is_ok());
        assert!(constituent.number_density().is_none());
        constituent
            .set_reference_cross_section(xs, HashMap::new())
            .unwrap();
        assert!(constituent.number_density().is_some());
    }
}
