from __future__ import annotations

from typing import Any

import numpy as np

from sasktran2._core_rust import PyGaussianHeightExtinction
from sasktran2.atmosphere import Atmosphere
from sasktran2.optical.base import OpticalProperty

from .base import Constituent


def _as_profile(value, num_altitudes: int) -> np.ndarray:
    value = np.asarray(value, dtype=np.float64)
    if value.size == 1:
        return np.full(num_altitudes, value.item(), dtype=np.float64)
    return value.reshape(-1)


class GaussianHeightExtinction(Constituent):
    _constituent: PyGaussianHeightExtinction

    def __init__(
        self,
        optical_property: OpticalProperty,
        height_m: float,
        width_fwhm_m: float,
        vertical_optical_depth: float,
        vertical_optical_depth_wavel_nm: float,
        altitudes_m: np.array,
        out_of_bounds_mode: str = "zero",
        **kwargs,
    ) -> None:
        """
        A constituent that is defined by a gaussian-shaped extinction profile.

        Parameters
        ----------
        optical_property : OpticalProperty
            The optical property defining the scattering information
        height_m : float
            Height of the centre of the gaussian extinction profile in [m]
        width_fwhm_m : float
            FWHM of the gaussian extinction profile in [m]
        vertical_optical_depth : float
            Vertical optical depth
        vertical_optical_depth_wavel_nm
            Wavelength that the vertical optical depth is specified at
        altitudes_m : np.array
            The altitude grid in [m] over which the optical depth is calculated, as well as the grid for any optical property arguments passed in through kwargs.
        out_of_bounds_mode : str, optional
            Interpolation mode for outside of the boundaries of the altitude grid, "extend" and "zero" are supported, by default "zero"
        kwargs : dict
            Additional arguments to pass to the optical property.

        Notes
        -----
        Derivatives require nonzero total atmospheric scattering wherever the
        profile can add scattering, e.g. ``vertical_optical_depth = 0`` with no
        background scatterer cannot be linearized.
        """
        super().__init__()

        self._out_of_bounds_mode = out_of_bounds_mode
        # Copied, since the Rust constituent keeps its own copy of the grid
        self._altitudes_m = np.array(altitudes_m, dtype=np.float64)
        self._optical_property = optical_property

        # Save inputs as array datatype so that they are mutable
        self._height_m = np.array(height_m, dtype=float)
        self._width_fwhm_m = np.array(width_fwhm_m, dtype=float)
        self._vertical_optical_depth = np.array(vertical_optical_depth, dtype=float)

        self._vertical_optical_depth_wavel_nm = vertical_optical_depth_wavel_nm

        self._kwargs = kwargs

        # Evaluated in add_to_atmosphere and reused by the register_derivative
        # call that follows it on the same state
        self._reference_cross_section = None

        self._constituent = PyGaussianHeightExtinction(
            optical_property,
            self._altitudes_m,
            self._height_m.item(),
            self._width_fwhm_m.item(),
            self._vertical_optical_depth.item(),
            out_of_bounds_mode,
            **self._aux_inputs(),
        )

    def _aux_inputs(self) -> dict:
        return {k: np.asarray(v, dtype=np.float64) for k, v in self._kwargs.items()}

    def __getattr__(self, __name: str) -> Any:
        if __name in self.__dict__.get("_kwargs", {}):
            return self._kwargs[__name]
        return None

    def __setattr__(self, __name: str, __value: Any) -> None:
        if __name in self.__dict__.get("_kwargs", {}):
            self._kwargs[__name] = __value
        else:
            super().__setattr__(__name, __value)

    @property
    def height_m(self):
        return self._height_m

    @height_m.setter
    def height_m(self, height_m: np.ndarray):
        self._height_m = height_m

    @property
    def width_fwhm_m(self):
        return self._width_fwhm_m

    @width_fwhm_m.setter
    def width_fwhm_m(self, width_fwhm_m: np.ndarray):
        self._width_fwhm_m = width_fwhm_m

    @property
    def vertical_optical_depth(self):
        return self._vertical_optical_depth

    @vertical_optical_depth.setter
    def vertical_optical_depth(self, vertical_optical_depth: np.ndarray):
        self._vertical_optical_depth = vertical_optical_depth

    @property
    def number_density(self) -> np.ndarray | None:
        """
        Number density [m^-3] on ``altitudes_m`` as of the last calculation,
        or None before the first calculation
        """
        return self._constituent.number_density

    def _reference_wavelength(self) -> np.ndarray:
        return np.array([self._vertical_optical_depth_wavel_nm], dtype=float)

    def _sync_constituent_state(self) -> None:
        """Pushes the current parameters, aux inputs and reference cross section to Rust"""
        self._reference_cross_section = _as_profile(
            self._optical_property.cross_sections(
                self._reference_wavelength(),
                altitudes_m=self._altitudes_m,
                **self._kwargs,
            ).extinction,
            len(self._altitudes_m),
        )

        # Setting the aux inputs clears the Rust reference cross section, so a
        # failure below never leaves new parameters normalized by an old one
        self._constituent.aux_inputs = self._aux_inputs()
        self._constituent.set_profile(
            np.asarray(self._height_m, dtype=float).item(),
            np.asarray(self._width_fwhm_m, dtype=float).item(),
            np.asarray(self._vertical_optical_depth, dtype=float).item(),
        )
        self._constituent.set_reference_cross_section(self._reference_cross_section)

    def add_to_atmosphere(self, atmo: Atmosphere):
        self._sync_constituent_state()
        self._constituent.add_to_atmosphere(atmo)

    def register_derivative(self, atmo: Atmosphere, name):
        # Derivatives are of the state from the preceding add_to_atmosphere;
        # only the cross section derivatives are added so the cached forward
        # optics stay valid
        if self._constituent.number_density is None:
            self._sync_constituent_state()
        d_reference_cross_section = {
            k: _as_profile(v, len(self._altitudes_m))
            for k, v in self._optical_property.cross_section_derivatives(
                self._reference_wavelength(),
                altitudes_m=self._altitudes_m,
                **self._kwargs,
            ).items()
        }
        self._constituent.set_reference_cross_section(
            self._reference_cross_section, d_reference_cross_section
        )
        self._constituent.register_derivative(atmo, name)
        return {}
