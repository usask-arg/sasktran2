from __future__ import annotations

import hashlib
import tempfile
import urllib.request
from functools import cache
from pathlib import Path

import numpy as np
from scipy import sparse

import sasktran2 as sk
from sasktran2._core_rust import _mt_ckd, _mt_ckd_linearized
from sasktran2.constituent.base import Constituent
from sasktran2.util.interpolation import linear_interpolating_matrix

__all__ = [
    "MT_CKD_AER_LICENSE",
    "MT_CKD_WAVENUMBERS_CM_INV",
    "MTCKDContinuum",
    "mt_ckd",
    "mt_ckd_linearized",
]

_MT_CKD_DATA_KEY = "continuum/mt_ckd_4_3.bin"
_MT_CKD_LICENSE_KEY = "continuum/MT_CKD_LICENSE.txt"
_MT_CKD_DATA_SHA256 = "06b5600ecb0f5a3417c46d226555bc516f5a55ae93b19b6e7b5431e50f8f0459"
_MT_CKD_LICENSE_SHA256 = (
    "3648e3e8a231da514f923409b9b5e41be5e1746e92692af3ce3ac89bc6803b69"
)

MT_CKD_WAVENUMBERS_CM_INV = np.arange(0.0, 19_901.0, 10.0)
"""The native 1,991-point MT_CKD wavenumber grid in cm^-1."""
MT_CKD_WAVENUMBERS_CM_INV.setflags(write=False)

MT_CKD_AER_LICENSE = """Copyright ©, Atmospheric and Environmental Research, Inc., 2022

All rights reserved. This source code was developed as part of the LBLRTM
software and is designed for scientific and research purposes. Atmospheric
and Environmental Research Inc. (AER) grants USER the right to download,
install, use and copy this software and data for scientific and research
purposes only. This software and data may be redistributed as long as this
copyright notice is reproduced on any copy made and appropriate acknowledgment
is given to AER. This software and data or any modified version of this
software and data may not be incorporated into proprietary software or data or
commercial software or data offered for sale without the express written
consent of AER. This software and data are provided as is without any expressed
or implied warranties.

Address questions to: aer_contnm@aer.com

General reference: Mlawer et al. (2012),
https://doi.org/10.1098/rsta.2011.0295"""


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _verified_standard_database_file(
    database_root: Path, key: str, expected_sha256: str
) -> Path:
    """Return ``database_root/key``, downloading it if absent or invalid.

    A download is written to a private temporary file beside the target and
    only renamed into place once its checksum has been verified. Concurrent
    processes therefore never observe, validate, or remove a partially
    written shared file.
    """
    path = database_root.joinpath(key)
    if path.exists() and _sha256(path) == expected_sha256:
        return path

    path.parent.mkdir(parents=True, exist_ok=True)
    url = sk.database.StandardDatabase().url(key)
    with tempfile.NamedTemporaryFile(
        dir=path.parent, prefix=f".{path.name}.", suffix=".part", delete=False
    ) as stream:
        temporary = Path(stream.name)
    try:
        try:
            urllib.request.urlretrieve(url, temporary)
        except OSError as error:
            msg = f"Failed to download the required MT_CKD file {key!r} from {url}"
            raise OSError(msg) from error

        actual_sha256 = _sha256(temporary)
        if actual_sha256 != expected_sha256:
            msg = (
                f"The downloaded MT_CKD file {key!r} failed checksum validation; "
                f"expected {expected_sha256}, found {actual_sha256}."
            )
            raise OSError(msg)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)
    return path


def _mt_ckd_data_file() -> Path:
    return _mt_ckd_data_file_in(sk.appconfig.database_root())


@cache
def _mt_ckd_data_file_in(database_root: Path) -> Path:
    if not database_root.joinpath(_MT_CKD_DATA_KEY).exists():
        print(  # noqa: T201
            "MT_CKD 4.3 coefficient data is licensed separately from "
            "SASKTRAN2 under the following AER terms:\n\n"
            f"{MT_CKD_AER_LICENSE}\n"
        )

    _verified_standard_database_file(
        database_root,
        _MT_CKD_LICENSE_KEY,
        _MT_CKD_LICENSE_SHA256,
    )
    return _verified_standard_database_file(
        database_root,
        _MT_CKD_DATA_KEY,
        _MT_CKD_DATA_SHA256,
    )


def _state_array(values: np.ndarray) -> np.ndarray:
    array = np.ascontiguousarray(np.atleast_1d(values), dtype=np.float64)
    if array.ndim != 1:
        msg = f"MT_CKD inputs must be scalars or one-dimensional; found shape {array.shape}"
        raise ValueError(msg)
    return array


def _wavenumber_interpolator(wavenumbers_cminv: np.ndarray) -> sparse.csr_array:
    """Sparse linear interpolation from the native MT_CKD grid.

    Each target wavenumber depends on at most two native samples, so the
    matrix holds ``2 * len(wavenumbers_cminv)`` values regardless of the
    resolution. Targets outside the native grid are zero.
    """
    target = np.asarray(wavenumbers_cminv, dtype=np.float64)
    native = MT_CKD_WAVENUMBERS_CM_INV
    spacing = native[1] - native[0]
    rows = np.flatnonzero((target >= native[0]) & (target <= native[-1]))
    position = (target[rows] - native[0]) / spacing
    lower = np.minimum(np.floor(position).astype(np.int64), native.size - 2)
    upper_weight = position - lower
    return sparse.csr_array(
        (
            np.concatenate([1.0 - upper_weight, upper_weight]),
            (np.concatenate([rows, rows]), np.concatenate([lower, lower + 1])),
        ),
        shape=(target.size, native.size),
    )


def _to_atmosphere_grid(
    values: np.ndarray, interpolator: sparse.csr_array
) -> np.ndarray:
    """Interpolate native-grid rows of ``values`` to the atmosphere's grid."""
    return np.asarray((interpolator @ values.T).T)


def mt_ckd(
    pressure_pa: np.ndarray,
    temperature_k: np.ndarray,
    vmr_h2o: np.ndarray,
    vmr_co2: np.ndarray,
    vmr_o3: np.ndarray,
    *,
    include_rayleigh: bool = True,
) -> np.ndarray:
    """Calculate the MT_CKD 4.3 extinction coefficient in m^-1.

    The returned columns correspond to
    :data:`MT_CKD_WAVENUMBERS_CM_INV`. The calculation uses a fixed one-metre
    reference column internally, so no geometric path length is an input.

    Inputs may be scalars or one-dimensional arrays of equal length. Pressure
    must be non-negative and temperature positive. As in MT_CKD's standalone
    model, every VMR is relative to dry air, consistent with SASKTRAN2's
    constituents; the dry-air column is taken as ``(1 - vmr_h2o)`` times the
    ideal-gas column for the given pressure and temperature.

    By default the result includes the historical Rayleigh-scattering term
    returned by the standalone MT_CKD wrapper, preserving low-level
    compatibility with :mod:`sasktran2_ext`. Set ``include_rayleigh=False``
    when only continuum absorption is required. :class:`MTCKDContinuum` always
    excludes Rayleigh so it can be combined safely with SASKTRAN2's Rayleigh
    constituent.

    The separately licensed AER coefficient data is downloaded from the
    SASKTRAN2 database on first use. Its scientific/research-only license is
    printed before that download, stored beside the cached data, and reproduced
    in :data:`MT_CKD_AER_LICENSE`. It is not covered by SASKTRAN2's MIT license.
    """
    return _mt_ckd(
        _state_array(pressure_pa),
        _state_array(temperature_k),
        _state_array(vmr_h2o),
        _state_array(vmr_co2),
        _state_array(vmr_o3),
        str(_mt_ckd_data_file()),
        include_rayleigh,
    )


def mt_ckd_linearized(
    pressure_pa: np.ndarray,
    temperature_k: np.ndarray,
    vmr_h2o: np.ndarray,
    vmr_co2: np.ndarray,
    vmr_o3: np.ndarray,
    *,
    include_rayleigh: bool = True,
) -> tuple[np.ndarray, ...]:
    """Calculate MT_CKD extinction and its five analytic Jacobians.

    The return values are extinction coefficient in m^-1 followed by
    derivatives with respect to pressure, temperature, H2O VMR, CO2 VMR, and
    O3 VMR. Their columns correspond to
    :data:`MT_CKD_WAVENUMBERS_CM_INV`. On first use, the separately licensed
    AER coefficient data is downloaded as described in :func:`mt_ckd`; it is
    not covered by SASKTRAN2's MIT license.

    ``include_rayleigh`` has the same compatibility behavior as in
    :func:`mt_ckd`.
    """
    return _mt_ckd_linearized(
        _state_array(pressure_pa),
        _state_array(temperature_k),
        _state_array(vmr_h2o),
        _state_array(vmr_co2),
        _state_array(vmr_o3),
        str(_mt_ckd_data_file()),
        include_rayleigh,
    )


class MTCKDContinuum(Constituent):
    """MT_CKD 4.3 continuum absorption with analytic linearization.

    The constructor and atmosphere requirements match
    ``sasktran2_ext.continuum.MTCKDContinuum``. The numerical-difference
    options are retained for source compatibility but are no longer used;
    pressure, temperature, H2O, CO2, and O3 derivatives are evaluated
    analytically by the Rust implementation.

    This constituent adds continuum absorption only. MT_CKD's historical
    Rayleigh term is excluded so scattering can be supplied by SASKTRAN2's
    dedicated Rayleigh constituent without double counting.

    The H2O, CO2, and O3 VMRs are read from the named constituents, which must
    provide ``altitudes_m`` and ``vmr``. They are interpolated to the model
    grid with each constituent's own ``out_of_bounds_mode`` (``"zero"`` when
    the constituent does not define one), so the continuum sees the same
    profiles as the corresponding absorbers. As in SASKTRAN2, VMRs are relative
    to dry air; see :func:`mt_ckd` for MT_CKD's dry-air column convention.

    MT_CKD's AER coefficient data is not covered by SASKTRAN2's MIT license.
    On first use it is downloaded from the SASKTRAN2 database after its
    scientific/research-only terms are printed, and the AER notice is stored
    beside the cached data. See :data:`MT_CKD_AER_LICENSE` for the full terms.

    Parameters
    ----------
    h2o_name : str, optional
        Name of the atmosphere's H2O constituent.
    co2_name : str, optional
        Name of the atmosphere's CO2 constituent.
    o3_name : str, optional
        Name of the atmosphere's O3 constituent.
    numeric_wf_fractional_change : float, optional
        Retained for compatibility with ``sasktran2_ext``.
    numeric_wf_central_difference : bool, optional
        Retained for compatibility with ``sasktran2_ext``.
    """

    def __init__(
        self,
        h2o_name: str = "H2O",
        co2_name: str = "CO2",
        o3_name: str = "O3",
        numeric_wf_fractional_change: float = 1e-2,
        numeric_wf_central_difference: bool = True,
    ) -> None:
        self._h2o_name = h2o_name
        self._co2_name = co2_name
        self._o3_name = o3_name
        self._mtckd_wavenumbers = MT_CKD_WAVENUMBERS_CM_INV
        self._fractional_change = numeric_wf_fractional_change
        self._central_difference = numeric_wf_central_difference
        self._linearized_cache: tuple[np.ndarray, ...] | None = None
        self._wavenumber_interpolator: sparse.csr_array | None = None
        self._vmr_interpolators: tuple[np.ndarray, ...] | None = None

    def _inputs(
        self, atmo: sk.Atmosphere
    ) -> tuple[tuple[np.ndarray, ...], tuple[np.ndarray, ...]]:
        if atmo.wavelengths_nm is None:
            msg = "It is required to give the Atmosphere object wavelengths to use the continuum constituent"
            raise ValueError(msg)
        if atmo.pressure_pa is None:
            msg = "It is required to set the pressure_pa property in the Atmosphere object to use the continuum constituent"
            raise ValueError(msg)
        if atmo.temperature_k is None:
            msg = "It is required to set the temperature_k property in the Atmosphere object to use the continuum constituent"
            raise ValueError(msg)

        constituents = []
        for species_name in (self._h2o_name, self._co2_name, self._o3_name):
            if atmo[species_name] is None:
                msg = f"It is required to add an {species_name} constituent to the Atmosphere object to use the continuum constituent"
                raise ValueError(msg)
            constituents.append(atmo[species_name])

        altitude_grid = atmo.model_geometry.altitudes()
        vmrs = []
        interpolators = []
        for constituent in constituents:
            interpolator = linear_interpolating_matrix(
                constituent.altitudes_m,
                altitude_grid,
                getattr(constituent, "out_of_bounds_mode", "zero"),
            )
            interpolators.append(interpolator)
            vmrs.append(interpolator @ constituent.vmr)
        return tuple(vmrs), tuple(interpolators)

    def add_to_atmosphere(self, atmo: sk.Atmosphere) -> None:
        (h2o_vmr, co2_vmr, o3_vmr), self._vmr_interpolators = self._inputs(atmo)
        self._wavenumber_interpolator = _wavenumber_interpolator(atmo.wavenumbers_cminv)
        inputs = (atmo.pressure_pa, atmo.temperature_k, h2o_vmr, co2_vmr, o3_vmr)
        if atmo.calculate_derivatives:
            self._linearized_cache = mt_ckd_linearized(*inputs, include_rayleigh=False)
            extinction = self._linearized_cache[0]
        else:
            self._linearized_cache = None
            extinction = mt_ckd(*inputs, include_rayleigh=False)
        atmo.storage.total_extinction[:] += _to_atmosphere_grid(
            extinction, self._wavenumber_interpolator
        )

    def register_derivative(self, atmo: sk.Atmosphere, name: str) -> None:
        if (
            self._linearized_cache is None
            or self._wavenumber_interpolator is None
            or self._vmr_interpolators is None
        ):
            msg = "MTCKDContinuum.add_to_atmosphere must be called before register_derivative"
            raise RuntimeError(msg)

        altitude_count = len(atmo.model_geometry.altitudes())
        native_grid_interpolator = np.eye(altitude_count)
        derivative_specs = (
            (
                "pressure_pa",
                "altitude",
                native_grid_interpolator,
                "wf_pressure_pa",
            ),
            (
                "temperature_k",
                "altitude",
                native_grid_interpolator,
                "wf_temperature_k",
            ),
            (
                f"{self._h2o_name}_vmr",
                f"{self._h2o_name}_altitude",
                self._vmr_interpolators[0],
                f"wf_{self._h2o_name}_vmr",
            ),
            (
                f"{self._co2_name}_vmr",
                f"{self._co2_name}_altitude",
                self._vmr_interpolators[1],
                f"wf_{self._co2_name}_vmr",
            ),
            (
                f"{self._o3_name}_vmr",
                f"{self._o3_name}_altitude",
                self._vmr_interpolators[2],
                f"wf_{self._o3_name}_vmr",
            ),
        )
        for (derivative_name, interp_dim, interpolator, assign_name), derivative in zip(
            derivative_specs,
            self._linearized_cache[1:],
            strict=True,
        ):
            if (
                derivative_name == "pressure_pa"
                and not atmo.calculate_pressure_derivative
            ):
                continue
            if (
                derivative_name == "temperature_k"
                and not atmo.calculate_temperature_derivative
            ):
                continue

            extinction_derivative = _to_atmosphere_grid(
                derivative, self._wavenumber_interpolator
            )
            mapping = atmo.storage.get_derivative_mapping(
                f"wf_{name}_{derivative_name}"
            )
            mapping.d_extinction[:] += extinction_derivative
            ssa_derivative = np.zeros_like(extinction_derivative)
            np.divide(
                -extinction_derivative * atmo.storage.ssa,
                atmo.storage.total_extinction,
                out=ssa_derivative,
                where=atmo.storage.total_extinction != 0.0,
            )
            mapping.d_ssa[:] += ssa_derivative
            mapping.interp_dim = interp_dim
            mapping.interpolator = interpolator
            mapping.assign_name = assign_name
