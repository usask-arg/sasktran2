"""Synthetic MERRA-2 optics tables shared by the tropospheric aerosol tests."""

from __future__ import annotations

import numpy as np
import xarray as xr

# Per-table (single-scattering albedo, asymmetry parameter) of the synthetic tables
TABLE_SSA_G = {
    "optics_BC.v1_3.nc": (0.3, 0.5),
    "optics_DU.v14_2.nc": (0.9, 0.7),
    "optics_OC.v1_3.nc": (0.95, 0.6),
    "optics_SS.v3_3.nc": (1.0, 0.75),
    "optics_SU.v1_3.nc": (1.0, 0.65),
}


def write_optics_tables(root, wavelengths_by_file=None):
    radius_bins = {
        "optics_BC.v1_3.nc": 2,
        "optics_DU.v14_2.nc": 5,
        "optics_OC.v1_3.nc": 2,
        "optics_SS.v3_3.nc": 5,
        "optics_SU.v1_3.nc": 2,
    }
    humidity = np.array([0.0, 0.5, 0.99])
    for filename, radius_count in radius_bins.items():
        wavelengths = (wavelengths_by_file or {}).get(
            filename, np.array([500e-9, 600e-9])
        )
        values = np.empty((radius_count, len(humidity), len(wavelengths)))
        for ih, rh in enumerate(humidity):
            values[:, ih, :] = 1 + rh * 2
        ssa, g = TABLE_SSA_G[filename]
        pmom = np.zeros((6, 3, *values.shape))
        pmom[0] = np.array([1.0, 3.0 * g, 0.2])[:, None, None, None]
        xr.Dataset(
            {
                "bext": (
                    ("radius", "rh", "lambda"),
                    values,
                    {"units": "m2 (kg dry mass)-1"},
                ),
                "bsca": (
                    ("radius", "rh", "lambda"),
                    ssa * values,
                    {"units": "m2 (kg dry mass)-1"},
                ),
                "pmom": (("nPol", "nMom", "radius", "rh", "lambda"), pmom),
            },
            coords={
                "radius": np.arange(radius_count),
                "rh": humidity,
                "lambda": ("lambda", wavelengths, {"units": "m"}),
            },
        ).to_netcdf(root / filename, engine="scipy")
    return root
