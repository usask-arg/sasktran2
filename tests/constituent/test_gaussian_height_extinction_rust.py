from __future__ import annotations

import numpy as np
import pytest
import sasktran2 as sk
from sasktran2.test_util.reference_gaussianheight import (
    GaussianHeightExtinction as ReferenceGaussianHeightExtinction,
)

PROFILE_PARAMETERS = ["height_m", "width_fwhm_m", "vertical_optical_depth"]


def _atmosphere():
    config = sk.Config()
    config.num_streams = 4
    config.delta_m_scaling = False

    altitude_grid = np.arange(0, 65001, 1000.0)
    geometry = sk.Geometry1D(
        0.6,
        0,
        6327000,
        altitude_grid,
        sk.InterpolationMethod.LinearInterpolation,
        sk.GeometryType.Spherical,
    )

    atmosphere = sk.Atmosphere(
        geometry, config, wavelengths_nm=np.array([310, 525, 750])
    )
    sk.climatology.us76.add_us76_standard_atmosphere(atmosphere)
    atmosphere["rayleigh"] = sk.constituent.Rayleigh()

    return atmosphere


def _optical_property(cls):
    return cls(
        sk.database.StandardDatabase().path("cross_sections/mie/sulfate_test.nc")
    )


def _constituent(cls, optical_cls, altitudes_m):
    return cls(
        optical_property=_optical_property(optical_cls),
        altitudes_m=altitudes_m,
        height_m=12500.0,
        width_fwhm_m=8000.0,
        vertical_optical_depth=0.1,
        vertical_optical_depth_wavel_nm=550,
        lognormal_median_radius=np.linspace(80.0, 180.0, len(altitudes_m)),
    )


def _run_atmosphere(constituent):
    atmosphere = _atmosphere()
    atmosphere["cloud"] = constituent
    atmosphere.internal_object()
    return atmosphere


def _assert_storage_parity(rust_atmo, reference_atmo):
    for field in ["total_extinction", "ssa", "leg_coeff"]:
        np.testing.assert_allclose(
            getattr(rust_atmo.storage, field),
            getattr(reference_atmo.storage, field),
            rtol=1e-13,
            atol=0,
        )


def _assert_mapping_parity(rust_atmo, reference_atmo, name):
    rust_mapping = rust_atmo.storage.get_derivative_mapping(name)
    reference_mapping = reference_atmo.storage.get_derivative_mapping(name)

    for field in [
        "d_extinction",
        "d_ssa",
        "d_leg_coeff",
        "scat_factor",
        "interpolator",
    ]:
        np.testing.assert_allclose(
            getattr(rust_mapping, field),
            getattr(reference_mapping, field),
            rtol=1e-12,
            atol=1e-15,
            err_msg=f"{name}.{field}",
        )

    assert rust_mapping.interp_dim == reference_mapping.interp_dim


OPTICAL_CLASSES = [
    sk.optical.database.OpticalDatabaseGenericScattererRust,
    sk.optical.database.OpticalDatabaseGenericScatterer,
]


@pytest.mark.parametrize("optical_cls", OPTICAL_CLASSES)
def test_gaussian_height_matches_python_reference_native_grid(optical_cls):
    altitudes_m = np.arange(0, 65001, 1000.0)

    rust_atmo = _run_atmosphere(
        _constituent(sk.constituent.GaussianHeightExtinction, optical_cls, altitudes_m)
    )
    reference_atmo = _run_atmosphere(
        _constituent(ReferenceGaussianHeightExtinction, optical_cls, altitudes_m)
    )

    _assert_storage_parity(rust_atmo, reference_atmo)
    for parameter in [*PROFILE_PARAMETERS, "lognormal_median_radius"]:
        _assert_mapping_parity(rust_atmo, reference_atmo, f"wf_cloud_{parameter}")


@pytest.mark.parametrize("optical_cls", OPTICAL_CLASSES)
def test_gaussian_height_matches_python_reference_interpolated_grid(optical_cls):
    # The reference treats the optical-input derivative on a distinct grid
    # approximately, so only the profile parameters are compared here.
    altitudes_m = np.array([0, 5000, 10000, 15000, 20000, 30000, 70000], dtype=float)

    rust_atmo = _run_atmosphere(
        _constituent(sk.constituent.GaussianHeightExtinction, optical_cls, altitudes_m)
    )
    reference_atmo = _run_atmosphere(
        _constituent(ReferenceGaussianHeightExtinction, optical_cls, altitudes_m)
    )

    _assert_storage_parity(rust_atmo, reference_atmo)
    for parameter in PROFILE_PARAMETERS:
        _assert_mapping_parity(rust_atmo, reference_atmo, f"wf_cloud_{parameter}")


def test_gaussian_height_number_density_integrates_to_optical_depth():
    altitudes_m = np.arange(0, 65001, 500.0)
    optical = _optical_property(sk.optical.database.OpticalDatabaseGenericScattererRust)
    cloud = sk.constituent.GaussianHeightExtinction(
        optical_property=optical,
        altitudes_m=altitudes_m,
        height_m=20000.0,
        width_fwhm_m=3000.0,
        vertical_optical_depth=0.3,
        vertical_optical_depth_wavel_nm=550,
        lognormal_median_radius=np.full_like(altitudes_m, 105.0),
    )
    _run_atmosphere(cloud)

    xs = optical.cross_sections(
        np.array([550.0]),
        altitudes_m=altitudes_m,
        lognormal_median_radius=np.full_like(altitudes_m, 105.0),
    ).extinction.flatten()
    np.testing.assert_allclose(
        np.trapezoid(cloud.number_density * xs, altitudes_m), 0.3, rtol=1e-12
    )


def test_gaussian_height_profile_updates_between_calculations():
    altitudes_m = np.arange(0, 65001, 1000.0)
    cloud = _constituent(
        sk.constituent.GaussianHeightExtinction,
        sk.optical.database.OpticalDatabaseGenericScattererRust,
        altitudes_m,
    )
    atmosphere = _run_atmosphere(cloud)
    extinction_before = atmosphere.storage.total_extinction.copy()

    # In-place modification, as done by the numerical derivative utilities
    cloud.height_m += 2000.0
    atmosphere.internal_object()
    moved = atmosphere.storage.total_extinction.copy()

    cloud.height_m -= 2000.0
    atmosphere.internal_object()

    assert not np.allclose(moved, extinction_before)
    np.testing.assert_allclose(
        atmosphere.storage.total_extinction, extinction_before, rtol=1e-14
    )


def test_gaussian_height_number_density_unset_before_calculation():
    cloud = _constituent(
        sk.constituent.GaussianHeightExtinction,
        sk.optical.database.OpticalDatabaseGenericScattererRust,
        np.arange(0, 65001, 1000.0),
    )
    assert cloud.number_density is None

    _run_atmosphere(cloud)
    assert cloud.number_density is not None


def test_gaussian_height_rejects_invalid_profiles():
    altitudes_m = np.arange(0, 65001, 1000.0)
    optical = _optical_property(sk.optical.database.OpticalDatabaseGenericScattererRust)

    with pytest.raises(ValueError, match="width_fwhm_m must be nonzero"):
        sk.constituent.GaussianHeightExtinction(
            optical_property=optical,
            altitudes_m=altitudes_m,
            height_m=12500.0,
            width_fwhm_m=0.0,
            vertical_optical_depth=0.1,
            vertical_optical_depth_wavel_nm=550,
            lognormal_median_radius=np.full_like(altitudes_m, 105.0),
        )

    # Entirely above the grid: the profile cannot be normalized
    cloud = sk.constituent.GaussianHeightExtinction(
        optical_property=optical,
        altitudes_m=altitudes_m,
        height_m=400000.0,
        width_fwhm_m=1000.0,
        vertical_optical_depth=0.1,
        vertical_optical_depth_wavel_nm=550,
        lognormal_median_radius=np.full_like(altitudes_m, 105.0),
    )
    with pytest.raises(ValueError, match="has no area on the altitude grid"):
        _run_atmosphere(cloud)


@pytest.mark.parametrize(
    ("height_m", "width_fwhm_m"),
    [(10000.0, 3000.0), (15000.0, 3000.0), (15000.0, 2500.0), (2000.0, 500.0)],
)
@pytest.mark.parametrize("optical", ["mie", "henyey_greenstein"])
def test_gaussian_height_without_background_scatterer(optical, height_m, width_fwhm_m):
    """
    Narrow profiles underflow far from the peak, which must not raise or give
    non-finite weighting functions
    """
    altitudes_m = np.arange(0, 65001, 1000.0)
    config = sk.Config()
    geometry = sk.Geometry1D(
        0.6,
        0,
        6372000,
        altitudes_m,
        sk.InterpolationMethod.LinearInterpolation,
        sk.GeometryType.Spherical,
    )
    viewing_geo = sk.ViewingGeometry()
    viewing_geo.add_ray(sk.TangentAltitudeSolar(height_m, 0, 200000, 0.6))

    if optical == "mie":
        optical_property = _optical_property(
            sk.optical.database.OpticalDatabaseGenericScattererRust
        )
        kwargs = {"lognormal_median_radius": np.full_like(altitudes_m, 105.0)}
    else:
        optical_property = sk.optical.HenyeyGreenstein.from_parameters(
            wavelength_nm=np.array([400.0, 800.0]),
            xs_total=np.array([1e-12, 1e-12]),
            ssa=np.array([0.99, 0.99]),
            g=np.array([0.7, 0.7]),
        )
        kwargs = {}

    def radiance(cls, calculate_derivatives):
        atmosphere = sk.Atmosphere(
            geometry,
            config,
            wavelengths_nm=np.array([550.0, 700.0]),
            calculate_derivatives=calculate_derivatives,
        )
        atmosphere["cloud"] = cls(
            optical_property=optical_property,
            altitudes_m=altitudes_m,
            height_m=height_m,
            width_fwhm_m=width_fwhm_m,
            vertical_optical_depth=0.1,
            vertical_optical_depth_wavel_nm=550,
            **kwargs,
        )
        return sk.Engine(config, geometry, viewing_geo).calculate_radiance(atmosphere)

    result = radiance(sk.constituent.GaussianHeightExtinction, True)
    reference = radiance(ReferenceGaussianHeightExtinction, False)

    np.testing.assert_allclose(
        result["radiance"].to_numpy(), reference["radiance"].to_numpy(), rtol=1e-10
    )
    for parameter in PROFILE_PARAMETERS:
        assert np.isfinite(result[f"wf_cloud_{parameter}"].to_numpy()).all()


def test_gaussian_height_copies_altitude_grid():
    altitudes_m = np.arange(0, 65001, 1000.0)
    cloud = _constituent(
        sk.constituent.GaussianHeightExtinction,
        sk.optical.database.OpticalDatabaseGenericScattererRust,
        altitudes_m,
    )
    _run_atmosphere(cloud)
    before = cloud.number_density.copy()

    altitudes_m *= 0.5
    _run_atmosphere(cloud)
    np.testing.assert_array_equal(cloud.number_density, before)
    np.testing.assert_array_equal(cloud._altitudes_m, np.arange(0, 65001, 1000.0))
