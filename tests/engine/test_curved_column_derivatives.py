"""Derivatives of MultipleScatterSource.CurvedColumn (spec §5.8, gates D2 and
D3): native JVP and VJP products and the weighting functions, also with
curved_column_forcing_order."""

from __future__ import annotations

import numpy as np
import pytest
import sasktran2 as sk
import xarray as xr
from sasktran2.test_util.wf import numeric_wf, validate_wf

EARTH_RADIUS_M = 6_372_000.0
ALTITUDES_M = np.arange(0.0, 40_001.0, 4_000.0)
WAVELENGTHS_NM = np.array([510.0, 690.0])
NUM_MOMENTS = 6


# curved-column levels off the atmosphere's altitudes (levels="coarse")
COARSE_LEVELS_M = np.array([0.0, 6_000.0, 13_000.0, 22_000.0, 31_000.0, 40_000.0])


def _config(
    num_stokes=1, delta_m_scaling=False, num_threads=1, levels=None, forcing_order=0
):
    config = sk.Config()
    config.curved_column_forcing_order = forcing_order
    if levels == "coarse":
        config.curved_column_altitude_grid_m = COARSE_LEVELS_M
    config.num_threads = num_threads
    config.num_stokes = num_stokes
    config.num_streams = 4
    config.num_singlescatter_moments = NUM_MOMENTS
    config.num_sza = 2
    config.single_scatter_source = sk.SingleScatterSource.Exact
    config.multiple_scatter_source = sk.MultipleScatterSource.CurvedColumn
    config.delta_m_scaling = delta_m_scaling
    return config


def _geometry(cos_sza=0.55):
    return sk.Geometry1D(
        cos_sza=cos_sza,
        solar_azimuth=0.15,
        earth_radius_m=EARTH_RADIUS_M,
        altitude_grid_m=ALTITUDES_M,
        interpolation_method=sk.InterpolationMethod.LinearInterpolation,
        geometry_type=sk.GeometryType.Spherical,
    )


def _viewing_geometry(cos_sza=0.55):
    viewing = sk.ViewingGeometry()
    viewing.add_ray(
        sk.GroundViewingSolar(
            cos_sza=cos_sza,
            relative_azimuth=0.35,
            cos_viewing_zenith=0.72,
            observer_altitude_m=100_000.0,
        )
    )
    viewing.add_ray(
        sk.TangentAltitudeSolar(
            tangent_altitude_m=11_000.0,
            relative_azimuth=-0.4,
            observer_altitude_m=100_000.0,
            cos_sza=cos_sza,
        )
    )
    return viewing


def _atmosphere(geometry, config, *, calculate_derivatives=False, shift=None):
    """Low-level atmosphere with a forward-peaked phase function, so that
    delta-M has something to remove; shift maps storage names to additive
    perturbations."""
    atmosphere = sk.Atmosphere(
        geometry,
        config,
        wavelengths_nm=WAVELENGTHS_NM,
        calculate_derivatives=calculate_derivatives,
    )
    altitude_factor = np.exp(-ALTITUDES_M / 7_600.0)[:, np.newaxis]
    spectral_factor = np.array([0.9, 1.1])[np.newaxis, :]
    atmosphere.storage.total_extinction[:] = (
        3.0e-5 * altitude_factor + 2.0e-9
    ) * spectral_factor
    atmosphere.storage.ssa[:] = (
        0.86 + 0.04 * np.exp(-ALTITUDES_M / 14_000.0)[:, np.newaxis]
    ) - np.array([0.0, 0.015])[np.newaxis, :]
    g = 0.6
    for degree in range(NUM_MOMENTS):
        atmosphere.leg_coeff.a1[degree] = (2 * degree + 1) * g**degree
    # one order that is zero everywhere
    atmosphere.leg_coeff.a1[3] = 0.0
    if config.num_stokes == 3:
        atmosphere.leg_coeff.a2[2] = 3.0
        atmosphere.leg_coeff.a3[2] = 0.4
        atmosphere.leg_coeff.b1[2] = -np.sqrt(6.0) / 2.0
    atmosphere.surface.albedo[:] = 0.12
    for name, values in (shift or {}).items():
        if name == "extinction":
            atmosphere.storage.total_extinction[:] += values[:, np.newaxis]
        elif name == "ssa":
            atmosphere.storage.ssa[:] += values[:, np.newaxis]
        elif name == "albedo":
            atmosphere.surface.albedo[:] += values
        else:
            index = int(name.split("_")[-1])
            atmosphere.storage.leg_coeff[index] += values[:, np.newaxis]
    return atmosphere


def _linearization(
    num_stokes,
    delta_m_scaling,
    num_threads=1,
    threading_model=None,
    levels=None,
    forcing_order=0,
    cos_sza=0.55,
):
    config = _config(num_stokes, delta_m_scaling, num_threads, levels, forcing_order)
    if threading_model is not None:
        config.threading_model = threading_model
    geometry = _geometry(cos_sza)
    atmosphere = _atmosphere(geometry, config, calculate_derivatives=True)
    engine = sk.Engine(config, geometry, _viewing_geometry(cos_sza))
    return config, geometry, engine, engine.linearize(atmosphere)


def _tangent(linearization, num_stokes):
    """A tangent on extinction, ssa, the albedo and three moments: a1 of
    order 2 (leg_coeff_2 or 8), a2 of order 2 (vector) or the a1 of order 3
    that is zero everywhere (scalar), and a1 of order num_streams = 4, which
    sets the delta-M fraction f."""
    stack = 4 if num_stokes == 3 else 1
    first = f"leg_coeff_{2 * stack}"
    second = "leg_coeff_9" if num_stokes == 3 else "leg_coeff_3"
    truncation = f"leg_coeff_{4 * stack}"
    names = ["extinction", "ssa", first, second, truncation, "albedo"]
    tangent = linearization.tangent_template[names]
    tangent["extinction"].data[:] = 0.08 * 3.0e-5 * np.exp(-ALTITUDES_M / 7_600.0)
    tangent["ssa"].data[:] = np.linspace(-0.015, 0.02, ALTITUDES_M.size)
    tangent[first].data[:] = np.linspace(-0.05, 0.08, ALTITUDES_M.size)
    tangent[second].data[:] = np.linspace(0.04, -0.03, ALTITUDES_M.size)
    tangent[truncation].data[:] = np.linspace(0.06, 0.02, ALTITUDES_M.size)
    tangent["albedo"].data[:] = 0.05
    return tangent, names


def _apply(jacobian, tangent, names, value_dims):
    """Jacobian times tangent, summed over the parameter dimensions."""
    total = 0
    for name in names:
        product = jacobian[name] * tangent[name]
        total = total + product.sum([d for d in product.dims if d not in value_dims])
    return total


def test_reports_native_linearization_backends():
    _, _, _, linearization = _linearization(1, False)
    assert linearization.backends == {
        "jvp": sk.LinearizationBackend.Native,
        "vjp": sk.LinearizationBackend.Native,
    }


# forcing_order and cos_sza: at 88 degrees some of the solar zenith angles the
# forcing polynomials are fitted at are in the planet's shadow or below the
# horizon
SHIFTED = [(0, 0.55), (4, 0.55), (3, np.cos(np.radians(88.0)))]


@pytest.mark.parametrize(("forcing_order", "cos_sza"), SHIFTED)
@pytest.mark.parametrize("levels", [None, "coarse"])
@pytest.mark.parametrize("delta_m_scaling", [False, True])
@pytest.mark.parametrize("num_stokes", [1, 3])
def test_native_products_match_jacobian_and_finite_differences(
    num_stokes, delta_m_scaling, levels, forcing_order, cos_sza
):
    config, geometry, engine, linearization = _linearization(
        num_stokes,
        delta_m_scaling,
        levels=levels,
        forcing_order=forcing_order,
        cos_sza=cos_sza,
    )
    tangent, names = _tangent(linearization, num_stokes)
    jvp = linearization.jvp(tangent)

    cotangent = xr.ones_like(linearization.value)
    cotangent.data[:] = np.linspace(0.35, 1.1, cotangent.size).reshape(cotangent.shape)
    gradient = linearization.vjp(cotangent, parameters=tuple(names))

    # adjoint identity
    lhs = float((jvp * cotangent).sum())
    rhs = float(sum((tangent[name] * gradient[name]).sum() for name in names))
    np.testing.assert_allclose(lhs, rhs, rtol=1.0e-10)

    # both products against the weighting functions: the weighting functions
    # come from adjoint solves, the JVP from tangent solves, so they agree to
    # the solver tolerance (1e-10) of the largest value (a small Stokes
    # component only to that absolutely)
    jacobian = linearization.jacobian
    xr.testing.assert_allclose(
        _apply(jacobian, tangent, names, jvp.dims).transpose(*jvp.dims),
        jvp,
        rtol=1.0e-9,
        atol=1.0e-10 * float(np.abs(jvp).max()),
    )
    for name in names:
        product = jacobian[name] * cotangent
        expected = product.sum([d for d in product.dims if d not in tangent[name].dims])
        xr.testing.assert_allclose(
            gradient[name].transpose(*expected.dims),
            expected,
            rtol=1.0e-9,
            atol=1.0e-10 * float(np.abs(expected).max()),
        )

    # and against central differences on rebuilt atmospheres
    epsilon = 1.0e-3
    perturbed = []
    for sign in (-1.0, 1.0):
        shift = {name: sign * epsilon * tangent[name].values for name in names}
        perturbed.append(
            engine.calculate_radiance(_atmosphere(geometry, config, shift=shift))
            .radiance.transpose(*jvp.dims)
            .values
        )
    finite_difference = (perturbed[1] - perturbed[0]) / (2.0 * epsilon)
    scale = np.abs(finite_difference).max()
    np.testing.assert_allclose(jvp.values, finite_difference, atol=2.0e-6 * scale)


@pytest.mark.parametrize("scale", [1e-20, 1e16])
@pytest.mark.parametrize("forcing_order", [0, 4])
@pytest.mark.parametrize("num_stokes", [1, 3])
def test_jvp_is_linear_in_the_tangent(num_stokes, forcing_order, scale):
    # the size of a tangent depends on the parameter's units
    _, _, _, linearization = _linearization(
        num_stokes, False, forcing_order=forcing_order, cos_sza=0.17
    )
    tangent, _ = _tangent(linearization, num_stokes)
    expected = linearization.jvp(tangent).to_numpy()
    actual = linearization.jvp(tangent * scale).to_numpy() / scale
    np.testing.assert_allclose(
        actual, expected, rtol=0, atol=1e-10 * np.abs(expected).max()
    )


def test_raw_storage_changes_are_not_reused():
    """Raw storage changed in place leaves the revision at 0: the source
    must recompute rather than reuse the tables of the last calculation."""
    config = _config(num_threads=2)
    config.threading_model = sk.ThreadingModel.Wavelength
    geometry = _geometry()
    atmosphere = _atmosphere(geometry, config, calculate_derivatives=True)
    engine = sk.Engine(config, geometry, _viewing_geometry())
    before = engine.calculate_radiance(atmosphere)["radiance"].to_numpy()
    assert atmosphere.revision == 0
    atmosphere.storage.ssa[:] *= 0.5
    value = engine.linearize(atmosphere).value.to_numpy()
    fresh = engine.calculate_radiance(atmosphere)["radiance"].to_numpy()
    assert not np.allclose(value, before, rtol=1e-3)
    np.testing.assert_allclose(value, fresh, rtol=1e-10)


@pytest.mark.parametrize(
    "threading_model",
    [sk.ThreadingModel.Wavelength, sk.ThreadingModel.Source],
)
@pytest.mark.parametrize("num_stokes", [1, 3])
@pytest.mark.parametrize("forcing_order", [0, 4])
def test_threaded_native_products_match_one_thread(
    threading_model, num_stokes, forcing_order
):
    _, _, _, reference = _linearization(num_stokes, True, forcing_order=forcing_order)
    _, _, _, threaded = _linearization(
        num_stokes,
        True,
        num_threads=2,
        threading_model=threading_model,
        forcing_order=forcing_order,
    )
    tangent, names = _tangent(reference, num_stokes)
    xr.testing.assert_allclose(
        threaded.jvp(tangent), reference.jvp(tangent), rtol=1.0e-12, atol=0
    )
    cotangent = xr.ones_like(reference.value)
    cotangent.data[:] = np.linspace(-0.4, 1.3, cotangent.size).reshape(cotangent.shape)
    expected = reference.vjp(cotangent, parameters=tuple(names))
    actual = threaded.vjp(cotangent, parameters=tuple(names))
    # Source threads add up the lines of sight in a different order. With the
    # forcing polynomial of degree 4 the terms nearly cancel at this solar
    # zenith angle, which magnifies the rounding to 1e-12 of the largest value.
    noise = 1.0e-10 if forcing_order else 0.0
    for name in names:
        xr.testing.assert_allclose(
            actual[name],
            expected[name],
            rtol=1.0e-12,
            atol=noise * float(abs(expected[name]).max()),
        )


@pytest.mark.parametrize("forcing_order", [0, 4])
@pytest.mark.parametrize("num_stokes", [1, 3])
def test_prepared_linearization_matches_a_fresh_one(num_stokes, forcing_order):
    # A prepared linearization computes its value from a zero tangent, and
    # its VJP reuses that radiance (until the atmosphere changes; see
    # test_curved_column_2d_derivatives for a change).
    config, geometry, engine, reference = _linearization(
        num_stokes, True, forcing_order=forcing_order
    )
    tangent, names = _tangent(reference, num_stokes)
    atmosphere = _atmosphere(geometry, config, calculate_derivatives=True)
    prepared = sk.Engine(config, geometry, _viewing_geometry()).linearize(
        atmosphere, prepare_parameters=tuple(names)
    )
    xr.testing.assert_allclose(prepared.value, reference.value, rtol=1e-12, atol=0)
    cotangent = xr.ones_like(reference.value)
    cotangent.data[:] = np.linspace(-0.4, 1.3, cotangent.size).reshape(cotangent.shape)
    expected = reference.vjp(cotangent, parameters=tuple(names))
    actual = prepared.vjp(cotangent, parameters=tuple(names))
    for name in names:
        xr.testing.assert_allclose(actual[name], expected[name], rtol=1.0e-12, atol=0)
    xr.testing.assert_allclose(
        prepared.jvp(tangent), reference.jvp(tangent), rtol=1.0e-12, atol=0
    )


def _scalar_atmosphere_numeric(engine, atmosphere, values, wf_name, change):
    """Central differences of every element of values (one wavelength)."""
    result = numeric_wf(values, change, engine, atmosphere, wf_name)
    return result[wf_name], result[wf_name + "_numeric"]


@pytest.mark.parametrize("forcing_order", [0, 4])
@pytest.mark.parametrize("num_stokes", [1, 3])
def test_weighting_functions_match_finite_differences(num_stokes, forcing_order):
    config = _config(num_stokes, forcing_order=forcing_order)
    geometry = _geometry()
    atmosphere = sk.test_util.scenarios.default_pure_scattering_atmosphere(
        config, geometry, 0.8, albedo=0.3
    )
    engine = sk.Engine(config, geometry, _viewing_geometry())

    # The coefficients of the forcing polynomials cancel, which leaves noise of
    # 1e-12 in the radiance here: the steps in the small extinctions at the top
    # must be larger (the differences' error falls with 1 / step).
    analytic, numeric = _scalar_atmosphere_numeric(
        engine,
        atmosphere,
        atmosphere.storage.total_extinction[:, 0],
        "wf_extinction",
        1e-4 if forcing_order == 0 else 1e-3,
    )
    validate_wf(analytic, numeric, decimal=5 if forcing_order == 0 else 4)

    analytic, numeric = _scalar_atmosphere_numeric(
        engine, atmosphere, atmosphere.storage.ssa[:, 0], "wf_ssa", 1e-5
    )
    validate_wf(analytic, numeric, decimal=6)

    # a1 of order 2 and (vector) a2 and b1 of order 2, and a zero moment
    indices = [2, 1] if num_stokes == 1 else [8, 9, 11, 4]
    for index in indices:
        radiance = engine.calculate_radiance(atmosphere)
        values = atmosphere.storage.leg_coeff[index, :, 0]
        fd = np.zeros_like(radiance[f"wf_leg_coeff_{index}"].values)
        for j in range(values.size):
            values[j] += 1e-4
            above = engine.calculate_radiance(atmosphere)["radiance"].values
            values[j] -= 2e-4
            below = engine.calculate_radiance(atmosphere)["radiance"].values
            values[j] += 1e-4
            fd[j] = (above - below) / 2e-4
        validate_wf(
            radiance[f"wf_leg_coeff_{index}"],
            xr.zeros_like(radiance[f"wf_leg_coeff_{index}"]) + fd,
            decimal=6,
        )

    radiance = engine.calculate_radiance(atmosphere)
    atmosphere.surface.albedo[:] += 1e-5
    above = engine.calculate_radiance(atmosphere)["radiance"]
    atmosphere.surface.albedo[:] -= 2e-5
    below = engine.calculate_radiance(atmosphere)["radiance"]
    atmosphere.surface.albedo[:] += 1e-5
    np.testing.assert_allclose(
        radiance["wf_albedo"].values,
        ((above - below) / 2e-5).values,
        rtol=1e-6,
        atol=1e-9 * float(np.abs(radiance["radiance"]).max()),
    )


@pytest.mark.parametrize("delta_m_scaling", [False, True])
@pytest.mark.parametrize("num_stokes", [1, 3])
def test_constituent_weighting_functions(num_stokes, delta_m_scaling):
    # Scattering groups: Rayleigh and an aerosol, whose number density
    # derivative carries d_leg_coeff (and with delta-M d_f).
    config = _config(num_stokes, delta_m_scaling)
    config.num_singlescatter_moments = 16
    config.num_streams = 8
    geometry = _geometry()
    atmosphere = sk.Atmosphere(
        geometry, config, wavelengths_nm=np.array([500.0]), calculate_derivatives=True
    )
    sk.climatology.us76.add_us76_standard_atmosphere(atmosphere)
    atmosphere["rayleigh"] = sk.constituent.Rayleigh()
    atmosphere["aerosol"] = sk.test_util.scenarios.test_aerosol_constituent(ALTITUDES_M)
    # Where a constituent's extinction is exactly zero its weighting function
    # has a kink that every source shows (one-sided differences disagree with
    # it by 2e-4 with single scatter alone), so keep the aerosol positive.
    extinction = atmosphere["aerosol"].extinction_per_m
    extinction[:] = np.maximum(extinction, 1.0e-9)
    atmosphere.surface.albedo[:] = 0.2
    engine = sk.Engine(config, geometry, _viewing_geometry())

    result = numeric_wf(
        atmosphere["aerosol"].extinction_per_m,
        1e-4,
        engine,
        atmosphere,
        "wf_aerosol_extinction",
    )
    validate_wf(
        result["wf_aerosol_extinction"],
        result["wf_aerosol_extinction_numeric"],
        wf_dim="aerosol_altitude",
        decimal=5,
    )


@pytest.mark.parametrize("forcing_order", [0, 4])
@pytest.mark.parametrize("num_stokes", [1, 3])
def test_brdf_weighting_functions(num_stokes, forcing_order):
    # Spec gate B4: a MODIS surface (all three kernels, not Lambertian), its
    # weighting functions, an atmospheric one through the reflected direct
    # beam, and the native products, which use the VJP path.
    wavelengths = np.array([500.0, 600.0])
    config = _config(num_stokes, forcing_order=forcing_order)
    config.num_singlescatter_moments = 16
    config.num_streams = 8
    geometry = _geometry()
    atmosphere = sk.Atmosphere(
        geometry, config, wavelengths_nm=wavelengths, calculate_derivatives=True
    )
    sk.climatology.us76.add_us76_standard_atmosphere(atmosphere)
    atmosphere["rayleigh"] = sk.constituent.Rayleigh()
    atmosphere["aerosol"] = sk.test_util.scenarios.test_aerosol_constituent(ALTITUDES_M)
    extinction = atmosphere["aerosol"].extinction_per_m
    extinction[:] = np.maximum(extinction, 1.0e-9)
    atmosphere["surface"] = sk.constituent.MODIS(
        isotropic=np.array([0.1, 0.12]),
        volumetric=np.array([0.05, 0.06]),
        geometric=np.array([0.02, 0.025]),
        wavelengths_nm=wavelengths,
    )
    engine = sk.Engine(config, geometry, _viewing_geometry())
    # larger steps with the forcing polynomials, as in
    # test_weighting_functions_match_finite_differences
    change = 1e-4 if forcing_order == 0 else 1e-2

    for kernel in ("isotropic", "volumetric", "geometric"):
        result = numeric_wf(
            getattr(atmosphere["surface"], kernel),
            change,
            engine,
            atmosphere,
            f"wf_surface_{kernel}",
        )
        # the radiance is linear in the kernel weights: the difference is
        # the solver's rounding (up to 2e-8 of a Q weighting function on
        # macOS, 1e-9 on Linux)
        validate_wf(
            result[f"wf_surface_{kernel}"],
            result[f"wf_surface_{kernel}_numeric"],
            wf_dim="surface_wavelength",
            decimal=7 if forcing_order == 0 else 6,
        )
    result = numeric_wf(extinction, change, engine, atmosphere, "wf_aerosol_extinction")
    validate_wf(
        result["wf_aerosol_extinction"],
        result["wf_aerosol_extinction_numeric"],
        wf_dim="aerosol_altitude",
        decimal=5 if forcing_order == 0 else 4,
    )

    linearization = engine.linearize(atmosphere)
    names = ["surface_isotropic", "surface_volumetric", "surface_geometric"]
    tangent = linearization.tangent_template[names]
    for i, name in enumerate(names):
        tangent[name].data[:] = np.linspace(0.02, -0.01, tangent[name].size) + 0.01 * i
    jvp = linearization.jvp(tangent)
    cotangent = xr.ones_like(linearization.value)
    cotangent.data[:] = np.linspace(0.35, 1.1, cotangent.size).reshape(cotangent.shape)
    gradient = linearization.vjp(cotangent, parameters=tuple(names))
    lhs = float((jvp * cotangent).sum())
    rhs = float(sum((tangent[name] * gradient[name]).sum() for name in names))
    np.testing.assert_allclose(lhs, rhs, rtol=1.0e-10)
    xr.testing.assert_allclose(
        _apply(linearization.jacobian, tangent, names, jvp.dims).transpose(*jvp.dims),
        jvp,
        rtol=1.0e-9,
        atol=1.0e-14,
    )
