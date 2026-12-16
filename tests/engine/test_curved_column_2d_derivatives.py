"""Derivatives of MultipleScatterSource.CurvedColumn in Geometry2D: native
JVP and VJP products, the Jacobian, and central differences.

See docs/specs/2026-12-10-curved-column-2d-derivatives-design.md.
"""

from __future__ import annotations

import numpy as np
import pytest
import sasktran2 as sk
import xarray as xr

EARTH_RADIUS_M = 6_372_000.0
ALTITUDES_M = np.arange(0.0, 40_001.0, 4_000.0)
HORIZONTAL = np.linspace(-0.25, 0.25, 6)
WAVELENGTHS_NM = np.array([510.0, 690.0])
NUM_MOMENTS = 6
# [horizontal, altitude], as the atmosphere's rows (altitude fastest)
_H, _Z = np.meshgrid(HORIZONTAL, ALTITUDES_M, indexing="ij")


# curved-column levels off the atmosphere's altitudes (levels="coarse")
COARSE_LEVELS_M = np.array([0.0, 6_000.0, 13_000.0, 22_000.0, 31_000.0, 40_000.0])


def _config(num_stokes=1, delta_m_scaling=False, num_threads=1, levels=None):
    config = sk.Config()
    if levels == "coarse":
        config.curved_column_altitude_grid_m = COARSE_LEVELS_M
    config.num_threads = num_threads
    config.num_stokes = num_stokes
    config.num_streams = 4
    config.num_singlescatter_moments = NUM_MOMENTS
    config.num_sza = 4
    config.single_scatter_source = sk.SingleScatterSource.Exact
    config.multiple_scatter_source = sk.MultipleScatterSource.CurvedColumn
    config.delta_m_scaling = delta_m_scaling
    return config


def _geometry():
    return sk.Geometry2D(0.55, 0.15, EARTH_RADIUS_M, ALTITUDES_M, HORIZONTAL)


def _viewing_geometry():
    viewing = sk.ViewingGeometry()
    viewing.add_ray(sk.GroundViewingSolar(0.55, 0.35, 0.72, 100_000.0))
    viewing.add_ray(sk.TangentAltitudeSolar(11_000.0, -0.4, 100_000.0, 0.55))
    viewing.add_ray(sk.TangentAltitudeSolar(21_000.0, 2.6, 100_000.0, 0.55))
    return viewing


def _atmosphere(geometry, config, *, calculate_derivatives=False, shift=None):
    """Optics that vary along the plane: extinction, ssa and the asymmetry
    of a forward-peaked phase function (so that delta-M has something to
    remove); shift maps storage names to additive perturbations
    [horizontal, altitude]."""
    atmosphere = sk.Atmosphere(
        geometry,
        config,
        wavelengths_nm=WAVELENGTHS_NM,
        calculate_derivatives=calculate_derivatives,
    )
    profile = np.exp(-_Z / 7_600.0) * (1.0 + 0.3 * np.sin(4.0 * _H))
    atmosphere.storage.total_extinction[:] = (
        3.0e-5 * profile.ravel()[:, np.newaxis] + 2.0e-9
    ) * np.array([0.9, 1.1])[np.newaxis, :]
    atmosphere.storage.ssa[:] = (
        0.86 + 0.04 * np.exp(-_Z / 14_000.0) - 0.05 * _H
    ).ravel()[:, np.newaxis] - np.array([0.0, 0.015])[np.newaxis, :]
    g = (0.6 + 0.2 * _H).ravel()
    for degree in range(NUM_MOMENTS):
        atmosphere.leg_coeff.a1[degree] = ((2 * degree + 1) * g**degree)[:, np.newaxis]
    # one order that is zero everywhere
    atmosphere.leg_coeff.a1[3] = 0.0
    if config.num_stokes == 3:
        atmosphere.leg_coeff.a2[2] = 3.0
        atmosphere.leg_coeff.a3[2] = 0.4
        atmosphere.leg_coeff.b1[2] = -np.sqrt(6.0) / 2.0
    atmosphere.surface.albedo[:] = 0.12
    for name, values in (shift or {}).items():
        if name == "extinction":
            atmosphere.storage.total_extinction[:] += values.reshape(-1, 1)
        elif name == "ssa":
            atmosphere.storage.ssa[:] += values.reshape(-1, 1)
        elif name == "albedo":
            atmosphere.surface.albedo[:] += values
        else:
            index = int(name.split("_")[-1])
            atmosphere.storage.leg_coeff[index] += values.reshape(-1, 1)
    return atmosphere


def _linearization(
    num_stokes, delta_m_scaling, num_threads=1, threading_model=None, levels=None
):
    config = _config(num_stokes, delta_m_scaling, num_threads, levels)
    if threading_model is not None:
        config.threading_model = threading_model
    geometry = _geometry()
    atmosphere = _atmosphere(geometry, config, calculate_derivatives=True)
    engine = sk.Engine(config, geometry, _viewing_geometry())
    return config, geometry, engine, engine.linearize(atmosphere)


def _tangent(linearization, num_stokes):
    """A tangent on extinction, ssa, the albedo and three moments (as in
    test_curved_column_derivatives), varying along the plane."""
    stack = 4 if num_stokes == 3 else 1
    first = f"leg_coeff_{2 * stack}"
    second = "leg_coeff_9" if num_stokes == 3 else "leg_coeff_3"
    truncation = f"leg_coeff_{4 * stack}"
    names = ["extinction", "ssa", first, second, truncation, "albedo"]
    tangent = linearization.tangent_template[names]
    ramp = np.linspace(-1.0, 1.0, ALTITUDES_M.size)[np.newaxis, :]
    across = np.cos(5.0 * _H)
    tangent["extinction"].data[:] = (
        0.08 * 3.0e-5 * np.exp(-_Z / 7_600.0) * (1.0 + 0.5 * across)
    )
    tangent["ssa"].data[:] = 0.015 * ramp + 0.01 * across
    tangent[first].data[:] = 0.06 * ramp * across + 0.02
    tangent[second].data[:] = -0.03 * ramp + 0.02 * np.sin(3.0 * _H)
    tangent[truncation].data[:] = 0.04 + 0.02 * ramp * across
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


@pytest.mark.parametrize("levels", [None, "coarse"])
@pytest.mark.parametrize("delta_m_scaling", [False, True])
@pytest.mark.parametrize("num_stokes", [1, 3])
def test_native_products_match_jacobian_and_finite_differences(
    num_stokes, delta_m_scaling, levels
):
    config, geometry, engine, linearization = _linearization(
        num_stokes, delta_m_scaling, levels=levels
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

    # both products against the weighting functions.  The Jacobian comes
    # from adjoint solves, the JVP from tangent solves: they agree to the
    # solver tolerance (1e-10) of each Stokes component's largest value.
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


@pytest.mark.parametrize(
    "threading_model",
    [sk.ThreadingModel.Wavelength, sk.ThreadingModel.Source],
)
def test_threaded_jacobian_matches_one_thread(threading_model):
    _, _, _, reference = _linearization(1, True)
    _, _, _, threaded = _linearization(
        1, True, num_threads=3, threading_model=threading_model
    )
    for name in ("extinction", "ssa", "albedo"):
        xr.testing.assert_allclose(
            threaded.jacobian[name], reference.jacobian[name], rtol=1e-9, atol=1e-16
        )


@pytest.mark.parametrize("num_threads", [1, 2])
def test_vjp_reuses_the_radiance_only_of_its_atmosphere(num_threads):
    # A VJP reuses the tables its linearization's radiance left, and only
    # those of the same atmosphere state: after an in-place change marked
    # with mark_changed(), one engine's prepared linearizations and VJPs
    # match those of fresh engines.  With two threads each wavelength keeps
    # a slot and is reused; with one, the two wavelengths share it and are
    # recomputed.
    config = _config(num_threads=num_threads)
    geometry = _geometry()
    viewing = _viewing_geometry()
    names = ("extinction", "ssa", "albedo")
    engine = sk.Engine(config, geometry, viewing)
    atmosphere = _atmosphere(geometry, config, calculate_derivatives=True)
    base = atmosphere.storage.total_extinction.copy()
    gradients = []
    for scale in (1.0, 1.3):
        atmosphere.storage.total_extinction[:] = scale * base
        atmosphere.mark_changed()
        linearization = engine.linearize(atmosphere, prepare_parameters=names)
        # the prepared value comes from a JVP with a zero tangent
        zero = linearization.jvp(linearization.tangent_template[list(names)])
        assert float(np.abs(zero).max()) == 0.0
        cotangent = xr.ones_like(linearization.value)
        gradient = linearization.vjp(cotangent, parameters=names)

        reference_atmosphere = _atmosphere(geometry, config, calculate_derivatives=True)
        reference_atmosphere.storage.total_extinction[:] = scale * base
        reference = sk.Engine(config, geometry, viewing).linearize(reference_atmosphere)
        reference_gradient = reference.vjp(cotangent, parameters=names)
        xr.testing.assert_allclose(
            linearization.value, reference.value, rtol=1e-12, atol=0.0
        )
        for name in names:
            scale_of = float(np.abs(reference_gradient[name]).max())
            xr.testing.assert_allclose(
                gradient[name], reference_gradient[name], atol=1e-12 * scale_of
            )
        gradients.append(gradient)
    # the change matters
    assert not np.allclose(gradients[0]["extinction"], gradients[1]["extinction"])


def test_uniform_jacobian_sums_to_geometry1d():
    # A horizontally uniform 2D atmosphere: moving every horizontal position
    # together is moving the 1D level.  Measured: 0.03 % of the largest
    # extinction and ssa weighting function, 0.4 % in the albedo one (the
    # columns sit at other solar zenith angles than in 1D).
    config = _config()
    config.num_sza = 2
    geometry = sk.Geometry2D(
        0.55, 0.15, EARTH_RADIUS_M, ALTITUDES_M, np.linspace(-0.4, 0.4, 9)
    )
    one_d = sk.Geometry1D(
        0.55,
        0.15,
        EARTH_RADIUS_M,
        ALTITUDES_M,
        sk.InterpolationMethod.LinearInterpolation,
        sk.GeometryType.Spherical,
    )
    viewing = sk.ViewingGeometry()
    viewing.add_ray(sk.TangentAltitudeSolar(11_000.0, -0.4, 100_000.0, 0.55))
    viewing.add_ray(sk.TangentAltitudeSolar(25_000.0, 0.6, 100_000.0, 0.55))

    def jacobian(geo):
        atmosphere = sk.Atmosphere(
            geo, config, wavelengths_nm=WAVELENGTHS_NM, calculate_derivatives=True
        )
        rows = atmosphere.storage.total_extinction.shape[0] // ALTITUDES_M.size
        profile = np.tile(np.exp(-ALTITUDES_M / 7_600.0), rows)[:, np.newaxis]
        atmosphere.storage.total_extinction[:] = 3.0e-5 * profile + 2.0e-9
        atmosphere.storage.ssa[:] = 0.9
        for degree in range(NUM_MOMENTS):
            atmosphere.leg_coeff.a1[degree] = (2 * degree + 1) * 0.6**degree
        atmosphere.surface.albedo[:] = 0.2
        return sk.Engine(config, geo, viewing).calculate_radiance(atmosphere)

    two = jacobian(geometry)
    one = jacobian(one_d)
    for name in ("wf_extinction", "wf_ssa"):
        summed = two[name].sum("horizontal_angle")
        scale = float(np.abs(one[name]).max())
        np.testing.assert_allclose(
            summed.transpose(*one[name].dims).values,
            one[name].values,
            atol=2e-3 * scale,
        )
    np.testing.assert_allclose(
        two["wf_albedo"].values, one["wf_albedo"].values, rtol=1e-2
    )
