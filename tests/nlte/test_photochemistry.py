from __future__ import annotations

import numpy as np
import pytest
import sasktran2 as sk
import xarray as xr
from sasktran2.database.hitran_line import HITRANLineDatabase

K_BOLTZMANN = 1.380649e-23


def _has_local_o2_hitran_cache():
    db = HITRANLineDatabase()
    return (db._db_root / "O2.data").exists() and (db._db_root / "O2.header").exists()


needs_o2_lines = pytest.mark.skipif(
    not _has_local_o2_hitran_cache(), reason="HITRAN O2 lines are not available"
)

ALTITUDES = np.arange(0.0, 120_001.0, 2_000.0)
COS_SZA = 0.6


def _state():
    z_km = ALTITUDES / 1e3
    temperature = 240.0 - 50.0 * np.exp(-(((z_km - 88.0) / 12.0) ** 2))
    pressure = 101325.0 * np.exp(-z_km / 7.0)
    return temperature, pressure, pressure / (K_BOLTZMANN * temperature)


def _o3_vmr():
    z_km = ALTITUDES / 1e3
    return 8e-6 * np.exp(-(((z_km - 32.0) / 10.0) ** 2)) + 1e-6 * np.exp(
        -(((z_km - 90.0) / 5.0) ** 2)
    )


def _atmosphere(emission_source=sk.EmissionSource.VolumeEmissionRate, absorbers=True):
    config = sk.Config()
    config.emission_source = emission_source
    config.single_scatter_source = sk.SingleScatterSource.NoSource
    geometry = sk.Geometry1D(
        COS_SZA,
        0.0,
        6_372_000.0,
        ALTITUDES,
        sk.InterpolationMethod.LinearInterpolation,
        sk.GeometryType.Spherical,
    )
    atmosphere = sk.Atmosphere(
        geometry, config, wavelengths_nm=np.arange(758.0, 772.0, 0.0005)
    )
    temperature, pressure, _ = _state()
    atmosphere.temperature_k = temperature
    atmosphere.pressure_pa = pressure
    if absorbers:
        atmosphere["O3"] = sk.constituent.VMRAltitudeAbsorber(
            sk.optical.O3DBM(), ALTITUDES, _o3_vmr()
        )
        atmosphere["O2"] = sk.constituent.VMRAltitudeAbsorber(
            sk.optical.O2UV(), ALTITUDES, np.full(ALTITUDES.size, 0.2095)
        )
    return atmosphere, geometry, config


def _background(absorbers=False):
    z_km = ALTITUDES / 1e3
    atomic_oxygen = 4e17 * np.exp(-(((z_km - 95.0) / 8.0) ** 2)) + 1e10
    variables = {"O": ("altitude", atomic_oxygen)}
    if absorbers:
        air = _state()[2]
        variables["O2"] = ("altitude", 0.2095 * air)
        variables["O3"] = ("altitude", _o3_vmr() * air)
    return xr.Dataset(variables, coords={"altitude": ALTITUDES})


def _rates():
    mechanism = sk.nlte.Mechanism.bundled("oxygen")
    z_km = ALTITUDES / 1e3
    shape = 1.0 / (1.0 + np.exp(-(z_km - 50.0) / 5.0))
    rates = xr.Dataset(
        {name: ("altitude", 1e-5 * shape) for name in mechanism.rate_inputs},
        coords={"altitude": ALTITUDES},
    )
    return rates.assign(P_O1D_ION=("altitude", np.zeros(ALTITUDES.size)))


@needs_o2_lines
def test_populations_match_the_kinetics():
    atmosphere, _, _ = _atmosphere()
    solution = sk.nlte.add_photochemical_species(
        atmosphere, ["o2(b)"], cos_sza=COS_SZA, background=_background(), rates=_rates()
    )
    assert atmosphere["O2(b) emission"] is not None

    # The same solve, with the background assembled by hand.
    temperature, pressure, air = _state()
    mechanism = sk.nlte.Mechanism.bundled("oxygen")
    chemistry = xr.Dataset(
        {
            "temperature_k": ("altitude", temperature),
            "pressure_pa": ("altitude", pressure),
            "O2": ("altitude", 0.2095 * air),
            "O3": ("altitude", atmosphere["O3"].vmr * air),
            "N2": ("altitude", 0.7808 * air),
            "CO2": ("altitude", 4.2e-4 * air),
            "O(3P)": ("altitude", _background()["O"].to_numpy()),
        },
        coords={"altitude": ALTITUDES},
    )
    expected = sk.nlte.solve(mechanism, chemistry, _rates())
    # Log-space interpolation of the inputs changes them at round-off, which
    # the high vibrational levels amplify; their densities are near zero.
    np.testing.assert_allclose(
        solution["density"].to_numpy(),
        expected["density"].to_numpy(),
        rtol=1e-6,
        atol=1.0,
    )
    assert "J_O3_O1D_A0" in solution


@needs_o2_lines
def test_optically_thin_limb_radiance_is_the_ver_integral():
    # Absorbers only in the background, so the line of sight is transparent.
    atmosphere, geometry, config = _atmosphere(absorbers=False)
    solution = sk.nlte.add_photochemical_species(
        atmosphere,
        ["O2(b)"],
        cos_sza=COS_SZA,
        background=_background(absorbers=True),
        rates=_rates(),
    )
    viewing = sk.ViewingGeometry()
    tangent = 85_000.0
    viewing.add_ray(sk.TangentAltitudeSolar(tangent, 0.0, 600_000.0, COS_SZA))
    radiance = sk.Engine(config, geometry, viewing).calculate_radiance(atmosphere)
    band = float(radiance["radiance"].sum()) * 0.0005

    # The A band and its 1-1 hot band (O2(b, v=1) -> O2(X, v=1)).
    ver = (
        solution["photon_ver"]
        .sel(transition=["o2b0_a_band", "o2b1_x1"])
        .sum("transition")
        .to_numpy()
    )
    r_t = 6_372_000.0 + tangent
    s = np.linspace(-1_300e3, 1_300e3, 200_001)
    altitude = np.sqrt(r_t**2 + s**2) - 6_372_000.0
    expected = np.trapezoid(np.interp(altitude, ALTITUDES, ver, right=0.0), s)
    np.testing.assert_allclose(band, expected / (4.0 * np.pi), rtol=1e-3)


def test_missing_atomic_oxygen():
    atmosphere, _, _ = _atmosphere()
    with pytest.raises(ValueError, match=r"O\(3P\)"):
        sk.nlte.add_photochemical_species(
            atmosphere, ["O2(b)"], cos_sza=COS_SZA, rates=_rates()
        )


def test_unknown_and_pending_species():
    atmosphere, _, _ = _atmosphere()
    with pytest.raises(ValueError, match="available: O2\\(b\\)"):
        sk.nlte.add_photochemical_species(atmosphere, ["OH(v=8)"], cos_sza=COS_SZA)
    with pytest.raises(NotImplementedError, match="1.27 um"):
        sk.nlte.add_photochemical_species(atmosphere, ["O2(a)"], cos_sza=COS_SZA)


@needs_o2_lines
def test_warns_without_the_ver_emission_source():
    atmosphere, _, _ = _atmosphere(sk.EmissionSource.Standard)
    with pytest.warns(UserWarning, match="VolumeEmissionRate"):
        sk.nlte.add_photochemical_species(
            atmosphere,
            ["O2(b)"],
            cos_sza=COS_SZA,
            background=_background(),
            rates=_rates(),
        )


@needs_o2_lines
def test_rates_from_the_actinic_flux():
    atmosphere, _, _ = _atmosphere()
    coarse = np.arange(0.0, 120_001.0, 10_000.0)
    solution = sk.nlte.add_photochemical_species(
        atmosphere,
        ["O2(b)"],
        cos_sza=COS_SZA,
        background=_background(),
        actinic_flux=sk.photolysis.ActinicFlux(coarse),
    )
    np.testing.assert_allclose(solution["altitude"], coarse)
    o2b = solution["density"].sel(state="O2(b)")
    # Daytime O2(b): about 1e12-1e14 m^-3 through the mesosphere.
    assert np.all((o2b.sel(altitude=[50e3, 70e3, 90e3]) > 1e11).to_numpy())
    assert np.all((o2b.sel(altitude=[50e3, 70e3, 90e3]) < 1e15).to_numpy())
    assert float(solution["J_O2_EXC_B0"].sel(altitude=120e3)) > 0.0


@needs_o2_lines
@pytest.mark.parametrize(
    ("band", "window"), [("2-0", (625.0, 640.0)), ("2-1", (694.0, 704.0))]
)
def test_weak_bands_conserve_ver(band, window):
    z = np.arange(0.0, 120_001.0, 2_000.0)
    config = sk.Config()
    config.emission_source = sk.EmissionSource.VolumeEmissionRate
    config.single_scatter_source = sk.SingleScatterSource.NoSource
    geometry = sk.Geometry1D(
        0.6,
        0.0,
        6_372_000.0,
        z,
        sk.InterpolationMethod.LinearInterpolation,
        sk.GeometryType.Spherical,
    )
    step = 0.0005
    atmosphere = sk.Atmosphere(
        geometry, config, wavelengths_nm=np.arange(*window, step)
    )
    atmosphere.temperature_k = np.full(z.size, 200.0)
    atmosphere.pressure_pa = 101325.0 * np.exp(-z / 7000.0)
    ver = 1.0e9 * np.exp(-0.5 * ((z - 90e3) / 5e3) ** 2)
    atmosphere["band"] = sk.constituent.O2BandEmissionRate(z, ver, band=band)
    viewing = sk.ViewingGeometry()
    tangent = 85_000.0
    viewing.add_ray(sk.TangentAltitudeSolar(tangent, 0.0, 600_000.0, 0.6))
    radiance = sk.Engine(config, geometry, viewing).calculate_radiance(atmosphere)
    band = float(radiance["radiance"].sum()) * step
    r_t = 6_372_000.0 + tangent
    s = np.linspace(-1_300e3, 1_300e3, 200_001)
    altitude = np.sqrt(r_t**2 + s**2) - 6_372_000.0
    expected = np.trapezoid(np.interp(altitude, z, ver, right=0.0), s) / (4.0 * np.pi)
    np.testing.assert_allclose(band, expected, rtol=1e-3)


@needs_o2_lines
def test_emission_wavelength_grid_resolves_hot_band_lines():
    grid = sk.nlte.emission_wavelength_grid(["O2(b)"], range_nm=(680.0, 790.0))
    for band in ("1-1", "2-1"):
        lines = sk.constituent.O2BandEmissionRate(
            np.array([0.0, 1.0]), np.zeros(2), band=band
        )
        weights = lines.line_weights(180.0)[0]
        strongest = lines.wavelengths_nm[np.argmax(weights)]
        # Outside the uniformly sampled windows, each line has its own points.
        beyond = lines.wavelengths_nm[lines.wavelengths_nm > 772.0]
        for centre in [
            strongest,
            *beyond[np.argsort(weights[lines.wavelengths_nm > 772.0])[-3:]],
        ]:
            assert np.sum(np.abs(grid - centre) < 0.004) >= 10


def test_emission_wavelength_grid():
    grid = sk.nlte.emission_wavelength_grid(["O(1S)"], range_nm=(550.0, 560.0))
    assert np.all(np.diff(grid) > 0)
    near = grid[np.abs(grid - 557.8888) < 0.01]
    # Doppler FWHM of O at 180 K is about 0.0015 nm: several points across it.
    assert near.size >= 15
    np.testing.assert_allclose(np.diff(grid[grid < 557.8]), 0.1, rtol=1e-6)


@needs_o2_lines
def test_red_line_with_ionospheric_production():
    atmosphere, _, _ = _atmosphere()
    production = np.full(ALTITUDES.size, 1.0e8)
    result = sk.nlte.add_photochemical_species(
        atmosphere,
        ["O(1D)"],
        cos_sza=COS_SZA,
        background=_background(),
        rates=_rates(),
        ionospheric_o1d_production=production,
    )
    assert atmosphere["O(1D) emission"] is not None
    budget = sk.nlte.budget(sk.nlte.Mechanism.bundled("oxygen"), result, "O(1D)")
    np.testing.assert_allclose(
        budget.sel(process="ionospheric_o1d"), production, rtol=1e-6
    )
    red = result["photon_ver"].sel(transition="o1d_630")
    np.testing.assert_allclose(
        red, 5.63e-3 * result["density"].sel(state="O(1D)"), rtol=1e-12
    )


@needs_o2_lines
def test_ionospheric_production_in_rates_is_kept():
    atmosphere, _, _ = _atmosphere()
    production = np.full(ALTITUDES.size, 1.0e8)
    o_density = _background()["O"].to_numpy()
    rates = _rates().assign(P_O1D_ION=("altitude", production / o_density))
    result = sk.nlte.add_photochemical_species(
        atmosphere, ["O2(b)"], cos_sza=COS_SZA, background=_background(), rates=rates
    )
    budget = sk.nlte.budget(sk.nlte.Mechanism.bundled("oxygen"), result, "O(1D)")
    np.testing.assert_allclose(
        budget.sel(process="ionospheric_o1d"), production, rtol=1e-6
    )
