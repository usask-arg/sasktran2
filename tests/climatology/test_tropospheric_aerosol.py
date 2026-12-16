from __future__ import annotations

import hashlib
import os
import warnings
from pathlib import Path

import numpy as np
import pytest
import sasktran2 as sk
import xarray as xr
from merra2_optics_tables import TABLE_SSA_G as _TABLE_SSA_G
from merra2_optics_tables import write_optics_tables as _write_optics_tables
from numpy.testing import assert_allclose, assert_array_equal
from sasktran2.climatology import tropospheric_aerosol as aerosol
from sasktran2.database import tropospheric_aerosol as database
from sasktran2.database import web
from sasktran2.optical.base import OpticalProperty, OpticalQuantities

_SPECIES = sk.database.MERRA2_AEROSOL_SPECIES
_AEROSOL_TYPES = sk.database.MERRA2_AEROSOL_TYPES
_OPTICS_FILES = tuple(sorted({filename for filename, _ in _SPECIES.values()}))


# Aerosol type used by the library tests that need just one.
_TYPE = "DU"
_CASE_DIMS = ("scenario", "aerosol_type", "month")


def _type_species_shares(species):
    """Each type's species shares of its AOD, (aerosol_type, species)."""
    shares = np.zeros((len(_AEROSOL_TYPES), len(species)))
    for index, members in enumerate(_AEROSOL_TYPES.values()):
        positions = [species.index(name) for name in members]
        shares[index, positions] = np.arange(1, len(positions) + 1)
        shares[index] /= shares[index].sum()
    return shares


@pytest.fixture()
def catalogue():
    scenarios = [
        f"{band}_{loading}"
        for band in ("sh_midlat", "tropical", "nh_midlat")
        for loading in ("low", "typical", "elevated", "extreme")
    ]
    aerosol_types = list(_AEROSOL_TYPES)
    months = [1, 4, 7, 10]
    altitude = np.arange(0.0, 20001.0, 1000.0)
    wavelengths = np.array([250.0, 550.0, 1000.0])
    shape = (len(scenarios), len(aerosol_types), len(months))
    i, t, j = np.meshgrid(*(np.arange(size) for size in shape), indexing="ij")
    scale = (i + 1) * (t + 1) * (j + 1) * 1e-6
    # The whole column, as the builder stores it: zero below the surface, and
    # aerosol above the tropopause too. The tropopause (12500 m) lies on a
    # catalogue cell boundary, so cutting there keeps whole cells.
    ext = (
        scale[..., None, None]
        * np.exp(-altitude / 6000)[:, None]
        * (550 / wavelengths)[None, :]
    )
    surface = np.full(shape, 1000.0)
    tropopause = np.full(shape, 12500.0)
    ext[..., altitude < 1000.0, :] = 0
    species = list(_SPECIES)
    shares = _type_species_shares(species)
    species_ext = shares[None, :, None, :, None] * ext[:, :, :, None, :, 1]
    return xr.Dataset(
        {
            "extinction_per_m": (
                (*_CASE_DIMS, "altitude_m", "wavelength_nm"),
                ext,
                {"units": "m-1"},
            ),
            "species_extinction_550nm_per_m": (
                (*_CASE_DIMS, "species", "altitude_m"),
                species_ext,
                {"units": "m-1"},
            ),
            "relative_humidity": (
                (*_CASE_DIMS, "altitude_m"),
                np.full((*shape, len(altitude)), 0.5),
                {"units": "1"},
            ),
            "latitude_band": (
                ("scenario",),
                [name.rsplit("_", 1)[0] for name in scenarios],
            ),
            "loading": (("scenario",), [name.rsplit("_", 1)[1] for name in scenarios]),
            "selection_aod_550nm": (_CASE_DIMS, np.full(shape, 0.1)),
            "selection_percentile": (_CASE_DIMS, np.full(shape, 50.0)),
            "candidate_count": (_CASE_DIMS, np.full(shape, 1000)),
            "column_total_aod_550nm": (_CASE_DIMS, np.full(shape, 0.2)),
            "selected_latitude_degrees": (_CASE_DIMS, np.zeros(shape)),
            "selected_longitude_degrees": (_CASE_DIMS, np.zeros(shape)),
            "selected_time": (
                _CASE_DIMS,
                np.full(shape, np.datetime64("2025-01-01")),
            ),
            "tropopause_altitude_m": (_CASE_DIMS, tropopause, {"units": "m"}),
            "surface_altitude_m": (_CASE_DIMS, surface, {"units": "m"}),
        },
        coords={
            "scenario": scenarios,
            "aerosol_type": aerosol_types,
            "month": months,
            "species": species,
            "altitude_m": ("altitude_m", altitude, {"units": "m"}),
            "wavelength_nm": ("wavelength_nm", wavelengths, {"units": "nm"}),
        },
        attrs={"catalogue_version": "v1", "schema_version": 3},
    )


@pytest.fixture()
def catalogue_path(catalogue, tmp_path):
    path = tmp_path / "catalogue.nc"
    catalogue.to_netcdf(path)
    return path


def test_load_scenarios_and_profile(catalogue, catalogue_path):
    data = aerosol.load_dataset(path=catalogue_path)
    assert (
        data.attrs["source_sha256"]
        == hashlib.sha256(catalogue_path.read_bytes()).hexdigest()
    )
    listing = aerosol.scenarios(path=catalogue_path)
    assert listing.sizes == {"scenario": 12, "aerosol_type": 5, "month": 4}
    assert aerosol.scenarios(month=4, path=catalogue_path).sizes == {
        "scenario": 12,
        "aerosol_type": 5,
    }
    dust = aerosol.scenarios(month=4, aerosol_type="dust", path=catalogue_path)
    assert dust.sizes == {"scenario": 12}
    assert dust.aerosol_type.item() == "DU"
    assert dust.latitude_band.sel(scenario="tropical_typical").item() == "tropical"

    result = aerosol.profile(
        "tropical_typical",
        aerosol_type=_TYPE,
        month=4,
        wavelength_nm=550,
        altitudes_m=np.arange(0.0, 21001.0, 500.0),
        path=catalogue_path,
    )
    assert result.sizes["altitude_m"] == 43
    assert float(result.extinction_per_m.sel(altitude_m=0)) == 0
    assert float(result.extinction_per_m.sel(altitude_m=1500)) > 0
    assert float(result.extinction_per_m.sel(altitude_m=13000)) == 0
    assert_allclose(result.tropospheric_aod, _catalogue_aod(catalogue))
    assert_allclose(result.aod, result.tropospheric_aod)
    assert result.attrs["aerosol_type"] == "DU"
    assert result.attrs["cut_at_tropopause"] == 1
    assert result.attrs["source_tropopause_field"] == "TROPPB"
    assert float(result.attrs["extinction_wavelength_nm"]) == 550


@pytest.fixture()
def offgrid_catalogue(catalogue):
    # Like the builder's output: the surface falls between catalogue levels,
    # levels below it are zero, and the column continues above the
    # tropopause. The tropopause (11500 m) lies on a cell boundary.
    catalogue = catalogue.copy(deep=True)
    catalogue["surface_altitude_m"][:] = 1300.0
    catalogue["tropopause_altitude_m"][:] = 11500.0
    below = catalogue.altitude_m < 1300.0
    for name in ("extinction_per_m", "species_extinction_550nm_per_m"):
        attrs = catalogue[name].attrs
        catalogue[name] = catalogue[name].where(~below, 0.0).assign_attrs(attrs)
    return catalogue


@pytest.fixture()
def offgrid_catalogue_path(offgrid_catalogue, tmp_path):
    path = tmp_path / "offgrid.nc"
    offgrid_catalogue.to_netcdf(path)
    return path


def _case(catalogue, scenario="tropical_typical", month=4):
    return catalogue.sel(scenario=scenario, aerosol_type=_TYPE, month=month)


def _cut_extinction(case, wavelength_nm=550.0):
    """Catalogue extinction with the levels above the tropopause zeroed.

    The fixtures' tropopause lies on a cell boundary, so this is exactly the
    profile cut at the tropopause on the catalogue grid.
    """
    extinction = case.extinction_per_m.sel(wavelength_nm=wavelength_nm)
    return extinction.where(case.altitude_m <= case.tropopause_altitude_m, 0.0)


def _catalogue_aod(catalogue, wavelength_nm=550.0):
    """The catalogue case's tropospheric AOD."""
    source = _case(catalogue)
    return np.trapezoid(_cut_extinction(source, wavelength_nm), source.altitude_m)


@pytest.mark.parametrize("spacing", [10.0, 37.0, 250.0, 700.0, 2500.0])
def test_profile_conserves_catalogue_aod_on_any_grid(
    offgrid_catalogue, offgrid_catalogue_path, spacing
):
    altitudes = np.arange(-500.0, 25000.0, spacing)
    result = aerosol.profile(
        "tropical_typical",
        aerosol_type=_TYPE,
        month=4,
        altitudes_m=altitudes,
        path=offgrid_catalogue_path,
    )
    extinction = result.extinction_per_m.values
    assert_allclose(
        np.trapezoid(extinction, altitudes),
        _catalogue_aod(offgrid_catalogue),
        rtol=1e-12,
    )
    assert (extinction >= 0).all()
    assert not extinction[(altitudes < 1300.0) | (altitudes > 11500.0)].any()


def test_profile_reproduces_catalogue_on_catalogue_grid(
    offgrid_catalogue, offgrid_catalogue_path
):
    source = _case(offgrid_catalogue)
    for wavelength in source.wavelength_nm.values:
        for altitudes in (None, source.altitude_m.values):
            result = aerosol.profile(
                "tropical_typical",
                aerosol_type=_TYPE,
                month=4,
                wavelength_nm=wavelength,
                altitudes_m=altitudes,
                path=offgrid_catalogue_path,
            )
            assert_allclose(
                result.extinction_per_m.values,
                _cut_extinction(source, wavelength).values,
                rtol=1e-12,
                atol=1e-25,
            )
            uncut = aerosol.profile(
                "tropical_typical",
                aerosol_type=_TYPE,
                month=4,
                wavelength_nm=wavelength,
                altitudes_m=altitudes,
                cut_at_tropopause=False,
                path=offgrid_catalogue_path,
            )
            assert_allclose(
                uncut.extinction_per_m.values,
                source.extinction_per_m.sel(wavelength_nm=wavelength).values,
                rtol=1e-12,
                atol=1e-25,
            )


def test_tropospheric_aod_integrates_a_partial_grid(
    offgrid_catalogue, offgrid_catalogue_path
):
    # A grid ending mid-troposphere: tropospheric_aod is the integral of the
    # returned profile, which misses the upper troposphere. Grids spanning the
    # whole troposphere are covered by test_profile_conserves_catalogue_aod.
    altitudes = np.arange(0.0, 6001.0, 10.0)
    result = aerosol.profile(
        "tropical_typical",
        aerosol_type=_TYPE,
        month=4,
        altitudes_m=altitudes,
        path=offgrid_catalogue_path,
    )
    assert_allclose(
        float(result.tropospheric_aod),
        np.trapezoid(result.extinction_per_m.values, altitudes),
        rtol=1e-12,
    )
    assert float(result.tropospheric_aod) < _catalogue_aod(offgrid_catalogue)


def test_profile_needs_a_tropospheric_level(offgrid_catalogue_path):
    with pytest.raises(ValueError, match="no level between the surface"):
        aerosol.profile(
            "tropical_typical",
            aerosol_type=_TYPE,
            month=4,
            altitudes_m=[0.0, 1000.0, 12000.0],
            path=offgrid_catalogue_path,
        )


def test_region_flags_distinguish_below_surface_and_above_tropopause(
    offgrid_catalogue_path,
):
    result = aerosol.profile(
        "tropical_typical",
        aerosol_type=_TYPE,
        month=4,
        altitudes_m=[0.0, 1299.0, 1300.0, 11500.0, 11501.0, 20000.0],
        path=offgrid_catalogue_path,
    )
    assert_array_equal(result.region.values, [-1, -1, 1, 1, 0, 0])
    assert result.region.attrs["flag_values"] == [-1, 0, 1]
    assert (
        result.region.attrs["flag_meanings"]
        == "below_surface above_tropopause troposphere"
    )


def test_smoothing_keeps_aod_and_stays_in_the_troposphere(
    offgrid_catalogue, offgrid_catalogue_path
):
    source = _case(offgrid_catalogue)
    altitudes = source.altitude_m.values
    for wavelength in source.wavelength_nm.values:
        raw = aerosol.profile(
            "tropical_typical",
            aerosol_type=_TYPE,
            month=4,
            wavelength_nm=wavelength,
            path=offgrid_catalogue_path,
        )
        smooth = aerosol.profile(
            "tropical_typical",
            aerosol_type=_TYPE,
            month=4,
            wavelength_nm=wavelength,
            smoothing_fwhm_m=3000.0,
            path=offgrid_catalogue_path,
        )
        extinction = smooth.extinction_per_m.values
        assert_allclose(
            np.trapezoid(extinction, altitudes),
            np.trapezoid(raw.extinction_per_m.values, altitudes),
            rtol=1e-12,
        )
        assert (extinction >= 0).all()
        assert not extinction[(altitudes < 1300.0) | (altitudes > 11500.0)].any()
        assert not np.allclose(extinction, raw.extinction_per_m.values)
        assert smooth.attrs["smoothing_fwhm_m"] == 3000.0
    # Smoothing evens out the profile: the exponential decay flattens.
    inside = (altitudes > 1300.0) & (altitudes < 11500.0)
    assert np.ptp(extinction[inside]) < np.ptp(raw.extinction_per_m.values[inside])


@pytest.mark.parametrize("tropopause", [11800.0, 11950.0, 12300.0])
def test_smoothing_keeps_the_aod_when_the_tropopause_is_inside_a_cell(
    offgrid_catalogue, tmp_path, tropopause
):
    # The builder stores aerosol above the tropopause, and the tropopause
    # usually falls partway through a catalogue cell. Smoothing must move only
    # the part of that cell below the tropopause, not aerosol from above it.
    offgrid_catalogue["tropopause_altitude_m"][:] = tropopause
    path = tmp_path / "midcell.nc"
    offgrid_catalogue.to_netcdf(path)
    options = {"aerosol_type": _TYPE, "month": 4, "path": path}
    for altitudes in (None, np.arange(0.0, 21001.0, 100.0)):
        for wavelength in offgrid_catalogue.wavelength_nm.values:
            raw = aerosol.profile(
                "tropical_typical",
                wavelength_nm=wavelength,
                altitudes_m=altitudes,
                **options,
            )
            smooth = aerosol.profile(
                "tropical_typical",
                wavelength_nm=wavelength,
                altitudes_m=altitudes,
                smoothing_fwhm_m=3000.0,
                **options,
            )
            assert_allclose(float(smooth.aod), float(raw.aod), rtol=1e-12)
            assert_allclose(
                float(smooth.tropospheric_aod), float(raw.tropospheric_aod), rtol=1e-12
            )
            above = smooth.altitude_m.values > tropopause
            assert not smooth.extinction_per_m.values[above].any()


def test_cut_inside_a_cell_keeps_only_the_aod_below_the_tropopause(
    offgrid_catalogue, tmp_path
):
    # Move the tropopause inside a catalogue cell (11500-12500 m). The cut keeps
    # only the part of that cell below the tropopause, the same AOD on any grid,
    # equal to the uncut profile's tropospheric AOD.
    offgrid_catalogue["tropopause_altitude_m"][:] = 12100.0
    path = tmp_path / "midcell.nc"
    offgrid_catalogue.to_netcdf(path)
    options = {"aerosol_type": _TYPE, "month": 4, "path": path}
    uncut = aerosol.profile("tropical_typical", cut_at_tropopause=False, **options)
    aod = float(uncut.tropospheric_aod)

    source = _case(offgrid_catalogue).extinction_per_m.sel(wavelength_nm=550.0)
    cells = source.values * np.diff(aerosol._cell_bounds(source.altitude_m.values))
    below = cells[source.altitude_m.values <= 11000.0].sum()
    straddling = cells[source.altitude_m.values == 12000.0].item()
    assert below < aod < below + straddling
    assert aod == pytest.approx(below + 0.6 * straddling, rel=0.05)

    for spacing in (10.0, 37.0, 250.0, 700.0):
        altitudes = np.arange(0.0, 21001.0, spacing)
        cut = aerosol.profile("tropical_typical", altitudes_m=altitudes, **options)
        assert_allclose(float(cut.aod), aod, rtol=1e-12)
        assert not cut.extinction_per_m.values[altitudes > 12100.0].any()


def test_uncut_profile_on_a_grid_above_the_tropopause(offgrid_catalogue_path):
    # Above the tropopause there is no troposphere to report, but the uncut
    # profile is still defined; a cut profile there would be empty.
    options = {"aerosol_type": _TYPE, "month": 4, "path": offgrid_catalogue_path}
    fine = aerosol.profile(
        "tropical_typical",
        altitudes_m=np.arange(0.0, 20001.0, 10.0),
        cut_at_tropopause=False,
        **options,
    )
    tropopause = float(fine.tropopause_altitude_m)
    grid = np.arange(tropopause + 1000.0, 20001.0, 500.0)
    result = aerosol.profile(
        "tropical_typical", altitudes_m=grid, cut_at_tropopause=False, **options
    )
    assert float(result.tropospheric_aod) == 0.0
    assert not (result.region.values == 1).any()
    inside = (fine.altitude_m.values >= grid[0]) & (fine.altitude_m.values <= grid[-1])
    expected = np.trapezoid(
        fine.extinction_per_m.values[inside], fine.altitude_m.values[inside]
    )
    assert expected > 0
    assert_allclose(float(result.aod), expected, rtol=1e-3)
    with pytest.raises(ValueError, match="no level between the surface"):
        aerosol.profile("tropical_typical", altitudes_m=grid, **options)


def test_smoothing_keeps_species_summing_to_the_total(offgrid_catalogue):
    case = _case(offgrid_catalogue)
    smooth = aerosol._smooth(case, 3000.0, 11500.0)
    assert_allclose(
        smooth.species_extinction_550nm_per_m.sum("species"),
        smooth.extinction_per_m.sel(wavelength_nm=550.0),
        rtol=1e-12,
        atol=1e-25,
    )
    assert smooth.species_extinction_550nm_per_m.dims == (
        case.species_extinction_550nm_per_m.dims
    )
    assert smooth.extinction_per_m.attrs["units"] == "m-1"


@pytest.mark.parametrize("fwhm", [250.0, 1000.0, 5000.0, 50000.0])
def test_smoothing_leaves_a_constant_profile_unchanged_at_the_boundaries(fwhm):
    altitudes = np.arange(0.0, 20001.0, 250.0)
    valid = (altitudes >= 1250.0) & (altitudes <= 11750.0)
    matrix = aerosol._smoothing_matrix(altitudes, valid, fwhm)
    constant = np.where(valid, 3.0, 0.0)
    assert_allclose(matrix @ constant, constant, rtol=1e-12, atol=1e-15)
    assert_allclose(matrix.sum(axis=0)[valid], 1.0, rtol=1e-12)
    assert not matrix[~valid].any()
    assert not matrix[:, ~valid].any()


def test_smoothing_an_uncut_profile_keeps_the_coarse_grid_unchanged(
    catalogue, tmp_path
):
    # A catalogue grid like the builder's: regular up to a point, coarser above.
    altitude = np.concatenate((np.arange(0.0, 15000.0, 500.0), [17000.0, 20000.0]))
    regridded = catalogue.interp(altitude_m=altitude)
    regridded.altitude_m.attrs["units"] = "m"
    for name in ("extinction_per_m", "species_extinction_550nm_per_m"):
        regridded[name].attrs["units"] = "m-1"
    regridded.relative_humidity.attrs["units"] = "1"
    path = tmp_path / "irregular.nc"
    regridded.to_netcdf(path)
    options = {
        "aerosol_type": _TYPE,
        "month": 4,
        "cut_at_tropopause": False,
        "path": path,
    }
    raw = aerosol.profile("tropical_typical", **options)
    smooth = aerosol.profile("tropical_typical", smoothing_fwhm_m=3000.0, **options)
    assert_allclose(float(smooth.aod), float(raw.aod), rtol=1e-12)
    coarse = smooth.altitude_m.values > 15000.0
    assert_array_equal(
        smooth.extinction_per_m.values[coarse], raw.extinction_per_m.values[coarse]
    )
    assert not np.allclose(smooth.extinction_per_m.values, raw.extinction_per_m.values)


@pytest.mark.parametrize(
    ("options", "message"),
    [
        ({"smoothing_fwhm_m": -1.0}, "smoothing_fwhm_m"),
        ({"smoothing_fwhm_m": np.nan}, "smoothing_fwhm_m"),
        ({"ground_altitude_m": np.inf}, "ground_altitude_m"),
    ],
)
def test_invalid_smoothing_or_ground(offgrid_catalogue_path, options, message):
    with pytest.raises(ValueError, match=message):
        aerosol.profile(
            "tropical_typical",
            aerosol_type=_TYPE,
            month=4,
            path=offgrid_catalogue_path,
            **options,
        )


def test_ground_altitude_moves_the_profile_to_the_model_ground(
    offgrid_catalogue, offgrid_catalogue_path
):
    raw = aerosol.profile(
        "tropical_typical", aerosol_type=_TYPE, month=4, path=offgrid_catalogue_path
    )
    moved = aerosol.profile(
        "tropical_typical",
        aerosol_type=_TYPE,
        month=4,
        ground_altitude_m=0.0,
        path=offgrid_catalogue_path,
    )
    # The catalogue surface is at 1300 m; everything moves down by that much.
    assert_allclose(moved.altitude_m, raw.altitude_m - 1300.0)
    assert_array_equal(moved.extinction_per_m.values, raw.extinction_per_m.values)
    assert float(moved.surface_altitude_m) == 0.0
    assert float(moved.tropopause_altitude_m) == 10200.0
    assert moved.attrs["vertical_shift_m"] == -1300.0
    assert moved.attrs["ground_altitude_m"] == 0.0
    assert raw.attrs["ground_altitude_m"] == "catalogue"

    altitudes = np.arange(0.0, 20001.0, 1000.0)
    on_grid = aerosol.profile(
        "tropical_typical",
        aerosol_type=_TYPE,
        month=4,
        altitudes_m=altitudes,
        ground_altitude_m=0.0,
        path=offgrid_catalogue_path,
    )
    assert float(on_grid.extinction_per_m.sel(altitude_m=0.0)) > 0
    assert_allclose(
        float(on_grid.tropospheric_aod), _catalogue_aod(offgrid_catalogue), rtol=1e-12
    )


def _atmosphere(altitudes_m, wavelengths_nm=(400.0, 600.0)):
    config = sk.Config()
    config.num_streams = 4
    geometry = sk.Geometry1D(
        0.6,
        0.0,
        6372000.0,
        altitudes_m,
        sk.InterpolationMethod.LinearInterpolation,
        sk.GeometryType.PlaneParallel,
    )
    viewing_geo = sk.ViewingGeometry()
    viewing_geo.add_ray(sk.GroundViewingSolar(0.6, 0.0, 0.8, 200000.0))
    atmo = sk.Atmosphere(geometry, config, wavelengths_nm=np.array(wavelengths_nm))
    sk.climatology.us76.add_us76_standard_atmosphere(atmo)
    atmo["rayleigh"] = sk.constituent.Rayleigh()
    return config, geometry, viewing_geo, atmo


def _radiance(constituent, altitudes_m):
    config, geometry, viewing_geo, atmo = _atmosphere(altitudes_m)
    atmo["tropospheric_aerosol"] = constituent
    engine = sk.Engine(config, geometry, viewing_geo)
    return engine.calculate_radiance(atmo)["radiance"].to_numpy()


def test_constituent_follows_the_atmosphere_grid_and_keeps_the_aod(
    offgrid_catalogue, offgrid_catalogue_path, wide_optics_root
):
    constituent = aerosol.constituent(
        "tropical_typical",
        aerosol_type=_TYPE,
        month=4,
        path=offgrid_catalogue_path,
        optics_root=wide_optics_root,
    )
    assert isinstance(constituent, aerosol.TroposphericAerosolConstituent)
    assert_array_equal(constituent.altitudes_m, offgrid_catalogue.altitude_m.values)
    for spacing in (1000.0, 2500.0):
        altitudes = np.arange(0.0, 30001.0, spacing)
        assert np.isfinite(_radiance(constituent, altitudes)).all()
        assert_array_equal(constituent.altitudes_m, altitudes)
        assert_allclose(
            np.trapezoid(constituent.extinction_per_m, altitudes),
            _catalogue_aod(offgrid_catalogue),
            rtol=1e-12,
        )


def test_following_the_grid_matches_an_explicit_grid(
    offgrid_catalogue_path, wide_optics_root
):
    altitudes = np.arange(0.0, 30001.0, 1000.0)
    options = {
        "month": 4,
        "path": offgrid_catalogue_path,
        "optics_root": wide_optics_root,
        "smoothing_fwhm_m": 1000.0,
        "ground_altitude_m": 0.0,
    }
    following = _radiance(
        aerosol.constituent("tropical_typical", aerosol_type=_TYPE, **options),
        altitudes,
    )
    explicit = _radiance(
        aerosol.constituent(
            "tropical_typical", aerosol_type=_TYPE, altitudes_m=altitudes, **options
        ),
        altitudes,
    )
    assert np.isfinite(following).all()
    assert_allclose(following, explicit, rtol=1e-12)
    config, geometry, viewing_geo, atmo = _atmosphere(altitudes)
    rayleigh_only = (
        sk.Engine(config, geometry, viewing_geo)
        .calculate_radiance(atmo)["radiance"]
        .to_numpy()
    )
    assert not np.allclose(following, rayleigh_only)


def test_explicit_grid_is_kept_when_added_to_another_atmosphere(
    offgrid_catalogue_path, wide_optics_root
):
    altitudes = np.arange(0.0, 20001.0, 500.0)
    constituent = aerosol.constituent(
        "tropical_typical",
        aerosol_type=_TYPE,
        month=4,
        altitudes_m=altitudes,
        path=offgrid_catalogue_path,
        optics_root=wide_optics_root,
    )
    assert np.isfinite(_radiance(constituent, np.arange(0.0, 30001.0, 1000.0))).all()
    assert_array_equal(constituent.altitudes_m, altitudes)


def test_edited_extinction_is_not_silently_remapped(
    offgrid_catalogue_path, wide_optics_root
):
    constituent = aerosol.constituent(
        "tropical_typical",
        aerosol_type=_TYPE,
        month=4,
        path=offgrid_catalogue_path,
        optics_root=wide_optics_root,
    )
    constituent.extinction_per_m = 2 * constituent.extinction_per_m
    with pytest.raises(ValueError, match="altitudes_m="):
        _radiance(constituent, np.arange(0.0, 30001.0, 1000.0))


def _count_hashes(monkeypatch):
    calls = []
    original = database._sha256

    def counting_sha256(path):
        calls.append(Path(path))
        return original(path)

    monkeypatch.setattr(database, "_sha256", counting_sha256)
    monkeypatch.setattr(aerosol, "_sha256", counting_sha256)
    return calls


def test_load_dataset_caches_each_file_until_it_changes(
    catalogue, catalogue_path, monkeypatch
):
    calls = _count_hashes(monkeypatch)
    first = aerosol.load_dataset(path=catalogue_path)
    first["extinction_per_m"][:] = -1.0
    second = aerosol.load_dataset(path=catalogue_path)
    assert len(calls) == 1
    xr.testing.assert_identical(second, aerosol.load_dataset(path=catalogue_path))
    assert (second.extinction_per_m.values >= 0).all()

    changed = catalogue.copy(deep=True)
    # Keep the units attribute, which older xarray drops after arithmetic.
    with xr.set_options(keep_attrs=True):
        changed["extinction_per_m"] = 2 * changed.extinction_per_m
    changed.attrs["note"] = "rebuilt"
    changed.to_netcdf(catalogue_path)
    status = catalogue_path.stat()
    os.utime(catalogue_path, ns=(status.st_atime_ns, status.st_mtime_ns + 10**9))
    reloaded = aerosol.load_dataset(path=catalogue_path)
    assert len(calls) == 2
    assert reloaded.attrs["note"] == "rebuilt"
    assert_allclose(reloaded.extinction_per_m, 2 * second.extinction_per_m)
    assert (
        reloaded.attrs["source_sha256"]
        == hashlib.sha256(catalogue_path.read_bytes()).hexdigest()
    )


def test_verified_catalogue_is_hashed_once_until_it_changes(
    catalogue, tmp_path, monkeypatch
):
    cache = tmp_path / "merra2" / "tropospheric_aerosol_scenarios" / "v1"
    cache.mkdir(parents=True)
    cached_file = cache / "tropospheric_aerosol_v1.nc"
    catalogue.to_netcdf(cached_file)
    checksum = hashlib.sha256(cached_file.read_bytes()).hexdigest()
    monkeypatch.setattr(database, "_FILES", {"v1": (cached_file.name, checksum)})
    calls = _count_hashes(monkeypatch)

    data = aerosol.load_dataset(db_root=tmp_path)
    assert data.attrs["source_mode"] == "verified_cache"
    assert len(calls) == 2  # verification and the recorded source checksum
    aerosol.scenarios(db_root=tmp_path)
    aerosol.profile("tropical_typical", aerosol_type=_TYPE, month=4, db_root=tmp_path)
    assert len(calls) == 2

    with cached_file.open("ab") as stream:
        stream.write(b"\0")
    with pytest.raises(OSError, match="checksum mismatch"):
        aerosol.load_dataset(db_root=tmp_path)


def test_catalogue_url_mirrors_the_cache_layout(tmp_path):
    db = database.TroposphericAerosolDatabase("v1", tmp_path)
    assert isinstance(db, sk.database.StandardDatabase)
    assert db.url == (
        "https://arg.usask.ca/sasktranfiles/sasktran2_db/v_latest/"
        "merra2/tropospheric_aerosol_scenarios/v1/"
        "tropospheric_aerosol_v1.nc"
    )


def test_catalogue_is_downloaded_once_and_verified(catalogue, tmp_path, monkeypatch):
    source = tmp_path / "server.nc"
    catalogue.to_netcdf(source)
    checksum = hashlib.sha256(source.read_bytes()).hexdigest()
    monkeypatch.setattr(database, "_FILES", {"v1": (source.name, checksum)})
    requested = []

    def fake_urlretrieve(url, filename):
        requested.append(url)
        Path(filename).write_bytes(source.read_bytes())

    monkeypatch.setattr(web.urllib.request, "urlretrieve", fake_urlretrieve)
    cache_root = tmp_path / "cache"
    data = aerosol.load_dataset(db_root=cache_root)
    assert data.attrs["source_mode"] == "verified_cache"
    assert requested == [database.TroposphericAerosolDatabase("v1", cache_root).url]
    cache = cache_root / "merra2" / "tropospheric_aerosol_scenarios" / "v1"
    assert sorted(p.name for p in cache.iterdir()) == [source.name]

    database.TroposphericAerosolDatabase("v1", cache_root).path()
    assert len(requested) == 1


def test_corrupt_download_is_rejected(tmp_path, monkeypatch):
    monkeypatch.setattr(database, "_FILES", {"v1": ("catalogue.nc", "0" * 64)})
    monkeypatch.setattr(
        web.urllib.request,
        "urlretrieve",
        lambda _url, filename: Path(filename).write_bytes(b"x"),
    )
    db = database.TroposphericAerosolDatabase("v1", tmp_path)
    with pytest.raises(OSError, match="remove the damaged cache entry"):
        db.path()


def test_failed_download_names_the_url(tmp_path, monkeypatch):
    def offline(_url, **_kwargs):
        msg = "network is unreachable"
        raise OSError(msg)

    monkeypatch.setattr(web.urllib.request, "urlretrieve", offline)
    db = database.TroposphericAerosolDatabase("v1", tmp_path)
    with pytest.raises(OSError, match="Could not download") as error:
        db.path()
    assert db.url in str(error.value)
    assert "path=" in str(error.value)
    assert list(db._db_root.iterdir()) == []


@pytest.mark.parametrize(
    ("scenario", "aerosol_type", "month", "wavelength", "message"),
    [
        ("tropical", "DU", 1, 550, "exact aerosol scenario"),
        ("tropical_typical", "smoke", 1, 550, "aerosol_type must be one of"),
        ("tropical_typical", None, 1, 550, "aerosol_type must be one of"),
        ("tropical_typical", "DU", 2, 550, "month must be"),
        ("tropical_typical", "DU", 1.0, 550, "month must be"),
        ("tropical_typical", "DU", 1, 10000, "within"),
    ],
)
def test_invalid_profile_selection(
    catalogue_path, scenario, aerosol_type, month, wavelength, message
):
    with pytest.raises(ValueError, match=message):
        aerosol.profile(
            scenario,
            aerosol_type=aerosol_type,
            month=month,
            wavelength_nm=wavelength,
            path=catalogue_path,
        )


def test_aerosol_type_accepts_codes_and_names_in_any_case(catalogue, catalogue_path):
    for name, code in sk.database.MERRA2_AEROSOL_TYPE_NAMES.items():
        source = catalogue.sel(scenario="nh_midlat_low", aerosol_type=code, month=7)
        for spelling in (code, code.lower(), name, name.title(), f" {name.upper()} "):
            result = aerosol.profile(
                "nh_midlat_low", aerosol_type=spelling, month=7, path=catalogue_path
            )
            assert result.attrs["aerosol_type"] == code
            assert_allclose(result.extinction_per_m, _cut_extinction(source))


def test_uncut_profile_keeps_aerosol_above_the_tropopause(catalogue, catalogue_path):
    altitudes = np.arange(0.0, 20001.0, 250.0)
    cut = aerosol.profile(
        "tropical_typical",
        aerosol_type=_TYPE,
        month=4,
        altitudes_m=altitudes,
        path=catalogue_path,
    )
    uncut = aerosol.profile(
        "tropical_typical",
        aerosol_type=_TYPE,
        month=4,
        altitudes_m=altitudes,
        cut_at_tropopause=False,
        path=catalogue_path,
    )
    above = altitudes > 12500.0
    assert not cut.extinction_per_m.values[above].any()
    assert (uncut.extinction_per_m.values[above] > 0).all()
    source = _case(catalogue)
    total = np.trapezoid(
        source.extinction_per_m.sel(wavelength_nm=550.0), source.altitude_m
    )
    assert_allclose(float(uncut.aod), total, rtol=1e-12)
    assert_allclose(float(uncut.tropospheric_aod), _catalogue_aod(catalogue))
    assert_allclose(float(cut.aod), float(cut.tropospheric_aod))
    assert_allclose(float(cut.aod), _catalogue_aod(catalogue), rtol=1e-12)
    assert uncut.attrs["cut_at_tropopause"] == 0
    assert "top of the catalogue grid" in uncut.attrs["profile_extension"]
    with pytest.raises(ValueError, match="cut_at_tropopause"):
        aerosol.profile(
            "tropical_typical",
            aerosol_type=_TYPE,
            month=4,
            cut_at_tropopause="no",
            path=catalogue_path,
        )


def test_constituents_of_two_types_add_up(catalogue_path, wide_optics_root):
    altitudes = np.arange(0.0, 30001.0, 1000.0)
    config, geometry, viewing_geo, atmo = _atmosphere(altitudes)
    for name in ("dust", "sulfate"):
        atmo[name] = aerosol.constituent(
            "tropical_typical",
            aerosol_type=name,
            month=4,
            path=catalogue_path,
            optics_root=wide_optics_root,
        )
    radiance = (
        sk.Engine(config, geometry, viewing_geo)
        .calculate_radiance(atmo)["radiance"]
        .to_numpy()
    )
    assert np.isfinite(radiance).all()
    dust, sulfate = (
        aerosol.profile(
            "tropical_typical",
            aerosol_type=name,
            month=4,
            altitudes_m=altitudes,
            path=catalogue_path,
        ).extinction_per_m.values
        for name in ("dust", "sulfate")
    )
    # Sulfate is the first type and dust the second in the synthetic catalogue.
    assert_allclose(dust, 2 * sulfate, rtol=1e-12)
    assert_allclose(atmo["dust"].extinction_per_m, dust)
    assert_allclose(atmo["sulfate"].extinction_per_m, sulfate)


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ("schema", "schema/version"),
        ("unit", "units"),
        ("species", "species_extinction_550nm_per_m"),
        ("humidity", "relative_humidity"),
        ("schema2", "schema/version"),
        ("types", "aerosol types"),
        ("outside", "outside each case's aerosol type"),
    ],
)
def test_invalid_catalogue(catalogue, tmp_path, change, message):
    if change == "schema":
        catalogue.attrs["schema_version"] = 1
    elif change == "schema2":
        catalogue.attrs["schema_version"] = 2
    elif change == "types":
        catalogue = catalogue.isel(aerosol_type=slice(0, 4))
    elif change == "outside":
        catalogue["species_extinction_550nm_per_m"][:] = 1e-6
    elif change == "unit":
        catalogue.extinction_per_m.attrs["units"] = "km-1"
    elif change == "species":
        catalogue = catalogue.drop_vars("species_extinction_550nm_per_m")
    else:
        with xr.set_options(keep_attrs=True):
            catalogue["relative_humidity"] = catalogue.relative_humidity + 1.0
    path = tmp_path / "invalid.nc"
    catalogue.to_netcdf(path)
    with pytest.raises(ValueError, match=message):
        aerosol.load_dataset(path=path)


class _ConstantOptics(OpticalProperty):
    def cross_sections(self, wavelengths_nm, altitudes_m, **kwargs):
        extinction = np.ones((len(altitudes_m), len(wavelengths_nm)))
        return OpticalQuantities(extinction=extinction, ssa=np.ones_like(extinction))

    def atmosphere_quantities(self, atmo, **kwargs):
        raise NotImplementedError


def test_constituent_uses_selected_reference_extinction(catalogue_path):
    result = aerosol.profile(
        "sh_midlat_low", aerosol_type=_TYPE, month=1, path=catalogue_path
    )
    constituent = aerosol.constituent(
        "sh_midlat_low",
        aerosol_type=_TYPE,
        month=1,
        optical_property=_ConstantOptics(),
        path=catalogue_path,
    )
    assert_allclose(constituent.extinction_per_m, result.extinction_per_m)


@pytest.fixture()
def wide_optics_root(tmp_path, monkeypatch):
    # Cover the synthetic catalogue's 250-1000 nm, and keep generated optical
    # databases out of the user's database root.
    monkeypatch.setenv("SASKTRAN2_DATABASE_ROOT", str(tmp_path / "database"))
    root = tmp_path / "optics"
    root.mkdir()
    return _write_optics_tables(
        root,
        dict.fromkeys(_OPTICS_FILES, np.array([200e-9, 550e-9, 1100e-9])),
    )


def _expected_mixture(catalogue):
    # Synthetic tables: every species has the same bext at a given RH, so the
    # mass weights reduce to the stored species shares.
    shares = (
        catalogue.species_extinction_550nm_per_m.sel(aerosol_type=_TYPE)
        .isel(scenario=0, month=0, altitude_m=1)
        .values
    )
    shares = shares / shares.sum()
    tables = [_SPECIES[name][0] for name in catalogue.species.values]
    ssa = np.array([_TABLE_SSA_G[table][0] for table in tables])
    g = np.array([_TABLE_SSA_G[table][1] for table in tables])
    mixed_ssa = np.sum(shares * ssa)
    mixed_a1 = np.array([1.0, np.sum(shares * ssa * 3 * g) / mixed_ssa, 0.2])
    return mixed_ssa, mixed_a1


def test_default_constituent_follows_catalogue_spectra_and_merra2_optics(
    catalogue, catalogue_path, wide_optics_root
):
    scenario, month = "tropical_typical", 4
    constituent = aerosol.constituent(
        scenario,
        aerosol_type=_TYPE,
        month=month,
        path=catalogue_path,
        optics_root=wide_optics_root,
    )
    case = _case(catalogue, scenario, month)
    reference = case.extinction_per_m.sel(wavelength_nm=550.0).values
    valid = reference > 0
    assert_allclose(constituent.extinction_per_m, _cut_extinction(case).values)

    database = constituent._optical_property._database
    assert database.xs_total.dims == ("altitude_m", "wavelength_nm")
    # The optics cover the levels the cut profile uses (surface 1000 m to the
    # tropopause at 12500 m), plus one level either side.
    assert database.altitude_m.values.tolist() == list(range(0, 14000, 1000))
    tabulated = np.isin(case.altitude_m.values, database.altitude_m.values)
    valid = valid[tabulated]
    reference = reference[tabulated]
    for wavelength in case.wavelength_nm.values:
        assert_allclose(
            database.xs_total.sel(wavelength_nm=wavelength).values[valid]
            * reference[valid],
            case.extinction_per_m.sel(wavelength_nm=wavelength).values[tabulated][
                valid
            ],
            rtol=1e-12,
        )
    mixed_ssa, mixed_a1 = _expected_mixture(catalogue)
    ssa = (database.xs_scattering / database.xs_total).values
    assert (ssa <= 1).all()
    assert_allclose(ssa, mixed_ssa, rtol=1e-12)
    assert_allclose(
        database.lm_a1.isel(altitude_m=1, wavelength_nm=0).values,
        mixed_a1,
        rtol=1e-12,
    )
    for name in ("lm_a2", "lm_a3", "lm_a4", "lm_b1", "lm_b2"):
        assert not database[name].values.any()


def _engine_inputs(nstokes, constituent):
    altitudes_m = np.arange(0.0, 20001.0, 1000.0)
    config = sk.Config()
    config.num_stokes = nstokes
    config.num_streams = 4
    geometry = sk.Geometry1D(
        0.6,
        0.0,
        6372000.0,
        altitudes_m,
        sk.InterpolationMethod.LinearInterpolation,
        sk.GeometryType.PlaneParallel,
    )
    viewing_geo = sk.ViewingGeometry()
    viewing_geo.add_ray(sk.GroundViewingSolar(0.6, 0.0, 0.8, 200000.0))
    atmo = sk.Atmosphere(geometry, config, wavelengths_nm=np.array([400.0, 600.0]))
    sk.climatology.us76.add_us76_standard_atmosphere(atmo)
    atmo["rayleigh"] = sk.constituent.Rayleigh()
    atmo["tropospheric_aerosol"] = constituent
    return config, geometry, viewing_geo, atmo


def test_default_constituent_runs_scalar_and_rejects_polarized(
    catalogue_path, wide_optics_root
):
    constituent = aerosol.constituent(
        "nh_midlat_extreme",
        aerosol_type=_TYPE,
        month=7,
        path=catalogue_path,
        optics_root=wide_optics_root,
    )
    config, geometry, viewing_geo, atmo = _engine_inputs(1, constituent)
    radiance = sk.Engine(config, geometry, viewing_geo).calculate_radiance(atmo)
    values = radiance["radiance"].to_numpy()
    assert np.isfinite(values).all()
    assert (values > 0).all()

    config, geometry, viewing_geo, atmo = _engine_inputs(3, constituent)
    with pytest.raises(ValueError, match="scalar"):
        sk.Engine(config, geometry, viewing_geo).calculate_radiance(atmo)

    # The synthetic catalogue covers 250-1000 nm.
    config, geometry, viewing_geo, atmo = _engine_inputs(1, constituent)
    atmo = sk.Atmosphere(geometry, config, wavelengths_nm=np.array([600.0, 1500.0]))
    sk.climatology.us76.add_us76_standard_atmosphere(atmo)
    atmo["tropospheric_aerosol"] = constituent
    with pytest.raises(ValueError, match="optics cover"):
        sk.Engine(config, geometry, viewing_geo).calculate_radiance(atmo)


def _mixed_optics_with_32_moments():
    altitude = np.array([0.0, 20000.0])
    wavelength = np.array([300.0, 900.0])
    moments = np.zeros((2, 2, 32))
    moments[..., 0] = 1.0
    moments[..., 1] = 2.1
    database = xr.Dataset(
        {
            "xs_total": (("altitude_m", "wavelength_nm"), np.ones((2, 2))),
            "xs_scattering": (("altitude_m", "wavelength_nm"), np.full((2, 2), 0.9)),
            **{
                name: (("altitude_m", "wavelength_nm", "legendre"), values)
                for name, values in [("lm_a1", moments)]
                + [
                    (name, np.zeros_like(moments))
                    for name in ("lm_a2", "lm_a3", "lm_a4", "lm_b1", "lm_b2")
                ]
            },
        },
        coords={"altitude_m": altitude, "wavelength_nm": wavelength},
    )
    return aerosol._MERRA2MixedAerosol(db=database)


def _recommended_config(moments):
    config = sk.Config()
    config.num_singlescatter_moments = moments
    config.delta_m_scaling = True
    config.multiple_scatter_source = sk.MultipleScatterSource.DiscreteOrdinates
    config.num_streams = 4
    return config


def _mixed_optics_quantities(optics, config):
    geometry = sk.Geometry1D(
        0.6,
        0.0,
        6372000.0,
        np.arange(0.0, 20001.0, 1000.0),
        sk.InterpolationMethod.LinearInterpolation,
        sk.GeometryType.PlaneParallel,
    )
    atmo = sk.Atmosphere(geometry, config, wavelengths_nm=np.array([550.0]))
    return optics.atmosphere_quantities(atmo, altitude_m=geometry.altitudes())


def test_mixed_optics_do_not_warn_with_the_recommended_engine_settings():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _mixed_optics_quantities(
            _mixed_optics_with_32_moments(), _recommended_config(32)
        )


def _truncated(config):
    config.num_singlescatter_moments = 16


def _without_delta_m(config):
    config.delta_m_scaling = False


def _discrete_ordinates_single_scatter(config):
    config.single_scatter_source = sk.SingleScatterSource.DiscreteOrdinates


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (_truncated, "keeps 16 of the aerosol's 32"),
        (_without_delta_m, "delta_m_scaling is off"),
        (_discrete_ordinates_single_scatter, "discrete-ordinates single-scatter"),
    ],
)
def test_mixed_optics_warn_about_engine_settings_for_forward_peaked_aerosol(
    change, message
):
    config = _recommended_config(32)
    change(config)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        _mixed_optics_quantities(_mixed_optics_with_32_moments(), config)
    messages = [str(item.message) for item in caught]
    assert len(messages) == 1, messages
    assert message in messages[0]


def test_mixed_optics_without_multiple_scatter_need_no_delta_m():
    config = sk.Config()  # no multiple-scatter source, delta-M off
    config.num_singlescatter_moments = 32
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _mixed_optics_quantities(_mixed_optics_with_32_moments(), config)


def test_default_constituent_keeps_every_table_moment(
    catalogue_path, wide_optics_root, monkeypatch
):
    # The synthetic tables store only three P11 moments, too few for a default
    # cap to show, so check what the optics tables are asked for.
    requested = []
    database = aerosol.OpticalDatabaseMERRA2Aerosol

    def recording_database(*args, **kwargs):
        requested.append(kwargs["max_legendre_moments"])
        return database(*args, **kwargs)

    monkeypatch.setattr(aerosol, "OpticalDatabaseMERRA2Aerosol", recording_database)
    default = aerosol.constituent(
        "tropical_low",
        aerosol_type=_TYPE,
        month=1,
        path=catalogue_path,
        optics_root=wide_optics_root,
    )
    assert requested
    assert set(requested) == {None}
    truncated = aerosol.constituent(
        "tropical_low",
        aerosol_type=_TYPE,
        month=1,
        path=catalogue_path,
        optics_root=wide_optics_root,
        max_legendre_moments=2,
    )
    assert default._optical_property._database.sizes["legendre"] == 3
    assert truncated._optical_property._database.sizes["legendre"] == 2


def test_default_constituent_requires_optics_covering_the_catalogue(
    catalogue_path, optics_root, monkeypatch, tmp_path
):
    monkeypatch.setenv("SASKTRAN2_DATABASE_ROOT", str(tmp_path / "database"))
    # The default synthetic tables cover only 500-600 nm.
    with pytest.raises(ValueError, match="optics table"):
        aerosol.constituent(
            "tropical_low",
            aerosol_type=_TYPE,
            month=1,
            path=catalogue_path,
            optics_root=optics_root,
        )


@pytest.fixture()
def optics_root(tmp_path):
    return _write_optics_tables(tmp_path)
