---
file_format: mystnb
kernelspec:
  name: python3
  display_name: Python 3
  language: python
---

(_example_tropospheric_aerosol)=
# Add tropospheric aerosol

Use `sk.climatology.tropospheric_aerosol` to add aerosol reference scenarios
from NASA's MERRA-2 reanalysis to an atmosphere, one aerosol type at a time:

```python
import sasktran2 as sk

aerosol = sk.climatology.tropospheric_aerosol
# atmosphere: an sk.Atmosphere created with the config settings below
atmosphere["dust"] = aerosol.constituent(
    "tropical_elevated", aerosol_type="dust", month=7, ground_altitude_m=0.0
)
atmosphere["sulfate"] = aerosol.constituent(
    "tropical_typical", aerosol_type="sulfate", month=7, ground_altitude_m=0.0
)
```

````{important}
Set these options on the `sk.Config` **before** creating the `sk.Atmosphere`:

```python
config.num_singlescatter_moments = 751
config.delta_m_scaling = True
config.multiple_scatter_source = sk.MultipleScatterSource.DiscreteOrdinates
config.num_streams = 16
```

Without them the radiance can be badly wrong. See
{ref}`_tropospheric_aerosol_radiance` for why.
````

Each constituent holds one of the five MERRA-2 aerosol types, taken from an
actual MERRA-2 column chosen for that type's loading. Build a mixture by adding
one constituent per type, under different names, each at its own loading level.
Each constituent supplies extinction from 250 nm to 40 µm, with
single-scattering albedo and phase function from the type's MERRA-2 species and
relative humidity. It supports scalar calculations only (`num_stokes = 1`).

`constituent()` returns an object to add to an `sk.Atmosphere`. To inspect a
scenario first, `profile()` returns an xarray Dataset with `extinction_per_m`,
`aod`, `tropospheric_aod` and the case's metadata.

You can add these constituents alongside your chosen gases and Rayleigh
scattering. To also include stratospheric aerosol, add
{ref}`stratospheric aerosol <_example_stratospheric_aerosol>` created with
`lower_extension="zero"`. Its default taper extends stratospheric aerosol down
into the troposphere. The tropospheric cases already include that aerosol, so
the taper would count it twice.

## Choose a scenario

Choose an aerosol type, a scenario and a month. Scenario names are
`<band>_<loading>`, for example `nh_midlat_elevated`. Pass the type as
`aerosol_type`, by name or code (upper or lower case):

| Aerosol type | `aerosol_type` | MERRA-2 species |
| --- | --- | --- |
| Sulfate | `"sulfate"` or `"SU"` | `SO4` |
| Dust | `"dust"` or `"DU"` | five size bins, `DU001`–`DU005` |
| Sea salt | `"sea_salt"` or `"SS"` | five size bins, `SS001`–`SS005` |
| Black carbon | `"black_carbon"` or `"BC"` | hydrophilic and hydrophobic |
| Organic carbon | `"organic_carbon"` or `"OC"` | hydrophilic and hydrophobic |

There are twelve scenarios for each type, for months 1, 4, 7 and 10 (January,
April, July and October):

| Latitude band | Name prefix | Available loading levels |
| --- | --- | --- |
| Southern midlatitudes, 55–35°S | `sh_midlat` | `low`, `typical`, `elevated`, `extreme` |
| Tropics, 20°S–20°N | `tropical` | `low`, `typical`, `elevated`, `extreme` |
| Northern midlatitudes, 35–55°N | `nh_midlat` | `low`, `typical`, `elevated`, `extreme` |

There are no scenarios for 20–35° or poleward of 55°. Other months raise an
error; use the nearest available month.

Start with `typical`, then use the other levels to explore the effect of aerosol
loading. Each type has its own levels, from area-weighted percentiles of that
type's monthly tropospheric aerosol optical depth (AOD) at 550 nm within each
latitude band. `typical` is a column near the median for that type, band and
month; `extreme` is near the top 1%:

| Loading | AOD percentile window |
| --- | --- |
| `low` | P10 ± 3 percentile points |
| `typical` | P50 ± 3 percentile points |
| `elevated` | P90 ± 3 percentile points |
| `extreme` | P99 ± 0.5 percentile points |

Within each window, the case is the column whose profile shape and particle mix
are closest to the window's median, so each case is typical rather than an
outlier. For dust and sea salt the mix is the size bins; for black and organic
carbon it is the hydrophilic share. Sulfate has one species, so only its shape
counts.

Because each type is selected separately, the dust `extreme` column in a band is
usually a different MERRA-2 column from the sulfate `extreme` one. Adding
several types combines aerosol from different places and times, each typical for
its own loading level.

You can list the scenarios and their selected columns in Python.
`selection_aod_550nm` is the 550 nm AOD of that type in the selected column, and
`column_total_aod_550nm` is the AOD of all aerosol in it. The full catalogue,
from `aerosol.load_dataset()`, also records the selected column's species shares
(`selection_species_aod_fraction`) and the window's median shares
(`candidate_median_species_aod_fraction`).

```{code-cell}
import numpy as np
import matplotlib.pyplot as plt
import sasktran2 as sk

aerosol = sk.climatology.tropospheric_aerosol
aerosol.scenarios(month=7, aerosol_type="dust")[
    [
        "latitude_band",
        "loading",
        "selection_aod_550nm",
        "column_total_aod_550nm",
        "selected_time",
    ]
]
```

## Compare the profiles

Use `profile()` to inspect extinction before adding a scenario. The extinction
is at 550 nm by default, in m⁻¹; pass `wavelength_nm` for any wavelength from
250 nm to 40 µm. Altitude is in meters.

```{code-cell}
types = {
    "sulfate": "Sulfate",
    "dust": "Dust",
    "sea_salt": "Sea salt",
    "black_carbon": "Black carbon",
    "organic_carbon": "Organic carbon",
}
fig, axes = plt.subplots(2, 3, figsize=(10, 8), sharey=True)
axes = axes.ravel()
axes[-1].remove()
for ax, (aerosol_type, title) in zip(axes, types.items()):
    for loading in ["low", "typical", "elevated", "extreme"]:
        profile = aerosol.profile(
            f"tropical_{loading}",
            aerosol_type=aerosol_type,
            month=7,
            ground_altitude_m=0.0,
        )
        troposphere = profile.region == 1
        ax.semilogx(
            profile.extinction_per_m.where(troposphere),
            profile.altitude_m / 1000,
            label=loading,
        )
    ax.set(title=f"{title}, tropics, July", xlabel="Extinction at 550 nm [m$^{-1}$]",
           ylim=(0, 18))
    ax.grid(alpha=0.2)
for ax in axes[::3]:
    ax.set_ylabel("Altitude above ground [km]")
axes[0].legend(title="Loading")
fig.tight_layout()
```

The catalogue stores the whole MERRA-2 column, from the surface to 84 km,
including aerosol above the tropopause. Its grid is 250 m apart up to 20 km and
coarser above. By default (`cut_at_tropopause=True`) profiles stop at the
tropopause. Extinction is zero below the surface and above the tropopause. The
`region` variable flags those levels as -1 and 0 and marks the troposphere with
1; the plot uses it to leave out the zero levels. Profile altitudes are
geometric heights above the WGS84 ellipsoid, converted from MERRA-2
geopotential heights with the EGM2008 geoid.

Pass `altitudes_m` to remap the profile to your own grid. The remap conserves
optical depth, so `tropospheric_aod` is the same on any grid that spans the
troposphere. This matters on coarse grids: plain linear interpolation onto a
1 km grid lost a median 24% of the optical depth across the catalogue cases,
mostly from the lowest few hundred meters.

## Adjust smoothing and ground altitude

The defaults keep the MERRA-2 column as it is:

| Option | Default | Effect |
| --- | --- | --- |
| `ground_altitude_m` | `None` | Keeps the column's real terrain height, which can be several hundred meters. Set it to move the whole profile so its surface lies at that altitude, for example `0.0` when the model's ground is at 0 m. |
| `smoothing_fwhm_m` | `0.0` | Applies a Gaussian of this full width at half maximum between the surface and the top of the profile, preserving optical depth at every wavelength. It acts on the 250 m part of the grid (up to 20 km); an uncut profile is not smoothed above that. |
| `cut_at_tropopause` | `True` | Stops the profile at the tropopause. Set `False` to keep the whole MERRA-2 column; `aod` is then the whole profile's optical depth and `tropospheric_aod` the part below the tropopause. The aerosol above the tropopause overlaps the stratospheric constituent (mostly sulfate), so don't add both without removing the overlap. |
| `altitudes_m` | `None` | Remaps the constituent onto the atmosphere's model altitudes when it is added. Pass a grid to choose it yourself, for example to edit `extinction_per_m` before the calculation. |

Smoothing is off by default. The stratospheric scenarios are smoothed because
satellite observations are noisy, but the structure here (boundary-layer top,
elevated dust and smoke layers) is real model structure, and widths above a few
hundred meters blur it. The same options work with `profile()`, so you can plot
a customized profile first:

```{code-cell}
for fwhm in (0.0, 1000.0):
    smoothed = aerosol.profile(
        "nh_midlat_extreme",
        aerosol_type="dust",
        month=7,
        smoothing_fwhm_m=fwhm,
        ground_altitude_m=0.0,
    )
    troposphere = smoothed.region == 1
    plt.plot(
        smoothed.extinction_per_m.where(troposphere),
        smoothed.altitude_m / 1000,
        label=f"{fwhm:g} m",
    )
plt.xlabel("Extinction at 550 nm [m$^{-1}$]")
plt.ylabel("Altitude above ground [km]")
plt.ylim(0, 18)
plt.legend(title="smoothing_fwhm_m")
plt.grid(alpha=0.2)
```

(_tropospheric_aerosol_radiance)=
## Calculate radiance with aerosol

This complete example creates an atmosphere, adds elevated tropical dust and
typical tropical sulfate, and calculates a limb radiance at three wavelengths:

```{code-cell}
config = sk.Config()
config.num_singlescatter_moments = 751
config.delta_m_scaling = True
config.multiple_scatter_source = sk.MultipleScatterSource.DiscreteOrdinates
config.num_streams = 16

model_geometry = sk.Geometry1D(
    cos_sza=0.6,
    solar_azimuth=0.,
    earth_radius_m=6372000.,
    altitude_grid_m=np.arange(0., 65001., 500.),
    interpolation_method=sk.InterpolationMethod.LinearInterpolation,
    geometry_type=sk.GeometryType.Spherical,
)
atmosphere = sk.Atmosphere(
    model_geometry, config, wavelengths_nm=np.array([525., 756., 1021.])
)
sk.climatology.us76.add_us76_standard_atmosphere(atmosphere)
atmosphere["rayleigh"] = sk.constituent.Rayleigh()
atmosphere["dust"] = aerosol.constituent(
    "tropical_elevated", aerosol_type="dust", month=7, ground_altitude_m=0.0
)
atmosphere["sulfate"] = aerosol.constituent(
    "tropical_typical", aerosol_type="sulfate", month=7, ground_altitude_m=0.0
)

viewing_geometry = sk.ViewingGeometry()
viewing_geometry.add_ray(sk.TangentAltitudeSolar(
    tangent_altitude_m=5000.,
    relative_azimuth=0.,
    observer_altitude_m=200000.,
    cos_sza=0.6,
))
engine = sk.Engine(config, model_geometry, viewing_geometry)
result = engine.calculate_radiance(atmosphere)
result.radiance
```

The config settings at the top of the example are required. Set them before
creating the `sk.Atmosphere`, which sizes its phase-function storage from the
config:

- `num_singlescatter_moments = 751`: coarse dust and sea salt scatter strongly
  forward and need hundreds of phase-function moments. The constituent keeps all
  751 MERRA-2 table moments, and the engine must keep them too: truncating sea
  salt to 128 moments gave radiance errors of tens of percent, or negative
  radiance, in testing.
- `delta_m_scaling = True`: without it, sea salt gave negative nadir radiance
  in testing even with all 751 moments, and dust was up to 15% low.
- Discrete-ordinates multiple scattering with `num_streams = 16`: with the
  settings above, this was within 0.3% of a 64-stream reference, except dust in
  limb geometry (up to 1.2%). Use `num_streams = 32` for better than 0.1%.
  With fewer streams, errors reached 5% at 8 streams and tens of percent at 2
  or 4.
- Keep the default exact single-scatter source; the discrete-ordinates
  single-scatter source uses only `num_streams` moments.

The constituent warns when the engine settings would misrepresent the aerosol.

The first use downloads the catalogue (6 MB) and the optics table for each
aerosol type you add (79 MB each; 199 MB for sea salt). They're cached in the
SASKTRAN2 database folder and checked against pinned checksums. Pass
`optics_root` to use local copies of the tables instead. Passing
`optical_property` replaces the MERRA-2 optics with your own, normalized to the
catalogue extinction at `wavelength_nm`; its spectral shape may then disagree
with the catalogue's.

## Rebuild the catalogue

The v1 catalogue was built from MERRA-2 for 2016–2025 with
`tools/databases/tropospheric_aerosol/build.py`. See the README in that folder
to rebuild it.
