---
file_format: mystnb
---

(_source_curved_column)=
# The Curved Column Source
The curved column source solves the multiple scattering problem on spherical shells, one solar zenith angle
at a time. Every column of the atmosphere uses the same set of straight rays through the shells, so all solar zenith angles
share one operator per wavelength. It can be enabled with

```{code-cell}
import sasktran2 as sk

config = sk.Config()

config.multiple_scatter_source = sk.MultipleScatterSource.CurvedColumn
config.num_sza = 9
```

{py:attr}`sasktran2.Config.num_sza` is the number of columns, spread over the solar zenith angles the lines of sight see.
The default of 1 is only suitable for ground viewing: limb radiances are then off by several percent of the
multiple scatter signal. Use 5 or more for limb viewing, and increase it until the solution stops changing.

## Advantages

 - Accounts for the sphericity of the atmosphere, unlike discrete ordinates, usually at a small fraction of the
   cost of the successive orders source
 - Supports polarization, any BRDF, delta-M scaling, full weighting functions and native JVP/VJP products
 - Works with {py:class}`sasktran2.Geometry1D`, {py:class}`sasktran2.Geometry2D` and the orbital plane engine

## Disadvantages

 - By default the columns are independent: a photon keeps its column's solar zenith angle between scatterings. The options
   below correct for this
 - Not suitable for twilight. With the sun at the horizon the default is up to tens of percent low
 - The diffuse rays and the paths to the sun are straight: {py:attr}`sasktran2.Config.solar_refraction` and
   {py:attr}`sasktran2.Config.multiple_scatter_refraction` are ignored by this source. Solar refraction changes limb multiple
   scatter by about 0.3 % at a solar zenith angle of 80 degrees, 0.9 % at 85 and 2.4 % at 88
 - Requires a spherical geometry, and does not support flux observers

## Corrections at Low Sun

Light that reaches a point from the sunward side was last scattered where the sun is higher. Three options account for
this, all of them off by default. The first two need {py:class}`sasktran2.Geometry1D`:

 - {py:attr}`sasktran2.Config.curved_column_forcing_order` gives the direct sunlight the solar zenith angle of the place
   where it scatters. The recommended value is 4. It supports derivatives.
 - {py:attr}`sasktran2.Config.curved_column_diffuse_rotation` does the same for light that has already been scattered. It
   needs the first option, and computes radiance only.
 - {py:attr}`sasktran2.Config.curved_column_ladder_orders` instead couples neighbouring columns. It is the only one of the three
   that works in 2D, and is limited to scalar radiances. It cannot be combined with the other two.

The table shows the error in the limb multiple scatter against converged successive orders calculations (rms over
tangent altitudes of 10 to 40 km, in percent, Rayleigh scattering and one aerosol) and the time of a radiance calculation with
9 columns relative to the default:

| Solar zenith angle, relative azimuth | Wavelength | Default | Forcing order 4 | Forcing order 4 and diffuse rotation | Ladder order 2 |
|---|---|---|---|---|---|
| 80, 0 | 450 nm | 0.83 | 0.22 | 0.10 | 0.08 |
| 80, 0 | 750 nm | 1.64 | 0.18 | 0.08 | 0.23 |
| 85, 0 | 450 nm | 2.22 | 0.41 | 0.20 | 0.08 |
| 85, 0 | 750 nm | 6.42 | 0.79 | 0.21 | 0.62 |
| Relative time | | 1 | 1.5 | 4.6 | 21 |

These errors are for levels 250 m apart. On 1 km levels the interpolation between the levels dominates at 750 nm, and up to
0.9 % remains with both corrections.

Do not use the forcing order where the solar zenith angle is above 88 degrees. A warning is logged if the lowest point of any
line of sight is past that, because the result can even become negative.

## Derivatives

Weighting functions are exact derivatives of the calculated radiance. The full Jacobian takes one adjoint solve for
every line of sight and Stokes component, so with many lines of sight the products of `Engine.linearize` are much faster.

## Speed

 - {py:attr}`sasktran2.Config.num_streams` caps the number of phase function moments that scatter light more than once. For an
   aerosol with an asymmetry of 0.7, 8 instead of 16 changes the limb multiple scatter by 0.03 %
 - {py:attr}`sasktran2.Config.curved_column_altitude_grid_m` solves the source on coarser levels than the atmosphere's

## Relevant Configuration Options

```{eval-rst}
.. autosummary::

  sasktran2.Config.multiple_scatter_source
  sasktran2.Config.num_sza
  sasktran2.Config.num_streams
  sasktran2.Config.num_stokes
  sasktran2.Config.delta_m_scaling
  sasktran2.Config.curved_column_forcing_order
  sasktran2.Config.curved_column_diffuse_rotation
  sasktran2.Config.curved_column_ladder_orders
  sasktran2.Config.curved_column_altitude_grid_m

```
