"""Photochemically excited emitters for a radiative-transfer atmosphere.

:func:`add_photochemical_species` connects the pieces: the atmosphere's
state and absorbers drive :class:`sasktran2.photolysis.ActinicFlux`, the
resulting photolysis and photoexcitation rates drive a bundled kinetic
mechanism through :func:`solve`, and the excited-state populations become
emission constituents of the atmosphere.
"""

from __future__ import annotations

import functools
import warnings
from collections.abc import Callable, Sequence
from dataclasses import dataclass

import numpy as np
import xarray as xr

import sasktran2 as sk

from . import Mechanism, solve

#: Volume mixing ratios used for background species that are neither in
#: ``background`` nor absorbers of the atmosphere.
DEFAULT_VMR = {"N2": 0.7808, "CO2": 4.2e-4}

#: Alternative names accepted in ``background``.
BACKGROUND_ALIASES = {"O": "O(3P)"}

#: Absorbers passed to the actinic-flux calculation when available.
PHOTOLYSIS_ABSORBERS = ("O2", "O3", "NO2", "N2", "O(3P)")


@dataclass(frozen=True)
class _Emitter:
    description: str
    #: Bundled kinetic mechanism, for emitters driven by state populations.
    mechanism: str | None = None
    #: Band constituent factory by mechanism transition id.
    bands: dict[str, Callable[[np.ndarray, np.ndarray], object]] | None = None
    #: Background species for emitters driven directly by the actinic flux.
    absorber: str | None = None
    #: Atomic lines by mechanism transition id: emitter molar mass
    #: [g mol^-1]. Each line is at its transition's vacuum wavelength in the
    #: mechanism.
    lines: dict[str, float] | None = None


class _Combined(sk.constituent.base.Constituent):
    """Several emission constituents added as one."""

    def __init__(self, parts: dict[str, object]):
        self.parts = parts

    def add_to_atmosphere(self, atmo):
        for part in self.parts.values():
            part.add_to_atmosphere(atmo)

    def register_derivative(self, atmo, name: str):
        for key, part in self.parts.items():
            part.register_derivative(atmo, f"{name}_{key}")


def _o2_band(band: str):
    def make(altitude_m, photon_ver):
        return sk.constituent.O2BandEmissionRate(altitude_m, photon_ver, band=band)

    return make


@functools.cache
def _line_wavelengths_nm(mechanism: str) -> dict[str, float]:
    """Vacuum wavelengths [nm] of a bundled mechanism's radiative transitions, by id."""
    inner = Mechanism.bundled(mechanism)._inner
    ids = inner.process_ids
    return {ids[index]: wavelength for index, _, _, wavelength in inner.transitions}


#: Molar mass of atomic oxygen [g mol^-1].
O_MOLAR_MASS = 15.999

#: Emitters :func:`add_photochemical_species` can add, by state id.
PHOTOCHEMICAL_SPECIES = {
    "O2(b)": _Emitter(
        mechanism="oxygen",
        bands={
            "o2b0_a_band": _o2_band("0-0"),
            "o2b1_x1": _o2_band("1-1"),
            "o2b1_b_band": _o2_band("1-0"),
            "o2b2_gamma_band": _o2_band("2-0"),
            "o2b2_x1": _o2_band("2-1"),
        },
        description=(
            "O2 b-X emission: the A band (0-0, 762 nm) with the 1-1 hot band, "
            "the B band (1-0, 688 nm) with the 2-1 band (697 nm), and the gamma "
            "band (2-0, 628 nm)"
        ),
    ),
    "O(1D)": _Emitter(
        mechanism="oxygen",
        lines={"o1d_630": O_MOLAR_MASS, "o1d_636": O_MOLAR_MASS},
        description=(
            "The O(1D) red line (630.0 nm) and 636.4 nm line; above about 150 km "
            "they need a supplied ionospheric production"
        ),
    ),
    "O(1S)": _Emitter(
        mechanism="oxygen_green",
        lines={"o1s_green_line": O_MOLAR_MASS, "o1s_297": O_MOLAR_MASS},
        description=(
            "The O(1S) green line (557.7 nm) and 297.2 nm line, from O2 "
            "photodissociation, the Barth mechanism and a supplied ionospheric "
            "production"
        ),
    ),
    "OH(A)": _Emitter(
        absorber="OH",
        description=(
            "OH A-X solar resonance fluorescence (bands near 282-350 nm, mostly "
            "0-0 at 308 nm) from thermal OH(X, v=0); needs OH in `background`"
        ),
    ),
}

_NOT_YET_AVAILABLE = {
    "O2(a)": "the O2 a-X (1.27 um) band emission is not implemented yet",
}


def _oxygen_rates(flux: xr.Dataset) -> xr.Dataset:
    from sasktran2 import photolysis

    return photolysis.photolysis_rates(flux, photolysis.presets.oxygen_photolysis())


def _green_rates(flux: xr.Dataset) -> xr.Dataset:
    from sasktran2 import photolysis

    return photolysis.photolysis_rates(flux, photolysis.presets.green_line_photolysis())


_RATE_FUNCTIONS = {"oxygen": _oxygen_rates, "oxygen_green": _green_rates}
#: Mechanisms that need another's solution, and the states they take from it.
_DEPENDS_ON = {"oxygen_green": ("oxygen", ("O2(a)",))}


def _canonical(name: str) -> str:
    known = {key.lower().replace(" ", ""): key for key in PHOTOCHEMICAL_SPECIES}
    key = name.lower().replace(" ", "")
    if key in known:
        return known[key]
    pending = {k.lower(): (k, why) for k, why in _NOT_YET_AVAILABLE.items()}
    if key in pending:
        state, why = pending[key]
        msg = f"{state} cannot be added yet: {why}"
        raise NotImplementedError(msg)
    msg = (
        f"Unknown photochemical species {name!r}; available: "
        f"{', '.join(PHOTOCHEMICAL_SPECIES)}"
    )
    raise ValueError(msg)


def _background_profiles(background: xr.Dataset | None) -> dict[str, xr.DataArray]:
    if background is None:
        return {}
    if "altitude" not in background.coords:
        msg = "background must have an 'altitude' coordinate [m]"
        raise ValueError(msg)
    profiles = {}
    for name, values in background.data_vars.items():
        profiles[BACKGROUND_ALIASES.get(str(name), str(name))] = values
    return profiles


def add_photochemical_species(
    atmosphere: sk.Atmosphere,
    species: Sequence[str],
    *,
    cos_sza: float,
    background: xr.Dataset | None = None,
    albedo: float = 0.3,
    earth_sun_distance_au: float = 1.0,
    actinic_flux=None,
    rates: xr.Dataset | None = None,
    ionospheric_o1s_production=None,
    ionospheric_o1d_production=None,
    oh_self_absorption: bool = True,
) -> xr.Dataset:
    """Solve the photochemistry of ``species`` and add their emission to ``atmosphere``.

    The atmosphere must have its temperature and pressure set. Background
    number densities for the kinetics and the actinic flux are taken, in
    order, from ``background``, from the atmosphere's
    :class:`~sasktran2.constituent.VMRAltitudeAbsorber` constituents with the
    same name (e.g. ``atmosphere["O3"]``), and for N2 and CO2 from
    :data:`DEFAULT_VMR`. Atomic oxygen, ``"O(3P)"`` (or ``"O"``), always comes
    from ``background``.

    The photochemistry is solved on the atmosphere's altitude grid, or on the
    grid of ``actinic_flux`` if one is given; the emission constituents
    interpolate onto the model grid. Emission only reaches the radiance when
    the engine's ``config.emission_source`` is
    ``sk.EmissionSource.VolumeEmissionRate``.

    Parameters
    ----------
    atmosphere
        A one-dimensional :class:`sasktran2.Atmosphere`.
    species
        Emitting states, from :data:`PHOTOCHEMICAL_SPECIES` (case
        insensitive). Each is added as the constituent ``"<state> emission"``.
    cos_sza
        Cosine of the solar zenith angle for the photochemistry, normally at
        the tangent point.
    background
        Number densities [m^-3] by species id on an ``altitude`` coordinate
        [m]. Interpolated in log space.
    albedo
        Lambertian surface albedo for the actinic flux.
    earth_sun_distance_au
        Earth-Sun distance for the actinic flux.
    actinic_flux
        A :class:`sasktran2.photolysis.ActinicFlux` to use instead of the
        default one on the atmosphere's altitude grid, e.g. to set the grid
        or the wavelength sampling.
    rates
        Precomputed rate inputs of the mechanisms [s^-1] on the photochemistry
        grid; skips the actinic-flux calculation.
    ionospheric_o1s_production
        For ``"O(1S)"``: O(1S) volume production [m^-3 s^-1] from ionospheric
        processes (N2(A) + O, photoelectron impact, O2+ + e), on the
        photochemistry grid. These dominate above about 105 km; without them
        the green line is underestimated there.
    ionospheric_o1d_production
        For ``"O(1D)"``: O(1D) volume production [m^-3 s^-1] from ionospheric
        processes, on the photochemistry grid; dominant above about 150 km.

        Either production can instead be given in ``rates`` as ``P_O1S_ION``
        or ``P_O1D_ION``, divided by [O(3P)]; an explicit argument replaces
        it. Without either it is zero.
    oh_self_absorption
        For ``"OH(A)"``: also add OH as a HITRAN line absorber (constituent
        ``"OH absorption"``), so the emission and the scattered sunlight are
        absorbed by OH along the line of sight. Skipped if the atmosphere
        already has an ``"OH"`` constituent.

    Returns
    -------
    xr.Dataset
        The solution of :func:`solve` on the photochemistry grid, with the
        rate inputs that drove it.

    Examples
    --------
    A limb A-band calculation with daytime O2(b) emission::

        config = sk.Config()
        config.emission_source = sk.EmissionSource.VolumeEmissionRate
        atmosphere = sk.Atmosphere(geometry, config, wavelengths_nm=wavelengths)
        atmosphere.temperature_k, atmosphere.pressure_pa = temperature, pressure
        atmosphere["O2"] = sk.constituent.VMRAltitudeAbsorber(o2_optics, z, o2_vmr)
        atmosphere["O3"] = sk.constituent.VMRAltitudeAbsorber(o3_optics, z, o3_vmr)
        atmosphere["rayleigh"] = sk.constituent.Rayleigh()
        atmosphere["solar"] = sk.constituent.SolarIrradiance(photon_units=True)

        background = xr.Dataset({"O": ("altitude", o_density)}, coords={"altitude": z})
        solution = sk.nlte.add_photochemical_species(
            atmosphere, ["O2(b)"], cos_sza=0.6, background=background
        )
        radiance = sk.Engine(config, geometry, viewing).calculate_radiance(atmosphere)

    The emission is in photon units, so the solar spectrum must be too.
    """
    from sasktran2 import photolysis
    from sasktran2.photolysis.flux import log_interp

    emitters = {_canonical(name): None for name in species}
    requested = {
        PHOTOCHEMICAL_SPECIES[name].mechanism
        for name in emitters
        if PHOTOCHEMICAL_SPECIES[name].mechanism is not None
    }
    order = []
    for name in sorted(requested, key=lambda m: m in _DEPENDS_ON):
        if name in _DEPENDS_ON and _DEPENDS_ON[name][0] not in order:
            order.append(_DEPENDS_ON[name][0])
        if name not in order:
            order.append(name)
    mechanisms = {name: Mechanism.bundled(name) for name in order}
    fluorescent = [n for n in emitters if PHOTOCHEMICAL_SPECIES[n].absorber]

    if not isinstance(atmosphere.model_geometry, sk.Geometry1D):
        msg = "add_photochemical_species supports one-dimensional atmospheres only"
        raise NotImplementedError(msg)
    if atmosphere.temperature_k is None or atmosphere.pressure_pa is None:
        msg = "set the atmosphere's temperature_k and pressure_pa first"
        raise ValueError(msg)

    model_altitude = np.asarray(atmosphere.model_geometry.altitudes(), dtype=float)
    altitude = (
        model_altitude
        if actinic_flux is None
        else np.asarray(actinic_flux.altitudes_m, dtype=float)
    )

    temperature = np.interp(altitude, model_altitude, atmosphere.temperature_k)
    pressure = log_interp(altitude, model_altitude, atmosphere.pressure_pa)
    air = log_interp(
        altitude,
        model_altitude,
        atmosphere.state_equation.dry_air_numberdensity["N"],
    )

    profiles = _background_profiles(background)

    def density(name: str) -> np.ndarray | None:
        if name in profiles:
            values = profiles[name]
            return log_interp(
                altitude, values["altitude"].to_numpy(), values.to_numpy()
            )
        constituent = atmosphere[name]
        if isinstance(constituent, sk.constituent.VMRAltitudeAbsorber):
            vmr = np.interp(altitude, constituent.altitudes_m, constituent.vmr)
            return vmr * air
        if name in DEFAULT_VMR:
            return DEFAULT_VMR[name] * air
        return None

    from_solutions = {
        state for name in order if name in _DEPENDS_ON for state in _DEPENDS_ON[name][1]
    }
    needed = [
        *(
            b
            for m in mechanisms.values()
            for b in m.background
            if b not in from_solutions and b != "M"
        ),
        *(PHOTOCHEMICAL_SPECIES[n].absorber for n in fluorescent),
    ]
    densities = {name: density(name) for name in dict.fromkeys(needed)}
    missing = [name for name, values in densities.items() if values is None]
    if missing:
        msg = (
            f"No number densities for {', '.join(missing)}: give them in "
            "`background`, or add them to the atmosphere as VMRAltitudeAbsorber "
            "constituents"
        )
        raise ValueError(msg)

    state = {
        "temperature_k": ("altitude", temperature),
        "pressure_pa": ("altitude", pressure),
    }
    chemistry = xr.Dataset(
        {**state, **{name: ("altitude", values) for name, values in densities.items()}},
        coords={"altitude": altitude},
    )

    flux = None
    if fluorescent or (mechanisms and rates is None):
        absorbers = {
            name: values
            for name in PHOTOLYSIS_ABSORBERS
            if (values := density(name)) is not None
        }
        optics = xr.Dataset(
            {**state, **{name: ("altitude", v) for name, v in absorbers.items()}},
            coords={"altitude": altitude},
        )
        calculator = actinic_flux or photolysis.ActinicFlux(altitude)
        flux = calculator.calculate(
            optics,
            cos_sza=cos_sza,
            albedo=albedo,
            earth_sun_distance_au=earth_sun_distance_au,
        )
    if mechanisms and rates is None:
        rates = xr.merge([_RATE_FUNCTIONS[name](flux) for name in order])
    # Ionospheric production enters as an optional rate input, production /
    # [O(3P)]. An explicit argument replaces one already in `rates`.
    for mechanism_name, rate_name, production, state, effect in (
        (
            "oxygen",
            "P_O1D_ION",
            ionospheric_o1d_production,
            "O(1D)",
            "the red line is underestimated above about 150 km",
        ),
        (
            "oxygen_green",
            "P_O1S_ION",
            ionospheric_o1s_production,
            "O(1S)",
            "the green line is underestimated above about 100 km",
        ),
    ):
        if mechanism_name not in mechanisms:
            continue
        if production is not None:
            per_atom = np.asarray(production, dtype=float) / np.maximum(
                densities["O(3P)"], 1.0
            )
            rates = rates.assign({rate_name: ("altitude", per_atom)})
        elif state in emitters and rate_name not in rates:
            warnings.warn(
                f"No ionospheric {state} production given; {effect}", stacklevel=2
            )

    results = []
    solutions = {}
    for name, mechanism in mechanisms.items():
        inputs = chemistry.assign(M=("altitude", air))
        if name in _DEPENDS_ON:
            parent, states = _DEPENDS_ON[name]
            for state in states:
                inputs[state] = solutions[parent]["density"].sel(state=state)
        solutions[name] = solve(mechanism, inputs, rates)
        solution = solutions[name]
        if len(mechanisms) > 1:
            solution = solution.rename(relative_residual=f"relative_residual_{name}")
        results += [
            solution,
            xr.Dataset(
                {
                    rate: ("altitude", np.asarray(rates[rate]))
                    for rate in mechanism.rate_inputs
                    if rate in rates
                },
                coords={"altitude": altitude},
            ),
        ]

    config = getattr(atmosphere, "_config", None)
    if (
        config is not None
        and config.emission_source != sk.EmissionSource.VolumeEmissionRate
    ):
        warnings.warn(
            "Photochemical emission reaches the radiance only with "
            "config.emission_source = sk.EmissionSource.VolumeEmissionRate",
            stacklevel=2,
        )
    for name in emitters:
        emitter = PHOTOCHEMICAL_SPECIES[name]
        if emitter.absorber is not None:
            o2 = density("O2")
            ver, constituent = _fluorescence(
                name,
                flux,
                temperature,
                densities[emitter.absorber],
                altitude,
                model_altitude,
                colliders={
                    "n2_density_m3": density("N2"),
                    "o2_density_m3": 0.2095 * air if o2 is None else o2,
                },
            )
            atmosphere[f"{name} emission"] = constituent
            if (
                name == "OH(A)"
                and oh_self_absorption
                and atmosphere[emitter.absorber] is None
            ):
                atmosphere["OH absorption"] = sk.constituent.VMRAltitudeAbsorber(
                    sk.optical.HITRANAbsorber("OH"),
                    altitude,
                    densities[emitter.absorber] / air,
                )
            results.append(
                xr.Dataset(
                    {f"{name} photon_ver": ("altitude", ver)},
                    coords={"altitude": altitude},
                )
            )
            continue
        solution = solutions[emitter.mechanism]
        parts = {
            transition: make(
                altitude,
                solution["photon_ver"].sel(transition=transition).to_numpy(),
            )
            for transition, make in (emitter.bands or {}).items()
        }
        wavelengths = _line_wavelengths_nm(emitter.mechanism)
        for transition, mass in (emitter.lines or {}).items():
            parts[transition] = sk.constituent.MonochromaticVolumeEmissionRate(
                altitude,
                solution["photon_ver"].sel(transition=transition).to_numpy(),
                wavelengths[transition],
                line_shape="doppler",
                emitter_molecular_weight_g_per_mol=mass,
            )
        atmosphere[f"{name} emission"] = _Combined(parts)

    return xr.merge(results, compat="no_conflicts", join="outer")


def _fluorescence(
    name, flux, temperature, density, altitude, model_altitude, colliders
):
    from . import fluorescence

    if name != "OH(A)":
        msg = f"no fluorescence model for {name}"
        raise NotImplementedError(msg)
    lines = fluorescence.oh_ax_lines()
    at_lines = fluorescence.actinic_flux_at_lines(flux, lines.wavelength_nm)
    ver, weights = fluorescence.oh_ax_fluorescence(
        lines, temperature, density, at_lines, **colliders
    )
    # Altitude-dependent line weights must be on the model grid. Linear
    # interpolation keeps each row summing to one.
    model_ver = np.interp(model_altitude, altitude, ver, left=0.0, right=0.0)
    model_weights = np.stack(
        [np.interp(model_altitude, altitude, w) for w in weights.T], axis=1
    )
    constituent = sk.constituent.LineListVolumeEmissionRate(
        model_altitude,
        model_ver,
        lines.wavelength_nm,
        model_weights,
        molecular_mass_g_per_mol=fluorescence.OH_MOLAR_MASS,
    )
    return ver, constituent


#: Molar mass of 16O2 [g mol^-1].
O2_MOLAR_MASS = 31.9988

#: Windows [nm] sampled uniformly by :func:`emission_wavelength_grid`, by
#: emitter: the O2 b-X bands, which also absorb along the line of sight.
BAND_WINDOWS_NM = {
    "O2(b)": ((759.0, 772.0), (686.0, 697.0), (627.0, 635.0)),
}


def _doppler_fwhm_nm(wavelength_nm, mass_g_per_mol, temperature_k):
    from scipy import constants

    mass = mass_g_per_mol * 1.0e-3 / constants.N_A
    return wavelength_nm * np.sqrt(
        8.0 * np.log(2.0) * constants.k * temperature_k / (mass * constants.c**2)
    )


def emission_wavelength_grid(
    species: Sequence[str],
    range_nm: tuple[float, float] = (280.0, 800.0),
    resolution_nm: float = 0.1,
    band_resolution_nm: float = 0.0005,
    temperature_k: float = 180.0,
    points_per_fwhm: int = 3,
    line_extent_fwhm: float = 3.0,
    line_fraction: float = 0.999,
) -> np.ndarray:
    """Wavelength grid [nm] for limb radiance with photochemical emission.

    ``resolution_nm`` over ``range_nm``; ``band_resolution_nm`` over the
    :data:`BAND_WINDOWS_NM` of band emitters; and around each line of
    discrete-line emitters (OH(A), O(1S)), ``points_per_fwhm`` points per
    Doppler FWHM at ``temperature_k`` out to ``line_extent_fwhm`` FWHM. For
    OH(A) and the band emitters, only the strongest lines carrying
    ``line_fraction`` of each emission are resolved; band lines inside the
    windows are already resolved.

    Lines between points of the coarse ``resolution_nm`` grid are lost, not
    spread out, so every emitted line needs fine sampling.
    """
    lo, hi = range_nm
    parts = [np.arange(lo, hi + resolution_nm / 2, resolution_nm)]

    def around(centres, mass):
        centres = np.asarray(centres, dtype=float)
        centres = centres[(centres >= lo) & (centres <= hi)]
        if centres.size == 0:
            return
        fwhm = _doppler_fwhm_nm(centres, mass, temperature_k)
        steps = np.arange(
            -line_extent_fwhm,
            line_extent_fwhm + 0.5 / points_per_fwhm,
            1.0 / points_per_fwhm,
        )
        parts.append(
            (
                centres[:, np.newaxis] + steps[np.newaxis, :] * fwhm[:, np.newaxis]
            ).ravel()
        )

    for name in (_canonical(n) for n in species):
        emitter = PHOTOCHEMICAL_SPECIES[name]
        for w_lo, w_hi in BAND_WINDOWS_NM.get(name, ()):
            a, b = max(w_lo, lo), min(w_hi, hi)
            if a < b:
                parts.append(
                    np.arange(a, b + band_resolution_nm / 2, band_resolution_nm)
                )
        for transition, mass in (emitter.lines or {}).items():
            around([_line_wavelengths_nm(emitter.mechanism)[transition]], mass)
        windows = BAND_WINDOWS_NM.get(name, ())
        for make in (emitter.bands or {}).values():
            # Hot bands (1-1, 2-1) and band tails extend past the windows.
            band = make(np.array([0.0, 1.0]), np.zeros(2))
            wavelength = np.asarray(band.wavelengths_nm)
            weights = np.asarray(band.line_weights(temperature_k))[0]
            order = np.argsort(weights)[::-1]
            keep = order[
                : np.searchsorted(np.cumsum(weights[order]), line_fraction) + 1
            ]
            outside = [
                w
                for w in wavelength[keep]
                if not any(w_lo <= w <= w_hi for w_lo, w_hi in windows)
            ]
            around(outside, O2_MOLAR_MASS)
        if name == "OH(A)":
            from . import fluorescence

            lines = fluorescence.oh_ax_lines()
            hsrs_wavelength, hsrs = fluorescence._hsrs_photons()
            solar = np.interp(lines.wavelength_nm, hsrs_wavelength, hsrs)[np.newaxis, :]
            _, weights = fluorescence.oh_ax_fluorescence(
                lines, [temperature_k], [1.0], solar
            )
            order = np.argsort(weights[0])[::-1]
            keep = order[
                : np.searchsorted(np.cumsum(weights[0][order]), line_fraction) + 1
            ]
            around(lines.wavelength_nm[keep], fluorescence.OH_MOLAR_MASS)
    grid = np.unique(np.round(np.concatenate(parts), 7))
    return grid[(grid >= lo) & (grid <= hi)]
