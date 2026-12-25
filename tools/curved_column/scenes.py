"""Shared scenes, engine runners and line-of-sight helpers for the curved-column gates."""

from __future__ import annotations

import time

import curved_column as cc
import numpy as np
import sasktran2 as sk

ALT = np.arange(0, 65001, 1000.0)
RG = 6372000.0
ALBEDO = 0.3
TAN = [10e3, 20e3, 30e3, 40e3, 50e3]
NMOM = 16


def geometry(
    cos_sza,
    geometry_type=sk.GeometryType.Spherical,
    solar_azimuth=0.0,
    earth_radius_m=RG,
):
    return sk.Geometry1D(
        cos_sza=cos_sza,
        solar_azimuth=solar_azimuth,
        earth_radius_m=earth_radius_m,
        altitude_grid_m=ALT,
        interpolation_method=sk.InterpolationMethod.LinearInterpolation,
        geometry_type=geometry_type,
    )


GREEK = ("a2", "a3", "b1")

# Aerosol extinction [1/m] on ALT: stratospheric layer at 20 km plus a boundary layer.
AEROSOL_EXTINCTION = 1.0e-6 * np.exp(
    -0.5 * ((ALT - 20e3) / 3e3) ** 2
) + 5.0e-5 * np.exp(-ALT / 1.5e3)


def engine_optics(wavelengths_nm, add_constituents, num_stokes=1, nmom=3):
    """Optical properties the engine's constituents give on ALT, one dict per wavelength.

    dict(k, ssa, beta[N, nmom]) with beta the a1 moments; with num_stokes = 3 also
    greek = dict(a2, a3, b1), each [N, nmom], b1 as the atmosphere stores it.
    add_constituents(atmosphere) adds the constituents.
    """
    config = sk.Config()
    config.num_stokes = num_stokes
    config.num_singlescatter_moments = max(nmom, NMOM)
    geo = geometry(0.5)
    viewing = sk.ViewingGeometry()
    viewing.add_ray(sk.TangentAltitudeSolar(20e3, 0.0, 200000, 0.5))
    atmosphere = sk.Atmosphere(
        geo,
        config,
        wavelengths_nm=np.atleast_1d(wavelengths_nm),
        calculate_derivatives=False,
    )
    add_constituents(atmosphere)
    sk.Engine(config, geo, viewing).calculate_radiance(atmosphere)
    storage = atmosphere.storage
    # storage arrays are views into the atmosphere: copy before it is freed
    k = np.array(storage.total_extinction, copy=True)
    ssa = np.array(storage.ssa, copy=True)
    leg = np.array(storage.leg_coeff, copy=True)  # [stack * moments, N, W]
    stack = 1 if num_stokes == 1 else 4
    out = []
    for w in range(k.shape[1]):
        o = dict(k=k[:, w], ssa=ssa[:, w], beta=leg[: stack * nmom : stack, :, w].T)
        if num_stokes == 3:
            o["greek"] = {
                name: leg[s : 4 * nmom : 4, :, w].T.copy()
                for s, name in enumerate(GREEK, start=1)
            }
        o["beta"] = o["beta"].copy()
        out.append(o)
    return out


def _add_rayleigh(atmosphere):
    sk.climatology.us76.add_us76_standard_atmosphere(atmosphere)
    atmosphere["rayleigh"] = sk.constituent.Rayleigh()


def rayleigh_optics(wavelengths_nm, num_stokes=1):
    """Rayleigh-only optical properties on ALT (3 moments), see engine_optics."""
    return engine_optics(wavelengths_nm, _add_rayleigh, num_stokes, nmom=3)


def mie_optics(
    wavelengths_nm,
    num_stokes=1,
    nmom=NMOM,
    median_radius_nm=80.0,
    extinction_wavelength_nm=745.0,
):
    """Rayleigh plus a lognormal H2SO4 Mie aerosol (width 1.6) with AEROSOL_EXTINCTION at
    extinction_wavelength_nm (at 450 nm the 745 nm profile is about 3 times larger)."""

    def add(atmosphere):
        _add_rayleigh(atmosphere)
        mie = sk.optical.Mie(
            sk.mie.LogNormalDistribution().freeze(
                median_radius=median_radius_nm, mode_width=1.6
            ),
            sk.mie.refractive.H2SO4(),
        )
        atmosphere["aerosol"] = sk.constituent.ExtinctionScatterer(
            mie, ALT, AEROSOL_EXTINCTION, extinction_wavelength_nm
        )

    return engine_optics(wavelengths_nm, add, num_stokes, nmom)


def add_aerosol(optics, g=0.7, nmom=NMOM):
    """Add a conservative Henyey-Greenstein aerosol with AEROSOL_EXTINCTION.

    The aerosol has a1 only (a2 = a3 = b1 = 0); greek moments, if present, are mixed.
    """
    out = []
    l = np.arange(nmom)
    beta_a = (2 * l + 1) * g**l
    k_a = AEROSOL_EXTINCTION

    def padded(moments):
        full = np.zeros((len(ALT), nmom))
        full[:, : moments.shape[1]] = moments
        return full

    for o in optics:
        k_scat_r = o["k"] * o["ssa"]
        k = o["k"] + k_a
        ssa = (k_scat_r + k_a) / k
        k_scat = (k * ssa)[:, None]
        beta = (k_scat_r[:, None] * padded(o["beta"]) + k_a[:, None] * beta_a) / k_scat
        mixed = dict(k=k, ssa=ssa, beta=beta)
        if "greek" in o:
            mixed["greek"] = {
                name: k_scat_r[:, None] * padded(o["greek"][name]) / k_scat
                for name in GREEK
            }
        out.append(mixed)
    return out


def column(optics_w, radius=RG):
    return cc.Column(
        radius, ALT, optics_w["k"], optics_w["ssa"], optics_w["beta"], ALBEDO
    )


def run_engine(
    optics,
    cos_sza,
    rays,
    source,
    geometry_type=sk.GeometryType.Spherical,
    num_sza=1,
    num_directions=None,
    reduced_horizon=True,
    num_streams=16,
    num_threads=8,
    solar_azimuth=0.0,
    delta_m_scaling=False,
    earth_radius_m=RG,
    num_stokes=1,
    albedo=ALBEDO,
    modis=None,
    ladder_orders=0,
    forcing_order=0,
    diffuse_rotation=False,
):
    """Radiance [wavelength, ray] (num_stokes = 1) or [wavelength, ray, stokes] (num_stokes = 3)
    for optical properties written straight into the storage.

    source: "none" (single scatter only), "do" (discrete ordinates), "do_full" (discrete
    ordinates for the single scatter too, with its own line-of-sight post-processing, which
    reflects the surface's BRDF exactly), "so" (successive orders) or "cc" (curved column).  num_streams is the stream count for "do" and the cap on the
    orders that scatter more than once for "cc".
    solar_azimuth rotates the model frame; rays defined by solar angles see the same scene.
    delta_m_scaling applies the engine's delta-M scaling of order num_streams for every
    source, "none" included (the atmosphere skips it unless more moments are stored than
    num_streams).  earth_radius_m sets the planet radius (1e9 m approximates plane-parallel
    geometry for "cc").  With num_stokes = 3 the optics' greek moments (zero if absent)
    are written too; albedo is the Lambertian surface albedo, unless modis = (isotropic,
    volumetric, geometric) makes the surface a MODIS BRDF.  ladder_orders sets
    Config.curved_column_ladder_orders, forcing_order
    Config.curved_column_forcing_order and diffuse_rotation
    Config.curved_column_diffuse_rotation for "cc".
    Returns (radiance, wall seconds including engine construction).
    """
    config = sk.Config()
    config.num_stokes = num_stokes
    config.num_threads = num_threads
    config.num_singlescatter_moments = max(NMOM, *(o["beta"].shape[1] for o in optics))
    # Also the delta-M order, so a "none" run subtracts the same single scatter.
    config.num_streams = num_streams
    config.single_scatter_source = sk.SingleScatterSource.Exact
    if source == "so":
        config.multiple_scatter_source = sk.MultipleScatterSource.SuccessiveOrders
        config.num_successive_orders_iterations = 300
        config.successive_orders_relative_tolerance = 1e-9
        if num_directions is not None:
            config.num_successive_orders_incoming = num_directions
            config.num_successive_orders_outgoing = num_directions
        config.successive_orders_reduced_horizon_quadrature = reduced_horizon
    elif source == "do":
        config.multiple_scatter_source = sk.MultipleScatterSource.DiscreteOrdinates
    elif source == "do_full":
        config.single_scatter_source = sk.SingleScatterSource.DiscreteOrdinates
        config.multiple_scatter_source = sk.MultipleScatterSource.DiscreteOrdinates
    elif source == "cc":
        config.multiple_scatter_source = sk.MultipleScatterSource.CurvedColumn
        config.curved_column_ladder_orders = ladder_orders
        config.curved_column_forcing_order = forcing_order
        config.curved_column_diffuse_rotation = diffuse_rotation
    elif source == "none":
        config.multiple_scatter_source = sk.MultipleScatterSource.NoSource
    else:
        msg = f"unknown source {source}"
        raise ValueError(msg)
    config.num_sza = num_sza
    config.delta_m_scaling = delta_m_scaling
    geo = geometry(cos_sza, geometry_type, solar_azimuth, earth_radius_m)
    viewing = sk.ViewingGeometry()
    for ray in rays:
        viewing.add_ray(ray)
    atmosphere = sk.Atmosphere(
        geo, config, numwavel=len(optics), calculate_derivatives=False
    )
    for w, o in enumerate(optics):
        atmosphere.storage.total_extinction[:, w] = o["k"]
        atmosphere.storage.ssa[:, w] = o["ssa"]
        atmosphere.leg_coeff.a1[:, :, w] = 0.0
        atmosphere.leg_coeff.a1[: o["beta"].shape[1], :, w] = o["beta"].T
        if num_stokes == 3:
            for name in GREEK:
                view = getattr(atmosphere.leg_coeff, name)
                view[:, :, w] = 0.0
                if "greek" in o:
                    view[: o["greek"][name].shape[1], :, w] = o["greek"][name].T
    if modis is None:
        atmosphere.surface.albedo[:] = albedo
    else:
        atmosphere.surface.brdf = sk.constituent.brdf.PyMODIS(num_stokes)
        atmosphere.surface.brdf_args[:, :] = np.asarray(modis, dtype=float)[:, None]
    start = time.time()
    radiance = (
        sk.Engine(config, geo, viewing)
        .calculate_radiance(atmosphere)["radiance"]
        .to_numpy()
    )
    if num_stokes == 1:
        radiance = radiance[:, :, 0]
    return radiance, time.time() - start


def limb_rays(sza_deg, relaz_deg):
    c0 = np.cos(np.radians(sza_deg))
    return [sk.TangentAltitudeSolar(t, np.radians(relaz_deg), 200000, c0) for t in TAN]


def limb_geometry(sza_deg, relaz_deg, tangent_alt, max_step=500.0):
    """Sub-step points along a limb line of sight, ordered far side -> observer side.

    Returns (altitude, cos of the local SZA, mu, phi, step) where mu and phi
    describe the PROPAGATION direction (toward the observer) in the local
    (zenith, sunward-horizontal) frame of each point.  The sasktran2 relative
    azimuth relaz maps to phi = pi - relaz at the tangent point.
    """
    theta = np.radians(sza_deg)
    sun = np.array([0.0, 0.0, 1.0])
    up_t = np.array([np.sin(theta), 0.0, np.cos(theta)])
    e_s = (sun - np.cos(theta) * up_t) / np.sin(theta)
    e_3 = np.cross(up_t, e_s)
    look = np.cos(np.radians(relaz_deg)) * e_s + np.sin(np.radians(relaz_deg)) * e_3
    omega = -look
    r_t = RG + tangent_alt
    s_top = np.sqrt((RG + ALT[-1]) ** 2 - r_t**2)
    n = int(np.ceil(2 * s_top / max_step))
    ds = 2 * s_top / n
    s = s_top - (np.arange(n) + 0.5) * ds
    x = r_t * up_t[None, :] + s[:, None] * look[None, :]
    r = np.linalg.norm(x, axis=1)
    up = x / r[:, None]
    cos_loc = up @ sun
    mu = up @ omega
    e_s_loc = sun[None, :] - cos_loc[:, None] * up
    e_s_loc /= np.linalg.norm(e_s_loc, axis=1)[:, None]
    e_3_loc = np.cross(up, e_s_loc)
    phi = np.arctan2(e_3_loc @ omega, e_s_loc @ omega)
    return r - RG, cos_loc, mu, phi, ds


def los_ms_radiance(col, solutions, cos_grid, z, cos_loc, mu, phi, ds):
    """Multiple-scatter radiance of one line of sight from column solutions on cos_grid (ascending).

    The source is linear in altitude and in cos(SZA) between columns.
    """
    n, num_legendre = col.legendre.shape
    dtau = col.k(z) * ds
    tau_after = dtau[::-1].cumsum()[::-1] - dtau
    weight = np.exp(-tau_after) * (-np.expm1(-dtau))
    j0 = np.clip(np.searchsorted(col.altitudes, z) - 1, 0, n - 2)
    f = (z - col.altitudes[j0]) / (col.altitudes[j0 + 1] - col.altitudes[j0])
    num_columns = len(cos_grid)
    if num_columns > 1:
        i0 = np.clip(np.searchsorted(cos_grid, cos_loc) - 1, 0, num_columns - 2)
        g = np.clip(
            (cos_loc - cos_grid[i0]) / (cos_grid[i0 + 1] - cos_grid[i0]), 0.0, 1.0
        )
    else:
        i0, g = np.zeros(len(z), dtype=int), np.zeros(len(z))
    i1 = np.minimum(i0 + 1, num_columns - 1)
    source = np.zeros(len(z))
    for m in range(len(solutions[0].psi)):
        coef = np.stack(
            [sol.source_coefficients(col, m) for sol in solutions]
        )  # [K, N, L-m]
        for li, l in enumerate(range(m, num_legendre)):
            c = coef[:, :, li]
            lower = (1 - f) * c[i0, j0] + f * c[i0, j0 + 1]
            upper = (1 - f) * c[i1, j0] + f * c[i1, j0 + 1]
            source += (
                np.cos(m * phi) * ((1 - g) * lower + g * upper) * cc.pbar(l, m, mu)
            )
    return float(np.sum(weight * source))


def sza_grid_for(geometries, num_columns, pad_deg=3.0):
    """Ascending cos(SZA) grid covering every line of sight, padded so SZA derivatives are centred."""
    lo = min(g[1].min() for g in geometries)
    hi = max(g[1].max() for g in geometries)
    sza = np.linspace(
        np.degrees(np.arccos(hi)) - pad_deg,
        min(np.degrees(np.arccos(lo)) + pad_deg, 89.5),
        num_columns,
    )
    return np.cos(np.radians(sza))[::-1].copy()
