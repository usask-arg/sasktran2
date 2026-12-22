"""Plane-parallel residual of the curved-column source in a thick boundary layer.

Spec 2026-12-08 section 9 item 9.  The scene is the Mie gate scene of
tests/engine/test_curved_column.py (Rayleigh + lognormal H2SO4 at 450 nm,
aerosol optical depth 0.085, mostly a 1.5 km scale-height boundary layer),
with the aerosol extinction scaled by SCALE (3 -> 0.26, 26 -> 2.2).

Two scene definitions:
  "linear1km"  the gate's scene: every quantity sampled at 1 km and linear in
               altitude between the 1 km points (Rayleigh and aerosol
               extinction each linear), resampled exactly onto any finer grid;
  "analytic"   the exponential boundary layer sampled on the grid itself.

Quantity: multiple-scatter radiance = total(source) - total(single scatter only)
in the same geometry, for ground-viewing rays (cos SZA 0.6, relative azimuth
0/45/90/180, cos view 0.5/0.9).  The curved column runs at planet radius 1e9 m;
discrete ordinates in plane-parallel geometry.

Importable; run as a script for the headline table:
    python tools/curved_column/pp_residual.py
"""

from __future__ import annotations

import functools
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
import sasktran2 as sk
import scenes

ALT1 = scenes.ALT.copy()
C0 = 0.6
RAYS = [(relaz, cv) for relaz in (0.0, 45.0, 90.0, 180.0) for cv in (0.5, 0.9)]
NMOM = scenes.NMOM


def bl_ext(z):
    """Unscaled aerosol extinction [1/m] (scenes.AEROSOL_EXTINCTION as a function)."""
    return 1.0e-6 * np.exp(-0.5 * ((z - 20e3) / 3e3) ** 2) + 5.0e-5 * np.exp(-z / 1.5e3)


@functools.cache
def _components():
    """Rayleigh k on ALT1, Rayleigh beta, aerosol ssa and beta (altitude independent)."""
    r = scenes.rayleigh_optics([450.0])[0]
    m = scenes.mie_optics([450.0], extinction_wavelength_nm=450.0)[0]
    k_r = r["k"]
    beta_r = np.zeros(NMOM)
    beta_r[: r["beta"].shape[1]] = r["beta"][0]
    k_a = m["k"] - k_r
    sca_a = m["k"] * m["ssa"] - k_r * r["ssa"]
    beta_a = (
        m["k"][0] * m["ssa"][0] * m["beta"][0] - k_r[0] * r["ssa"][0] * beta_r
    ) / sca_a[0]
    ssa_a = sca_a[0] / k_a[0]
    assert np.allclose(k_a, scenes.AEROSOL_EXTINCTION, rtol=1e-6)
    assert np.allclose(r["ssa"], 1.0)
    return k_r, beta_r, ssa_a, beta_a


def optics(grid, scale, scene="linear1km"):
    """[dict(k, ssa, beta)] on grid."""
    k_r1, beta_r, ssa_a, beta_a = _components()
    if scene == "linear1km":
        k_r = np.interp(grid, ALT1, k_r1)
        k_a = scale * np.interp(grid, ALT1, bl_ext(ALT1))
    elif scene == "analytic":
        k_r = np.exp(np.interp(grid, ALT1, np.log(k_r1)))
        k_a = scale * bl_ext(grid)
    else:
        raise ValueError(scene)
    s_a = k_a * ssa_a
    k = k_r + k_a
    sca = k_r + s_a
    beta = (k_r[:, None] * beta_r[None, :] + s_a[:, None] * beta_a[None, :]) / sca[
        :, None
    ]
    return [dict(k=k, ssa=sca / k, beta=beta)]


def grid(dz_bl, top_bl=6000.0, dz_mid=None, z_mid=20000.0):
    """dz_bl spacing to top_bl, then dz_mid (default min(dz_bl*4, 1000)) to z_mid, 1 km above."""
    if dz_mid is None:
        dz_mid = min(4 * dz_bl, 1000.0)
    a = np.arange(0.0, top_bl, dz_bl)
    b = np.arange(top_bl, z_mid, dz_mid)
    c = np.arange(z_mid, 65000.0 + 1, 1000.0)
    return np.unique(np.round(np.concatenate([a, b, c]), 6))


def run(
    opt,
    alt,
    source,
    pp=False,
    num_streams=16,
    num_sza=1,
    cc_levels=None,
    num_threads=8,
    env=None,
):
    """Total radiance [ray] for optics opt on atmosphere grid alt."""
    config = sk.Config()
    config.num_threads = num_threads
    config.num_singlescatter_moments = max(NMOM, num_streams)
    config.num_streams = num_streams
    config.single_scatter_source = sk.SingleScatterSource.Exact
    config.delta_m_scaling = False
    if source == "do":
        config.multiple_scatter_source = sk.MultipleScatterSource.DiscreteOrdinates
    elif source == "do_full":
        config.single_scatter_source = sk.SingleScatterSource.DiscreteOrdinates
        config.multiple_scatter_source = sk.MultipleScatterSource.DiscreteOrdinates
    elif source == "cc":
        config.multiple_scatter_source = sk.MultipleScatterSource.CurvedColumn
        if cc_levels is not None:
            config.curved_column_altitude_grid_m = np.asarray(cc_levels, float)
    elif source == "so":
        config.multiple_scatter_source = sk.MultipleScatterSource.SuccessiveOrders
        config.num_successive_orders_iterations = 300
        config.successive_orders_relative_tolerance = 1e-9
    elif source == "none":
        config.multiple_scatter_source = sk.MultipleScatterSource.NoSource
    else:
        raise ValueError(source)
    config.num_sza = num_sza
    geo = sk.Geometry1D(
        cos_sza=C0,
        solar_azimuth=0.0,
        earth_radius_m=scenes.RG if pp else 1e9,
        altitude_grid_m=np.asarray(alt, float),
        interpolation_method=sk.InterpolationMethod.LinearInterpolation,
        geometry_type=(
            sk.GeometryType.PlaneParallel if pp else sk.GeometryType.Spherical
        ),
    )
    viewing = sk.ViewingGeometry()
    for relaz, cv in RAYS:
        viewing.add_ray(sk.GroundViewingSolar(C0, np.radians(relaz), cv, 200000))
    atmosphere = sk.Atmosphere(geo, config, numwavel=1, calculate_derivatives=False)
    o = opt[0]
    atmosphere.storage.total_extinction[:, 0] = o["k"]
    atmosphere.storage.ssa[:, 0] = o["ssa"]
    atmosphere.leg_coeff.a1[:, :, 0] = 0.0
    atmosphere.leg_coeff.a1[: o["beta"].shape[1], :, 0] = o["beta"].T
    atmosphere.surface.albedo[:] = scenes.ALBEDO
    old = {}
    for key, value in (env or {}).items():
        old[key] = os.environ.get(key)
        os.environ[key] = str(value)
    try:
        rad = sk.Engine(config, geo, viewing).calculate_radiance(atmosphere)["radiance"]
    finally:
        for key, value in old.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value
    return rad.to_numpy()[0, :, 0]


@functools.cache
def _ss(alt_key, scale, scene, pp, num_streams):
    alt = np.array(alt_key)
    return run(optics(alt, scale, scene), alt, "none", pp=pp, num_streams=num_streams)


def ms(alt, scale, source, scene="linear1km", pp=None, num_streams=16, **kw):
    """Multiple-scatter radiance [ray] = total - single scatter in the same geometry."""
    if pp is None:
        pp = source in ("do", "do_full")
    alt = np.asarray(alt, float)
    total = run(
        optics(alt, scale, scene), alt, source, pp=pp, num_streams=num_streams, **kw
    )
    return total - _ss(tuple(alt), scale, scene, pp, num_streams)


def pct(a, ref):
    d = 100 * (a - ref) / ref
    return f"{np.abs(d).max():6.3f} (mean {d.mean():+6.3f})"


if __name__ == "__main__":
    for scale in (1.0, 3.0, 26.0):
        t = time.time()
        cc = ms(ALT1, scale, "cc")
        do = ms(ALT1, scale, "do")
        print(
            f"scale {scale:4.0f}  1 km grid: CC-DO max|%| {pct(cc, do)}  ({time.time() - t:.1f} s)"
        )
