"""Time the curved-column derivatives on limb rays, one thread.

Run:  .pixi/envs/default/bin/python tools/curved_column/benchmark_derivatives.py
Prints ms per wavelength for radiance only, the full Jacobian (wf_*), one
native JVP and one native VJP, for the curved column (CC, and CC f4 with
curved_column_forcing_order = 4) and, for comparison, discrete ordinates
(radiance and Jacobian).  Each is the best of REPEATS runs.

Memory: the curved column peaks at about 0.4 GB here, with or without
derivatives.  Discrete ordinates on these limb rays needs about 1.7 GB per
solar angle at 16 streams in scalar mode and over 3 GB in vector mode, so it is
run as a scalar reference only, with num_sza = 1.  Running it with num_sza = 5
and num_stokes = 3 used tens of GB.
"""

from __future__ import annotations

import time

import numpy as np
import sasktran2 as sk
import scenes
import xarray as xr

SZA, RELAZ = 60.0, 0.0
REPEATS = 5


def setup(
    optics,
    source,
    num_stokes,
    num_streams,
    num_sza=5,
    derivatives=True,
    forcing_order=0,
):
    config = sk.Config()
    config.curved_column_forcing_order = forcing_order
    config.num_threads = 1
    config.num_stokes = num_stokes
    config.num_singlescatter_moments = scenes.NMOM
    config.num_streams = num_streams
    config.num_sza = num_sza
    config.delta_m_scaling = False
    config.single_scatter_source = sk.SingleScatterSource.Exact
    config.multiple_scatter_source = source
    c0 = np.cos(np.radians(SZA))
    geometry = scenes.geometry(c0)
    viewing = sk.ViewingGeometry()
    for ray in scenes.limb_rays(SZA, RELAZ):
        viewing.add_ray(ray)
    atmosphere = sk.Atmosphere(
        geometry, config, numwavel=len(optics), calculate_derivatives=derivatives
    )
    for w, o in enumerate(optics):
        atmosphere.storage.total_extinction[:, w] = o["k"]
        atmosphere.storage.ssa[:, w] = o["ssa"]
        atmosphere.leg_coeff.a1[:, :, w] = 0.0
        atmosphere.leg_coeff.a1[: o["beta"].shape[1], :, w] = o["beta"].T
        if num_stokes == 3:
            for name in scenes.GREEK:
                view = getattr(atmosphere.leg_coeff, name)
                view[:, :, w] = 0.0
                if "greek" in o:
                    view[: o["greek"][name].shape[1], :, w] = o["greek"][name].T
    atmosphere.surface.albedo[:] = scenes.ALBEDO
    engine = sk.Engine(config, geometry, viewing)
    return engine, atmosphere


def timed(function):
    best = np.inf
    for _ in range(REPEATS):
        start = time.perf_counter()
        function()
        best = min(best, time.perf_counter() - start)
    return best


def main():
    num_wavelengths = 1
    wavelengths = np.linspace(450.0, 750.0, num_wavelengths)
    print(
        f"Rayleigh + HG aerosol (16 moments), {num_wavelengths} wavelengths; "
        f"limb SZA {SZA:.0f}, {len(scenes.limb_rays(SZA, RELAZ))} rays, "
        "one thread; ms per wavelength (DO: scalar only, num_sza = 1)"
    )
    print(
        "  source  stokes  streams   radiance   jacobian        jvp        vjp",
        flush=True,
    )
    for num_stokes in (1, 3):
        optics = scenes.add_aerosol(scenes.rayleigh_optics(wavelengths, num_stokes))
        runs = [
            (sk.MultipleScatterSource.CurvedColumn, "CC", 16, 5, 0),
            (sk.MultipleScatterSource.CurvedColumn, "CC f4", 16, 5, 4),
            (sk.MultipleScatterSource.CurvedColumn, "CC", 8, 5, 0),
            (sk.MultipleScatterSource.CurvedColumn, "CC f4", 8, 5, 4),
        ]
        if num_stokes == 1:
            runs.append((sk.MultipleScatterSource.DiscreteOrdinates, "DO", 16, 1, 0))
        for source, label, num_streams, num_sza, forcing_order in runs:
            # An atmosphere with calculate_derivatives=True computes the full
            # Jacobian even when derivatives=False only drops the wf_* output,
            # so radiance is timed on its own atmosphere.
            engine, atmosphere = setup(
                optics,
                source,
                num_stokes,
                num_streams,
                num_sza,
                derivatives=False,
                forcing_order=forcing_order,
            )
            radiance = timed(
                lambda engine=engine, atmosphere=atmosphere: engine.calculate_radiance(
                    atmosphere
                )
            )
            engine, atmosphere = setup(
                optics,
                source,
                num_stokes,
                num_streams,
                num_sza,
                forcing_order=forcing_order,
            )
            jacobian = timed(
                lambda engine=engine, atmosphere=atmosphere: engine.calculate_radiance(
                    atmosphere, derivatives=True
                )
            )
            jvp = vjp = float("nan")
            if source == sk.MultipleScatterSource.CurvedColumn:
                linearization = engine.linearize(atmosphere)
                tangent = linearization.tangent_template[["extinction"]]
                tangent["extinction"].data[:] = 1e-7
                jvp = timed(lambda lin=linearization, t=tangent: lin.jvp(t))
                cotangent = xr.ones_like(linearization.value)
                vjp = timed(
                    lambda lin=linearization, c=cotangent: lin.vjp(
                        c, parameters=("extinction",)
                    )
                )
            scale = 1e3 / num_wavelengths
            print(
                f"  {label:6s}  {num_stokes:6d}  {num_streams:7d}  "
                f"{radiance * scale:9.1f}  {jacobian * scale:9.1f}  "
                f"{jvp * scale:9.1f}  {vjp * scale:9.1f}",
                flush=True,
            )


if __name__ == "__main__":
    main()
