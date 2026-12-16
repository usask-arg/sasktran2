"""Accuracy and cost of the curved-column cap on orders that scatter again.

Run:  .pixi/envs/default/bin/python tools/curved_column/gate_cap.py
For a forward-peaked aerosol with 16 and 32 Legendre moments on limb rays,
prints the engine time per wavelength (one thread) for each num_streams cap,
the difference from successive orders with 590 directions, and the difference
from no cap, both as the largest percentage of the multiple-scatter signal.
Takes a few minutes, mostly in the successive-orders reference.
"""

from __future__ import annotations

import time

import numpy as np
import sasktran2 as sk
import scenes

SZA = 60.0


def run(optics, source, nmom, relaz, num_streams=16, num_directions=None):
    config = sk.Config()
    config.num_threads = 1
    config.num_singlescatter_moments = nmom
    config.num_streams = num_streams
    config.num_sza = 5
    config.delta_m_scaling = False
    config.single_scatter_source = sk.SingleScatterSource.Exact
    config.multiple_scatter_source = source
    if num_directions is not None:
        config.num_successive_orders_incoming = num_directions
        config.num_successive_orders_outgoing = num_directions
        config.num_successive_orders_iterations = 300
        config.successive_orders_relative_tolerance = 1e-9
    geometry = scenes.geometry(np.cos(np.radians(SZA)))
    viewing = sk.ViewingGeometry()
    for ray in scenes.limb_rays(SZA, relaz):
        viewing.add_ray(ray)
    atmosphere = sk.Atmosphere(
        geometry, config, numwavel=len(optics), calculate_derivatives=False
    )
    for w, o in enumerate(optics):
        atmosphere.storage.total_extinction[:, w] = o["k"]
        atmosphere.storage.ssa[:, w] = o["ssa"]
        atmosphere.leg_coeff.a1[:, :, w] = 0.0
        atmosphere.leg_coeff.a1[: o["beta"].shape[1], :, w] = o["beta"].T
    atmosphere.surface.albedo[:] = scenes.ALBEDO
    engine = sk.Engine(config, geometry, viewing)
    start = time.perf_counter()
    radiance = engine.calculate_radiance(atmosphere)["radiance"].to_numpy()[:, :, 0]
    return radiance, 1e3 * (time.perf_counter() - start) / len(optics)


if __name__ == "__main__":
    wavelengths = np.linspace(450.0, 750.0, 4)
    for nmom, caps in ((16, (2, 4, 6, 8, 12, 16)), (32, (4, 8, 12, 16, 24, 32))):
        optics = scenes.add_aerosol(scenes.rayleigh_optics(wavelengths), nmom=nmom)
        for relaz in (0.0, 90.0):
            single, _ = run(optics, sk.MultipleScatterSource.NoSource, nmom, relaz)
            so, _ = run(
                optics,
                sk.MultipleScatterSource.SuccessiveOrders,
                nmom,
                relaz,
                num_directions=590,
            )
            ms_reference = so - single
            uncapped, _ = run(
                optics, sk.MultipleScatterSource.CurvedColumn, nmom, relaz, nmom
            )
            print(
                f"\n{nmom} moments, relative azimuth {relaz:.0f}, SZA {SZA:.0f}, "
                "5 SZA columns, one thread",
                flush=True,
            )
            print(
                "  cap   ms/wavelength   max|err| % of MS vs SO-590   "
                "max|cap - no cap| % of MS",
                flush=True,
            )
            for cap in caps:
                radiance, ms = run(
                    optics, sk.MultipleScatterSource.CurvedColumn, nmom, relaz, cap
                )
                error = 100 * np.max(np.abs(radiance - so) / ms_reference)
                own = 100 * np.max(np.abs(radiance - uncapped) / ms_reference)
                print(
                    f"  {cap:3d}   {ms:13.1f}   {error:26.3f}   {own:24.3f}",
                    flush=True,
                )
