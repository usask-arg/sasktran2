"""Time the multiple-scatter sources on limb rays, one thread.

Run:  .pixi/envs/default/bin/python tools/curved_column/benchmark_engine.py
Prints engine construction time and calculation time per wavelength, and the
difference of each source from successive orders with 590 directions.
"""

from __future__ import annotations

import time

import numpy as np
import sasktran2 as sk
import scenes

SZA, RELAZ = 60.0, 0.0


def run(optics, source, num_sza, num_directions=None):
    config = sk.Config()
    config.num_threads = 1
    config.num_singlescatter_moments = scenes.NMOM
    config.num_streams = 16
    config.num_sza = num_sza
    config.delta_m_scaling = False
    config.single_scatter_source = sk.SingleScatterSource.Exact
    config.multiple_scatter_source = source
    if num_directions is not None:
        config.num_successive_orders_incoming = num_directions
        config.num_successive_orders_outgoing = num_directions
        config.num_successive_orders_iterations = 300
        config.successive_orders_relative_tolerance = 1e-9
    c0 = np.cos(np.radians(SZA))
    geometry = scenes.geometry(c0)
    viewing = sk.ViewingGeometry()
    for ray in scenes.limb_rays(SZA, RELAZ):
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
    start = time.perf_counter()
    engine = sk.Engine(config, geometry, viewing)
    built = time.perf_counter()
    radiance = engine.calculate_radiance(atmosphere)["radiance"].to_numpy()[:, :, 0]
    done = time.perf_counter()
    return radiance, built - start, 1e3 * (done - built) / len(optics)


if __name__ == "__main__":
    cases = (
        ("DO, num_sza=1", sk.MultipleScatterSource.DiscreteOrdinates, 1, None),
        ("DO, num_sza=5", sk.MultipleScatterSource.DiscreteOrdinates, 5, None),
        ("SO default, num_sza=5", sk.MultipleScatterSource.SuccessiveOrders, 5, None),
        ("CurvedColumn, num_sza=1", sk.MultipleScatterSource.CurvedColumn, 1, None),
        ("CurvedColumn, num_sza=5", sk.MultipleScatterSource.CurvedColumn, 5, None),
        ("CurvedColumn, num_sza=9", sk.MultipleScatterSource.CurvedColumn, 9, None),
    )
    for label, optics in (
        (
            "Rayleigh, 20 wavelengths",
            scenes.rayleigh_optics(np.linspace(330.0, 700.0, 20)),
        ),
        (
            "Rayleigh + aerosol (16 moments), 4 wavelengths",
            scenes.add_aerosol(scenes.rayleigh_optics(np.linspace(450.0, 750.0, 4))),
        ),
    ):
        print(
            f"\n{label}; limb SZA {SZA:.0f}, azimuth {RELAZ:.0f}; one thread",
            flush=True,
        )
        single, _, _ = run(optics, sk.MultipleScatterSource.NoSource, 1)
        reference, _, ref_ms = run(
            optics, sk.MultipleScatterSource.SuccessiveOrders, 5, 590
        )
        ms_reference = reference - single
        print(f"  SO 590 directions reference: {ref_ms:.1f} ms / wavelength")
        print(
            "  source                     construct s   ms / wavelength   max |error| % of MS",
            flush=True,
        )
        for name, source, num_sza, num_directions in cases:
            radiance, construct, per_wavelength = run(
                optics, source, num_sza, num_directions
            )
            error = 100 * np.max(
                np.abs(radiance - single - ms_reference) / ms_reference
            )
            print(
                f"  {name:26s} {construct:10.2f}   {per_wavelength:14.2f}   {error:12.2f}",
                flush=True,
            )
