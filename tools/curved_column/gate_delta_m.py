"""Accuracy of curved column with delta-M on limb rays (spec gate M3).

Run:  .pixi/envs/default/bin/python tools/curved_column/gate_delta_m.py
For Henyey-Greenstein aerosols (g = 0.7 with 16 and 32 moments, g = 0.85
with 64 moments) prints, for each order N, the engine time per wavelength
(one thread, including engine construction) and the largest difference of
the total radiance from successive orders with 590 directions and all
moments (no delta-M), as a percentage of the multiple-scatter signal: once
with N as the cap on the orders that scatter again (no delta-M) and once
with delta-M of order N.  Gate M3: delta-M within 1 % for every case.
Takes several minutes, mostly in the successive-orders reference.
"""

from __future__ import annotations

import numpy as np
import scenes

SZA = 60.0
CASES = ((0.7, 16, (8,)), (0.7, 32, (8, 16)), (0.85, 64, (8, 16)))


if __name__ == "__main__":
    c0 = np.cos(np.radians(SZA))
    wavelengths = np.linspace(450.0, 750.0, 4)
    for g, nmom, orders in CASES:
        optics = scenes.add_aerosol(
            scenes.rayleigh_optics(wavelengths), g=g, nmom=nmom
        )
        for relaz in (0.0, 90.0):
            rays = scenes.limb_rays(SZA, relaz)
            single, _ = scenes.run_engine(
                optics, c0, rays, "none", num_sza=5, num_threads=1
            )
            reference, _ = scenes.run_engine(
                optics, c0, rays, "so", num_sza=5, num_directions=590, num_threads=8
            )
            ms = reference - single
            print(
                f"\ng = {g}, {nmom} moments, relative azimuth {relaz:.0f}, "
                f"SZA {SZA:.0f}, 5 SZA columns, one thread",
                flush=True,
            )
            print(
                "    N   cap: ms/wavelength  max|err| % of MS"
                "   delta-M: ms/wavelength  max|err| % of MS",
                flush=True,
            )
            for order in orders:
                row = []
                for delta_m in (False, True):
                    radiance, seconds = scenes.run_engine(
                        optics,
                        c0,
                        rays,
                        "cc",
                        num_sza=5,
                        num_streams=order,
                        num_threads=1,
                        delta_m_scaling=delta_m,
                    )
                    error = 100 * np.max(np.abs(radiance - reference) / ms)
                    row += [1e3 * seconds / len(wavelengths), error]
                print(
                    f"  {order:3d}   {row[0]:17.1f}  {row[1]:16.3f}"
                    f"   {row[2]:21.1f}  {row[3]:16.3f}",
                    flush=True,
                )
