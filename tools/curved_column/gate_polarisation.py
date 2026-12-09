"""Accuracy and cost of the curved column with polarisation on limb rays (spec gate P3).

Run:  .pixi/envs/default/bin/python tools/curved_column/gate_polarisation.py
For Rayleigh, Rayleigh plus a g = 0.7 Henyey-Greenstein aerosol (a1 only) and
Rayleigh plus a lognormal H2SO4 Mie aerosol (all four Greek coefficients), 16
moments, at relative azimuth 0 and 90 degrees: the largest difference of the
multiple-scatter I, Q and U from successive orders with 590 directions, as a
percentage of the multiple-scatter I, and the engine time per wavelength (one
thread, including engine construction) of the curved column with num_stokes 1
and 3.  Gate P3: Q and U within 1 % for every case.
Takes several minutes, mostly in the successive-orders reference.
"""

from __future__ import annotations

import numpy as np
import scenes

SZA = 60.0
WAVELENGTHS = np.linspace(450.0, 750.0, 4)
SCENES = {
    "rayleigh": lambda: scenes.rayleigh_optics(WAVELENGTHS, num_stokes=3),
    "rayleigh + HG": lambda: scenes.add_aerosol(
        scenes.rayleigh_optics(WAVELENGTHS, num_stokes=3)
    ),
    "rayleigh + Mie": lambda: scenes.mie_optics(WAVELENGTHS, num_stokes=3),
}


if __name__ == "__main__":
    c0 = np.cos(np.radians(SZA))
    print(
        f"SZA {SZA:.0f}, 5 SZA columns, {len(WAVELENGTHS)} wavelengths "
        f"{WAVELENGTHS[0]:.0f}-{WAVELENGTHS[-1]:.0f} nm, tangent altitudes "
        f"{scenes.TAN[0] / 1e3:.0f}-{scenes.TAN[-1] / 1e3:.0f} km",
        flush=True,
    )
    print(
        "  scene             relaz   max|err| % of MS I: I      Q      U"
        "   ms/wavelength: scalar  vector",
        flush=True,
    )
    for name, make_optics in SCENES.items():
        optics = make_optics()
        for relaz in (0.0, 90.0):
            rays = scenes.limb_rays(SZA, relaz)

            def run(source, num_stokes=3, **kwargs):
                return scenes.run_engine(
                    optics, c0, rays, source, num_sza=5, num_stokes=num_stokes, **kwargs
                )

            single, _ = run("none", num_threads=1)
            reference, _ = run("so", num_directions=590, num_threads=8)
            curved, vector_seconds = run("cc", num_threads=1)
            _, scalar_seconds = run("cc", num_stokes=1, num_threads=1)
            ms_i = (reference - single)[..., 0]
            error = 100 * np.max(
                np.abs(curved - reference) / ms_i[..., None], axis=(0, 1)
            )
            per_wavelength = 1e3 / len(WAVELENGTHS)
            print(
                f"  {name:16s} {relaz:5.0f}   "
                f"{error[0]:21.3f} {error[1]:6.3f} {error[2]:6.3f}"
                f"   {scalar_seconds * per_wavelength:20.1f} "
                f"{vector_seconds * per_wavelength:7.1f}",
                flush=True,
            )
