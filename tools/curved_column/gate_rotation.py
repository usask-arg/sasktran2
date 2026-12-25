"""The curved column's finite-rotation options against a converged successive-orders limb reference.

Run:  python tools/curved_column/gate_rotation.py            compare (minutes)
      python tools/curved_column/gate_rotation.py reference  recompute the reference (hours, 45 GB)

Scene: US76 Rayleigh plus a Henyey-Greenstein aerosol (g = 0.7, scenes.add_aerosol),
450 and 750 nm, limb views at tangent altitudes 10/20/30/40/50 km, SZA 80 and
85, relative azimuth 0 and 90.  Prints the error in % of the reference's
multiple-scatter radiance of: the default, curved_column_ladder_orders 2,
curved_column_forcing_order 2 and 4, and 4 with curved_column_diffuse_rotation.

Successive orders with its default grids cannot judge these options:

  - its columns span the solar zenith angles of the lines of sight only and the
    source is constant beyond them, so at relative azimuth 90 its diffuse field
    does not rotate at all.  Two guard rays at SZA -/+ HALF_WIDTH widen them;
  - at 40-50 km it still moves by several percent between 770 and 1202
    directions;
  - 1 km levels put it up to 1.4 % low.

One calculation cannot be converged in all of these at once, so the reference
is the product of a run with many directions and ratios of cheaper runs, one
per grid (reference() below).  The ratios depend on the number of directions
by at most 0.1 % (docs/specs/2026-12-16-curved-column-shifted-forcing-design.md,
section 5.2).  The number of directions is what remains: between the last two
tried the reference moves by up to 0.3 % at 10-40 km (0.8 % at 50 km) at
relative azimuth 90, and by up to 1.1 % (2.6 %) at 0.  The atmosphere is
piecewise linear on the 1 km levels in every run.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import sasktran2 as sk
import scenes

WAVELENGTHS = [450.0, 750.0]
CASES = [(80, 0), (80, 90), (85, 0), (85, 90)]
HALF_WIDTH = 16.0  # degrees: the longest diffuse flight turns by this much
LEVELS = scenes.ALT.copy()
REFERENCE = Path(__file__).with_name("rotation_reference.json")


def optics_on(spacing):
    """The scene's optics on levels `spacing` metres apart, linear between the 1 km ones."""
    base = scenes.add_aerosol(scenes.rayleigh_optics(WAVELENGTHS))
    z = np.arange(0.0, LEVELS[-1] + 1.0, spacing)
    out = []
    for o in base:
        scattering = o["k"] * o["ssa"]
        k = np.interp(z, LEVELS, o["k"])
        s = np.interp(z, LEVELS, scattering)
        beta = np.stack([np.interp(z, LEVELS, scattering * b) for b in o["beta"].T], 1)
        out.append({"k": k, "ssa": s / k, "beta": beta / s[:, None]})
    return z, out


def multiple_scatter(
    sza, relaz, source, spacing=1000.0, half_width=0.0, num_threads=24, **kwargs
):
    """[wavelength, tangent altitude]; half_width > 0 adds the guard rays."""
    original = scenes.ALT
    z, optics = optics_on(spacing)
    scenes.ALT = z
    try:
        c0 = np.cos(np.radians(sza))
        rays = scenes.limb_rays(sza, relaz)
        n = len(rays)
        if half_width > 0:
            rays += [
                sk.GroundViewingSolar(np.cos(np.radians(s)), 0.0, 0.999999, 200000.0)
                for s in (sza - half_width, sza + half_width)
            ]
        single, _ = scenes.run_engine(optics, c0, rays, "none")
        total, _ = scenes.run_engine(
            optics, c0, rays, source, num_threads=num_threads, **kwargs
        )
    finally:
        scenes.ALT = original
    return (total - single)[:, :n]


def reference(sza, relaz):
    def so(directions, num_sza, **kwargs):
        return multiple_scatter(
            sza, relaz, "so", num_directions=directions, num_sza=num_sza, **kwargs
        )

    # columns over -/+ HALF_WIDTH, extrapolated in their spacing
    w33 = so(194, 33, half_width=HALF_WIDTH)
    w65 = so(194, 65, half_width=HALF_WIDTH)
    wide = w65 + (w65 - w33) / 3.0
    if relaz == 90:
        # the lines of sight see one solar zenith angle: two columns do
        base = so(3470, 2) * wide / so(194, 33)
        levels = so(194, 2, spacing=250.0) / so(194, 2)
    else:
        base = so(2030, 5) * (so(1202, 9) / so(1202, 5)) * (wide / so(194, 9))
        levels = so(194, 5, spacing=250.0) / so(194, 5)
    return base * levels


def compare():
    stored = json.loads(REFERENCE.read_text())
    variants = {
        "default": {},
        "ladder 2": {"ladder_orders": 2},
        "forcing 2": {"forcing_order": 2},
        "forcing 4": {"forcing_order": 4},
        "forcing 4 + diffuse": {"forcing_order": 4, "diffuse_rotation": True},
    }
    for sza, relaz in CASES:
        ref = np.array(stored[f"{sza}_{relaz}"])
        results = {
            name: multiple_scatter(
                sza,
                relaz,
                "cc",
                spacing=250.0,
                num_sza=17 if relaz == 0 else 2,
                **kwargs,
            )
            for name, kwargs in variants.items()
        }
        for w, wavelength in enumerate(WAVELENGTHS):
            print(f"SZA {sza}, relative azimuth {relaz}, {wavelength:.0f} nm")
            for name, ms in results.items():
                error = 100.0 * (ms[w] / ref[w] - 1.0)
                rms = np.sqrt(np.mean(error[:4] ** 2))
                print(
                    f"  {name:20s}",
                    " ".join(f"{e:6.2f}" for e in error),
                    f"  rms 10-40 km {rms:.2f}",
                )


if __name__ == "__main__":
    if sys.argv[1:] == ["reference"]:
        values = {f"{s}_{a}": reference(s, a).tolist() for s, a in CASES}
        REFERENCE.write_text(json.dumps(values, indent=1) + "\n")
    else:
        compare()
