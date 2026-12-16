"""Gate 1: isotropic scattering, tangent-ray solver vs the brute-force oracle.

Run:  python tools/curved_column/gate_oracle.py
Pass: every printed error is below 0.1 %.
"""

from __future__ import annotations

import curved_column as cc
import isotropic_oracle as oracle
import numpy as np


def errors(tau_v=0.3, albedo=0.3, sza_deg=(0.0, 60.0, 80.0, 85.0), n_core=16):
    """Return {sza: (max % error of the multiple-scatter source over 0-50 km, % error of the ground radiance)}."""
    k0 = tau_v / oracle.H_SCALE
    z, lam = oracle.build_lambda(oracle.RE, k0, 0)
    n = len(z)
    scale = np.concatenate([np.ones(n), [albedo]])[:, None]
    inverse = np.linalg.inv(np.eye(n + 1) - scale * lam[0])

    def extinction(zz):
        return k0 * np.exp(-np.asarray(zz) / oracle.H_SCALE)

    col = cc.Column(
        oracle.RE,
        z,
        extinction(z),
        np.ones(n),
        np.ones((n, 1)),
        albedo,
        extinction_fn=extinction,
    )
    solver = cc.CurvedColumnSolver(col, n_core=n_core)
    out = {}
    for sza in sza_deg:
        c = np.cos(np.radians(sza))
        transmission = oracle.solar_transmission(oracle.RE, k0, z, np.array([c]))[:, 0]
        q = np.concatenate(
            [transmission / (4 * np.pi), [albedo / np.pi * c * transmission[0]]]
        )
        x = inverse @ q
        sol = solver.solve(c, transmission=transmission)
        ms_oracle = x[:n] - q[:n]
        ms_solver = sol.psi[0][:, 0]
        source_error = 100 * np.max(np.abs(ms_solver - ms_oracle)[:51] / ms_oracle[:51])
        ground_error = 100 * (sol.ground_radiance - x[n]) / x[n] if x[n] > 0 else 0.0
        out[sza] = (source_error, ground_error)
    return out


if __name__ == "__main__":
    for tau_v, albedo in ((0.3, 0.3), (1.0, 0.0), (0.1, 0.9)):
        print(f"vertical optical depth {tau_v}, albedo {albedo}")
        for sza, (source_error, ground_error) in errors(tau_v, albedo).items():
            print(
                f"  SZA {sza:4.0f}: MS source max error 0-50 km {source_error:.4f} %, ground radiance {ground_error:+.4f} %"
            )
