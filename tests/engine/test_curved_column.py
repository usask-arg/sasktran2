"""Engine tests for MultipleScatterSource.CurvedColumn."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest
import sasktran2 as sk

sys.path.insert(
    0, str(Path(__file__).resolve().parents[2] / "tools" / "curved_column")
)

import scenes


def _config(num_stokes=1, delta_m_scaling=False):
    config = sk.Config()
    config.num_stokes = num_stokes
    config.num_threads = 1
    config.single_scatter_source = sk.SingleScatterSource.Exact
    config.multiple_scatter_source = sk.MultipleScatterSource.CurvedColumn
    config.delta_m_scaling = delta_m_scaling
    return config


def _radiance(config, geometry_type=sk.GeometryType.Spherical, derivatives=False):
    geometry = scenes.geometry(0.5, geometry_type)
    viewing = sk.ViewingGeometry()
    # A ground-viewing ray is valid in every geometry type.  A limb ray is
    # rejected in plane-parallel geometry whatever the source, which would
    # let test_rejects_plane_parallel_geometry pass for the wrong reason.
    viewing.add_ray(sk.GroundViewingSolar(0.5, 0.0, 0.8, 200000))
    atmosphere = sk.Atmosphere(
        geometry, config, numwavel=1, calculate_derivatives=derivatives
    )
    optics = scenes.rayleigh_optics([450.0])[0]
    atmosphere.storage.total_extinction[:, 0] = optics["k"]
    atmosphere.storage.ssa[:, 0] = optics["ssa"]
    atmosphere.leg_coeff.a1[:3, :, 0] = optics["beta"].T
    atmosphere.surface.albedo[:] = scenes.ALBEDO
    return sk.Engine(config, geometry, viewing).calculate_radiance(atmosphere)


def test_enum_round_trips_through_config():
    config = sk.Config()
    config.multiple_scatter_source = sk.MultipleScatterSource.CurvedColumn
    assert config.multiple_scatter_source == sk.MultipleScatterSource.CurvedColumn


# Configuration validation logs the reason and raises RuntimeError without
# the reason in the message.  With DiscreteOrdinates in place of CurvedColumn
# all three calls below return a radiance, so the error can only come from
# the validation added in this task.
def test_rejects_vector_calculation():
    with pytest.raises(RuntimeError):
        _radiance(_config(num_stokes=3))


def test_rejects_delta_m_scaling():
    with pytest.raises(RuntimeError):
        _radiance(_config(delta_m_scaling=True))


def test_rejects_plane_parallel_geometry():
    with pytest.raises(RuntimeError):
        _radiance(_config(), geometry_type=sk.GeometryType.PlaneParallel)
