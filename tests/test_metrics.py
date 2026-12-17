"""Metric definitions on hand-built inputs."""

import numpy as np
import pytest

from descent.metrics import glide_slope_margin_m, thrust_bound_violations
from descent.vehicle import Vehicle


def test_glide_slope_margin_hand_values():
    target = np.zeros(3)
    pts = np.array([
        [-1000.0, 0.0, 1000.0],   # 45 deg elevation
        [0.0, -1000.0, 0.0],      # on the ground, 1000 m crossrange
        [0.0, 0.0, 50.0],         # directly above
    ])
    m = glide_slope_margin_m(pts, target, glide_slope_deg=45.0)
    np.testing.assert_allclose(m, [0.0, -1000.0, 50.0], atol=1e-9)
    limited = glide_slope_margin_m(pts, target, glide_slope_deg=45.0, range_m=500.0)
    assert np.isnan(limited[0]) and np.isnan(limited[1]) and limited[2] == pytest.approx(50.0)


def test_thrust_bound_violation_counts():
    veh = Vehicle(max_thrust_N=1000.0, min_throttle=0.1, isp_s=300.0, dry_mass_kg=1.0)
    cmds = np.array([[0, 0, 500.0], [0, 0, 1200.0], [0, 50.0, 0], [0, 0, 1000.0]])
    above, below, worst = thrust_bound_violations(cmds, veh)
    assert (above, below) == (1, 1)
    assert worst == pytest.approx(200.0)
