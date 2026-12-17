"""Engine limit and throttle-band behaviour of the vehicle model."""

import numpy as np
import pytest

from descent.vehicle import Vehicle

VEH = Vehicle(max_thrust_N=40000.0, min_throttle=0.1, isp_s=300.0, dry_mass_kg=7000.0,
              forbidden_throttle_band=(0.65, 0.925))


def test_limit_thrust_clips_magnitude_and_keeps_direction():
    over = np.array([30000.0, 0.0, 40000.0])  # |T| = 50000 N
    out = VEH.limit_thrust(over)
    assert np.linalg.norm(out) == pytest.approx(40000.0)
    np.testing.assert_allclose(out / np.linalg.norm(out), over / 50000.0)
    under = np.array([0.0, 1000.0, 0.0])
    assert np.linalg.norm(VEH.limit_thrust(under)) == pytest.approx(4000.0)
    inside = np.array([1000.0, 2000.0, 20000.0])
    np.testing.assert_array_equal(VEH.limit_thrust(inside), inside)


def test_zero_command_gives_min_thrust_up():
    np.testing.assert_allclose(VEH.limit_thrust(np.zeros(3)), [0.0, 0.0, 4000.0])


def test_thrust_scale_applies_after_limit():
    scaled = Vehicle(40000.0, 0.1, 300.0, 7000.0, thrust_scale=1.02)
    out = scaled.applied_thrust(np.array([0.0, 0.0, 50000.0]))
    np.testing.assert_allclose(out, [0.0, 0.0, 40800.0])


def test_forbidden_band_is_open_interval():
    flags = VEH.in_forbidden_band([0.6, 0.65, 0.8, 0.925, 1.0])
    np.testing.assert_array_equal(flags, [False, False, True, False, False])
