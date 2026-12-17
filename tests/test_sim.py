"""Closed-loop simulator: zero-order hold, touchdown handling, and an end-to-end run."""

import numpy as np
import pytest

from descent.dynamics import G0_STANDARD, uniform_gravity
from descent.guidance.baseline import baseline_from_scenario
from descent.metrics import compute_metrics
from descent.scenarios import load_scenario
from descent.sim import run_scenario, simulate
from descent.vehicle import Vehicle

G = uniform_gravity(1.62)


class ConstantThrust:
    """Test guidance: fixed thrust vector; records the times it is called."""

    def __init__(self, thrust):
        self.thrust = np.asarray(thrust, dtype=float)
        self.calls = []

    def command(self, t, state):
        self.calls.append(t)
        return self.thrust


def test_guidance_called_at_its_period_with_zero_order_hold():
    veh = Vehicle(50000.0, 0.0, 300.0, 1000.0)
    gd = ConstantThrust([0.0, 0.0, 20000.0])
    x0 = np.array([0.0, 0.0, 1e5, 0.0, 0.0, 0.0, 10000.0])
    res = simulate(gd, x0, veh, G, integration_step_s=0.1, guidance_period_s=2.0, t_max_s=10.0)
    np.testing.assert_allclose(gd.calls, [0.0, 2.0, 4.0, 6.0, 8.0], atol=1e-12)
    assert res.termination == "t_max"
    assert res.t[-1] == pytest.approx(10.0)
    assert res.thrust_commanded.shape == (100, 3)


def test_rejects_period_that_is_not_a_step_multiple():
    veh = Vehicle(50000.0, 0.0, 300.0, 1000.0)
    x0 = np.array([0.0, 0.0, 1e5, 0.0, 0.0, 0.0, 10000.0])
    with pytest.raises(ValueError):
        simulate(ConstantThrust([0, 0, 1]), x0, veh, G, 0.1, 0.25, 10.0)


def test_free_fall_touchdown_time_and_speed():
    """Zero thrust from rest at height h: t = sqrt(2h/g), v = g t."""
    veh = Vehicle(50000.0, 0.0, 300.0, 1000.0)  # min throttle 0 so zero command gives no thrust
    h = 1000.0
    x0 = np.array([0.0, 0.0, h, 0.0, 0.0, 0.0, 10000.0])
    res = simulate(ConstantThrust([0, 0, 0]), x0, veh, G, 0.1, 1.0, 100.0)
    t_exact = np.sqrt(2 * h / 1.62)
    assert res.termination == "touchdown"
    assert res.t[-1] == pytest.approx(t_exact, abs=1e-8)
    assert res.states[-1, 2] == pytest.approx(0.0, abs=1e-6)
    assert -res.states[-1, 5] == pytest.approx(1.62 * t_exact, abs=1e-7)


def test_sim_constant_burn_mass_matches_rocket_equation():
    veh = Vehicle(50000.0, 0.1, 311.0, 1000.0)
    thrust = np.array([0.0, 0.0, 30000.0])
    x0 = np.array([0.0, 0.0, 1e6, 0.0, 0.0, 0.0, 15000.0])
    res = simulate(ConstantThrust(thrust), x0, veh, G, 0.1, 2.0, 100.0)
    ve = 311.0 * G0_STANDARD
    m_exact = 15000.0 - 30000.0 / ve * 100.0
    assert res.states[-1, 6] == pytest.approx(m_exact, abs=1e-8)
    dvz = res.states[-1, 5] - (-1.62 * 100.0)
    assert dvz == pytest.approx(ve * np.log(15000.0 / m_exact), abs=1e-8)


def test_baseline_lands_on_nominal_scenario():
    """End-to-end regression check; thresholds are loose sanity bounds, not requirements."""
    sc = load_scenario("lm_pdi_nominal")
    m = compute_metrics(run_scenario(baseline_from_scenario(sc), sc), sc)
    assert m["landed"]
    assert m["propellant_remaining_kg"] > 0
    assert m["touchdown_vertical_speed_mps"] < 1.0
    assert m["touchdown_horizontal_speed_mps"] < 1.0
    assert m["terminal_position_error_m"] < 5.0
    assert m["thrust_above_max_count"] == 0
