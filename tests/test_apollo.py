"""Apollo-style target-referenced guidance: equations, time-to-go, throttle logic, closed loop.

The ideal-case tests use unconstrained thrust (min throttle 0, very large max
thrust) and no dispersions, so any miss comes from the law and the
discretisation, not from saturation.
"""

import dataclasses

import numpy as np
import pytest

from descent.dynamics import derivatives, rk4_step
from descent.gravity import UniformGravity
from descent.guidance.apollo import (APPROACH, BRAKING, TERMINAL, ApolloGuidance, ThrottleLogic,
                                     apollo_from_scenario, apollo_targets_for_scenario,
                                     non_thrust_accel_fn, quadratic_guidance_accel, solve_time_to_go)
from descent.guidance.apollo_targets import PhaseTargets, reference_throttle, solve_quartic
from descent.metrics import compute_metrics
from descent.scenarios import load_scenario
from descent.sim import run_scenario

G_UNIFORM = np.array([0.0, 0.0, -1.62])


@pytest.fixture(scope="module")
def scenario():
    return load_scenario("lm_pdi_nominal")


@pytest.fixture(scope="module")
def targets(scenario):
    return apollo_targets_for_scenario(scenario)


def _random_phase(rng, T_switch=-1.0):
    """A phase with arbitrary, moderately sized targets (frame L, SI)."""
    return PhaseTargets(rng.normal(0, 1000, 3), rng.normal(0, 20, 3), rng.normal(0, 1, 3),
                        rng.normal(0, 0.01, 3), rng.normal(0, 1e-4, 3), T_switch)


# ---------------------------------------------------------------------------
# Equations

def test_quadratic_law_matches_direct_boundary_value_solve():
    """Eq. 7 equals a(L) of the quadratic-in-time acceleration that meets R, V, A at T = 0,
    found here independently by solving the 3x3 linear system for its coefficients."""
    rng = np.random.default_rng(0)
    for _ in range(20):
        tg = _random_phase(rng)
        r, v = rng.normal(0, 2000, 3), rng.normal(0, 50, 3)
        T, lead = -rng.uniform(5, 300), rng.uniform(0, 3)
        tau = -T
        # a(s) = c0 + c1 s + c2 s^2 for s in [0, tau]; integrate twice.
        M = np.array([[tau**2 / 2, tau**3 / 6, tau**4 / 12],
                      [tau, tau**2 / 2, tau**3 / 3],
                      [1.0, tau, tau**2]])
        rhs = np.array([tg.R_m - r - v * tau, tg.V_mps - v, tg.A_mps2])
        c = np.linalg.solve(M, rhs)
        expected = c[0] + c[1] * lead + c[2] * lead**2
        np.testing.assert_allclose(quadratic_guidance_accel(tg, r, v, T, lead), expected,
                                   rtol=1e-9, atol=1e-12)


def test_quartic_solve_reproduces_its_conditions():
    rng = np.random.default_rng(1)
    vals = [rng.normal(0, s, 3) for s in (1e4, 100, 1, 100, 1)]
    conds = [("r", -500.0, vals[0]), ("v", -500.0, vals[1]), ("a", -500.0, vals[2]),
             ("r", -60.0, vals[3]), ("v", -60.0, vals[4])]
    ph = PhaseTargets(*solve_quartic(conds, 500.0), -60.0)
    r0, v0, a0 = ph.reference(-500.0)
    r1, v1, _ = ph.reference(-60.0)
    for got, want in [(r0, vals[0]), (v0, vals[1]), (a0, vals[2]), (r1, vals[3]), (v1, vals[4])]:
        np.testing.assert_allclose(got, want, rtol=1e-9, atol=1e-6)


@pytest.mark.parametrize("T_true", [-600.0, -300.0, -60.0, -6.0, -1.0, -0.05])
def test_time_to_go_recovers_reference_time(targets, T_true):
    """A state on the braking quartic at T_true gives back T_true, from a guess 20 % off."""
    r, v, _ = targets.braking.reference(T_true)
    T, _ = solve_time_to_go(targets.braking, r[0], v[0], 1.2 * T_true)
    assert T == pytest.approx(T_true, rel=1e-8, abs=1e-8)


# ---------------------------------------------------------------------------
# Throttle logic

def test_throttle_logic_hysteresis_keeps_out_of_band():
    logic = ThrottleLogic(0.1, band=(0.65, 0.925))
    demands = [1.2, 0.9, 0.7, 0.64, 0.8, 0.9, 0.93, 0.8, 0.5, 0.05]
    got = [logic.throttle(d) for d in demands]
    expected = [1.0, 1.0, 1.0, 0.64, 0.65, 0.65, 1.0, 1.0, 0.5, 0.1]
    np.testing.assert_allclose(got, expected, rtol=1e-8)
    assert not any(0.65 < f < 0.925 for f in got)


def test_throttle_logic_without_band_is_a_clip():
    logic = ThrottleLogic(0.1, band=(0.65, 0.925), avoid_band=False)
    np.testing.assert_allclose([logic.throttle(d) for d in (1.3, 0.8, 0.05)], [1.0, 0.8, 0.1])


# ---------------------------------------------------------------------------
# Target design

def test_design_meets_its_boundary_conditions(scenario, targets):
    d = targets.design
    T0, T_hg = targets.braking_T0_s, -d.braking_switch_s
    r0, v0, _ = targets.braking.reference(T0)
    np.testing.assert_allclose(r0, scenario.r0_m, atol=1e-3)
    np.testing.assert_allclose(v0, scenario.v0_mps, atol=1e-6)
    r_hg, v_hg, a_hg = targets.braking.reference(T_hg)
    np.testing.assert_allclose(r_hg, np.array(d.high_gate_position_m) + scenario.r_target_m, atol=1e-3)
    np.testing.assert_allclose(v_hg, d.high_gate_velocity_mps, atol=1e-6)
    # Approach starts where braking hands off, with the same acceleration.
    r_a, v_a, a_a = targets.approach.reference(-d.approach_duration_s)
    np.testing.assert_allclose([r_a, v_a, a_a], [r_hg, v_hg, a_hg], atol=1e-6)
    # Reference throttle: starts at the design value, ends at the high-gate goal, never above 1.
    _, thr, _ = reference_throttle(targets.braking, T0, T_hg, scenario.m0_kg,
                                   non_thrust_accel_fn(scenario.gravity_model),
                                   scenario.vehicle.max_thrust_N, scenario.vehicle.isp_s)
    assert thr[0] == pytest.approx(d.initial_throttle, rel=1e-9)
    assert thr[-1] == pytest.approx(d.high_gate_throttle, abs=1e-4)
    assert thr.max() <= 1.0


# ---------------------------------------------------------------------------
# Ideal closed loop (unconstrained thrust, no dispersions)

def _fly_until_phase_ends(guidance, x0, gravity, h, period, isp=311.0, t_max=2000.0):
    """Fly with fixed-step RK4 and ZOH guidance until the guidance leaves its first phase.

    Thrust is applied exactly as commanded (no limits). Returns (state, guidance.T at the last
    in-phase update, max |commanded accel| in m/s^2).
    """
    accel = non_thrust_accel_fn(gravity)
    n_sub = int(round(period / h))
    first = guidance.phase
    x, t, k, a_max, T_last = np.array(x0, float), 0.0, 0, 0.0, None
    while t < t_max:
        if k % n_sub == 0:
            thrust = guidance.command(t, x)
            if guidance.phase != first:
                return x, T_last, a_max
            T_last = guidance.T
            a_max = max(a_max, np.linalg.norm(thrust / x[6] + accel(x[0:3], x[3:6])))
        x = rk4_step(lambda _t, xx: derivatives(xx, thrust, accel(xx[0:3], xx[3:6]), isp), t, x, h)
        k += 1
        t = k * h
    raise AssertionError("phase did not end")


def _unconstrained(targets, gravity, **kw):
    return ApolloGuidance(targets, gravity, max_thrust_N=1e9, min_throttle=0.0, forbidden_band=None, **kw)


def test_ideal_approach_reaches_target_from_offset_start():
    """Approach phase flown from a state 300 m / 3 m/s off its reference, uniform gravity,
    guidance every 0.1 s, phase ended at T = -0.5 s. The quadratic law's error decays like
    |T|^3 (docs/apollo_guidance.md section 4), so the state should sit on the reference at
    the end: tolerances 0.5 m and 0.1 m/s."""
    rng = np.random.default_rng(2)
    D = 110.0
    conds = [("r", -D, [-7700.0, 0.0, 2300.0]), ("v", -D, [140.0, 0.0, -40.0]),
             ("a", -D, [-1.0, 0.0, 0.3]), ("r", 0.0, [0.0, 0.0, 30.0]), ("v", 0.0, [0.0, 0.0, -1.0])]
    phase = PhaseTargets(*solve_quartic(conds, D), -0.5)
    tg = dataclasses.replace(_dummy_targets(phase), approach=phase)
    gd = _unconstrained(tg, G_UNIFORM)
    gd.reset()
    gd.phase, gd.T = APPROACH, -D
    r, v, _ = phase.reference(-D)
    x0 = np.concatenate([r + rng.normal(0, 300, 3) * [1, 0, 1], v + rng.normal(0, 3, 3) * [1, 0, 1], [8700.0]])
    x, T_end, _ = _fly_until_phase_ends(gd, x0, G_UNIFORM, h=0.1, period=0.1)
    r_ref, v_ref, _ = phase.reference(T_end + 0.1)
    np.testing.assert_allclose(x[0:3], r_ref, atol=0.5)
    np.testing.assert_allclose(x[3:6], v_ref, atol=0.1)


def _dummy_targets(phase):
    """ApolloTargets whose braking phase is unused (for approach-only tests)."""
    from descent.guidance.apollo_targets import ApolloTargets
    return ApolloTargets(braking=phase, approach=phase, braking_T0_s=-110.0)


def _braking_hand_off_error(scenario, targets, period, lead=0.0):
    """Position (m) and velocity (m/s) error vs the braking reference at the hand-off update."""
    gd = _unconstrained(targets, scenario.gravity_model, lead_s=lead)
    gd.reset()
    x, T_last, _ = _fly_until_phase_ends(gd, scenario.initial_state(), scenario.gravity_model,
                                         h=scenario.integration_step_s, period=period)
    T_switch = T_last + period
    assert targets.braking.T_switch_s <= T_switch < targets.braking.T_switch_s + period
    r_ref, v_ref, _ = targets.braking.reference(T_switch)
    return np.linalg.norm(x[0:3] - r_ref), np.linalg.norm(x[3:6] - v_ref)


def test_ideal_braking_follows_reference_to_hand_off(scenario, targets):
    """Nominal start, spherical rotating Moon, unconstrained thrust. On the reference the
    quadratic law commands exactly the quartic's acceleration (docs/apollo_guidance.md
    section 4), so the only error source is the zero-order hold: the hand-off error should
    be small at the 2 s guidance period (10 m, 0.5 m/s) and shrink about linearly with the
    period (ratio 2 +- 0.4 when the period is halved)."""
    pos2, vel2 = _braking_hand_off_error(scenario, targets, 2.0)
    pos1, vel1 = _braking_hand_off_error(scenario, targets, 1.0)
    assert pos2 < 10.0 and vel2 < 0.5
    assert 1.6 < pos2 / pos1 < 2.4
    assert 1.6 < vel2 / vel1 < 2.4


def test_time_to_go_near_target_has_no_blow_up():
    """Fly a phase to T = -0.2 s with 0.1 s updates: time-to-go advances by the update
    interval each cycle and the commanded acceleration stays bounded."""
    rng = np.random.default_rng(3)
    D = 60.0
    conds = [("r", -D, [-3000.0, 0.0, 800.0]), ("v", -D, [90.0, 0.0, -20.0]),
             ("a", -D, [-1.0, 0.0, 0.2]), ("r", 0.0, [0.0, 0.0, 30.0]), ("v", 0.0, [0.0, 0.0, -1.0])]
    phase = PhaseTargets(*solve_quartic(conds, D), -0.2)
    gd = _unconstrained(_dummy_targets(phase), G_UNIFORM)
    gd.reset()
    gd.phase, gd.T = APPROACH, -D
    r, v, _ = phase.reference(-D)
    x0 = np.concatenate([r + rng.normal(0, 50, 3) * [1, 0, 1], v + rng.normal(0, 1, 3) * [1, 0, 1], [8000.0]])
    x, T_end, a_max = _fly_until_phase_ends(gd, x0, G_UNIFORM, h=0.1, period=0.1)
    T_hist = np.array(gd.log["ttg_s"][:-1])  # last entry is the update that switched phase
    np.testing.assert_allclose(np.diff(T_hist), 0.1, atol=1e-3)
    assert -0.3 < T_end < -0.2 + 1e-9
    assert a_max < 10.0
    assert np.all(np.isfinite(x))


# ---------------------------------------------------------------------------
# Nominal closed loop on the shared scenario (limits applied by the vehicle)

@pytest.mark.parametrize("avoid_band", [True, False])
def test_nominal_landing(scenario, targets, avoid_band):
    gd = apollo_from_scenario(scenario, targets=targets, avoid_band=avoid_band)
    res = run_scenario(gd, scenario)
    m = compute_metrics(res, scenario)
    assert m["landed"]
    assert m["propellant_remaining_kg"] > 0.0
    assert m["touchdown_vertical_speed_mps"] < 1.5
    assert m["touchdown_horizontal_speed_mps"] < 0.5
    assert m["terminal_position_error_m"] < 10.0
    assert m["thrust_above_max_count"] == 0 and m["thrust_below_min_count"] == 0
    if avoid_band:
        assert m["forbidden_band_time_s"] == 0.0
    # Phases occur once each, in order.
    phases = [p for i, p in enumerate(gd.log["phase"]) if i == 0 or p != gd.log["phase"][i - 1]]
    assert phases == [BRAKING, APPROACH, TERMINAL]


def test_uniform_gravity_object_and_vector_agree():
    f_vec = non_thrust_accel_fn(G_UNIFORM)
    f_obj = non_thrust_accel_fn(UniformGravity(G_UNIFORM))
    r, v = np.array([1.0, 2.0, 3.0]), np.array([4.0, 5.0, 6.0])
    np.testing.assert_array_equal(f_vec(r, v), f_obj(r, v))
