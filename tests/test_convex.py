"""Convex (lossless-convexification) guidance: relaxation tightness, re-simulation
with RK4, monotone fuel under looser constraints, failure handling, closed loop.

Derivation and equation numbers: docs/convex_guidance.md.
"""

from dataclasses import replace

import numpy as np
import pytest

from descent.dynamics import derivatives, propagate
from descent.gravity import UniformGravity
from descent.guidance.convex import ConvexGuidance, ConvexTuning, convex_from_scenario
from descent.guidance.convex_problem import MinFuelProblem, ProblemSpec, _failed_plan
from descent.metrics import compute_metrics
from descent.scenarios import load_scenario
from descent.sim import run_scenario

G_MOON = np.array([0.0, 0.0, -1.62])
FLAT = UniformGravity(G_MOON)

# Short approach case used for fast problem-level tests (all values are test inputs,
# not scenario data): 1.5 km altitude, 2 km uprange, descending and moving downrange.
SHORT_SPEC = ProblemSpec(
    max_thrust_N=45040.0, min_thrust_N=4504.0, isp_s=311.0, dry_mass_kg=6000.0,
    r_target_m=np.zeros(3), v_target_mps=np.zeros(3),
    glide_slope_deg=5.0, glide_slope_range_m=None,
)
SHORT_R0 = np.array([-2000.0, 300.0, 1500.0])
SHORT_V0 = np.array([40.0, -5.0, -20.0])
SHORT_M0 = 8000.0
TIGHT_RTOL = 1e-5  # |u| = sigma to this fraction of the largest sigma


def flat_data(problem, t_rel, glide=True):
    """Uniform gravity, flat ground z >= 0, and glide mask for a MinFuelProblem."""
    n = problem.N
    a_ext = np.tile(G_MOON, (n, 1))
    normals = np.tile([0.0, 0.0, 1.0], (n + 1, 1))
    offsets = np.zeros(n + 1)
    mask = np.full(n + 1, glide)
    return a_ext, normals, offsets, mask


def solve_short(spec=SHORT_SPEC, tgo=60.0, n=40, glide=True):
    prob = MinFuelProblem(spec, n)
    t_rel = prob.node_times(tgo)
    return prob.solve(SHORT_R0, SHORT_V0, SHORT_M0, 0.0, t_rel, *flat_data(prob, t_rel, glide))


@pytest.fixture(scope="module")
def scenario():
    return load_scenario("lm_pdi_nominal")


@pytest.fixture(scope="module")
def pdi_plan(scenario):
    """First (full time-to-go search) plan from PDI, and the guidance that made it."""
    g = convex_from_scenario(scenario)
    counter = {"n": 0, "failed": 0, "statuses": []}
    plan = g._full_search(scenario.r0_m, scenario.v0_mps, scenario.m0_kg, 0.0, counter)
    assert plan is not None and plan.ok
    return g, plan


def test_node_times_first_interval_is_the_hold():
    prob = MinFuelProblem(SHORT_SPEC, 10)
    t = prob.node_times(50.0, first_interval_s=2.0)
    assert t[0] == 0.0 and t[1] == pytest.approx(2.0) and t[-1] == pytest.approx(50.0)
    np.testing.assert_allclose(np.diff(t[1:]), 48.0 / 9)
    np.testing.assert_allclose(prob.node_times(50.0), np.linspace(0.0, 50.0, 11))


@pytest.mark.parametrize("pointing", [None, 25.0])
def test_relaxation_is_tight_short_problem(pointing):
    plan = solve_short(replace(SHORT_SPEC, pointing_max_deg=pointing))
    assert plan.ok, plan.status
    gap = np.abs(np.linalg.norm(plan.u, axis=1) - plan.sigma)
    assert gap.max() <= TIGHT_RTOL * plan.sigma.max()


def test_relaxation_is_tight_pdi_plan(pdi_plan):
    _, plan = pdi_plan
    gap = np.abs(np.linalg.norm(plan.u, axis=1) - plan.sigma)
    assert gap.max() <= TIGHT_RTOL * plan.sigma.max()


def test_vertical_min_fuel_profile_is_bang_bang():
    """Analytic check: for the 1-D vertical landing with free final time, the
    minimum-fuel thrust is minimum thrust then maximum thrust, with one switch
    (Pontryagin; the Hamiltonian is linear in the thrust magnitude). Each
    interval's thrust must sit at a bound, except near the switch (at most two
    intervals: in discrete time the switch can spread over two, and the cost is
    nearly flat there). "At a bound" is checked against the SOCP's own bounds
    (C8), (C9), which are conservative approximations of rho1/m and rho2/m
    (docs/convex_guidance.md section 3); the result is also compared with the
    true bounds to 0.2 % of max thrust."""
    spec = replace(SHORT_SPEC, glide_slope_deg=0.0)
    tuning = ConvexTuning(n_intervals=60, tgo_scan_s=(20.0, 120.0), tgo_golden_tol_s=0.01)
    g = ConvexGuidance(spec, FLAT, tuning)
    counter = {"n": 0, "failed": 0, "statuses": []}
    plan = g._full_search(np.array([0.0, 0.0, 1500.0]), np.array([0.0, 0.0, -30.0]),
                          SHORT_M0, 0.0, counter)
    assert plan is not None and plan.ok
    t_rel = plan.t[:-1] - plan.t[0]
    z = np.log(plan.m[:-1] / SHORT_M0)
    z0 = np.log((SHORT_M0 - spec.alpha * spec.max_thrust_N * t_rel) / SHORT_M0)
    d = z - z0
    lower = spec.min_thrust_N / SHORT_M0 * np.exp(-z0) * (1 - d + 0.5 * d**2)  # (C8)
    upper = spec.max_thrust_N / SHORT_M0 * np.exp(-z0) * (1 - d)  # (C9)
    at_min = np.isclose(plan.sigma, lower, rtol=1e-3)
    at_max = np.isclose(plan.sigma, upper, rtol=1e-3)
    throttle = plan.m[:-1] * plan.sigma / spec.max_thrust_N
    assert np.all(np.abs(throttle[at_max] - 1.0) < 2e-3)
    assert np.all(np.abs(throttle[at_min] - 0.1) < 2e-3)
    assert np.sum(~(at_min | at_max)) <= 2
    # Minimum first, then maximum: once at max, never back at min.
    first_max = np.argmax(at_max)
    assert at_max.any() and not at_min[first_max:].any()
    np.testing.assert_allclose(plan.u[:, 0:2], 0.0, atol=1e-6)


def resimulate(plan, gravity, isp_s, h=0.05):
    """RK4 re-simulation of a plan's control u_k (thrust = m(t) u_k inside each interval,
    which is what the SOCP assumes). Returns node states (N+1, 7) and dense states."""
    x = np.concatenate([plan.r[0], plan.v[0], [plan.m[0]]])
    nodes, dense = [x.copy()], [x.copy()]
    for k, u in enumerate(plan.u):
        def f(_t, s, u=u):
            return derivatives(s, s[6] * u, gravity.acceleration(s[0:3], s[3:6]), isp_s)
        dt = plan.t[k + 1] - plan.t[k]
        n_sub = max(1, int(np.ceil(dt / h)))
        for _ in range(n_sub):
            x = propagate(f, 0.0, x, dt / n_sub, 1)
            dense.append(x.copy())
        nodes.append(x.copy())
    return np.array(nodes), np.array(dense)


def check_constraints(plan, spec, nodes, dense, env, pos_tol_m, vel_tol_mps, gs_tol_m):
    """Every SOCP constraint, checked on the RK4 re-simulation."""
    m_nodes = nodes[:, 6]
    # Thrust bounds at the start of each interval (upper bound holds throughout because
    # mass only decreases; the lower bound can dip by the interval's mass ratio).
    thrust_start = m_nodes[:-1] * np.linalg.norm(plan.u, axis=1)
    assert np.all(thrust_start <= spec.max_thrust_N * (1 + 1e-6))
    assert np.all(thrust_start >= spec.min_thrust_N * (1 - 1e-6))
    thrust_end = m_nodes[1:] * np.linalg.norm(plan.u, axis=1)
    assert np.all(thrust_end >= spec.min_thrust_N * (m_nodes[1:] / m_nodes[:-1]) * (1 - 1e-6))
    # Mass.
    assert m_nodes[-1] >= spec.dry_mass_kg
    np.testing.assert_allclose(m_nodes, plan.m, rtol=1e-6)
    # Terminal conditions.
    assert np.linalg.norm(nodes[-1, 0:3] - spec.r_target_m) <= pos_tol_m
    assert np.linalg.norm(nodes[-1, 3:6] - spec.v_target_mps) <= vel_tol_mps
    # Ground: altitude of every dense sample, except the touchdown point itself.
    alt = np.array([env.altitude(r) for r in dense[:-1, 0:3]])
    assert alt.min() >= -pos_tol_m
    # Glide slope where it applies.
    d = dense[:, 0:3] - spec.r_target_m
    rho = np.hypot(d[:, 0], d[:, 1])
    rng = np.inf if spec.glide_slope_range_m is None else spec.glide_slope_range_m
    margin = d[:, 2] - np.tan(np.radians(spec.glide_slope_deg)) * rho
    assert np.min(margin[rho <= rng]) >= -gs_tol_m
    # Pointing.
    if spec.pointing_max_deg is not None:
        cosang = plan.u @ np.asarray(spec.pointing_axis) / np.linalg.norm(plan.u, axis=1)
        assert np.all(cosang >= np.cos(np.radians(spec.pointing_max_deg)) - 1e-6)


@pytest.mark.parametrize("pointing", [None, 25.0])
def test_short_plan_satisfies_constraints_after_rk4(pointing):
    spec = replace(SHORT_SPEC, pointing_max_deg=pointing)
    plan = solve_short(spec)
    assert plan.ok
    nodes, dense = resimulate(plan, FLAT, spec.isp_s)
    # Uniform gravity and thrust = m u_k make the ZOH discretisation exact, so only
    # the solver tolerance and RK4 error remain.
    check_constraints(plan, spec, nodes, dense, FLAT, pos_tol_m=1e-3, vel_tol_mps=1e-4,
                      gs_tol_m=1e-3)


def test_pdi_plan_satisfies_constraints_after_rk4(pdi_plan, scenario):
    g, plan = pdi_plan
    nodes, dense = resimulate(plan, scenario.gravity_model, g.spec.isp_s)
    # Spherical gravity is frozen per interval in the SOCP (docs/convex_guidance.md
    # section 4), so open-loop re-simulation drifts. Measured drift over the ~498 s
    # plan: 2.8 m and 0.013 m/s at the end; tolerances are about 3x that.
    # Closed-loop re-planning removes this drift.
    check_constraints(plan, g.spec, nodes, dense, scenario.gravity_model,
                      pos_tol_m=10.0, vel_tol_mps=0.05, gs_tol_m=1.0)


def fuel(spec, tgo, r0=SHORT_R0, v0=SHORT_V0, glide=True):
    prob = MinFuelProblem(spec, 40)
    t_rel = prob.node_times(tgo)
    plan = prob.solve(r0, v0, SHORT_M0, 0.0, t_rel, *flat_data(prob, t_rel, glide))
    assert plan.ok, plan.status
    return plan.fuel_kg


# A low, diving approach where the glide-slope cone is active (test input).
GS_R0 = np.array([-3000.0, 0.0, 500.0])
GS_V0 = np.array([50.0, 0.0, -25.0])


def test_fuel_holds_or_decreases_when_constraints_are_loosened():
    """Same time-to-go and gravity data; only one constraint changes in each sequence.
    The thrust upper bound is not varied: it also moves the linearisation point z0(t)
    of (C8)-(C9), so those feasible sets are not nested."""
    tol = 1e-6 * SHORT_M0  # solver tolerance, kg
    sequences = {
        "glide slope 8, 6, 4, 2 deg, off": (
            [fuel(replace(SHORT_SPEC, glide_slope_deg=a), 40.0, GS_R0, GS_V0)
             for a in (8.0, 6.0, 4.0, 2.0)]
            + [fuel(SHORT_SPEC, 40.0, GS_R0, GS_V0, glide=False)]),
        "pointing 25, 30, 45 deg, off": (
            [fuel(replace(SHORT_SPEC, pointing_max_deg=a), 60.0) for a in (25.0, 30.0, 45.0)]
            + [fuel(SHORT_SPEC, 60.0)]),
        "min throttle 0.3, 0.2, 0.1": (
            [fuel(replace(SHORT_SPEC, min_thrust_N=f * 45040.0), 60.0) for f in (0.3, 0.2, 0.1)]),
    }
    for name, seq in sequences.items():
        assert np.all(np.diff(seq) <= tol), (name, seq)
        # The constraint was active at its tightest setting (the test is not vacuous).
        assert seq[0] > seq[-1] + 1.0, (name, seq)


class _StubProblem:
    """Wraps MinFuelProblem; fails every solve once fail is set."""

    def __init__(self, real):
        self.real, self.fail, self.N = real, False, real.N

    def node_times(self, *a, **k):
        return self.real.node_times(*a, **k)

    def solve(self, *a, **k):
        return _failed_plan("infeasible", 0.0) if self.fail else self.real.solve(*a, **k)


def test_failed_solves_fall_back_to_last_plan_and_are_counted():
    spec = SHORT_SPEC
    tuning = ConvexTuning(n_intervals=30, tgo_scan_s=(20.0, 120.0), tgo_scan_points=8)
    g = ConvexGuidance(spec, FLAT, tuning)
    g.problem = _StubProblem(g.problem)
    x0 = np.concatenate([SHORT_R0, SHORT_V0, [SHORT_M0]])
    first = g.command(0.0, x0)
    assert g.log[-1].mode == "search" and g.plan.ok
    failed_before = g.stats["non_optimal_solves"]
    g.problem.fail = True
    x1 = x0.copy()
    x1[6] -= 10.0
    cmd = g.command(2.0, x1)
    assert g.log[-1].mode == "fallback"
    np.testing.assert_allclose(cmd, x1[6] * g.plan.u[g.plan.interval_index(2.0)])
    assert g.stats["fallback_updates"] == 1
    assert g.stats["non_optimal_solves"] - failed_before == g.log[-1].n_solves > 0
    assert g.stats["status_counts"]["infeasible"] >= g.log[-1].n_solves
    assert np.all(np.isfinite(first))


def test_infeasible_from_the_start_is_reported_not_hidden():
    # Too little propellant to stop: every solve is infeasible.
    spec = replace(SHORT_SPEC, dry_mass_kg=SHORT_M0 - 1.0)
    tuning = ConvexTuning(n_intervals=20, tgo_scan_s=(20.0, 120.0), tgo_scan_points=4)
    g = ConvexGuidance(spec, FLAT, tuning)
    cmd = g.command(0.0, np.concatenate([SHORT_R0, SHORT_V0, [SHORT_M0]]))
    assert g.plan is None and g.log[-1].mode == "no_plan"
    assert g.stats["no_plan_updates"] == 1 and g.stats["non_optimal_solves"] == g.stats["solves"]
    assert np.all(np.isfinite(cmd))


def test_closed_loop_nominal_lands(scenario):
    g = convex_from_scenario(scenario)
    res = run_scenario(g, scenario)
    m = compute_metrics(res, scenario)
    assert m["landed"]
    assert m["terminal_position_error_m"] < 5.0
    assert m["touchdown_vertical_speed_mps"] < 2.0
    assert m["touchdown_horizontal_speed_mps"] < 2.0
    assert m["thrust_above_max_count"] == 0 and m["thrust_below_min_count"] == 0
    assert m["propellant_remaining_kg"] > 0.0
    # At touchdown the vehicle is at the cone's apex; allow the horizontal miss times tan(gamma).
    assert m["min_glide_slope_margin_m"] >= -np.tan(np.radians(scenario.glide_slope_deg)) * 5.0
    assert g.stats["fallback_updates"] == 0 and g.stats["no_plan_updates"] == 0
