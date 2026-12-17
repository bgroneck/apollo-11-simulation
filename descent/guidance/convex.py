"""Closed-loop convex (lossless-convexification) minimum-fuel guidance.

At each guidance update the law re-plans a minimum-fuel trajectory from the
current state to the target by solving the SOCP in convex_problem.py, then
commands the first interval of the plan: thrust = m * u_0 (N, frame L).
Design and derivation: docs/convex_guidance.md (sections 4 to 6).

Gravity: the SOCP needs the non-thrust acceleration as known values on each
interval. They are evaluated from the environment model along a reference
trajectory (successive approximation, docs/convex_guidance.md section 4):
the straight line at the first solve, refined by re-solving until the
trajectory stops moving, and afterwards the previous plan shifted in time.
The ground is handled the same way: a half-space tangent to the surface
below each reference node.

Final time: free. The first solve searches the time-to-go (coarse scan, then
golden-section refinement). Later updates keep the previous plan's final time
and compare it with +/- delta neighbours (one pattern-search step per update),
so the time-to-go follows the optimum without a full search each cycle.

Failures: any solver status other than "optimal" is a failed solve. If every
candidate at an update fails, the law runs the full time-to-go search; if that
also fails it keeps flying the last feasible plan. All of this is counted in
self.stats and logged per update in self.log.
"""

import math
from dataclasses import dataclass, field, replace
from typing import Optional

import numpy as np

from descent.guidance.convex_problem import MinFuelProblem, ProblemSpec

_GOLDEN = (math.sqrt(5.0) - 1.0) / 2.0


@dataclass(frozen=True)
class ConvexTuning:
    """Tuning parameters (all documented in docs/convex_guidance.md section 6).

    n_intervals: discretisation intervals N of every solve.
    tgo_scan_s: (low, high) bracket for the time-to-go scan, s.
    tgo_scan_points: number of geometrically spaced scan points.
    tgo_golden_tol_s: golden-section stop width, s.
    gravity_iterations: max successive-approximation solves at a full search.
    gravity_tol_m: stop iterating when the plan moves less than this, m.
    tgo_step_rel, tgo_step_min_s: pattern-search step delta = max(min, rel * tgo).
    hold_s: length of the first plan interval, s. Set to the guidance period
        so the plan knows its first command is held that long (zero-order hold).
    terminal_tgo_s: below this time-to-go the law stops re-planning (a plan
        needs at least terminal_tgo_s - hold_s of time after its first held
        interval, otherwise its tail intervals become degenerate). Must exceed
        hold_s.
    terminal_descent_mps: in the terminal mode, the commanded velocity is this
        descent rate along local up with zero horizontal velocity, reached by a
        deadbeat velocity loop. Needed because the minimum-fuel plan meets the
        ground with zero velocity (tangential contact), so without it the vehicle
        can hover just above the ground once the plan ends.
    """

    n_intervals: int = 60
    tgo_scan_s: tuple = (20.0, 1500.0)
    tgo_scan_points: int = 16
    tgo_golden_tol_s: float = 1.0
    gravity_iterations: int = 4
    gravity_tol_m: float = 1.0
    tgo_step_rel: float = 0.01
    tgo_step_min_s: float = 0.5
    hold_s: float = 2.0
    terminal_tgo_s: float = 2.5
    terminal_descent_mps: float = 1.0


CONVEX_TUNING = ConvexTuning()


@dataclass
class UpdateLog:
    """What happened at one guidance update (SI)."""

    t: float
    # "search" (first plan), "track" (pattern step), "research" (track failed, full
    # search succeeded), "fallback" (all failed, last plan kept), "terminal", "no_plan".
    mode: str
    tgo: float
    n_solves: int
    n_failed: int
    statuses: list = field(default_factory=list)
    plan_fuel_kg: float = float("nan")


class ConvexGuidance:
    """Guidance object for descent.sim: command(t, state) -> thrust (N, frame L).

    spec: ProblemSpec (bounds, Isp, target, constraints).
    environment: object with acceleration(r, v) (m/s^2), altitude(r) (m) and
        local_up(r) (unit vector), all frame L.
    tuning: ConvexTuning.
    """

    def __init__(self, spec: ProblemSpec, environment, tuning: ConvexTuning = CONVEX_TUNING):
        self.spec = spec
        self.env = environment
        self.tuning = tuning
        self.problem = MinFuelProblem(spec, tuning.n_intervals)
        self.reset()

    def reset(self):
        self.plan = None
        self.log = []
        # solves: every SOCP solved. non_optimal_solves: those whose status was not
        # "optimal" (mostly infeasible time-to-go probes, which are expected).
        # status_counts: solver status -> count. *_updates: updates per mode.
        self.stats = {"updates": 0, "solves": 0, "non_optimal_solves": 0, "status_counts": {},
                      "search_updates": 0, "track_updates": 0, "research_updates": 0, "fallback_updates": 0,
                      "terminal_updates": 0, "no_plan_updates": 0}

    # ---- reference-dependent problem data -------------------------------------------

    def _problem_data(self, r_ref, v_ref):
        """Interval accelerations, ground half-spaces and glide mask from a reference.

        r_ref, v_ref: (N+1, 3) reference positions (m) and velocities (m/s).
        Accelerations are evaluated at interval midpoints.
        """
        sp = self.spec
        r_mid = 0.5 * (r_ref[1:] + r_ref[:-1])
        v_mid = 0.5 * (v_ref[1:] + v_ref[:-1])
        a_ext = np.array([self.env.acceleration(r, v) for r, v in zip(r_mid, v_mid)])
        normals = np.array([self.env.local_up(r) for r in r_ref])
        alts = np.array([self.env.altitude(r) for r in r_ref])
        ground_points = r_ref - alts[:, None] * normals
        offsets = np.sum(normals * ground_points, axis=1)
        horiz = np.hypot(*(r_ref[:, 0:2] - np.asarray(sp.r_target_m)[0:2]).T)
        if sp.glide_slope_range_m is None:
            mask = np.ones(len(r_ref), dtype=bool)
        else:
            mask = horiz <= sp.glide_slope_range_m
        return a_ext, normals, offsets, mask

    def node_times(self, tgo):
        """Plan node times relative to the solve, s: first interval hold_s if it fits."""
        hold = self.tuning.hold_s
        return self.problem.node_times(tgo, hold if tgo >= self.tuning.terminal_tgo_s else None)

    def _solve(self, r0, v0, m0, t0, tgo, r_ref, v_ref, counter):
        counter["n"] += 1
        plan = self.problem.solve(r0, v0, m0, t0, self.node_times(tgo),
                                  *self._problem_data(r_ref, v_ref))
        counter["statuses"].append(plan.status)
        if not plan.ok:
            counter["failed"] += 1
        return plan

    def _straight_reference(self, r0, v0, tgo):
        """Straight-line reference from the current state to the target (first iterate)."""
        s = (self.node_times(tgo) / tgo)[:, None]
        r_t, v_t = np.asarray(self.spec.r_target_m), np.asarray(self.spec.v_target_mps)
        return r0 + s * (r_t - r0), v0 + s * (v_t - v0)

    def _solve_iterated(self, r0, v0, m0, t0, tgo, counter):
        """Solve at fixed tgo, re-evaluating gravity along the result until it settles."""
        r_ref, v_ref = self._straight_reference(r0, v0, tgo)
        plan = None
        for _ in range(self.tuning.gravity_iterations):
            new = self._solve(r0, v0, m0, t0, tgo, r_ref, v_ref, counter)
            if not new.ok:
                return new if plan is None else plan
            moved = np.max(np.linalg.norm(new.r - r_ref, axis=1))
            plan, r_ref, v_ref = new, new.r, new.v
            if moved < self.tuning.gravity_tol_m:
                break
        return plan

    # ---- time-to-go search -----------------------------------------------------------

    def _full_search(self, r0, v0, m0, t0, counter):
        """Scan tgo geometrically, then golden-section refine around the best point."""
        tu = self.tuning
        lo, hi = tu.tgo_scan_s
        grid = np.geomspace(lo, hi, tu.tgo_scan_points)
        plans = [self._solve_iterated(r0, v0, m0, t0, tg, counter) for tg in grid]
        fuel = np.array([p.fuel_kg if p.ok else np.inf for p in plans])
        if not np.isfinite(fuel).any():
            return None
        i = int(np.argmin(fuel))
        a, b = grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]
        best = plans[i]
        cache = {}

        def evaluate(tg):
            if tg not in cache:
                cache[tg] = self._solve_iterated(r0, v0, m0, t0, tg, counter)
            p = cache[tg]
            return p.fuel_kg if p.ok else np.inf, p

        c, d = b - _GOLDEN * (b - a), a + _GOLDEN * (b - a)
        while b - a > tu.tgo_golden_tol_s:
            fc, pc = evaluate(c)
            fd, pd = evaluate(d)
            for f, p in ((fc, pc), (fd, pd)):
                if f < best.fuel_kg:
                    best = p
            if fc <= fd:
                b, d = d, c
                c = b - _GOLDEN * (b - a)
            else:
                a, c = c, d
                d = a + _GOLDEN * (b - a)
        return best

    def _track(self, r0, v0, m0, t0, counter):
        """One pattern-search step on tgo around the previous plan's final time."""
        tu = self.tuning
        tgo = self.plan.t_final - t0
        delta = max(tu.tgo_step_min_s, tu.tgo_step_rel * tgo)
        best = None
        for tg in (tgo, tgo - delta, tgo + delta):
            if tg < tu.terminal_tgo_s:
                continue
            # Previous plan, stretched from its remaining time onto the new node times.
            frac = self.node_times(tg) / tg
            prev_t = t0 + frac * (self.plan.t_final - t0)
            r_ref, v_ref = self.plan.state_at(prev_t)
            plan = self._solve(r0, v0, m0, t0, tg, r_ref, v_ref, counter)
            if plan.ok and (best is None or plan.fuel_kg < best.fuel_kg):
                best = plan
        return best

    # ---- guidance interface ----------------------------------------------------------

    def command(self, t, state):
        """Commanded thrust vector, N, frame L. t: s. state: (7,) [r m, v m/s, m kg]."""
        r0, v0, m0 = state[0:3], state[3:6], float(state[6])
        counter = {"n": 0, "failed": 0, "statuses": []}
        self.stats["updates"] += 1

        if self.plan is not None and self.plan.t_final - t < self.tuning.terminal_tgo_s:
            mode, plan = "terminal", None
        elif self.plan is None:
            mode, plan = "search", self._full_search(r0, v0, m0, t, counter)
        else:
            mode, plan = "track", self._track(r0, v0, m0, t, counter)
            if plan is None:
                mode, plan = "research", self._full_search(r0, v0, m0, t, counter)

        if plan is not None:
            self.plan = plan
        elif mode != "terminal":
            mode = "fallback" if self.plan is not None else "no_plan"

        self.stats["solves"] += counter["n"]
        self.stats["non_optimal_solves"] += counter["failed"]
        for status in counter["statuses"]:
            self.stats["status_counts"][status] = self.stats["status_counts"].get(status, 0) + 1
        self.stats[f"{mode}_updates"] += 1
        tgo = self.plan.t_final - t if self.plan is not None else float("nan")
        fuel = self.plan.fuel_kg if plan is not None else float("nan")
        self.log.append(UpdateLog(t, mode, tgo, counter["n"], counter["failed"],
                                  counter["statuses"], fuel))

        if mode == "terminal" or self.plan is None:
            return m0 * self._terminal_acceleration(r0, v0)
        return m0 * self.plan.u[self.plan.interval_index(t)]

    def _terminal_acceleration(self, r, v):
        """Deadbeat rate-of-descent command, m/s^2 (thrust/mass), frame L.

        a = -a_ext + (v_des - v) / hold_s with v_des = -terminal_descent_mps * up:
        over one held interval the velocity error is removed (if the thrust bounds
        allow). Also used if no feasible plan was ever found.
        """
        v_des = -self.tuning.terminal_descent_mps * np.asarray(self.env.local_up(r))
        return (v_des - v) / self.tuning.hold_s - np.asarray(self.env.acceleration(r, v))


def spec_from_scenario(scenario, pointing_max_deg: Optional[float] = None):
    """ProblemSpec for a Scenario (glide-slope range read if the scenario defines it)."""
    veh = scenario.vehicle
    return ProblemSpec(
        max_thrust_N=veh.max_thrust_N,
        min_thrust_N=veh.min_thrust_N,
        isp_s=veh.isp_s,
        dry_mass_kg=veh.dry_mass_kg,
        r_target_m=np.asarray(scenario.r_target_m, dtype=float),
        v_target_mps=np.asarray(scenario.v_target_mps, dtype=float),
        glide_slope_deg=scenario.glide_slope_deg,
        glide_slope_range_m=scenario.glide_slope_range_m,
        pointing_max_deg=pointing_max_deg,
    )


def convex_from_scenario(scenario, tuning: ConvexTuning = CONVEX_TUNING, pointing_max_deg=None):
    """ConvexGuidance for a Scenario: its gravity model, and hold_s = its guidance period."""
    tuning = replace(tuning, hold_s=scenario.guidance_period_s,
                     terminal_tgo_s=1.25 * scenario.guidance_period_s)
    return ConvexGuidance(spec_from_scenario(scenario, pointing_max_deg),
                          scenario.gravity_model, tuning)
