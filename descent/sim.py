"""Closed-loop descent simulator.

Any guidance object with a method

    command(t, state) -> thrust_vector

can be flown. Inputs to command(): t in s since simulation start, state (7,)
[r (m), v (m/s), m (kg)] in frame L. Output: commanded thrust vector, N, frame L.
An optional reset() method is called once before the run.

Timing: guidance is called every guidance_period_s, which must be an integer
multiple of the RK4 step integration_step_s. The command is held constant
(zero-order hold) between updates. The vehicle limits and scales the command
(Vehicle.applied_thrust) before it enters the dynamics.

Termination: touchdown (z crosses ground_z_m; the final step is shortened by
bisection so the last state lies on the ground) or t_max_s.
"""

import time
from dataclasses import dataclass, field

import numpy as np

from descent.dynamics import derivatives, rk4_step

_TOUCHDOWN_TOL_S = 1e-9  # bisection stops when the step bracket is this small


@dataclass
class SimResult:
    """Time histories from one run.

    t: (N,) s. states: (N, 7) [r m, v m/s, m kg], frame L.
    thrust_commanded / thrust_applied: (N-1, 3) N, held over [t[i], t[i+1]].
    update_times: (K,) s, times guidance was called.
    update_commands: (K, 3) N, the command returned at each update.
    compute_times: (K,) s, wall-clock duration of each guidance call.
    termination: "touchdown" or "t_max".
    """

    t: np.ndarray
    states: np.ndarray
    thrust_commanded: np.ndarray
    thrust_applied: np.ndarray
    update_times: np.ndarray
    update_commands: np.ndarray
    compute_times: np.ndarray
    termination: str
    info: dict = field(default_factory=dict)


def _steps_per_update(guidance_period_s, integration_step_s):
    n = int(round(guidance_period_s / integration_step_s))
    if n < 1 or abs(n * integration_step_s - guidance_period_s) > 1e-9 * guidance_period_s:
        raise ValueError("guidance_period_s must be an integer multiple of integration_step_s")
    return n


def _touchdown_step(f, t, x, h, ground_z_m):
    """Find the step length in (0, h] that puts z on the ground; returns (h_star, state)."""
    lo, hi = 0.0, h
    x_hi = rk4_step(f, t, x, hi)
    while hi - lo > _TOUCHDOWN_TOL_S:
        mid = 0.5 * (lo + hi)
        x_mid = rk4_step(f, t, x, mid)
        if x_mid[2] <= ground_z_m:
            hi, x_hi = mid, x_mid
        else:
            lo = mid
    return hi, x_hi


def simulate(guidance, x0, vehicle, gravity_mps2, integration_step_s,
             guidance_period_s, t_max_s, ground_z_m=0.0):
    """Fly one closed-loop descent.

    Inputs:
        guidance: object with command(t, state) -> (3,) thrust in N, frame L.
        x0: (7,) initial state [m, m/s, kg], frame L.
        vehicle: descent.vehicle.Vehicle.
        gravity_mps2: (3,) gravity vector, m/s^2, frame L.
        integration_step_s: RK4 step, s.
        guidance_period_s: guidance update period, s (multiple of the RK4 step).
        t_max_s: maximum simulated time, s.
        ground_z_m: altitude of the touchdown plane, m.
    Output: SimResult.
    """
    x = np.array(x0, dtype=float)
    if x[2] <= ground_z_m:
        raise ValueError("initial altitude must be above the ground plane")
    n_sub = _steps_per_update(guidance_period_s, integration_step_s)
    if hasattr(guidance, "reset"):
        guidance.reset()

    ts, xs, cmds, apps = [0.0], [x.copy()], [], []
    update_times, update_commands, compute_times = [], [], []
    termination = "t_max"
    k = 0
    t = 0.0
    while t < t_max_s - 1e-12:
        if k % n_sub == 0:
            start = time.perf_counter()
            commanded = np.asarray(guidance.command(t, x.copy()), dtype=float).reshape(3)
            compute_times.append(time.perf_counter() - start)
            update_times.append(t)
            update_commands.append(commanded.copy())
            applied = vehicle.applied_thrust(commanded)

        def f(_t, xx, thrust=applied):
            return derivatives(xx, thrust, gravity_mps2, vehicle.isp_s, vehicle.dry_mass_kg)

        h = min(integration_step_s, t_max_s - t)
        x_new = rk4_step(f, t, x, h)
        if x_new[2] <= ground_z_m:
            h, x_new = _touchdown_step(f, t, x, h, ground_z_m)
            termination = "touchdown"
        k += 1
        # Use k * step to avoid accumulating round-off in t; partial steps use t + h.
        t = k * integration_step_s if h == integration_step_s else t + h
        x = x_new
        ts.append(t)
        xs.append(x.copy())
        cmds.append(commanded.copy())
        apps.append(applied.copy())
        if termination == "touchdown":
            break

    return SimResult(
        t=np.array(ts),
        states=np.array(xs),
        thrust_commanded=np.array(cmds).reshape(-1, 3),
        thrust_applied=np.array(apps).reshape(-1, 3),
        update_times=np.array(update_times),
        update_commands=np.array(update_commands).reshape(-1, 3),
        compute_times=np.array(compute_times),
        termination=termination,
    )


def run_scenario(guidance, scenario):
    """Fly a guidance law on a descent.scenarios.Scenario. Returns SimResult."""
    return simulate(
        guidance,
        scenario.initial_state(),
        scenario.vehicle,
        scenario.gravity_mps2,
        scenario.integration_step_s,
        scenario.guidance_period_s,
        scenario.t_max_s,
        ground_z_m=scenario.ground_z_m,
    )
