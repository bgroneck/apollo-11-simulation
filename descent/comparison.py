"""Phase 3 comparison runner: fly each guidance law on the same (possibly dispersed) scenario.

Methods (all built from the NOMINAL scenario, then flown on the truth scenario):
    baseline       trivial velocity-field law (descent/guidance/baseline.py)
    apollo_band    Apollo-style P63/P64 law, two-mode throttle that avoids the
                   65-92.5 % band (as the missions did; "historical" setting)
    apollo_noband  same law, plain throttle clip (like-for-like with convex,
                   which does not avoid the band)
    convex         lossless-convexification minimum-fuel law, re-solved every 2 s
    convex_reserve sensitivity variant: the same convex law planning with only
                   CONVEX_RESERVE_FRACTION of max thrust (a thrust reserve, like
                   the margin the Apollo-style design leaves); the engine and the
                   simulator are unchanged

Apollo targets are designed once on the nominal scenario and held fixed for
dispersed trials (docs/ASSUMPTIONS.md A5). Each law uses nominal Isp and
nominal thrust; the truth may differ (descent/dispersions.py).

Outputs are plain dicts of floats/lists so they can be written as JSON.
Units SI, frame L (docs/CONVENTIONS.md).
"""

import time
import warnings
from dataclasses import replace
from functools import lru_cache

import numpy as np

from descent.dispersions import DEFAULT_SIGMAS, dispersed_scenario
from descent.gravity import SphericalMoonGravity
from descent.guidance.apollo import apollo_from_scenario, apollo_targets_for_scenario
from descent.guidance.baseline import baseline_from_scenario
from descent.guidance.convex import convex_from_scenario
from descent.metrics import compute_metrics, glide_slope_margin_m
from descent.scenarios import load_scenario
from descent.sim import run_scenario

METHODS = ("baseline", "apollo_band", "apollo_noband", "convex", "convex_reserve")
LABELS = {
    "baseline": "Baseline (velocity field)",
    "apollo_band": "Apollo-style, band avoided",
    "apollo_noband": "Apollo-style, band not avoided",
    "convex": "Convex min-fuel",
    "convex_reserve": "Convex min-fuel, 5 % thrust reserve",
}

# Planning thrust ceiling of the convex_reserve variant, as a fraction of max
# thrust. Chosen before running it: 2.5 sigma of the 2 % thrust-magnitude
# dispersion, so that a weak engine can still fly the plan in about 99 % of
# draws. Not tuned on results. The minimum thrust bound is unchanged.
CONVEX_RESERVE_FRACTION = 0.95

# Altitude gates (m) at which the speeds are reported, and the window (s)
# before touchdown over which the thrust margin is reported. Chosen before any
# Phase 3 run: 100 m and 30 m are low-gate scale heights for a crewed lander;
# 60 s is about the length of a final vertical descent.
ALTITUDE_GATES_M = (100.0, 30.0)
MARGIN_WINDOW_S = 60.0
FULL_THROTTLE = 0.98  # throttle at or above this counts as "at full thrust"


@lru_cache(maxsize=None)
def nominal_setup(scenario_name):
    """(nominal scenario, Apollo targets designed on it); cached per process."""
    nominal = load_scenario(scenario_name)
    return nominal, apollo_targets_for_scenario(nominal)


def make_guidance(method, scenario_name):
    """Guidance object for a method, built from the nominal scenario."""
    nominal, targets = nominal_setup(scenario_name)
    if method == "baseline":
        return baseline_from_scenario(nominal)
    if method == "apollo_band":
        return apollo_from_scenario(nominal, targets=targets, avoid_band=True)
    if method == "apollo_noband":
        return apollo_from_scenario(nominal, targets=targets, avoid_band=False)
    if method == "convex":
        return convex_from_scenario(nominal)
    if method == "convex_reserve":
        guidance = convex_from_scenario(nominal)
        spec = replace(guidance.spec, max_thrust_N=CONVEX_RESERVE_FRACTION * guidance.spec.max_thrust_N)
        return type(guidance)(spec, guidance.env, guidance.tuning)
    raise ValueError(f"unknown method {method!r}")


# ---- derived quantities -------------------------------------------------------------

def surface_coordinates(gravity, positions_m):
    """Signed downrange arc, crossrange arc and altitude (m) for (N, 3) positions in L.

    Spherical Moon: downrange = R * atan2(p_x, p_z), crossrange = R * asin(p_y / |p|),
    p = r - centre (negative downrange = uprange of the site). Other models: x, y.
    """
    r = np.atleast_2d(positions_m)
    alt = np.array([gravity.altitude(x) for x in r])
    if isinstance(gravity, SphericalMoonGravity):
        p = r - gravity.center
        down = gravity.radius * np.arctan2(p[:, 0], p[:, 2])
        cross = gravity.radius * np.arcsin(p[:, 1] / np.linalg.norm(p, axis=1))
        return down, cross, alt
    return r[:, 0].copy(), r[:, 1].copy(), alt


def local_speeds(gravity, states):
    """(horizontal speed m/s, vertical velocity m/s positive up) for (N, 7) states."""
    up = np.array([gravity.local_up(x[0:3]) for x in states])
    v = states[:, 3:6]
    v_up = np.sum(v * up, axis=1)
    v_h = np.linalg.norm(v - v_up[:, None] * up, axis=1)
    return v_h, v_up


def throttle_setting(thrust_N, vehicle):
    """Throttle the engine is set to for commands (K, 3): |limited command| / max thrust."""
    mag = np.linalg.norm(np.atleast_2d(thrust_N), axis=1)
    return np.clip(mag / vehicle.max_thrust_N, vehicle.min_throttle, 1.0)


def speeds_at_altitude(alt_m, v_h, v_up, gate_m):
    """(horizontal, descent) speed in m/s at the first downward crossing of gate_m.

    Linear interpolation between the samples around the crossing; NaN if the
    altitude never crosses the gate from above.
    """
    above = alt_m > gate_m
    idx = np.nonzero(above[:-1] & ~above[1:])[0]
    if idx.size == 0:
        return float("nan"), float("nan")
    i = idx[0]
    w = (alt_m[i] - gate_m) / (alt_m[i] - alt_m[i + 1])
    return float(v_h[i] + w * (v_h[i + 1] - v_h[i])), float(-(v_up[i] + w * (v_up[i + 1] - v_up[i])))


def margin_metrics(result, scenario):
    """Approach/landing margin metrics (docs/CONVENTIONS.md, Phase 3 additions).

    gate speeds: horizontal and descent speed at ALTITUDE_GATES_M.
    full_throttle_frac_last60: fraction of the last MARGIN_WINDOW_S seconds
        with throttle setting >= FULL_THROTTLE.
    throttle_margin_last60_mean: time-averaged (1 - throttle setting) over the
        same window (0 = no thrust left for corrections).
    """
    grav = scenario.gravity_model
    _, _, alt = surface_coordinates(grav, result.states[:, 0:3])
    v_h, v_up = local_speeds(grav, result.states)
    out = {}
    for gate in ALTITUDE_GATES_M:
        h, d = speeds_at_altitude(alt, v_h, v_up, gate)
        out[f"horizontal_speed_at_{gate:.0f}m_mps"] = h
        out[f"descent_speed_at_{gate:.0f}m_mps"] = d
    thr = throttle_setting(result.thrust_commanded, scenario.vehicle)
    dt = np.diff(result.t)
    window = result.t[:-1] >= result.t[-1] - MARGIN_WINDOW_S
    span = float(np.sum(dt[window]))
    out["full_throttle_frac_last60"] = float(np.sum(dt[window & (thr >= FULL_THROTTLE)]) / span)
    out["throttle_margin_last60_mean"] = float(np.sum(dt[window] * (1.0 - thr[window])) / span)
    return out


def trajectory_record(result, scenario):
    """Time histories at the guidance update times plus the final state (for plots).

    Keys (lists): t_s, downrange_m, crossrange_m, altitude_m, v_horizontal_mps,
    v_up_mps, throttle (setting at that update), mass_kg, glide_margin_m
    (NaN outside the cone region).
    """
    n_upd = result.update_times.size
    step = max(1, int(round(scenario.guidance_period_s / scenario.integration_step_s)))
    idx = np.unique(np.r_[np.arange(0, n_upd) * step, result.t.size - 1])
    idx = idx[idx < result.t.size]
    st = result.states[idx]
    down, cross, alt = surface_coordinates(scenario.gravity_model, st[:, 0:3])
    v_h, v_up = local_speeds(scenario.gravity_model, st)
    thr = throttle_setting(result.update_commands, scenario.vehicle)
    thr = np.r_[thr, thr[-1]][: idx.size] if thr.size < idx.size else thr[: idx.size]
    gs = glide_slope_margin_m(st[:, 0:3], scenario.r_target_m, scenario.glide_slope_deg,
                              scenario.glide_slope_range_m)

    def rounded(a, nd):
        return [None if not np.isfinite(x) else round(float(x), nd) for x in a]

    return {"t_s": rounded(result.t[idx], 2), "downrange_m": rounded(down, 1),
            "crossrange_m": rounded(cross, 1), "altitude_m": rounded(alt, 2),
            "v_horizontal_mps": rounded(v_h, 3), "v_up_mps": rounded(v_up, 3),
            "throttle": rounded(thr, 4), "mass_kg": rounded(st[:, 6], 2),
            "glide_margin_m": rounded(gs, 2)}


# ---- one run --------------------------------------------------------------------

def fly(method, scenario_name, truth=None, keep_trajectory=False):
    """Fly one method on `truth` (default: the nominal scenario). Returns a JSON-ready dict.

    Keys: method, metrics (descent.metrics.compute_metrics + margin_metrics),
    solver_stats (convex only, else None), wall_time_s, and trajectory if asked.
    """
    nominal, _ = nominal_setup(scenario_name)
    truth = nominal if truth is None else truth
    guidance = make_guidance(method, scenario_name)
    start = time.perf_counter()
    with warnings.catch_warnings():
        # cvxpy warns on "optimal_inaccurate"; the status itself is counted in solver_stats.
        warnings.simplefilter("ignore", UserWarning)
        result = run_scenario(guidance, truth)
    wall = time.perf_counter() - start
    metrics = compute_metrics(result, truth)
    metrics.update(margin_metrics(result, truth))
    out = {"method": method, "metrics": metrics,
           "solver_stats": dict(guidance.stats) if hasattr(guidance, "stats") else None,
           "wall_time_s": wall}
    if keep_trajectory:
        out["trajectory"] = trajectory_record(result, truth)
    return out


def fly_trial(args):
    """Monte Carlo work item (picklable): (method, scenario_name, base_seed, trial, sigmas, keep)."""
    method, scenario_name, base_seed, trial, sigmas, keep = args
    nominal, _ = nominal_setup(scenario_name)
    truth, disp = dispersed_scenario(nominal, base_seed, trial, sigmas or DEFAULT_SIGMAS)
    try:
        out = fly(method, scenario_name, truth, keep_trajectory=keep)
        out["error"] = None
    except Exception as exc:  # recorded and counted as a failed trial, never dropped silently
        out = {"method": method, "metrics": None, "solver_stats": None, "wall_time_s": None,
               "error": f"{type(exc).__name__}: {exc}"}
    out.update({"trial": int(trial), "seed": [int(base_seed), int(trial)], "dispersion": disp})
    return out
