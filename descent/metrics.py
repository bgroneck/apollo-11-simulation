"""Performance metrics for one simulated descent. Definitions are in docs/CONVENTIONS.md.

All inputs are SI, frame L. Every metric name carries its unit.
"""

import numpy as np

# Relative tolerance before a commanded thrust counts as outside the bounds.
THRUST_BOUND_RTOL = 1e-6


def glide_slope_margin_m(positions_m, r_target_m, glide_slope_deg, range_m=np.inf):
    """Height above the glide-slope cone, m (positive = inside the allowed region).

    margin = (z - z_target) - tan(gamma) * rho, with rho the horizontal
    (x-y) distance to the target in frame L and gamma the minimum elevation
    angle of the vehicle as seen from the target. The cone is a straight cone
    about the site's vertical in frame L. Points with rho > range_m are
    outside the constrained region and get NaN.
    positions_m: (N, 3). Returns (N,).
    """
    d = np.atleast_2d(positions_m) - r_target_m
    rho = np.hypot(d[:, 0], d[:, 1])
    margin = d[:, 2] - np.tan(np.radians(glide_slope_deg)) * rho
    return np.where(rho <= range_m, margin, np.nan)


def thrust_bound_violations(thrust_commanded_N, vehicle):
    """Count commands whose magnitude lies outside [min, max] thrust.

    thrust_commanded_N: (K, 3) commands, N (one row per guidance update).
    Returns (n_above_max, n_below_min, worst_excess_N), where worst_excess_N
    is the largest distance outside the bounds (0 if none).
    """
    mag = np.linalg.norm(np.atleast_2d(thrust_commanded_N), axis=1)
    upper = vehicle.max_thrust_N * (1 + THRUST_BOUND_RTOL)
    lower = vehicle.min_thrust_N * (1 - THRUST_BOUND_RTOL)
    above, below = mag > upper, mag < lower
    excess = np.maximum(mag - vehicle.max_thrust_N, vehicle.min_thrust_N - mag)
    worst = float(excess[above | below].max(initial=0.0))
    return int(above.sum()), int(below.sum()), worst


def compute_metrics(result, scenario):
    """Metrics dict for a SimResult flown on a Scenario.

    Touchdown speeds are evaluated at the final state along and across the
    local vertical; if the run ended at t_max they describe the state at
    t_max (see the 'landed' flag). The glide-slope margin is the minimum over
    samples within glide_slope_range_m of the target (NaN if none).
    """
    veh = scenario.vehicle
    final = result.states[-1]
    r_f, v_f, m_f = final[0:3], final[3:6], final[6]

    n_above, n_below, worst = thrust_bound_violations(result.update_commands, veh)
    step_dt = np.diff(result.t)

    # Forbidden-band time uses the limited command, i.e. the throttle setting.
    cmd_mag = np.linalg.norm(result.thrust_commanded, axis=1)
    throttle_setting = np.clip(cmd_mag / veh.max_thrust_N, veh.min_throttle, 1.0)
    band_time = float(np.sum(step_dt[veh.in_forbidden_band(throttle_setting)]))

    gs = glide_slope_margin_m(result.states[:, 0:3], scenario.r_target_m,
                              scenario.glide_slope_deg, scenario.glide_slope_range_m)
    up = scenario.gravity_model.local_up(r_f)
    v_up = float(v_f @ up)

    return {
        "landed": result.termination == "touchdown",
        "termination": result.termination,
        "propellant_used_kg": float(result.states[0, 6] - m_f),
        "propellant_remaining_kg": float(m_f - veh.dry_mass_kg),
        "terminal_position_error_m": float(np.linalg.norm(r_f - scenario.r_target_m)),
        "terminal_velocity_error_mps": float(np.linalg.norm(v_f - scenario.v_target_mps)),
        "touchdown_vertical_speed_mps": -v_up,
        "touchdown_horizontal_speed_mps": float(np.linalg.norm(v_f - v_up * up)),
        "min_glide_slope_margin_m": float(np.nanmin(gs)) if np.any(np.isfinite(gs)) else float("nan"),
        "thrust_above_max_count": n_above,
        "thrust_below_min_count": n_below,
        "thrust_worst_violation_N": worst,
        "forbidden_band_time_s": band_time,
        "time_of_flight_s": float(result.t[-1] - result.t[0]),
        "guidance_updates": int(result.compute_times.size),
        "guidance_compute_mean_s": float(np.mean(result.compute_times)),
        "guidance_compute_max_s": float(np.max(result.compute_times)),
    }
