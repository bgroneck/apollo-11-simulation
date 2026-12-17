"""Helpers for the Phase 3 report: metric tables, statistics, meta.json, figures.

Everything here reads the JSON written by scripts/run_nominal.py and
scripts/run_monte_carlo.py; nothing re-runs a simulation. scripts/make_report.py
calls these to write report/ and interactive/.
"""

import numpy as np

from descent.stats import paired_bootstrap, summarize

# Categorical colours in a fixed order (one per method, never cycled), plus a
# line style per method so identity does not rest on colour alone.
STYLE = {
    "apollo_band": {"color": "#257de0", "ls": "-"},
    "apollo_noband": {"color": "#f47230", "ls": "--"},
    "convex": {"color": "#00b894", "ls": "-"},
    "convex_reserve": {"color": "#f2a600", "ls": "-."},
    "baseline": {"color": "#7a7a7a", "ls": ":"},
}

# Metrics reported in the Monte Carlo tables: key -> (label, unit, decimals).
MC_METRICS = {
    "propellant_used_kg": ("Propellant used", "kg", 1),
    "time_of_flight_s": ("Time of flight", "s", 1),
    "terminal_position_error_m": ("Terminal position error", "m", 2),
    "touchdown_vertical_speed_mps": ("Touchdown vertical speed", "m/s", 2),
    "touchdown_horizontal_speed_mps": ("Touchdown horizontal speed", "m/s", 2),
    "min_glide_slope_margin_m": ("Min glide-slope margin", "m", 2),
    "horizontal_speed_at_30m_mps": ("Horizontal speed at 30 m", "m/s", 1),
    "descent_speed_at_30m_mps": ("Descent speed at 30 m", "m/s", 1),
    "full_throttle_frac_last60": ("Fraction of last 60 s at >= 98 % throttle", "-", 2),
    "throttle_margin_last60_mean": ("Mean throttle margin, last 60 s", "-", 2),
    "forbidden_band_time_s": ("Time in 65-92.5 % band", "s", 1),
    "thrust_above_max_count": ("Commands above max thrust", "count", 0),
    "thrust_below_min_count": ("Commands below min thrust", "count", 0),
    "thrust_worst_violation_N": ("Worst thrust-bound violation", "N", 1),
    "guidance_compute_mean_s": ("Guidance compute time per update (mean)", "s", 4),
    "guidance_compute_max_s": ("Guidance compute time per update (max)", "s", 3),
}

# Paired differences reported (a - b).
PAIRS = (("convex", "apollo_noband"), ("convex", "apollo_band"), ("apollo_band", "apollo_noband"),
         ("convex_reserve", "apollo_noband"), ("convex_reserve", "convex"))


def metric_array(mc, method, key):
    """(n_trials,) array of one metric for one method, ordered by trial; NaN for failed runs."""
    runs = sorted((r for r in mc["runs"] if r["method"] == method), key=lambda r: r["trial"])
    return np.array([np.nan if r["metrics"] is None or r["metrics"].get(key) is None
                     else float(r["metrics"][key]) for r in runs])


def mc_summary(mc):
    """{method: {metric: summarize(...)}} for every MC_METRICS key."""
    return {m: {k: summarize(metric_array(mc, m, k)) for k in MC_METRICS} for m in mc["methods"]}


def mc_paired(mc, rng, n_resamples=10000):
    """{"a-b": {metric: paired_bootstrap(...)}} for every pair in PAIRS present in the run."""
    out = {}
    for a, b in PAIRS:
        if a in mc["methods"] and b in mc["methods"]:
            out[f"{a}-{b}"] = {k: paired_bootstrap(metric_array(mc, a, k), metric_array(mc, b, k),
                                                   rng, n_resamples) for k in MC_METRICS}
    return out


def outcome_counts(mc, method, td_vertical_max=3.0, td_horizontal_max=1.5):
    """Counts of run errors, non-landings, and landings outside the stated touchdown limits.

    The limits are the report's soft-touchdown criteria (m/s), chosen before the
    Monte Carlo run [UNVERIFIED: from model knowledge, order of the LM's
    touchdown-velocity design limits]. They classify trials; no trial is excluded.
    """
    runs = [r for r in mc["runs"] if r["method"] == method]
    errors = [r["trial"] for r in runs if r["error"] is not None]
    ok = [r for r in runs if r["error"] is None]
    not_landed = [r["trial"] for r in ok if not r["metrics"]["landed"]]
    hard = [r["trial"] for r in ok if r["metrics"]["landed"] and (
        r["metrics"]["touchdown_vertical_speed_mps"] > td_vertical_max
        or r["metrics"]["touchdown_horizontal_speed_mps"] > td_horizontal_max)]
    out = {"n": len(runs), "errors": errors, "not_landed": not_landed, "outside_touchdown_limits": hard,
           "td_vertical_max_mps": td_vertical_max, "td_horizontal_max_mps": td_horizontal_max}
    stats = [r["solver_stats"] for r in ok if r["solver_stats"]]
    if stats:
        out["fallback_updates_total"] = int(sum(s["fallback_updates"] for s in stats))
        out["trials_with_fallback"] = int(sum(s["fallback_updates"] > 0 for s in stats))
        out["no_plan_updates_total"] = int(sum(s["no_plan_updates"] for s in stats))
        out["research_updates_total"] = int(sum(s["research_updates"] for s in stats))
        out["solves_total"] = int(sum(s["solves"] for s in stats))
        out["non_optimal_solves_total"] = int(sum(s["non_optimal_solves"] for s in stats))
        counts = {}
        for s in stats:
            for k, v in s["status_counts"].items():
                counts[k] = counts.get(k, 0) + v
        out["status_counts"] = counts
    return out


def fmt(x, nd):
    """Number formatted to nd decimals; 'n/a' for NaN or None."""
    if x is None or not np.isfinite(x):
        return "n/a"
    return f"{x:,.{nd}f}"


META_REQUIRED = ("slug", "title", "summary", "status", "date_started", "date_updated", "role",
                 "tags", "results", "thumbnail", "links", "provenance")


def validate_meta(meta):
    """Raise ValueError if meta does not follow the report/meta.json contract."""
    missing = [k for k in META_REQUIRED if k not in meta]
    if missing:
        raise ValueError(f"meta.json missing fields: {missing}")
    if len(meta["summary"]) > 200:
        raise ValueError("summary longer than 200 characters")
    for r in meta["results"]:
        if set(r) != {"metric", "value", "unit", "conditions"}:
            raise ValueError(f"bad results entry: {r}")
    if set(meta["provenance"]) != {"git_hash", "generated_at", "scenario_hash"}:
        raise ValueError("provenance must have git_hash, generated_at, scenario_hash")
    return meta
