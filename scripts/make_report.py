"""Generate report/ (index.md, meta.json, stats.json, figures/) and interactive/index.html
from results/nominal.json, results/monte_carlo.json and results/mc_trajectories.json.gz.

Usage: python3 scripts/make_report.py

No simulation is run here. Bootstrap resampling uses a fixed seed
(BOOTSTRAP_SEED) so the report is reproducible from the same results files.
"""

import gzip
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from descent import figures  # noqa: E402
from descent.comparison import ALTITUDE_GATES_M, LABELS, MARGIN_WINDOW_S  # noqa: E402
from descent.interactive import build_html  # noqa: E402
from descent.reporting import (MC_METRICS, fmt, mc_paired, mc_summary, metric_array,  # noqa: E402
                               outcome_counts, validate_meta)
from scripts.run_nominal import git_hash  # noqa: E402

BOOTSTRAP_SEED = 12345
N_RESAMPLES = 10000
DATE_STARTED = "2026-12-17"

REPORT = ROOT / "report"
FIG = REPORT / "figures"


def load():
    nominal = json.loads((ROOT / "results" / "nominal.json").read_text())
    mc = json.loads((ROOT / "results" / "monte_carlo.json").read_text())
    traj_path = ROOT / "results" / "mc_trajectories.json.gz"
    traj = json.loads(gzip.open(traj_path, "rt").read()) if traj_path.exists() else None
    return nominal, mc, traj


def make_figures(nominal, mc):
    """Write all figures; returns list of (file name, caption) in report order."""
    FIG.mkdir(parents=True, exist_ok=True)
    out = []

    def add(name, caption):
        out.append((name, caption))
        return FIG / name

    figures.trajectories(nominal, add("fig1_trajectories.png",
        "Nominal trajectories, downrange (surface arc) vs altitude. Left: whole descent from PDI. Right: last 12 km "
        "with the 5 deg glide-slope cone (applies within 10 km) and the Apollo-style design high gate."))
    figures.velocities(nominal, add("fig2_velocities.png",
        "Nominal surface-relative horizontal speed and vertical velocity vs time since PDI."))
    figures.throttle(nominal, add("fig3_throttle.png",
        "Nominal throttle setting (|limited command| / max thrust) vs time, one panel per method, with the "
        "thrust bounds and the 65-92.5 % band that the Apollo procedures avoided (shaded; not enforced by the simulator)."))
    figures.mass(nominal, add("fig4_mass.png", "Nominal vehicle mass vs time."))
    figures.glide_margin(nominal, add("fig5_glide_margin.png",
        "Nominal height above the glide-slope cone within 10 km of the site (negative = outside the cone)."))
    figures.mc_distributions(mc, ["propellant_used_kg", "time_of_flight_s", "terminal_position_error_m"],
                             ["Propellant used (kg)", "Time of flight (s)", "Terminal position error (m)"],
                             add("fig6_mc_fuel_time_miss.png",
                                 f"Monte Carlo ({mc['n_trials']} matched-seed trials per method): propellant used, "
                                 "time of flight, terminal position error. Boxes: quartiles and median; whiskers: "
                                 "1.5 IQR; dots: individual trials."))
    figures.mc_distributions(mc, ["touchdown_vertical_speed_mps", "touchdown_horizontal_speed_mps",
                                  "horizontal_speed_at_30m_mps", "throttle_margin_last60_mean"],
                             ["Touchdown vertical speed (m/s)", "Touchdown horizontal speed (m/s)",
                              "Horizontal speed at 30 m altitude (m/s)", "Mean throttle margin, last 60 s (-)"],
                             add("fig7_mc_margins.png",
                                 "Monte Carlo touchdown and margin metrics (same trials as Figure 6)."))
    figures.mc_fuel_vs_thrust_error(mc, add("fig9_mc_fuel_vs_thrust_error.png",
        "Monte Carlo propellant used vs the trial's thrust-magnitude error (actual / commanded - 1). Neither law knows this error."))
    figures.mc_paired_fuel(mc, add("fig8_mc_paired_fuel.png",
        "Paired (same trial, same dispersion) propellant difference, convex minus each Apollo-style setting."))
    figures.thumbnail(nominal, REPORT / "thumbnail.png")
    return out


def pick_trials(mc):
    """A few Monte Carlo trials for the interactive page: (trial, why), chosen by fixed rules."""
    conv = metric_array(mc, "convex", "propellant_used_kg")
    ap = metric_array(mc, "apollo_band", "propellant_used_kg")
    tdv = metric_array(mc, "convex", "touchdown_vertical_speed_mps")
    diff = conv - ap
    rules = [
        (int(np.nanargmin(np.abs(diff - np.nanmedian(diff)))), "median convex-minus-Apollo propellant difference"),
        (int(np.nanargmax(diff)), "smallest convex propellant saving vs Apollo (band avoided)"),
        (int(np.nanargmax(conv)), "largest convex propellant use"),
        (int(np.nanargmax(tdv)), "largest convex touchdown vertical speed"),
        (int(np.nanargmax(ap)), "largest Apollo-style (band avoided) propellant use"),
    ]
    seen, out = set(), []
    for trial, why in rules:
        if trial not in seen:
            seen.add(trial)
            out.append((trial, why))
    return out


def describe_dispersion(d):
    return ", ".join(f"{k} {v:+.3g}" for k, v in d.items())


def interactive_cases(nominal, mc, traj):
    cases = [{"label": "Nominal (no dispersions)",
              "description": "Nominal scenario lm_pdi_nominal; all four methods.",
              "runs": {m: r["trajectory"] for m, r in nominal["runs"].items()}}]
    if traj is None:
        return cases
    disp = {r["trial"]: r["dispersion"] for r in mc["runs"] if r["method"] == mc["methods"][0]}
    for trial, why in pick_trials(mc):
        runs = {m: traj[m][str(trial)] for m in mc["methods"] if str(trial) in traj.get(m, {})}
        cases.append({"label": f"Monte Carlo trial {trial} ({why})",
                      "description": f"Trial {trial}, seed [{mc['base_seed']}, {trial}]. Dispersion: "
                                     f"{describe_dispersion(disp[trial])}.",
                      "runs": runs})
    return cases


# ---- markdown ------------------------------------------------------------------------

def nominal_table(nominal):
    keys = ["propellant_used_kg", "time_of_flight_s", "terminal_position_error_m",
            "touchdown_vertical_speed_mps", "touchdown_horizontal_speed_mps", "min_glide_slope_margin_m",
            "horizontal_speed_at_100m_mps", "descent_speed_at_100m_mps",
            "horizontal_speed_at_30m_mps", "descent_speed_at_30m_mps",
            "full_throttle_frac_last60", "throttle_margin_last60_mean", "forbidden_band_time_s",
            "thrust_above_max_count", "thrust_below_min_count", "guidance_compute_mean_s", "guidance_compute_max_s"]
    names = dict((k, (v[0], v[1], v[2])) for k, v in MC_METRICS.items())
    names.update({"horizontal_speed_at_100m_mps": ("Horizontal speed at 100 m", "m/s", 1),
                  "descent_speed_at_100m_mps": ("Descent speed at 100 m", "m/s", 1),
                  "thrust_below_min_count": ("Commands below min thrust", "count", 0)})
    methods = ["apollo_band", "apollo_noband", "convex", "baseline"]
    lines = ["| Metric | Unit | " + " | ".join(LABELS[m] for m in methods) + " |",
             "|---|---|" + "---|" * len(methods)]
    for k in keys:
        label, unit, nd = names[k]
        vals = [nominal["runs"][m]["metrics"][k] for m in methods]
        lines.append(f"| {label} | {unit} | " + " | ".join(fmt(float(v), nd) for v in vals) + " |")
    return "\n".join(lines)


def mc_table(summary, methods):
    lines = ["| Metric | Unit | " + " | ".join(LABELS[m] for m in methods) + " |",
             "|---|---|" + "---|" * len(methods)]
    for k, (label, unit, nd) in MC_METRICS.items():
        cells = []
        for m in methods:
            s = summary[m][k]
            extra = f" (n={s['n']})" if s["n_nan"] else ""
            cells.append(f"{fmt(s['mean'], nd)} / {fmt(s['median'], nd)} / {fmt(s['p95'], nd)}{extra}")
        lines.append(f"| {label} | {unit} | " + " | ".join(cells) + " |")
    return "\n".join(lines)


def paired_table(paired):
    keys = ["propellant_used_kg", "time_of_flight_s", "terminal_position_error_m",
            "touchdown_vertical_speed_mps", "touchdown_horizontal_speed_mps",
            "horizontal_speed_at_30m_mps", "throttle_margin_last60_mean"]
    pairs = list(paired)
    head = " | ".join(f"{LABELS[p.split('-')[0]]} minus {LABELS[p.split('-')[1]]}" for p in pairs)
    lines = [f"| Metric | Unit | {head} |", "|---|---|" + "---|" * len(pairs)]
    for k in keys:
        label, unit, nd = MC_METRICS[k]
        cells = []
        for p in pairs:
            s = paired[p][k]
            cells.append(f"{fmt(s['mean'], nd)} [{fmt(s['mean_lo'], nd)}, {fmt(s['mean_hi'], nd)}]"
                         + (f" (n={s['n']})" if s["n_dropped"] else ""))
        lines.append(f"| {label} | {unit} | " + " | ".join(cells) + " |")
    return "\n".join(lines)


def outcome_lines(outcomes):
    rows = ["| Method | Runs | Run errors | Did not land | Landed outside touchdown limits | Convex fallback updates (trials) | Convex non-optimal solves / total |",
            "|---|---|---|---|---|---|---|"]
    for m, o in outcomes.items():
        fb = f"{o['fallback_updates_total']} ({o['trials_with_fallback']})" if "fallback_updates_total" in o else "-"
        ns = f"{o['non_optimal_solves_total']} / {o['solves_total']}" if "solves_total" in o else "-"
        hard = f"{len(o['outside_touchdown_limits'])}" + (f" (trials {o['outside_touchdown_limits'][:10]})" if o["outside_touchdown_limits"] else "")
        rows.append(f"| {LABELS[m]} | {o['n']} | {len(o['errors'])} | {len(o['not_landed'])} | {hard} | {fb} | {ns} |")
    return "\n".join(rows)


# ---- derived nominal analysis ------------------------------------------------------------

G0 = 9.80665


def nominal_analysis(nominal):
    """Per method: equivalent delta-v, and propellant split at the Apollo-style high-gate range.

    delta_v_equiv = Isp g0 ln(m0 / mf) with the nominal Isp (m/s): the velocity
    change the propellant would buy in free space. Its excess over the initial
    surface-relative speed is a combined gravity, steering and hover loss.
    The split uses the first time the vehicle comes within |high-gate downrange|
    of the site (surface arc).
    """
    isp = nominal["isp_s"]
    hg_down = abs(nominal["apollo_high_gate_m"][0])
    out = {}
    for m, run in nominal["runs"].items():
        tr = run["trajectory"]
        mass = np.array(tr["mass_kg"])
        down = np.array(tr["downrange_m"])
        k = int(np.argmax(np.abs(down) <= hg_down))
        dv = isp * G0 * np.log(mass[0] / mass[-1])
        out[m] = {"delta_v_equiv_mps": float(dv), "t_at_high_gate_range_s": float(tr["t_s"][k]),
                  "altitude_at_high_gate_range_m": float(tr["altitude_m"][k]),
                  "propellant_to_high_gate_range_kg": float(mass[0] - mass[k]),
                  "propellant_after_high_gate_range_kg": float(mass[k] - mass[-1])}
    return out


def thrust_error_correlation(mc):
    """Pearson correlation of propellant used with the thrust-magnitude error, per method."""
    out = {}
    for m in mc["methods"]:
        runs = sorted((r for r in mc["runs"] if r["method"] == m), key=lambda r: r["trial"])
        x = np.array([r["dispersion"]["thrust_scale_rel"] for r in runs])
        y = metric_array(mc, m, "propellant_used_kg")
        ok = np.isfinite(y)
        out[m] = float(np.corrcoef(x[ok], y[ok])[0, 1])
    return out


def overshoot(traj, mc):
    """{method: (n trials that flew past the site by > 100 m, max downrange past the site in m)} or None.

    Uses the saved trajectories (downrange > 0 means beyond the site).
    """
    if traj is None:
        return None
    out = {}
    for m in mc["methods"]:
        peaks = [max(t["downrange_m"]) for t in traj.get(m, {}).values()]
        out[m] = (int(sum(p > 100.0 for p in peaks)), float(max(peaks)) if peaks else float("nan"))
    return out


def exceedance_breakdown(mc, method, td_vertical_max=3.0, td_horizontal_max=1.5):
    """Split landings outside the touchdown limits by whether the trial had fallback updates.

    Returns dict: with_fallback, without_fallback (counts), without_fallback_tdh_range (m/s, min, max),
    without_fallback_tdv_max (m/s), above_max_only_worst_N (largest violation in trials whose only
    bound violations were above max).
    """
    runs = [r for r in mc["runs"] if r["method"] == method and r["error"] is None]
    out = [r for r in runs if r["metrics"]["touchdown_vertical_speed_mps"] > td_vertical_max
           or r["metrics"]["touchdown_horizontal_speed_mps"] > td_horizontal_max]
    fb = [r for r in out if r["solver_stats"] and r["solver_stats"]["fallback_updates"] > 0]
    nofb = [r for r in out if r not in fb]
    tdh = [r["metrics"]["touchdown_horizontal_speed_mps"] for r in nofb]
    above_only = [r["metrics"]["thrust_worst_violation_N"] for r in runs
                  if r["metrics"]["thrust_above_max_count"] > 0 and r["metrics"]["thrust_below_min_count"] == 0]
    return {"with_fallback": len(fb), "without_fallback": len(nofb),
            "without_fallback_tdh_range": (min(tdh), max(tdh)) if tdh else (float("nan"), float("nan")),
            "without_fallback_tdv_max": max((r["metrics"]["touchdown_vertical_speed_mps"] for r in nofb),
                                            default=float("nan")),
            "above_max_only_worst_N": max(above_only, default=0.0)}


def fallback_thrust_sign(mc, method="convex"):
    """(trials with fallback updates, of which engine weaker than modelled)."""
    runs = [r for r in mc["runs"] if r["method"] == method and r["solver_stats"]]
    fb = [r for r in runs if r["solver_stats"]["fallback_updates"] > 0]
    return len(fb), sum(r["dispersion"]["thrust_scale_rel"] < 0 for r in fb)


# ---- report text ---------------------------------------------------------------------------

def build_markdown(nominal, mc, summary, paired, outcomes, analysis, corr, figs, provenance, over):
    """report/index.md as a string. Every number comes from the results files."""
    N = nominal["runs"]
    nm = {m: N[m]["metrics"] for m in N}
    fig_no = {name: i for i, (name, _) in enumerate(figs, 1)}

    def fig(name):
        return f"Figure {fig_no[name]}"

    def figure_block(name, caption):
        return f"![Figure {fig_no[name]}](figures/{name})\n\n*Figure {fig_no[name]}. {caption}*\n"

    s = {m: summary[m] for m in summary}
    p = paired
    fb_trials, fb_weak = fallback_thrust_sign(mc, "convex")
    fbr_trials, fbr_weak = fallback_thrust_sign(mc, "convex_reserve") if "convex_reserve" in mc["methods"] else (0, 0)
    sig = mc["sigmas"]
    a = analysis
    oc = outcomes
    lim_v, lim_h = oc["convex"]["td_vertical_max_mps"], oc["convex"]["td_horizontal_max_mps"]

    ex = exceedance_breakdown(mc, "convex")
    below_runs = [r for r in mc["runs"] if r["method"] == "convex" and r["metrics"]["thrust_below_min_count"] > 0]
    below = [r["trial"] for r in below_runs]
    below_fb = sum(r["solver_stats"]["fallback_updates"] > 0 for r in below_runs)
    over_r = ("" if over is None or "convex_reserve" not in over else
              f"{over['convex_reserve'][0]} trials flying more than 100 m past the site (plain: {over['convex'][0]}),")
    if over is None:
        over_text = ""
    else:
        over_text = (f"In {over['convex'][0]} convex trials the vehicle flew more than 100 m past the site before "
                     f"turning back (worst {over['convex'][1] / 1e3:.1f} km past it, visible in the interactive "
                     f"viewer); Apollo-style (band avoided): {over['apollo_band'][0]} trials. ")

    def pd(pair, key, nd=0):
        q = p[pair][key]
        return f"{fmt(q['mean'], nd)} [{fmt(q['mean_lo'], nd)}, {fmt(q['mean_hi'], nd)}]"

    fuel_save_nom_band = nm["apollo_band"]["propellant_used_kg"] - nm["convex"]["propellant_used_kg"]
    fuel_save_nom_noband = nm["apollo_noband"]["propellant_used_kg"] - nm["convex"]["propellant_used_kg"]

    md = f"""# Apollo-style lunar descent guidance vs. convex powered-descent guidance

Status: complete for the scenarios run (one nominal scenario, {mc['n_trials']}-trial dispersion Monte Carlo).
Generated by `scripts/make_report.py` at {provenance['generated_at']} from results produced at commit
`{provenance['git_hash']}`; scenario file SHA-256 `{provenance['scenario_hash']}`.

**What is historical, what is not.** No primary source documents were available to this project. The
Apollo-style law is a *reconstruction* of the structure of Klumpp's target-referenced polynomial guidance
(braking P63, approach P64) from model knowledge, with *designed* targets, not the flight targets, and a
*simplified* terminal descent in place of P65/P66. The convex law follows the published
lossless-convexification formulation as recalled from model knowledge. Every vehicle and scenario number
(LM mass, thrust, throttle range, Isp, PDI state) is an UNVERIFIED placeholder (`docs/SOURCES.md`). The
results compare two guidance laws on a plausible LM-like problem; they are not a re-creation of a specific
Apollo landing.

## 1. Problem

A lunar-module-like lander starts powered descent at a placeholder PDI state (480 km uprange along the
surface, 15,240 m altitude, 1690 m/s horizontal) and must land at rest at a fixed site. The question is how
much propellant and how much margin a modern convex-optimization guidance law gains or loses relative to an
Apollo-style polynomial guidance law when both fly the same vehicle, scenario and constraints in closed
loop.

## 2. Methods compared

| Label | What it is | Source status |
|---|---|---|
| {LABELS['apollo_band']} | Target-referenced quartic guidance (time-to-go from the downrange jerk equation, quadratic acceleration command), braking then approach phase, then a 1 m/s vertical terminal descent. Throttle: full thrust until the demand drops below 65 %, then throttled at or below 65 % (the band 65-92.5 % is never used). `docs/apollo_guidance.md`. | Reconstructed structure, designed targets, simplified terminal phase |
| {LABELS['apollo_noband']} | Same law, throttle simply clipped to [10 %, 100 %]. This is the like-for-like setting: the convex law does not avoid the band either. | as above |
| {LABELS['convex']} | Minimum-fuel SOCP (lossless convexification, 60 intervals, Clarabel), re-solved every 2 s from the current state, first interval commanded; free final time tracked by a pattern search; 2.5 s deadbeat terminal mode. `docs/convex_guidance.md`. | Formulation from model knowledge; closed-loop details are this project's design |
| {LABELS['convex_reserve']} | Sensitivity variant added in this phase: the same convex law, but it plans with 95 % of max thrust as its ceiling, leaving a 5 % reserve. The engine model is unchanged. The 5 % was fixed before running it (2.5 sigma of the thrust dispersion) and not tuned. | Design choice of this report |
| {LABELS['baseline']} | Trivial constant-deceleration velocity-field law used to exercise the pipeline. It ignores the glide-slope cone. | Not a serious guidance law |

## 3. Setup (shared by every method)

- Dynamics: 3-DOF point mass, thrust vector as control, mass flow from Isp, RK4 at 0.1 s; spherical,
  rotating Moon (central gravity plus Coriolis and centrifugal terms in the site-fixed frame); touchdown when
  altitude reaches zero. No attitude dynamics, no terrain, no navigation errors (`docs/ASSUMPTIONS.md`).
- Vehicle: max thrust {nominal['max_thrust_N']:,.0f} N, min throttle {nominal['min_throttle']:.0%}, Isp
  {nominal['isp_s']:.0f} s, initial mass {nominal['initial_mass_kg']:,.0f} kg, dry mass (mass with usable
  descent propellant exhausted) {nominal['dry_mass_kg']:,.0f} kg. Avoided throttle band
  {nominal['forbidden_throttle_band'][0]:.0%}-{nominal['forbidden_throttle_band'][1]:.1%}: reported, not
  enforced by the simulator.
- Constraints: {nominal['glide_slope_deg']:.0f} deg glide-slope cone within
  {nominal['glide_slope_range_m'] / 1e3:.0f} km of the site (only the convex law plans with it; it is
  reported for all).
- Guidance: every law updates every 2 s with zero-order hold; every law sees the true state and uses the
  simulator's gravity model; every command passes through the same thrust limiter.
- Dispersions (Monte Carlo, Gaussian, one sigma): initial position {sig['downrange_m']:.0f} m downrange,
  {sig['crossrange_m']:.0f} m crossrange, {sig['altitude_m']:.0f} m altitude; initial velocity
  {sig['v_downrange_mps']:.0f} / {sig['v_crossrange_mps']:.0f} / {sig['v_vertical_mps']:.0f} m/s along the
  same axes; initial mass {sig['mass_kg']:.0f} kg (propellant load; dry mass fixed); Isp {sig['isp_s']:.0f} s;
  thrust magnitude {sig['thrust_scale_rel']:.0%} (actual / commanded). The guidance laws are built from the
  nominal scenario: they see the true state, including mass, but not the true Isp or thrust scale. These
  sigmas are modelling choices [UNVERIFIED], not Apollo dispersion data.
- Seeds: trial *i* uses `numpy.random.default_rng([{mc['base_seed']}, i])`, *i* = 0 ... {mc['n_trials'] - 1},
  identical for every method (matched pairs). Bootstrap: percentile method, {N_RESAMPLES} resamples, seed
  {BOOTSTRAP_SEED}.
- Exclusions: none. Every run is in every statistic; failures are counted in Table 4 instead.
- Metric definitions: `docs/CONVENTIONS.md` (metrics table, including the Phase 3 margin metrics).

## 4. Results

### 4.1 Nominal scenario (one deterministic run per method)

*Table 1. Nominal metrics. Gate speeds are at the first downward crossing of the altitude; throttle
margin = time-average of (1 - throttle) over the last {MARGIN_WINDOW_S:.0f} s.*

{nominal_table(nominal)}

On the nominal case the convex law uses {fmt(fuel_save_nom_band, 0)} kg less propellant than the Apollo-style
law with the band avoided ({fmt(fuel_save_nom_noband, 0)} kg less than with the band not avoided), and lands
{fmt(nm['apollo_band']['time_of_flight_s'] - nm['convex']['time_of_flight_s'], 0)} s sooner. Planning with a
5 % thrust reserve costs the convex law
{fmt(nm['convex_reserve']['propellant_used_kg'] - nm['convex']['propellant_used_kg'], 0)} kg on this case.

**Where the propellant difference comes from.** Table 2 splits each run at the first time it comes within
the Apollo-style design high-gate range ({abs(nominal['apollo_high_gate_m'][0]) / 1e3:.1f} km) of the site.
The equivalent velocity change is `Isp g0 ln(m0/mf)` (nominal Isp); its excess over the 1690 m/s initial
speed is the combined gravity, steering and hover loss.

*Table 2. Nominal propellant split and equivalent velocity change.*

| Method | Equivalent delta-v (m/s) | Excess over 1690 m/s (m/s) | Time at high-gate range (s) | Altitude there (m) | Propellant before (kg) | Propellant after (kg) |
|---|---|---|---|---|---|---|
""" + "\n".join(
        f"| {LABELS[m]} | {fmt(a[m]['delta_v_equiv_mps'], 0)} | {fmt(a[m]['delta_v_equiv_mps'] - 1690, 0)} | "
        f"{fmt(a[m]['t_at_high_gate_range_s'], 0)} | {fmt(a[m]['altitude_at_high_gate_range_m'], 0)} | "
        f"{fmt(a[m]['propellant_to_high_gate_range_kg'], 0)} | {fmt(a[m]['propellant_after_high_gate_range_kg'], 0)} |"
        for m in ("apollo_band", "apollo_noband", "convex", "convex_reserve", "baseline")) + f"""

The Apollo-style law spends {fmt(a['apollo_band']['propellant_after_high_gate_range_kg'], 0)} kg after the
high-gate range, the convex law {fmt(a['convex']['propellant_after_high_gate_range_kg'], 0)} kg. The
Apollo-style design deliberately flies a {fmt(a['apollo_band']['t_at_high_gate_range_s'], 0)}-s braking phase
that holds altitude near 15 km for its first minutes ({fig('fig1_trajectories.png')}), then a long,
slow approach from a high gate at about 2.2 km altitude, and finishes with a 1 m/s vertical descent from about
30 m. The convex plan instead descends earlier, is lower at every downrange distance inside the last 12 km, and
brakes at close to full thrust all the way down: it passes
30 m altitude at {fmt(nm['convex']['horizontal_speed_at_30m_mps'], 0)} m/s horizontal and
{fmt(nm['convex']['descent_speed_at_30m_mps'], 1)} m/s descent rate, against
{fmt(nm['apollo_band']['horizontal_speed_at_30m_mps'], 1)} and {fmt(nm['apollo_band']['descent_speed_at_30m_mps'], 1)}
m/s for the Apollo-style law, and spends {nm['convex']['full_throttle_frac_last60']:.0%} of its last 60 s at
or above 98 % throttle ({fig('fig3_throttle.png')}). The propellant saving is therefore mostly a saving in
time spent fighting gravity, bought by giving up the approach-phase visibility, hover and thrust margin that
the Apollo-style trajectory carries by design. The reconstructed Apollo-style targets were not optimised
for propellant (`docs/apollo_guidance.md` section 8); a different target design would change the gap.

Avoiding the throttle band costs the Apollo-style law nothing on this case (it uses
{fmt(-(nm['apollo_band']['propellant_used_kg'] - nm['apollo_noband']['propellant_used_kg']), 1)} kg less with the
band avoided): staying at full thrust longer early in braking reduces gravity loss.

{figure_block(*figs[0])}
{figure_block(*figs[1])}
{figure_block(*figs[2])}
{figure_block(*figs[3])}
{figure_block(*figs[4])}

### 4.2 Dispersion Monte Carlo ({mc['n_trials']} matched trials per method)

*Table 3. Monte Carlo statistics, mean / median / 95th percentile over {mc['n_trials']} trials per method
(n shown only where a metric was undefined for some trials).*

{mc_table(summary, [m for m in ('apollo_band', 'apollo_noband', 'convex', 'convex_reserve', 'baseline') if m in summary])}

*Table 4. Outcomes. "Landed outside touchdown limits": vertical speed above {lim_v:g} m/s or horizontal
speed above {lim_h:g} m/s at touchdown (limits chosen before the run, of the order of LM landing-gear design
limits [UNVERIFIED: from model knowledge]). Convex "fallback" = an update where every solve failed and the
last feasible plan was flown. Non-optimal solves include the expected infeasible probes of the time-to-go
search.*

{outcome_lines(outcomes)}

*Table 5. Paired differences (same trial, a minus b): mean and {int(100 * 0.95)} % percentile-bootstrap
confidence interval of the mean.*

{paired_table(paired)}

Under dispersions the convex law still uses less propellant on average: the paired mean difference is
{pd('convex-apollo_band', 'propellant_used_kg')} kg against the Apollo-style law with the band avoided and
{pd('convex-apollo_noband', 'propellant_used_kg')} kg against the band-not-avoided setting. But its
distribution has a long upper tail (95th percentile {fmt(s['convex']['propellant_used_kg']['p95'], 0)} kg,
maximum {fmt(s['convex']['propellant_used_kg']['max'], 0)} kg, against
{fmt(s['apollo_band']['propellant_used_kg']['p95'], 0)} and {fmt(s['apollo_band']['propellant_used_kg']['max'], 0)}
kg), and {len(oc['convex']['outside_touchdown_limits'])} of {oc['convex']['n']} convex trials touched down
outside the stated limits, against {len(oc['apollo_band']['outside_touchdown_limits'])} for the Apollo-style
law (both settings). Every run of every method reached the ground; no run raised an error.

**Why the convex law's tail exists (investigated, not tuned away).** The convex law's propellant use is
strongly correlated with the trial's thrust-magnitude error (Pearson r = {corr['convex']:.2f}; Apollo-style
with band avoided r = {corr['apollo_band']:.2f}; {fig('fig9_mc_fuel_vs_thrust_error.png')}). The guidance
assumes nominal thrust. The minimum-fuel plan runs the engine near 100 % for most of the descent, so when the
real engine is a few percent weaker the plan cannot be flown: the re-planned final time keeps slipping,
re-solves become infeasible, and the law falls back to its last plan. Of the {fb_trials} convex trials with
fallback updates, {fb_weak} had an engine weaker than modelled. {over_text}The worst cases touch down at up to {fmt(s['convex']['touchdown_horizontal_speed_mps']['max'], 0)} m/s
horizontal and {fmt(s['convex']['touchdown_vertical_speed_mps']['max'], 1)} m/s vertical. The Apollo-style
law has throttle margin through most of its approach (mean throttle margin in the last 60 s
{fmt(s['apollo_band']['throttle_margin_last60_mean']['mean'], 2)} against
{fmt(s['convex']['throttle_margin_last60_mean']['mean'], 2)}) and absorbs the same thrust errors.
Of the {len(oc['convex']['outside_touchdown_limits'])} convex landings outside the limits,
{ex['with_fallback']} came from trials with fallback updates. The other {ex['without_fallback']} had
horizontal touchdown speeds of {ex['without_fallback_tdh_range'][0]:.1f} to {ex['without_fallback_tdh_range'][1]:.1f} m/s
(vertical at most {ex['without_fallback_tdv_max']:.1f} m/s). They are consistent with the limitation of the
2.5 s terminal mode found in Phase 2B, which cannot remove the remaining horizontal velocity in one hold
(`docs/convex_guidance.md` section 8); that attribution was checked on the nominal run only.

The convex law also issued commands slightly outside the thrust bounds
({int(sum(r['metrics']['thrust_above_max_count'] for r in mc['runs'] if r['method'] == 'convex'))} above max,
{int(sum(r['metrics']['thrust_below_min_count'] for r in mc['runs'] if r['method'] == 'convex'))} below min,
over {mc['n_trials']} runs of about 250 updates each). In trials with only above-max commands the excess is
at most {ex['above_max_only_worst_N']:.1f} N ({100 * ex['above_max_only_worst_N'] / nominal['max_thrust_N']:.3f} % of
max thrust; the plan's thrust bound is enforced on its own mass prediction, and a weak engine leaves the vehicle heavier
than predicted); the below-min commands occurred in {len(below)} trials ({', '.join(map(str, below))}), {below_fb} of them with
fallback updates (worst {fmt(s['convex']['thrust_worst_violation_N']['max'], 0)} N
below the minimum). The simulator clips every
command, so these do not violate the engine model, but they show the plan no longer matches the vehicle.

**Thrust reserve sensitivity: a planning reserve alone does not help.** Planning with a 95 % thrust ceiling
costs {pd('convex_reserve-convex', 'propellant_used_kg', 0)} kg relative to the plain convex law and keeps a
mean saving of {pd('convex_reserve-apollo_noband', 'propellant_used_kg', 0)} kg against the Apollo-style law
(band not avoided), but it did not make the law more robust: {oc['convex_reserve']['trials_with_fallback']}
trials with fallback updates (plain convex: {oc['convex']['trials_with_fallback']}),
{len(oc['convex_reserve']['outside_touchdown_limits'])} landings outside the limits (plain:
{len(oc['convex']['outside_touchdown_limits'])}), {over_r} and a propellant-thrust-error correlation of
r = {corr['convex_reserve']:.2f}. The reason is structural: the law commands the planned thrust, and the
plan now saturates at 95 % instead of 100 %, so the reserve is never used. A weak engine leaves the vehicle
just as far behind its plan. Using a reserve needs feedback that can command more than the plan when the
vehicle falls behind (or an estimate of the actual thrust); that was not implemented. This is one fixed
reserve value on one scenario.

**Compute cost.** Apollo-style guidance takes well under a millisecond per update in Python. The convex law
takes {fmt(s['convex']['guidance_compute_mean_s']['mean'] * 1e3, 0)} ms per update on average (several SOCP
solves per update) and {fmt(s['convex']['guidance_compute_max_s']['mean'], 1)} s at the first update, where it
searches the final time; measured on a {mc['cpu_count']}-core container with {mc['workers']} runs in parallel,
so absolute times are indicative only. The whole Monte Carlo took {mc['wall_time_s'] / 60:.1f} min of wall time.

{figure_block(*figs[5])}
{figure_block(*figs[6])}
{figure_block(*[f for f in figs if f[0].startswith('fig8')][0])}
{figure_block(*[f for f in figs if f[0].startswith('fig9')][0])}

## 5. Summary of findings (for these scenarios only)

1. Nominal: convex minimum-fuel guidance used {fmt(fuel_save_nom_band, 0)} kg
   ({fuel_save_nom_band / nm['apollo_band']['propellant_used_kg']:.1%}) less propellant than the reconstructed
   Apollo-style law and landed {fmt(nm['apollo_band']['time_of_flight_s'] - nm['convex']['time_of_flight_s'], 0)} s
   sooner, by flying a near-minimum-time trajectory at near-full thrust with no approach or hover phase.
2. Dispersed ({mc['n_trials']} matched trials): mean saving {pd('convex-apollo_band', 'propellant_used_kg')} kg
   against the Apollo-style law with the band avoided, but with a heavy tail tied to thrust shortfalls, and
   {len(oc['convex']['outside_touchdown_limits'])} landings outside the touchdown limits against
   {len(oc['apollo_band']['outside_touchdown_limits'])}.
3. The convex law's failures under dispersion trace to thrust shortfalls the guidance does not know about:
   its plan has no thrust margin, so a few percent less thrust makes it overshoot the site, fall back to stale
   plans, or land fast. A 5 % planning reserve did not fix this, because the law never commands more than
   its plan (Table 4, Table 5).
4. Avoiding the 65-92.5 % throttle band cost the Apollo-style law nothing in propellant here (Table 5,
   column "Apollo-style, band avoided minus Apollo-style, band not avoided").

## 6. Limitations

- No primary sources: the Apollo-style law is a reconstruction with designed targets; vehicle, PDI and
  dispersion values are UNVERIFIED placeholders. The size of the propellant gap depends on the Apollo-style
  target design, which was not optimised and was not tuned on these results.
- One scenario (one PDI state, one site on the equator, one approach azimuth). Nothing here generalises to
  other vehicles, sites or constraint sets.
- 3-DOF point mass: no attitude dynamics, no thrust-pointing or rate limits, no crew-visibility constraint,
  no terrain, no navigation errors, no landing-site redesignation. Adding them is expected to cost the
  convex trajectory more than the Apollo-style one, because the convex trajectory has no margin built in;
  this was not tested.
- The convex law only plans with the glide-slope cone; the Apollo-style law has no explicit cone and touches
  it only through its terminal miss. The convex law's terminal mode is crude (2.5 s deadbeat).
- Both laws know the true state and the true gravity model; neither knows the true thrust or Isp.
- {mc['n_trials']} trials per method; 95th percentiles from 100 samples are rough, and the bootstrap
  intervals assume the trials are representative of the dispersion model.

## 7. UNVERIFIED items that matter most to the conclusions

| Item | Value used | Why it matters |
|---|---|---|
| Apollo-style targets (high gate, approach duration, braking reference throttle) | high gate (-7.7 km, 2.3 km), 110 s approach, 0.92 / 0.50 reference throttle | Sets how much time the Apollo-style law spends at low altitude and low throttle, i.e. most of the propellant gap |
| Max thrust, min throttle, Isp | 45,040 N, 10 %, 311 s | Set thrust-to-weight and therefore the minimum-time trajectory the convex law approaches |
| PDI state | 480 km, 15,240 m, 1690 m/s | Sets total delta-v and how far the braking phase must fly |
| Thrust-magnitude dispersion | 2 % one sigma | Drives the convex law's tail and its touchdown-limit exceedances |
| Throttle band | 65-92.5 % | Only affects the Apollo-style band-avoided setting |

The full table is in `docs/SOURCES.md`.

## 8. Sources

No uploaded primary sources. Citations as recalled from model knowledge, all `[UNVERIFIED]`:
A. R. Klumpp, "Apollo lunar descent guidance", Automatica 10, 1974 (Apollo-style law);
B. Açıkmeşe and S. R. Ploen, JGCD 30(5), 2007; L. Blackmore, B. Açıkmeşe and D. P. Scharf, JGCD 33(4), 2010;
B. Açıkmeşe, J. M. Carson III and L. Blackmore, IEEE TCST 21(6), 2013 (convex law). Derivations:
`docs/apollo_guidance.md`, `docs/convex_guidance.md`.

## 9. Reproduce

```bash
python3 -m pip install -r requirements.txt
python3 scripts/run_nominal.py                       # about 1 min
python3 scripts/run_monte_carlo.py --trials=100      # about {mc['wall_time_s'] / 60:.0f} min with {mc['workers']} workers
python3 scripts/make_report.py                       # report/ and interactive/index.html
```

Interactive viewer: `interactive/index.html` (open in a browser; no network access needed).
"""
    return md


def build_meta(nominal, mc, summary, paired, provenance, outcomes):
    nm = nominal["runs"]
    q = paired["convex-apollo_band"]["propellant_used_kg"]
    cond_nom = "lm_pdi_nominal (UNVERIFIED LM-like placeholders), spherical rotating Moon, 2 s guidance, no dispersions"
    cond_mc = (f"{mc['n_trials']} matched-seed trials, base seed {mc['base_seed']}, dispersions per report section 3; "
               "mean and 95 % bootstrap CI")
    results = [
        {"metric": "Propellant used, Apollo-style (band avoided)", "value": round(nm["apollo_band"]["metrics"]["propellant_used_kg"], 1),
         "unit": "kg", "conditions": cond_nom},
        {"metric": "Propellant used, convex min-fuel", "value": round(nm["convex"]["metrics"]["propellant_used_kg"], 1),
         "unit": "kg", "conditions": cond_nom},
        {"metric": "Paired propellant difference, convex minus Apollo-style (band avoided)",
         "value": f"{q['mean']:.0f} [{q['mean_lo']:.0f}, {q['mean_hi']:.0f}]", "unit": "kg", "conditions": cond_mc},
        {"metric": "Landings outside touchdown limits, convex / Apollo-style",
         "value": f"{len(outcomes['convex']['outside_touchdown_limits'])} / {len(outcomes['apollo_band']['outside_touchdown_limits'])}",
         "unit": f"trials of {mc['n_trials']}", "conditions": cond_mc.split(";")[0] + "; limits 3 m/s vertical, 1.5 m/s horizontal"},
        {"metric": "Horizontal speed at 30 m altitude, convex / Apollo-style",
         "value": f"{nm['convex']['metrics']['horizontal_speed_at_30m_mps']:.1f} / {nm['apollo_band']['metrics']['horizontal_speed_at_30m_mps']:.1f}",
         "unit": "m/s", "conditions": cond_nom},
    ]
    save = nm["apollo_band"]["metrics"]["propellant_used_kg"] - nm["convex"]["metrics"]["propellant_used_kg"]
    summary_text = (f"Convex guidance used {save:.0f} kg less propellant than a reconstructed Apollo P63/P64 law "
                    "but flew with almost no thrust margin and was less robust to thrust errors.")
    meta = {
        "slug": "apollo-vs-convex-descent-guidance",
        "title": "Apollo-style lunar descent guidance vs. convex powered-descent guidance",
        "summary": summary_text,
        "status": "complete",
        "date_started": DATE_STARTED,
        "date_updated": provenance["generated_at"][:10],
        "role": "Simulation study: reconstruction, implementation and closed-loop comparison",
        "tags": ["guidance", "lunar landing", "Apollo", "convex optimization", "lossless convexification",
                 "Monte Carlo", "simulation"],
        "results": results,
        "thumbnail": "thumbnail.png",
        "links": [{"label": "Report", "href": "index.md"},
                  {"label": "Interactive viewer", "href": "../interactive/index.html"},
                  {"label": "Apollo-style guidance derivation", "href": "../docs/apollo_guidance.md"},
                  {"label": "Convex guidance derivation", "href": "../docs/convex_guidance.md"}],
        "provenance": provenance,
    }
    return validate_meta(meta)


def main():
    nominal, mc, traj = load()
    if nominal["scenario_sha256"] != mc["scenario_sha256"]:
        raise SystemExit("nominal and Monte Carlo results come from different scenario files")
    provenance = {"git_hash": mc["git_hash"],
                  "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                  "scenario_hash": mc["scenario_sha256"]}
    REPORT.mkdir(exist_ok=True)
    figs = make_figures(nominal, mc)
    figs.sort(key=lambda f: int(f[0][3:].split("_")[0]))
    summary = mc_summary(mc)
    paired = mc_paired(mc, np.random.default_rng(BOOTSTRAP_SEED), N_RESAMPLES)
    outcomes = {m: outcome_counts(mc, m) for m in mc["methods"]}
    analysis = nominal_analysis(nominal)
    corr = thrust_error_correlation(mc)
    over = overshoot(traj, mc)
    (REPORT / "index.md").write_text(build_markdown(nominal, mc, summary, paired, outcomes, analysis, corr,
                                                    figs, provenance, over))
    meta = build_meta(nominal, mc, summary, paired, provenance, outcomes)
    (REPORT / "meta.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n")
    stats = {"summary": summary, "paired": paired, "outcomes": outcomes, "nominal_analysis": analysis,
             "thrust_error_correlation": corr, "overshoot_trials_and_max_m": over,
             "convex_exceedance_breakdown": exceedance_breakdown(mc, "convex"), "bootstrap_seed": BOOTSTRAP_SEED, "n_resamples": N_RESAMPLES,
             "provenance": provenance}
    (REPORT / "stats.json").write_text(json.dumps(stats, indent=1, default=float) + "\n")
    page = build_html(interactive_cases(nominal, mc, traj), nominal["forbidden_throttle_band"],
                      nominal["min_throttle"], provenance["generated_at"], provenance["git_hash"][:12])
    (ROOT / "interactive").mkdir(exist_ok=True)
    (ROOT / "interactive" / "index.html").write_text(page)
    print(f"wrote report/index.md, report/meta.json, report/stats.json, {len(figs)} figures, "
          f"interactive/index.html ({len(page) / 1e3:.0f} kB)", file=sys.stderr)


if __name__ == "__main__":
    main()
