"""Report figures (plain matplotlib, white background, labelled axes with units).

Each function takes the loaded results JSON and a path, draws one figure, and
saves it as PNG. Inputs: nominal = results/nominal.json, mc = results/monte_carlo.json.
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from descent.comparison import LABELS  # noqa: E402
from descent.reporting import STYLE, metric_array  # noqa: E402

plt.rcParams.update({"figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
                     "axes.grid": True, "grid.color": "#dddddd", "grid.linewidth": 0.6,
                     "font.size": 9, "legend.fontsize": 8, "lines.linewidth": 1.6})

SHORT = {"apollo_band": "Apollo-style\nband avoided", "apollo_noband": "Apollo-style\nband not avoided",
         "convex": "Convex", "convex_reserve": "Convex\n5 % reserve", "baseline": "Baseline"}
ORDER = ("apollo_band", "apollo_noband", "convex", "convex_reserve", "baseline")


def _arr(traj, key):
    return np.array([np.nan if v is None else v for v in traj[key]], dtype=float)


def _line(ax, run, method, x, y, **kw):
    st = STYLE[method]
    ax.plot(_arr(run["trajectory"], x), _arr(run["trajectory"], y), color=st["color"], ls=st["ls"],
            label=LABELS[method], **kw)


def _save(fig, path):
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def trajectories(nominal, path):
    """Downrange vs altitude: full descent (left) and the last 12 km with the glide-slope cone (right)."""
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4))
    for m in ORDER:
        run = nominal["runs"][m]
        tr = run["trajectory"]
        a1.plot(_arr(tr, "downrange_m") / 1e3, _arr(tr, "altitude_m") / 1e3, color=STYLE[m]["color"],
                ls=STYLE[m]["ls"], label=LABELS[m])
        a2.plot(_arr(tr, "downrange_m") / 1e3, _arr(tr, "altitude_m"), color=STYLE[m]["color"],
                ls=STYLE[m]["ls"], label=LABELS[m])
    gs = np.radians(nominal["glide_slope_deg"])
    rng_km = nominal["glide_slope_range_m"] / 1e3
    x = np.linspace(-rng_km, 0, 50)
    a2.plot(x, -np.tan(gs) * x * 1e3, color="black", lw=0.8, label=f"{nominal['glide_slope_deg']:.0f} deg glide-slope cone")
    hg = nominal.get("apollo_high_gate_m")
    a1.set(xlabel="Downrange from site (km, surface arc)", ylabel="Altitude (km)", title="Full descent")
    a2.set(xlabel="Downrange from site (km, surface arc)", ylabel="Altitude (m)", title="Last 12 km",
           xlim=(-12, 0.5), ylim=(0, 3500))
    if hg:
        a2.plot(hg[0] / 1e3, hg[2], "k^", ms=6, label="Apollo-style high gate (design)")
    a1.legend(loc="lower left")
    a2.legend(loc="upper right")
    _save(fig, path)


def velocities(nominal, path):
    """Local horizontal speed and vertical velocity vs time."""
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 3.8))
    for m in ORDER:
        run = nominal["runs"][m]
        _line(a1, run, m, "t_s", "v_horizontal_mps")
        _line(a2, run, m, "t_s", "v_up_mps")
    a1.set(xlabel="Time since PDI (s)", ylabel="Horizontal speed (m/s)", title="Horizontal speed (surface-relative)")
    a2.set(xlabel="Time since PDI (s)", ylabel="Vertical velocity (m/s, + up)", title="Vertical velocity")
    a1.legend()
    _save(fig, path)


def throttle(nominal, path):
    """Throttle setting vs time with bounds and the avoided band, one panel per method."""
    methods = [m for m in ORDER if m in nominal["runs"]]
    fig, axes = plt.subplots(len(methods), 1, figsize=(9, 1.9 * len(methods)), sharex=True)
    band = nominal["forbidden_throttle_band"]
    for ax, m in zip(axes, methods):
        tr = nominal["runs"][m]["trajectory"]
        ax.step(_arr(tr, "t_s"), _arr(tr, "throttle"), where="post", color=STYLE[m]["color"], label="Throttle setting")
        ax.axhline(1.0, color="black", lw=0.8, ls="--", label="Max thrust")
        ax.axhline(nominal["min_throttle"], color="black", lw=0.8, ls=":", label="Min throttle")
        if band:
            ax.axhspan(band[0], band[1], color="#cccccc", alpha=0.5, lw=0, label="Avoided band (not enforced by sim)")
        ax.set(ylabel="Throttle (-)", ylim=(0, 1.08))
        ax.set_title(LABELS[m], fontsize=9, loc="left")
    axes[-1].set_xlabel("Time since PDI (s)")
    handles, labels = axes[0].get_legend_handles_labels()
    # Neutral proxy for the throttle line, whose colour differs per panel.
    handles[0] = matplotlib.lines.Line2D([], [], color="black")
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.legend(handles, labels, loc="upper center", ncol=4)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def mass(nominal, path):
    """Vehicle mass vs time."""
    fig, ax = plt.subplots(figsize=(6.5, 3.6))
    for m in ORDER:
        _line(ax, nominal["runs"][m], m, "t_s", "mass_kg")
    ax.set(xlabel="Time since PDI (s)", ylabel="Mass (kg)", title="Vehicle mass")
    ax.legend()
    _save(fig, path)


def glide_margin(nominal, path):
    """Glide-slope margin vs downrange inside the constrained region."""
    fig, ax = plt.subplots(figsize=(6.5, 3.6))
    for m in ORDER:
        tr = nominal["runs"][m]["trajectory"]
        ax.plot(_arr(tr, "downrange_m") / 1e3, _arr(tr, "glide_margin_m"), color=STYLE[m]["color"],
                ls=STYLE[m]["ls"], label=LABELS[m])
    ax.axhline(0.0, color="black", lw=0.8)
    ax.set(xlabel="Downrange from site (km, surface arc)", ylabel="Height above cone (m)",
           title=f"Glide-slope margin ({nominal['glide_slope_deg']:.0f} deg cone, within "
                 f"{nominal['glide_slope_range_m'] / 1e3:.0f} km)", ylim=(-500, 2500))
    ax.legend()
    _save(fig, path)


def mc_distributions(mc, keys, labels, path):
    """Box plots (with individual trials as dots) of selected metrics, one panel per metric."""
    methods = [m for m in ORDER if m in mc["methods"]]
    fig, axes = plt.subplots(1, len(keys), figsize=(3.4 * len(keys), 4.2))
    rng = np.random.default_rng(0)  # jitter of the dots only
    for ax, key, label in zip(np.atleast_1d(axes), keys, labels):
        data = [metric_array(mc, m, key) for m in methods]
        data = [d[np.isfinite(d)] for d in data]
        ax.boxplot(data, widths=0.5, showfliers=False, medianprops={"color": "black"})
        for i, (m, d) in enumerate(zip(methods, data), 1):
            ax.plot(i + rng.uniform(-0.15, 0.15, d.size), d, "o", ms=2.5, color=STYLE[m]["color"], alpha=0.7)
        ax.set_xticks(range(1, len(methods) + 1))
        ax.set_xticklabels([SHORT[m] for m in methods], fontsize=7, rotation=30, ha="right")
        ax.set_ylabel(label)
    _save(fig, path)


def mc_paired_fuel(mc, path):
    """Histogram of paired propellant differences (convex minus each Apollo setting)."""
    fig, ax = plt.subplots(figsize=(6.5, 3.6))
    conv = metric_array(mc, "convex", "propellant_used_kg")
    for other in ("apollo_noband", "apollo_band"):
        d = conv - metric_array(mc, other, "propellant_used_kg")
        d = d[np.isfinite(d)]
        ax.hist(d, bins=20, histtype="step", lw=1.6, color=STYLE[other]["color"], ls=STYLE[other]["ls"],
                label=f"Convex minus {LABELS[other]} (n = {d.size})")
    ax.axvline(0, color="black", lw=0.8)
    ax.set(xlabel="Paired propellant difference (kg, negative = convex uses less)", ylabel="Trials",
           title="Matched-seed propellant difference per trial")
    ax.legend()
    _save(fig, path)


def thumbnail(nominal, path):
    """Small trajectory figure for meta.json."""
    fig, ax = plt.subplots(figsize=(4, 2.5))
    for m in ("apollo_band", "convex"):
        tr = nominal["runs"][m]["trajectory"]
        ax.plot(_arr(tr, "downrange_m") / 1e3, _arr(tr, "altitude_m"), color=STYLE[m]["color"],
                ls=STYLE[m]["ls"], label=LABELS[m])
    ax.set(xlabel="Downrange (km)", ylabel="Altitude (m)", xlim=(-12, 0.5), ylim=(0, 3500))
    ax.legend(fontsize=7)
    _save(fig, path)


def mc_fuel_vs_thrust_error(mc, path):
    """Propellant used vs the trial's thrust-magnitude error, per method."""
    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    for m in [m for m in ORDER if m in mc["methods"] and m != "baseline"]:
        runs = sorted((r for r in mc["runs"] if r["method"] == m), key=lambda r: r["trial"])
        x = np.array([100 * r["dispersion"]["thrust_scale_rel"] for r in runs])
        y = metric_array(mc, m, "propellant_used_kg")
        mk = {"apollo_band": "o", "apollo_noband": "x", "convex": "s", "convex_reserve": "^"}[m]
        ax.plot(x, y, mk, ms=3.5, color=STYLE[m]["color"], label=LABELS[m], alpha=0.8,
                mfc="none" if mk in "s^" else STYLE[m]["color"])
    ax.set(xlabel="Thrust-magnitude error of the trial (%; negative = engine weaker than modelled)",
           ylabel="Propellant used (kg)", title="Propellant vs thrust error (guidance assumes nominal thrust)")
    ax.legend(fontsize=7)
    _save(fig, path)
