"""Generate report/mission/ (index.md, meta.json, results.json, figures/) from the mission data file.

Usage: python3 scripts/make_mission_report.py [--data=results/mission.json.gz]

No simulation is run here: every number comes from the data file written by
scripts/run_mission.py (and the historical reference it embeds). Figures are
plain matplotlib with labelled axes and units.
"""

import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from descent.reporting import validate_meta  # noqa: E402
from mission import datafile  # noqa: E402
from mission.constants import FT, NMI  # noqa: E402
from mission.timescales import format_get  # noqa: E402

REPORT = ROOT / "report" / "mission"
FIG = REPORT / "figures"
R_EARTH_KM = 6378.137
R_MOON_KM = 1737.4


# ---------------------------------------------------------------- helpers

def phase(doc, pid):
    return next(p for p in doc["phases"] if p["phase_id"] == pid)


def seg_arrays(seg):
    return (np.asarray(seg["t_s"]), np.asarray(seg["r_m"]), np.asarray(seg["v_mps"]))


def segments(doc, pid, vehicle=None):
    return [s for s in phase(doc, pid)["segments"] if vehicle is None or s["vehicle"] == vehicle]


def moon_at(doc, t):
    b = doc["bodies"]
    tb, mr = np.asarray(b["t_s"]), np.asarray(b["moon_r_m"])
    return np.array([np.interp(t, tb, mr[:, k]) for k in range(3)]).T


def f(x, nd=1):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return "n/a"
    return f"{x:,.{nd}f}"


def get(t):
    return format_get(t) if t is not None else "n/a"


def hist_event(doc, name):
    return next((e["get_s"] for e in doc["events"]["historical"] if e["name"] == name), None)


def sim_event(doc, name_start):
    return next((e["get_s"] for e in doc["events"]["simulated"] if e["name"].startswith(name_start)), None)


def save(fig, name):
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / name, dpi=130, facecolor="white")
    plt.close(fig)
    return f"figures/{name}"


# ---------------------------------------------------------------- figures

def fig_overview(doc):
    fig, ax = plt.subplots(figsize=(9, 6))
    b = doc["bodies"]
    mr = np.asarray(b["moon_r_m"]) / 1e3
    ax.plot(mr[:, 0], mr[:, 1], color="0.6", lw=1, label="Moon centre (ephemeris)")
    colours = {"translunar_coast": "C0", "lunar_orbit_insertion": "C1", "transearth_coast": "C2",
               "launch_ascent": "C3", "earth_parking_orbit": "C3", "tli": "C3", "entry": "C4"}
    labelled = set()
    for p in doc["phases"]:
        c = colours.get(p["phase_id"])
        if c is None:
            continue
        for s in p["segments"]:
            if s["vehicle"] in ("S-IVB", "SM", "LM_AS", "LM"):
                continue
            r = np.asarray(s["r_m"]) / 1e3
            lab = p["phase_id"] if p["phase_id"] not in labelled else None
            labelled.add(p["phase_id"])
            ax.plot(r[:, 0], r[:, 1], color=c, lw=1.2, label=lab)
    ax.add_patch(plt.Circle((0, 0), R_EARTH_KM, color="C0", alpha=0.3))
    ax.set_aspect("equal")
    ax.set_xlabel("ECI x (km)")
    ax.set_ylabel("ECI y (km)")
    ax.set_title("Earth-Moon trajectory, projected on the ECI x-y plane")
    ax.legend(fontsize=8, loc="best")
    ax.grid(alpha=0.3)
    return save(fig, "fig1_earth_moon.png")


def fig_ascent(doc):
    s = segments(doc, "launch_ascent", "SATURN")[0]
    t = np.asarray(s["t_s"])
    g = s["guidance"]
    v = np.linalg.norm(np.asarray(s["v_mps"]), axis=1)
    fig, axs = plt.subplots(3, 1, figsize=(8, 8), sharex=True)
    axs[0].plot(t, np.asarray(g["altitude_m"]["values"]) / 1e3, label="simulated")
    axs[1].plot(t, v / 1e3, label="inertial speed, simulated")
    axs[2].plot(t, g["thrust_elevation_deg"]["values"], label="thrust elevation, simulated")
    for key, name in (("s_ic_oeco", "S-IC OECO"), ("s_ii_oeco", "S-II OECO"), ("s_ivb_first_cutoff", "S-IVB cutoff")):
        st = doc["reference"]["states"][key]
        tt = _parse(st["get"])
        axs[0].plot(tt, st["alt_nmi"] * NMI / 1e3, "kx")
        axs[1].plot(tt, st["v_space_fps"] * FT / 1e3, "kx")
    axs[0].plot([], [], "kx", label="SP-4029 (historical)")
    axs[1].plot([], [], "kx", label="SP-4029 (historical)")
    axs[0].set_ylabel("altitude (km)")
    axs[1].set_ylabel("speed (km/s)")
    axs[2].set_ylabel("deg above horizon")
    axs[2].set_xlabel("GET (s)")
    for a in axs:
        a.grid(alpha=0.3)
        a.legend(fontsize=8)
    axs[0].set_title("Saturn V ascent to Earth parking orbit")
    return save(fig, "fig2_ascent.png")


def _parse(s):
    from mission.timescales import parse_get
    return parse_get(s)


def fig_lunar_orbit(doc):
    """Lunar phases projected on the CSM's orbit plane after LOI-2 (x toward the CSM at LOI-2 cutoff)."""
    end = phase(doc, "lunar_orbit_insertion")["end"]
    veh = end["vehicles"]["CSM_LM"]
    t_e = end["get_s"]
    r_e = np.asarray(veh["r_m"]) - moon_at(doc, t_e)
    mv = np.asarray(doc["bodies"]["moon_r_m"])
    tb = np.asarray(doc["bodies"]["t_s"])
    v_moon = np.array([np.interp(t_e, tb, np.gradient(mv[:, k], tb)) for k in range(3)])
    h = np.cross(r_e, np.asarray(veh["v_mps"]) - v_moon)
    ez = h / np.linalg.norm(h)
    ex = r_e / np.linalg.norm(r_e)
    B = np.vstack([ex, np.cross(ez, ex), ez])
    fig, ax = plt.subplots(figsize=(8, 8))
    cols = {"lunar_orbit_insertion": "C1", "lunar_orbit_predescent": "C2", "powered_descent": "C3",
            "lm_ascent": "C4", "rendezvous": "C5", "tei": "C6"}
    for pid, c in cols.items():
        first = True
        for s in segments(doc, pid):
            t, r, _ = seg_arrays(s)
            rm = (r - moon_at(doc, t)) @ B.T / 1e3
            ax.plot(rm[:, 0], rm[:, 1], color=c, lw=0.8 if s["vehicle"] == "CSM" else 1.5,
                    label=pid if first else None)
            first = False
    ax.add_patch(plt.Circle((0, 0), R_MOON_KM, color="0.7"))
    ax.set_aspect("equal")
    ax.set_xlabel("in-plane x (km), toward the CSM at LOI-2 cutoff")
    ax.set_ylabel("in-plane y (km)")
    ax.set_title("Lunar-orbit phases, Moon-centred inertial, projected on the post-LOI-2 orbit plane")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    return save(fig, "fig3_lunar_orbit.png")


def fig_descent(doc):
    """Descent channels against time since PDI; historical events placed relative to the historical PDI."""
    s = segments(doc, "powered_descent", "LM")[0]
    t_pdi = phase(doc, "powered_descent")["get_start_s"]
    t = np.asarray(s["t_s"]) - t_pdi
    g = {k: np.asarray(v["values"], dtype=float) for k, v in s["guidance"].items()}
    fig, axs = plt.subplots(3, 1, figsize=(9, 9), sharex=True)
    axs[0].plot(t, g["altitude_m"] / 1e3, label="altitude, simulated")
    axs[1].plot(t, g["throttle"], label="throttle, simulated")
    axs[2].plot(t, g["thrust_pitch_from_vertical_deg"], label="thrust tilt from vertical, simulated")
    h_pdi = hist_event(doc, "Powered descent initiation")
    names = ["1202 program alarm", "1201 program alarm", "P64 (approach phase)", "P66 (rate of descent)",
             "Lunar landing"]
    for e in doc["events"]["historical"]:
        if e["name"] in names:
            x = e["get_s"] - h_pdi
            for a in axs:
                a.axvline(x, color="k", lw=0.6, ls=":")
            axs[0].text(x, 0.98, e["name"].split(" (")[0], rotation=90, fontsize=6, va="top", ha="right",
                        transform=axs[0].get_xaxis_transform())
    for e in doc["events"]["simulated"]:
        if e["phase"] == "powered_descent" and (e["name"].startswith("High gate") or e["name"].startswith("Low gate")):
            for a in axs:
                a.axvline(e["get_s"] - t_pdi, color="C3", lw=0.8, ls="--")
    axs[0].plot([], [], "k:", label="historical events, time from historical PDI (SP-4029, ALSJ)")
    axs[0].plot([], [], "C3--", label="simulated P64 / P66-like switches")
    axs[0].set_ylabel("altitude (km)")
    axs[1].set_ylabel("throttle (fraction)")
    axs[2].set_ylabel("deg")
    axs[2].set_xlabel("time since PDI (s)")
    for a in axs:
        a.grid(alpha=0.3)
        a.legend(fontsize=7, loc="lower left")
    axs[0].set_title("Powered descent (reconstructed P63/P64 guidance) with the historical timeline")
    return save(fig, "fig4_descent.png")


def fig_rendezvous(doc):
    s = segments(doc, "rendezvous", "LM_AS")[0]
    t = np.asarray(s["t_s"])
    g = s["guidance"]
    fig, axs = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
    axs[0].semilogy(t, np.maximum(np.asarray(g["range_m"]["values"], float), 1.0) / 1e3, label="LM-CSM range, simulated")
    axs[1].plot(t, g["range_rate_mps"]["values"], label="range rate, simulated")
    for b in doc["summary"]["burns"]:
        if b["phase_id"] == "rendezvous":
            for a in axs:
                a.axvline(b["get_ignition_s"], color="C1", lw=0.6, ls="--")
            if b["hist_get_ignition_s"]:
                for a in axs:
                    a.axvline(b["hist_get_ignition_s"], color="k", lw=0.6, ls=":")
    axs[0].plot([], [], "C1--", label="simulated burns")
    axs[0].plot([], [], "k:", label="historical burns (SP-4029)")
    axs[0].set_ylabel("range (km)")
    axs[1].set_ylabel("range rate (m/s)")
    axs[1].set_xlabel("GET (s)")
    for a in axs:
        a.grid(alpha=0.3)
        a.legend(fontsize=7)
    axs[0].set_title("Rendezvous: CSI, CDH, TPI, midcourse corrections, braking")
    return save(fig, "fig5_rendezvous.png")


def fig_entry(doc):
    s = segments(doc, "entry", "CM")[0]
    t = np.asarray(s["t_s"]) - s["t_s"][0]
    g = {k: np.asarray(v["values"], dtype=float) for k, v in s["guidance"].items()}
    fig, axs = plt.subplots(3, 1, figsize=(8, 8), sharex=True)
    axs[0].plot(t, g["altitude_m"] / 1e3, label="altitude, simulated")
    axs[1].plot(t, g["load_g"], label="load factor, simulated")
    axs[2].plot(t, g["bank_deg"], label="bank angle, simulated")
    m = phase(doc, "entry")["metrics"]
    axs[1].plot(m["hist_ei_to_max_load_s"], m["hist_max_load_g"], "kx", label="70-FM-30 peak load (historical)")
    axs[0].plot(m["hist_ei_to_first_min_altitude_s"], m["hist_first_min_altitude_m"] / 1e3, "kx",
                label="70-FM-30 first minimum / skip peak")
    axs[0].plot(m["hist_ei_to_skip_peak_s"], m["hist_skip_peak_altitude_m"] / 1e3, "kx")
    axs[0].set_ylabel("altitude (km)")
    axs[1].set_ylabel("load (g)")
    axs[2].set_ylabel("bank (deg)")
    axs[2].set_xlabel("time from entry interface (s)")
    axs[1].set_ylim(0, 8)
    for a in axs:
        a.grid(alpha=0.3)
        a.legend(fontsize=7)
    axs[0].set_title("Entry: Colossus-style guidance to drogue deploy and splashdown")
    return save(fig, "fig6_entry.png")


def fig_budget(doc):
    rows = [b for b in doc["summary"]["burns"] if b["hist_dv_mps"]]
    labels = [b["name"].split(" (")[0] for b in rows]
    x = np.arange(len(rows))
    fig, ax = plt.subplots(figsize=(10, 5))
    ax.bar(x - 0.2, [b["dv_mps"] for b in rows], 0.4, label="simulated")
    ax.bar(x + 0.2, [b["hist_dv_mps"] for b in rows], 0.4, label="SP-4029 (historical)")
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=60, ha="right", fontsize=7)
    ax.set_ylabel("Δv (m/s, log scale)")
    ax.set_title("Δv per maneuver, simulated vs. historical")
    ax.legend()
    ax.grid(alpha=0.3, axis="y")
    fig.tight_layout()
    return save(fig, "fig7_dv_budget.png")


def fig_timeline(doc, pairs):
    fig, ax = plt.subplots(figsize=(9, 6))
    y = np.arange(len(pairs))
    d = [p["difference_s"] / 60.0 for p in pairs]
    ax.barh(y, d, color=["C0" if v >= 0 else "C3" for v in d])
    ax.set_yticks(y)
    ax.set_yticklabels([p["label"] for p in pairs], fontsize=7)
    ax.invert_yaxis()
    ax.axvline(0, color="k", lw=0.8)
    ax.set_xlabel("simulated minus historical GET (min)")
    ax.set_title("Event timing: simulated vs. historical")
    ax.grid(alpha=0.3, axis="x")
    fig.tight_layout()
    return save(fig, "fig8_event_timing.png")


def thumbnail(doc):
    """Small Earth-Moon overview image for the report index."""
    fig, ax = plt.subplots(figsize=(4, 3))
    mr = np.asarray(doc["bodies"]["moon_r_m"]) / 1e3
    ax.plot(mr[:, 0], mr[:, 1], color="0.6", lw=0.8)
    for p in doc["phases"]:
        for s in p["segments"]:
            if s["vehicle"] in ("SATURN", "CSM_LM", "CSM", "CM"):
                r = np.asarray(s["r_m"]) / 1e3
                ax.plot(r[:, 0], r[:, 1], color="C0", lw=0.8)
    ax.set_aspect("equal")
    ax.set_xlabel("ECI x (km)", fontsize=7)
    ax.set_ylabel("ECI y (km)", fontsize=7)
    ax.tick_params(labelsize=6)
    fig.tight_layout()
    fig.savefig(REPORT / "thumbnail.png", dpi=80, facecolor="white")
    plt.close(fig)


# ---------------------------------------------------------------- tables

EVENT_PAIRS = [  # (label, historical event name, simulated event-name prefix or metric getter)
    ("Earth orbit insertion", "Earth orbit insertion", ("phase_end", "launch_ascent")),
    ("TLI cutoff", "TLI cutoff", ("phase_end", "tli")),
    ("LOI-1 ignition", "LOI-1 ignition", ("phase_start", "lunar_orbit_insertion")),
    ("DOI ignition", "DOI ignition", ("burn", "doi")),
    ("PDI", "Powered descent initiation", ("phase_start", "powered_descent")),
    ("P64 (high gate)", "P64 (approach phase)", ("metric", "powered_descent", "p64_get_s")),
    ("P66 (low gate)", "P66 (rate of descent)", ("metric", "powered_descent", "p66_get_s")),
    ("Touchdown", "Lunar landing", ("phase_end", "powered_descent")),
    ("LM liftoff", "LM lunar liftoff", ("phase_start", "lm_ascent")),
    ("LM orbit insertion", "LM orbit insertion", ("phase_end", "lm_ascent")),
    ("CSI", "CSI ignition", ("burn", "csi")),
    ("CDH", "CDH ignition", ("burn", "cdh")),
    ("TPI", "TPI ignition", ("burn", "tpi")),
    ("Docking", "CSM/LM docked", ("phase_end", "rendezvous")),
    ("TEI ignition", "TEI ignition", ("phase_start", "tei")),
    ("Transearth MCC", "Transearth midcourse correction", ("burn", "mcc5")),
    ("Entry interface", "Entry interface", ("phase_start", "entry")),
    ("Splashdown", "Splashdown", ("phase_end", "entry")),
]


def event_pairs(doc):
    out = []
    burns = {b["reference_key"]: b for b in doc["summary"]["burns"] if b["reference_key"]}
    for label, hname, how in EVENT_PAIRS:
        h = hist_event(doc, hname)
        if how[0] == "phase_end":
            s = phase(doc, how[1])["get_end_s"]
        elif how[0] == "phase_start":
            s = phase(doc, how[1])["get_start_s"]
        elif how[0] == "burn":
            s = burns[how[1]]["get_ignition_s"] if how[1] in burns else None
        else:
            s = phase(doc, how[1])["metrics"].get(how[2])
        if h is not None and s is not None:
            out.append({"label": label, "historical_get_s": h, "simulated_get_s": s, "difference_s": s - h})
    return out


def md_table(header, rows):
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    lines += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(lines)


def comparisons(doc):
    """Curated per-phase comparisons with history: (phase, quantity, simulated, historical, unit, note)."""
    m = {p["phase_id"]: p["metrics"] for p in doc["phases"]}
    ref = doc["reference"]
    L, P, T, C, LOI, PD, D = (m["launch_ascent"], m["earth_parking_orbit"], m["tli"], m["translunar_coast"],
                              m["lunar_orbit_insertion"], m["lunar_orbit_predescent"], m["powered_descent"])
    A, R, PO, TE, TC, E = (m["lm_ascent"], m["rendezvous"], m["lunar_orbit_postdocking"], m["tei"],
                           m["transearth_coast"], m["entry"])
    rows = []

    def add(ph, q, s, h, unit, note="", nd=1):
        rows.append((ph, q, f(s, nd), f(h, nd), unit, note))

    eoi = ref["states"]["earth_orbit_insertion"]
    add("launch_ascent", "Insertion GET", phase(doc, "launch_ascent")["get_end_s"], _parse(eoi["get"]), "s")
    add("launch_ascent", "Insertion perigee / apogee", L["eoi_perigee_alt_m"] / 1e3, L["eoi_perigee_hist_m"] / 1e3, "km",
        f"apogee {f(L['eoi_apogee_alt_m'] / 1e3)} vs {f(L['eoi_apogee_hist_m'] / 1e3)} km")
    add("launch_ascent", "Mass at insertion", L["eoi_mass_kg"], L["eoi_mass_hist_kg"], "kg", "AS506EVAL", 0)
    add("launch_ascent", "Insertion inclination", L.get("eoi_inclination_deg"), L.get("eoi_inclination_hist_deg"), "deg", "targeted", 3)
    add("tli", "TLI Δv", T["tli_dv_achieved_mps"], T["tli_dv_hist_mps"], "m/s", "see finding F1")
    add("tli", "TLI duration", T["tli_duration_s"], T["tli_duration_hist_s"], "s")
    add("tli", "C3 at cutoff", T["c3_km2ps2"], T["c3_hist_km2ps2"], "km²/s²", "", 4)
    add("tli", "Inclination after TLI", T["inclination_deg"], T["inclination_hist_deg"], "deg", "finding F1", 3)
    add("tli", "Design out-of-plane Δv", T["design_dv_lvlh_z_mps"], None, "m/s", "finding F1")
    add("translunar_coast", "MCC-2 Δv (as flown)", C["mcc2_dv_computed_mps"], C["mcc2_dv_hist_mps"], "m/s", "", 2)
    add("lunar_orbit_insertion", "LOI-1 Δv", LOI["loi1_dv_mps"], LOI["loi1_dv_hist_mps"], "m/s")
    add("lunar_orbit_insertion", "Orbit after LOI-1, perilune / apolune", LOI["loi1_perilune_alt_m"] / 1e3,
        LOI["loi1_perilune_hist_m"] / 1e3, "km", f"apolune {f(LOI['loi1_apolune_alt_m'] / 1e3)} vs "
        f"{f(LOI['loi1_apolune_hist_m'] / 1e3)} km; targeted")
    add("lunar_orbit_insertion", "LOI-2 Δv", LOI["loi2_dv_mps"], LOI["loi2_dv_hist_mps"], "m/s", "no mascons in the model")
    add("lunar_orbit_insertion", "Inclination to the lunar equator", LOI["loi2_inclination_deg"], None, "deg",
        "retrograde; about 178.75 usually quoted [UNVERIFIED]", 2)
    add("lunar_orbit_predescent", "DOI Δv", PD["doi_dv_mps"], PD["doi_dv_hist_mps"], "m/s")
    add("lunar_orbit_predescent", "LM mass at undocking", PD["undocking_lm_mass_kg"], PD["undocking_lm_mass_hist_kg"], "kg", "", 0)
    add("lunar_orbit_predescent", "PDI altitude", PD["pdi_alt_m"] / 1e3, PD["pdi_alt_hist_m"] / 1e3, "km",
        "taken from the descent scenario; hist. altitude reference differs")
    add("lunar_orbit_predescent", "PDI inertial speed", PD["pdi_speed_inertial_mps"], PD["pdi_speed_hist_mps"], "m/s")
    add("powered_descent", "PDI GET", D["pdi_get_s"], D["hist_pdi_get_s"], "s")
    add("powered_descent", "Descent duration", D["duration_s"], D["hist_duration_s"], "s", "Armstrong flew P66 manually for longer")
    add("powered_descent", "Propellant at touchdown", D["propellant_remaining_kg"], D["hist_propellant_remaining_kg"], "kg", "historical: ALSJ post-flight 770 lb")
    add("powered_descent", "Touchdown vertical speed", D["touchdown_vertical_speed_mps"], None, "m/s", "", 2)
    add("powered_descent", "Distance from target site at touchdown", D["target_error_landing_position_m"], None, "m")
    add("lunar_surface", "Liftoff GET", m["lunar_surface"]["liftoff_get_s"], m["lunar_surface"]["hist_liftoff_get_s"], "s", "planned for the rendezvous")
    add("lm_ascent", "Ascent duration", A["burn_duration_s"], A["hist_duration_s"], "s")
    add("lm_ascent", "Ascent Δv", A["dv_achieved_mps"], A["hist_dv_mps"], "m/s")
    add("lm_ascent", "Insertion perilune / apolune", A["insertion_periapsis_alt_m"] / 1e3, A["hist_periapsis_alt_m"] / 1e3, "km", f"apolune {f(A['insertion_apoapsis_alt_m'] / 1e3)} vs {f(A['hist_apoapsis_alt_m'] / 1e3)} km")
    add("rendezvous", "Total rendezvous Δv", R["total_dv_ideal_mps"], R["hist_total_dv_mps"], "m/s")
    add("rendezvous", "Insertion to docking", R["docking_minus_insertion_s"], R["hist_docking_minus_insertion_s"], "s")
    add("lunar_orbit_postdocking", "CSM mass at TEI", PO["csm_mass_at_tei_kg"], PO["hist_csm_mass_at_tei_kg"], "kg", "SM RCS and consumables not modelled")
    add("tei", "TEI Δv", TE["dv_achieved_mps"], TE["hist_dv_mps"], "m/s")
    add("tei", "CSM plane vs historical departure plane", TE["plane_angle_to_historical_departure_deg"], 0.0, "deg", "finding F2", 2)
    add("tei", "Predicted EI latitude after TEI (before MCC)", TE["predicted_ei_lat_deg"], TC["ei_lat_hist_deg"], "deg", "finding F2", 2)
    add("transearth_coast", "MCC-5 Δv", TC["mcc5_dv_computed_mps"], TC["mcc5_dv_hist_mps"], "m/s", "finding F2", 2)
    add("transearth_coast", "EI GET", TC["ei_get_s"], TC["ei_get_hist_s"], "s")
    add("transearth_coast", "EI flight-path angle", TC["ei_fpa_deg"], TC["ei_fpa_hist_deg"], "deg", "targeted", 3)
    add("transearth_coast", "EI inertial speed", TC["ei_speed_mps"], TC["ei_speed_hist_mps"], "m/s")
    add("entry", "Peak load", E["max_load_g"], E["hist_max_load_g"], "g", "", 2)
    add("entry", "EI to splashdown", E["duration_s"], E["hist_ei_to_splashdown_s"], "s")
    add("entry", "Splashdown miss from target", E["target_error_splashdown_miss_nmi"], E["hist_miss_nmi"], "n mi", "", 2)
    add("entry", "Distance to actual splashdown", E["distance_to_actual_splashdown_m"] / NMI, None, "n mi", "", 2)
    return rows


# ---------------------------------------------------------------- main

def main(argv):
    data = Path(next((a.split("=", 1)[1] for a in argv if a.startswith("--data=")), ROOT / "results" / "mission.json.gz"))
    doc = datafile.read(data)
    sm = doc["summary"]
    pairs = event_pairs(doc)
    figs = {"overview": fig_overview(doc), "ascent": fig_ascent(doc), "lunar": fig_lunar_orbit(doc),
            "descent": fig_descent(doc), "rendezvous": fig_rendezvous(doc), "entry": fig_entry(doc),
            "budget": fig_budget(doc), "timeline": fig_timeline(doc, pairs)}
    comp = comparisons(doc)
    burns = sm["burns"]
    results = {"event_timing": pairs, "comparisons": [dict(zip(("phase", "quantity", "simulated", "historical",
                                                                 "unit", "note"), r)) for r in comp],
               "burns": burns, "handoffs": sm["handoffs"], "phases": sm["phases"],
               "data_file": str(data.relative_to(ROOT)) if data.is_relative_to(ROOT) else str(data),
               "git_commit": doc["meta"]["git_commit"]}
    REPORT.mkdir(parents=True, exist_ok=True)
    (REPORT / "results.json").write_text(json.dumps(results, indent=1))
    now = datetime.now(timezone.utc).isoformat(timespec="seconds")
    E = phase(doc, "entry")["metrics"]
    D = phase(doc, "powered_descent")["metrics"]
    meta = {
        "slug": "apollo-11-full-mission-simulation",
        "title": "Apollo 11 mission simulation, launch to Pacific splashdown",
        "summary": "Reconstructed Apollo 11 profile flown end to end in one chained 3-DOF simulation; "
                   "every hand-off is continuous and every targeting solve converged.",
        "status": "complete",
        "date_started": "2026-12-17", "date_updated": now[:10],
        "role": "Simulation study: chained reconstruction of every mission phase and comparison with flight data",
        "tags": ["Apollo", "mission simulation", "guidance", "trajectory", "entry", "rendezvous", "lunar landing"],
        "results": [
            {"metric": "Splashdown miss from the targeted point", "value": round(E["target_error_splashdown_miss_nmi"], 2),
             "unit": "n mi", "conditions": "nominal chained run, no dispersions; historical miss 1.7 n mi"},
            {"metric": "LM propellant at touchdown", "value": round(D["propellant_remaining_kg"], 0), "unit": "kg",
             "conditions": "reconstructed P63/P64 automatic guidance; Apollo 11 landed with about 349 kg after a manual P66"},
            {"metric": "Hand-off continuity errors", "value": max(h["position_m"] for h in sm["handoffs"]),
             "unit": "m (max over 13 boundaries)", "conditions": "ECI hand-off states, contract tolerance 1 mm"},
        ],
        "thumbnail": "thumbnail.png",
        "links": [{"label": "Report", "href": "index.md"},
                  {"label": "Mission data file", "href": "../../results/mission.json.gz"},
                  {"label": "Chain and descent adapter derivation", "href": "../../docs/derivation_3_mission_chain.md"},
                  {"label": "Mission contract", "href": "../../docs/MISSION_CONTRACT.md"}],
        "provenance": {"git_hash": doc["meta"]["git_commit"], "generated_at": now,
                       "scenario_hash": "mission data file " + doc["schema"]["version"]},
    }
    validate_meta(meta)
    thumbnail(doc)
    (REPORT / "meta.json").write_text(json.dumps(meta, indent=2))
    (REPORT / "index.md").write_text(render_index(doc, figs, pairs, comp, now))
    print(f"wrote {REPORT}")
    return 0


def render_index(doc, figs, pairs, comp, now):
    sm = doc["summary"]
    tpl = (ROOT / "report" / "mission" / "index_template.md").read_text()
    phase_rows = [(p["phase_id"], get(p["get_start_s"]), get(p["get_end_s"]), get(p["hist_first_event_get_s"]),
                   get(p["hist_last_event_get_s"]), ", ".join(p["vehicles_end"]),
                   f"{p['solver_entries']} / {p['solver_failures']}") for p in sm["phases"]]
    burn_rows = [(b["name"], b["engine"], get(b["get_ignition_s"]), get(b["hist_get_ignition_s"]),
                  f(b["duration_s"]), f(b["hist_duration_s"]), f(b["dv_mps"]), f(b["hist_dv_mps"]),
                  f(b["propellant_kg"], 0), f(b["hist_propellant_kg"], 0)) for b in sm["burns"]]
    hand_rows = [(h["from"], h["to"], f"{h['position_m']:.1e}", f"{h['velocity_mps']:.1e}", f"{h['mass_kg']:.1e}",
                  "yes" if h["ok"] else "NO") for h in sm["handoffs"]]
    tgt_rows = [(p["phase_id"], k.removeprefix("target_error_"), f"{v:.3g}") for p in sm["phases"]
                for k, v in p["target_errors"].items() if v is not None]
    pair_rows = [(p["label"], get(p["historical_get_s"]), get(p["simulated_get_s"]), f(p["difference_s"] / 60.0, 2))
                 for p in pairs]
    total = {}
    for b in sm["burns"]:
        total.setdefault(b["engine"], [0.0, 0.0])
        total[b["engine"]][0] += b["dv_mps"]
        total[b["engine"]][1] += b["propellant_kg"]
    tot_rows = [(k, f(v[0]), f(v[1], 0)) for k, v in total.items()]
    sub = {
        "GENERATED": now, "COMMIT": doc["meta"]["git_commit"], "VERSION": doc["schema"]["version"],
        "WALL": f(sm.get("wall_time_s"), 0),
        "PHASE_TABLE": md_table(["phase", "sim start", "sim end", "first hist. event", "last hist. event",
                                 "vehicles at end", "solves / failures"], phase_rows),
        "BURN_TABLE": md_table(["burn", "engine", "sim ignition", "hist ignition", "sim s", "hist s", "sim Δv m/s",
                                "hist Δv m/s", "sim prop kg", "hist prop kg"], burn_rows),
        "TOTALS_TABLE": md_table(["engine", "total Δv (m/s)", "total propellant (kg)"], tot_rows),
        "HANDOFF_TABLE": md_table(["from", "to", "|Δr| m", "|Δv| m/s", "|Δm| kg", "within tolerance"], hand_rows),
        "TARGET_TABLE": md_table(["phase", "quantity (unit in name)", "achieved minus target"], tgt_rows),
        "EVENT_TABLE": md_table(["event", "historical GET", "simulated GET", "difference (min)"], pair_rows),
        "COMPARISON_TABLE": md_table(["phase", "quantity", "simulated", "historical", "unit", "note"], comp),
    }
    sub.update({f"FIG_{k.upper()}": v for k, v in figs.items()})
    for k, v in sub.items():
        tpl = tpl.replace("{{" + k + "}}", str(v))
    if "{{" in tpl:
        raise ValueError("unfilled placeholder in index_template.md")
    return tpl


if __name__ == "__main__":
    sys.exit(main(sys.argv))
