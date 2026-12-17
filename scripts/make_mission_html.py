"""Build interactive/mission.html, the self-contained mission walkthrough.

Reads the mission data file (results/mission.json.gz, schema
apollo-mission-data 1.x, docs/MISSION_DATA_FORMAT.md), reduces it to the
quantities the page draws (display units: km, km/s, kPa, deg, GET s), and
inlines it together with:

- interactive/src/mission_template.html  page layout, CSS and JavaScript
- interactive/src/mission_panels.html    historical and GNC panel text per phase
- interactive/vendor/three-r147.min.js   three.js r147 (MIT) for the 3D view
- interactive/vendor/ne_110m_land.json   Natural Earth 1:110m land outlines

The page runs no simulation. Positions are taken from the data file; the
only computations here are frame changes for display (ECI -> MCI with the
same analytic Moon ephemeris the simulation used, ECI -> ECEF -> geodetic
for ground tracks) and Hermite densification of sparse coast samples so the
drawn curves are smooth.

Usage:
    python3 scripts/make_mission_html.py [--data results/mission.json.gz] [--out interactive/mission.html]
"""

import argparse
import gzip
import json
import math
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from mission import datafile  # noqa: E402
from mission.constants import R_MOON  # noqa: E402
from mission.ephemeris import moon_state, sun_state  # noqa: E402
from mission.frames import eci_to_ecef_matrix, ecef_to_geodetic  # noqa: E402

KM = 1e-3
G0 = 9.80665
NEAR_MOON_M = 70.0e6       # tracks entirely within this distance of the Moon are stored Moon-centred
BODY_STEP_S = 1200.0       # spacing of the Moon/Sun/orientation table in the page
MAX_SWEEP_RAD = math.radians(3.0)  # densify until each drawn chord sweeps at most this angle about Earth or Moon

PHASE_VIEW = {             # which 2D close-up each phase shows
    "launch_ascent": "launch",
    "earth_parking_orbit": "groundtrack",
    "tli": "groundtrack",
    "translunar_coast": "coast",
    "lunar_orbit_insertion": "lunar",
    "lunar_orbit_predescent": "lunar",
    "powered_descent": "descent",
    "lunar_surface": "lunar",
    "lm_ascent": "ascent",
    "rendezvous": "rendezvous",
    "lunar_orbit_postdocking": "lunar",
    "tei": "lunar",
    "transearth_coast": "coast",
    "entry": "entry",
}


# ------------------------------------------------------------------ helpers

def rnd(a, nd):
    """Round an array-like to nd decimals and return a flat Python list (None for NaN)."""
    arr = np.asarray(a, dtype=float).ravel()
    out = np.round(arr, nd).tolist()
    return [None if (v is None or not math.isfinite(v)) else (int(v) if nd == 0 else v) for v in out]


def decimate(n, max_points):
    """Indices 0..n-1 thinned to at most max_points, always keeping the last index."""
    if n <= max_points:
        return np.arange(n)
    idx = np.unique(np.linspace(0, n - 1, max_points).round().astype(int))
    return idx


def hermite(t0, t1, r0, r1, v0, v1, s):
    """Cubic Hermite position at fraction s in [0, 1] of [t0, t1] (r m, v m/s)."""
    h = t1 - t0
    h00 = 2 * s**3 - 3 * s**2 + 1
    h10 = s**3 - 2 * s**2 + s
    h01 = -2 * s**3 + 3 * s**2
    h11 = s**3 - s**2
    return h00 * r0 + h10 * h * v0 + h01 * r1 + h11 * h * v1


def moon_r(t):
    return moon_state(float(t))[0]


def densify(t, r, v):
    """Insert Hermite points so each chord sweeps <= MAX_SWEEP_RAD about the Earth and the Moon.

    t (N,) s, r (N,3) m ECI, v (N,3) m/s ECI. Returns (t, r) arrays. Only for
    drawing: the inserted points are interpolations, not simulation output.
    """
    ts, rs = [t[0]], [r[0]]
    for i in range(len(t) - 1):
        m0, m1 = moon_r(t[i]), moon_r(t[i + 1])
        ang_e = _angle(r[i], r[i + 1])
        ang_m = _angle(r[i] - m0, r[i + 1] - m1)
        n = int(min(60, math.ceil(max(ang_e, ang_m) / MAX_SWEEP_RAD)))
        for k in range(1, n):
            s = k / n
            ts.append(t[i] + s * (t[i + 1] - t[i]))
            rs.append(hermite(t[i], t[i + 1], r[i], r[i + 1], v[i], v[i + 1], s))
        ts.append(t[i + 1])
        rs.append(r[i + 1])
    return np.array(ts), np.array(rs)


def _angle(a, b):
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    if na == 0 or nb == 0:
        return 0.0
    return math.acos(max(-1.0, min(1.0, float(a @ b) / (na * nb))))


def geodetic_track(t, r_eci):
    """(lat deg, lon deg, height km) WGS-84 for ECI positions (m) at GET t (s)."""
    out = []
    for ti, ri in zip(t, r_eci):
        lat, lon, h = ecef_to_geodetic(eci_to_ecef_matrix(float(ti)) @ ri)
        out.append((math.degrees(lat), math.degrees(lon), h * KM))
    return np.array(out)


def channel(seg, name):
    g = seg.get("guidance", {}).get(name)
    return None if g is None else np.array([np.nan if x is None else x for x in g["values"]], dtype=float)


def great_circle_km(lat0, lon0, lat, lon, radius_km):
    """Arc length (km) on a sphere from (lat0, lon0) to (lat, lon), degrees."""
    p0, l0, p, l = map(np.radians, (lat0, lon0, lat, lon))
    c = np.sin(p0) * np.sin(p) + np.cos(p0) * np.cos(p) * np.cos(l - l0)
    return radius_km * np.arccos(np.clip(c, -1, 1))


# ------------------------------------------------------------------ 3D tracks

def build_tracks(doc):
    """Per-segment drawable tracks. Each: vehicle, phase, primary 'E' (ECI km) or 'M' (MCI km), t, xyz flat."""
    tracks = []
    for ph in doc["phases"]:
        for seg in ph["segments"]:
            t = np.array(seg["t_s"], dtype=float)
            if len(t) < 2:
                continue
            r = np.array(seg["r_m"], dtype=float)
            v = np.array(seg["v_mps"], dtype=float)
            td, rd = densify(t, r, v)
            moon = np.array([moon_r(x) for x in td])
            rel = rd - moon
            near_moon = bool(np.all(np.linalg.norm(rel, axis=1) < NEAR_MOON_M))
            xyz = rel if near_moon else rd
            nd = 1
            tracks.append({
                "v": seg["vehicle"], "ph": ph["phase_id"], "p": "M" if near_moon else "E",
                "t": rnd(td, 1), "x": rnd(xyz * KM, nd),
            })
    return tracks


def build_bodies(t_end):
    """Moon (ECI km), Sun unit vector (ECI), Earth rotation angle (rad, unwrapped), Moon MCI->MCMF matrix."""
    from mission.frames import mci_to_mcmf_matrix
    ts = np.arange(-1800.0, t_end + 2 * BODY_STEP_S, BODY_STEP_S)
    moon, sun, era, mm = [], [], [], []
    for t in ts:
        moon.append(moon_r(t) * KM)
        s = sun_state(float(t))[0]
        sun.append(s / np.linalg.norm(s))
        M = eci_to_ecef_matrix(float(t))
        era.append(math.atan2(M[0, 1], M[0, 0]))  # angle of ECEF x from ECI x about the pole
        mm.append(mci_to_mcmf_matrix(float(t)).ravel())
    era = np.unwrap(np.array(era))
    return {"t0": float(ts[0]), "dt": BODY_STEP_S, "n": len(ts),
            "moon": rnd(np.array(moon), 2), "sun": rnd(np.array(sun), 6),
            "era": rnd(era, 6), "mm": rnd(np.array(mm), 6)}


# ------------------------------------------------------------------ close-up datasets

def seg_of(phase, vehicle, need=None):
    """The longest segment of `vehicle` in `phase` (optionally with guidance channel `need`)."""
    segs = [s for s in phase["segments"] if s["vehicle"] == vehicle and (need is None or need in s.get("guidance", {}))]
    return max(segs, key=lambda s: len(s["t_s"])) if segs else None


def closeup_launch(ph, ref):
    seg = seg_of(ph, "SATURN", "altitude_m")
    t = np.array(seg["t_s"])
    r = np.array(seg["r_m"])
    geo = geodetic_track(t, r)
    pad = ref["sites"]["launch_pad"]
    down = great_circle_km(geo[0, 0], geo[0, 1], geo[:, 0], geo[:, 1], 6371.0)
    mass = np.array(seg["mass_kg"])
    acc = channel(seg, "thrust_N") / mass / G0
    idx = decimate(len(t), 700)
    return {"t": rnd(t[idx], 1), "down": rnd(down[idx], 2), "alt": rnd(channel(seg, "altitude_m")[idx] * KM, 3),
            "q": rnd(channel(seg, "dynamic_pressure_Pa")[idx] * KM, 2), "mach": rnd(channel(seg, "mach")[idx], 2),
            "elev": rnd(channel(seg, "thrust_elevation_deg")[idx], 2), "acc": rnd(acc[idx], 3),
            "mass": rnd(mass[idx] * 1e-3, 1), "speed": rnd(np.linalg.norm(np.array(seg["v_mps"]), axis=1)[idx] * KM, 3),
            "pad": {"lat": pad["lat_geocentric_deg"], "lon": pad["lon_deg"]}}


def closeup_groundtrack(doc, ref):
    """SATURN ground track from liftoff to 1 h after TLI cutoff, plus TLI altitude/speed."""
    t_all, r_all = [], []
    for ph in doc["phases"]:
        if ph["phase_id"] not in ("launch_ascent", "earth_parking_orbit", "tli", "translunar_coast"):
            continue
        for seg in ph["segments"]:
            if seg["vehicle"] != "SATURN":
                continue
            t = np.array(seg["t_s"])
            r = np.array(seg["r_m"])
            v = np.array(seg["v_mps"])
            td, rd = densify(t, r, v) if ph["phase_id"] != "launch_ascent" else (t, r)
            t_all.append(td)
            r_all.append(rd)
    t = np.concatenate(t_all)
    r = np.concatenate(r_all)
    order = np.argsort(t, kind="stable")
    t, r = t[order], r[order]
    tli = next(p for p in doc["phases"] if p["phase_id"] == "tli")
    keep = t <= tli["get_end_s"] + 3600.0
    t, r = t[keep], r[keep]
    idx = decimate(len(t), 1500)
    geo = geodetic_track(t[idx], r[idx])
    seg = seg_of(tli, "SATURN", "altitude_m")
    ti = np.array(seg["t_s"])
    j = decimate(len(ti), 300)
    return {"t": rnd(t[idx], 1), "lat": rnd(geo[:, 0], 2), "lon": rnd(geo[:, 1], 2), "h": rnd(geo[:, 2], 1),
            "tli": {"t": rnd(ti[j], 1), "alt": rnd(channel(seg, "altitude_m")[j] * KM, 2),
                    "speed": rnd(np.linalg.norm(np.array(seg["v_mps"]), axis=1)[j] * KM, 4),
                    "mass": rnd(np.array(seg["mass_kg"])[j] * 1e-3, 2)},
            "pad": {"lat": ref["sites"]["launch_pad"]["lat_geocentric_deg"], "lon": ref["sites"]["launch_pad"]["lon_deg"]}}


def closeup_coast(doc, phase_id):
    """Distance from Earth and Moon (km) and Earth-relative inertial speed (km/s) through a coast phase."""
    ph = next(p for p in doc["phases"] if p["phase_id"] == phase_id)
    main = {"translunar_coast": ("CSM_LM", "SATURN"), "transearth_coast": ("CSM", "CM")}[phase_id]
    rows = []
    for seg in ph["segments"]:
        if seg["vehicle"] not in main:
            continue
        for ti, ri, vi in zip(seg["t_s"], seg["r_m"], seg["v_mps"]):
            rows.append((ti, ri, vi))
    rows.sort(key=lambda x: x[0])
    t = np.array([x[0] for x in rows])
    r = np.array([x[1] for x in rows])
    v = np.array([x[2] for x in rows])
    td, rd = densify(t, r, v)
    # Earth-relative speed at the densified points from the Hermite derivative is not needed for a chart;
    # use the sample speeds and interpolate linearly in time.
    sp = np.interp(td, t, np.linalg.norm(v, axis=1))
    moon = np.array([moon_r(x) for x in td])
    idx = decimate(len(td), 900)
    return {"t": rnd(td[idx], 0), "rE": rnd(np.linalg.norm(rd[idx], axis=1) * KM, 0),
            "rM": rnd(np.linalg.norm(rd[idx] - moon[idx], axis=1) * KM, 0), "vE": rnd(sp[idx] * KM, 4)}


def closeup_lunar(doc, phase_id):
    """Basis of the phase's reference plane for the Moon-centred 2D view (unit vectors, MCI).

    e1 = radial direction of the first segment's vehicle at the phase start,
    e3 = its orbit normal, e2 = e3 x e1. The page projects the Moon-centred
    tracks of the phase onto (e1, e2)."""
    ph = next(p for p in doc["phases"] if p["phase_id"] == phase_id)
    s0 = ph["segments"][0]
    m0, mv0 = moon_state(s0["t_s"][0])
    r0 = np.array(s0["r_m"][0]) - m0
    v0 = np.array(s0["v_mps"][0]) - mv0
    e3 = np.cross(r0, v0)
    e3 /= np.linalg.norm(e3)
    e1 = r0 / np.linalg.norm(r0)
    e2 = np.cross(e3, e1)
    return {"e1": rnd(e1, 6), "e2": rnd(e2, 6), "e3": rnd(e3, 6)}


def closeup_descent(ph):
    seg = seg_of(ph, "LM", "throttle")
    t = np.array(seg["t_s"])
    L = np.array(seg["local"]["L"]["r_m"])
    idx = decimate(len(t), 700)
    names = ["throttle", "throttle_demand", "thrust_pitch_from_vertical_deg", "program_code", "time_to_go_s",
             "altitude_m", "range_to_site_m", "vertical_speed_mps", "horizontal_speed_mps"]
    ch = {n: channel(seg, n) for n in names}
    return {"t": rnd(t[idx], 2), "x": rnd(L[idx, 0], 1), "z": rnd(L[idx, 2], 1),
            "alt": rnd(ch["altitude_m"][idx], 1), "range": rnd(ch["range_to_site_m"][idx], 1),
            "thr": rnd(ch["throttle"][idx], 4), "thrd": rnd(ch["throttle_demand"][idx], 4),
            "pitch": rnd(ch["thrust_pitch_from_vertical_deg"][idx], 2), "prog": rnd(ch["program_code"][idx], 0),
            "tgo": rnd(ch["time_to_go_s"][idx], 1), "vz": rnd(ch["vertical_speed_mps"][idx], 2),
            "vh": rnd(ch["horizontal_speed_mps"][idx], 2), "mass": rnd(np.array(seg["mass_kg"])[idx], 1)}


def closeup_ascent(ph):
    seg = seg_of(ph, "LM_AS", "altitude_m")
    t = np.array(seg["t_s"])
    r = np.array(seg["r_m"])
    rel = r - np.array([moon_r(x) for x in t])
    u = rel / np.linalg.norm(rel, axis=1)[:, None]
    down = R_MOON * KM * np.arccos(np.clip(u @ u[0], -1, 1))
    idx = decimate(len(t), 500)
    return {"t": rnd(t[idx], 1), "down": rnd(down[idx], 2), "alt": rnd(channel(seg, "altitude_m")[idx] * KM, 3),
            "vr": rnd(channel(seg, "radial_velocity_mps")[idx], 2), "vh": rnd(channel(seg, "horizontal_velocity_mps")[idx], 2),
            "pitch": rnd(channel(seg, "thrust_pitch_above_horizontal_deg")[idx], 2),
            "mass": rnd(np.array(seg["mass_kg"])[idx], 1)}


def closeup_rendezvous(ph):
    seg = seg_of(ph, "LM_AS", "range_m")
    t = np.array(seg["t_s"])
    lv = np.array(seg["local"]["LVLH"]["r_m"])
    idx = decimate(len(t), 1200)
    return {"t": rnd(t[idx], 1), "rad": rnd(lv[idx, 0] * KM, 3), "along": rnd(lv[idx, 1] * KM, 3),
            "range": rnd(channel(seg, "range_m")[idx] * KM, 3), "rdot": rnd(channel(seg, "range_rate_mps")[idx], 3),
            "elev": rnd(channel(seg, "elevation_angle_deg")[idx], 2), "thrust": rnd(channel(seg, "thrust_N")[idx], 0)}


def closeup_entry(ph, ref):
    seg = seg_of(ph, "CM", "bank_deg")
    t = np.array(seg["t_s"])
    ecef = np.array(seg["local"]["ECEF"]["r_m"])
    geo = np.array([ecef_to_geodetic(x) for x in ecef])
    idx = decimate(len(t), 900)
    tgt = ref["sites"]["splashdown_target"]
    act = ref["sites"]["splashdown_actual"]
    return {"t": rnd(t[idx], 1), "alt": rnd(channel(seg, "altitude_m")[idx] * KM, 3),
            "rtg": rnd(channel(seg, "range_to_target_m")[idx] * KM, 2), "xr": rnd(channel(seg, "crossrange_m")[idx] * KM, 3),
            "g": rnd(channel(seg, "load_g")[idx], 3), "bank": rnd(channel(seg, "bank_deg")[idx], 1),
            "bankc": rnd(channel(seg, "bank_cmd_deg")[idx], 1), "ld": rnd(channel(seg, "ld_cmd")[idx], 3),
            "prog": rnd(channel(seg, "program")[idx], 0), "v": rnd(channel(seg, "speed_rel_mps")[idx] * KM, 4),
            "lat": rnd(np.degrees(geo[idx, 0]), 3), "lon": rnd(np.degrees(geo[idx, 1]), 3),
            "target": {"lat": tgt["lat_deg"], "lon": tgt["lon_deg"]}, "actual": {"lat": act["lat_deg"], "lon": act["lon_deg"]}}


# ------------------------------------------------------------------ assemble

def burn_attitude_sign(ph, b):
    """+1 if the burn's velocity change is along the vehicle's velocity (prograde), -1 if against.

    Used only to point the drawn vehicle and plume (the data file holds no attitude)."""
    for seg in ph["segments"]:
        if seg["vehicle"] != b["vehicle"]:
            continue
        t = np.array(seg["t_s"])
        if t[0] <= b["get_ignition_s"] + 1e-6 and t[-1] >= b["get_cutoff_s"] - 1e-6:
            v = np.array(seg["v_mps"])
            i0 = int(np.searchsorted(t, b["get_ignition_s"]))
            i1 = max(i0, int(np.searchsorted(t, b["get_cutoff_s"])) - 1)
            dv = v[min(i1, len(v) - 1)] - v[min(i0, len(v) - 1)]
            return 1 if dv @ v[min(i0, len(v) - 1)] >= 0 else -1
    return 1


def build_page_data(doc):
    ref = doc["reference"]
    phases = {p["phase_id"]: p for p in doc["phases"]}
    summ = {p["phase_id"]: p for p in doc.get("summary", {}).get("phases", [])}
    ph_list = []
    for p in doc["phases"]:
        s = summ.get(p["phase_id"], {})
        ph_list.append({"id": p["phase_id"], "title": p["title"], "t0": p["get_start_s"], "t1": p["get_end_s"],
                        "h0": s.get("hist_first_event_get_s"), "h1": s.get("hist_last_event_get_s"),
                        "view": PHASE_VIEW.get(p["phase_id"], "coast"), "notes": p.get("notes") or "",
                        "metrics": {k: v for k, v in (p.get("metrics") or {}).items() if isinstance(v, (int, float))},
                        "target_errors": s.get("target_errors", {}), "mass_end_kg": s.get("mass_end_kg", {}),
                        "solver": [s.get("solver_entries"), s.get("solver_failures")]})
    burns = []
    for p in doc["phases"]:
        for b in p["burns"]:
            burns.append({"ph": p["phase_id"], "name": b["name"], "veh": b["vehicle"], "eng": b["engine"],
                          "t0": b["get_ignition_s"], "t1": b["get_cutoff_s"], "dv": b["dv_achieved_mps"],
                          "prop": b["propellant_kg"], "guid": b.get("guidance") or "", "dir": burn_attitude_sign(p, b)})
    ev = doc["events"]
    events = {k: [{"t": e["get_s"], "n": e["name"], "ph": e["phase"], "src": e.get("source") or "",
                   "veh": e.get("vehicle") or "", "d": e.get("description") or ""} for e in ev[k]]
              for k in ("historical", "simulated")}
    t_end = max(p["get_end_s"] for p in doc["phases"])
    data = {
        "meta": {**doc["meta"], "schema": doc["schema"]},
        "phases": ph_list,
        "tracks": build_tracks(doc),
        "bodies": build_bodies(t_end),
        "events": events,
        "burns": burns,
        "summary": {"burns": doc.get("summary", {}).get("burns", []), "handoffs": doc.get("summary", {}).get("handoffs", []),
                    "ok": doc.get("summary", {}).get("ok"), "solver_failures": doc.get("summary", {}).get("solver_failures")},
        "sources": ref.get("sources", {}),
        "sites": ref.get("sites", {}),
        "R": {"earth": 6378.137, "moon": R_MOON * KM},
        "close": {
            "launch_ascent": closeup_launch(phases["launch_ascent"], ref),
            "groundtrack": closeup_groundtrack(doc, ref),
            "translunar_coast": closeup_coast(doc, "translunar_coast"),
            "transearth_coast": closeup_coast(doc, "transearth_coast"),
            "powered_descent": closeup_descent(phases["powered_descent"]),
            "lm_ascent": closeup_ascent(phases["lm_ascent"]),
            "rendezvous": closeup_rendezvous(phases["rendezvous"]),
            "entry": closeup_entry(phases["entry"], ref),
        },
    }
    for pid, view in PHASE_VIEW.items():
        if view == "lunar":
            data["close"][pid] = closeup_lunar(doc, pid)
    return data


def _script_safe(text):
    """Make text safe to place inside a <script> element."""
    return text.replace("</", "<\\/")


def render(data, template, panels, three_js, land):
    """Fill the template's placeholders. Returns the HTML string."""
    payload = json.dumps(data, separators=(",", ":"), allow_nan=False)
    html = template
    html = html.replace("/*@@THREE_JS@@*/", _script_safe(three_js))
    html = html.replace("/*@@MISSION_DATA@@*/", "const MD = " + _script_safe(payload) + ";")
    html = html.replace("/*@@LAND@@*/", "const LAND = " + _script_safe(json.dumps(land, separators=(",", ":"))) + ";")
    html = html.replace("<!--@@PANELS@@-->", panels)
    html = html.replace("@@DATA_COMMIT@@", str(data["meta"].get("git_commit", ""))[:10])
    html = html.replace("@@DATA_CREATED@@", str(data["meta"].get("created_utc", "")))
    return html


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--data", default=os.path.join(ROOT, "results", "mission.json.gz"))
    ap.add_argument("--out", default=os.path.join(ROOT, "interactive", "mission.html"))
    args = ap.parse_args(argv)
    doc = datafile.read(args.data)
    data = build_page_data(doc)
    src = os.path.join(ROOT, "interactive", "src")
    ven = os.path.join(ROOT, "interactive", "vendor")
    with open(os.path.join(src, "mission_template.html"), encoding="utf-8") as f:
        template = f.read()
    with open(os.path.join(src, "mission_panels.html"), encoding="utf-8") as f:
        panels = f.read()
    with open(os.path.join(ven, "three-r147.min.js"), encoding="utf-8") as f:
        three_js = f.read()
    with open(os.path.join(ven, "ne_110m_land.json"), encoding="utf-8") as f:
        land = json.load(f)["polygons"]
    html = render(data, template, panels, three_js, land)
    with open(args.out, "w", encoding="utf-8") as f:
        f.write(html)
    print(f"wrote {args.out} ({len(html) / 1024:.0f} KiB; data {len(json.dumps(data, separators=(',', ':'))) / 1024:.0f} KiB)")


if __name__ == "__main__":
    main()
