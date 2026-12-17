"""Phases translunar_coast and transearth_coast: n-body coasts with midcourse corrections.

Derivation: docs/derivation_2A_translunar.md. Summary:
- Coasts: mission.phases.cislunar.coast (Earth J2 + Moon + Sun, region-dependent origin and step).
- Midcourse corrections (MCCs) at the flight-plan slots. At every slot the
  correction is computed by Newton shooting (mission.targeting.shoot) on
  the LVLH Δv of a finite burn followed by the n-body coast:
    translunar: perilune altitude, perilune GET and landing-site crossrange
      (spacecraft.lunar_arrival_targets);
    transearth: flight-path angle, geodetic latitude and longitude at entry
      interface (70-FM-30 best-estimate trajectory values).
  Whether a computed correction is executed follows the Apollo 11 flight
  as flown by default (translunar: only MCC-2; transearth: only MCC-5);
  option mode="threshold" executes any correction above threshold_mps
  instead. Cancelled corrections are still computed and reported.
- Translunar events: SLA panel jettison and CSM separation (transposition),
  docking, LM extraction (vehicle split into CSM_LM and S-IVB), evasive
  maneuver (SPS), and the end of S-IVB tracking at the start of its
  slingshot burn (not modelled).
- Transearth events: CM/SM separation (SM dropped from tracking).
"""

import numpy as np

from mission.constants import FT
from mission.contract import Event, HandoffState, PhaseResult, VehicleState
from mission.forces import earth_centred_nbody, moon_centred_nbody
from mission.frames import ecef_to_geodetic, eci_to_ecef, earth_pole_eci, flight_angles
from mission.phasekit import propagation_to_segment
from mission.phases import cislunar
from mission.phases.maneuver import burn_vehicle
from mission.phases.spacecraft import lunar_arrival_targets, rcs_engine, site_crossrange_m, sps_engine
from mission.reference import get_of, maneuver, parse_get, raw
from mission.targeting import shoot

# Flight-plan times (GET s). Sources: SP-4029 timeline unless marked.
SLA_JETTISON_GET = parse_get("003:15:23.0")      # CSM separated from S-IVB (SP-4029 timeline)
DOCKING_GET = parse_get("003:24:03.7")           # CSM docked with LM/S-IVB (SP-4029 timeline)
LM_EXTRACTION_GET = parse_get("004:17:03.0")     # [UNVERIFIED: from model knowledge]
EVASIVE_GET = parse_get("004:40:01.72")          # SP-4029 translunar phase
SIVB_TRACKING_END_GET = parse_get("005:37:47.6")  # S-IVB APS slingshot ignition (SP-4029), not modelled
# Evasive maneuver: SP-4029 gives Δv 19.7 ft/s; the direction (radially outward in Earth
# LVLH) is a modelling choice [UNVERIFIED: direction not found in the sources read].
EVASIVE_DV_LVLH = np.array([19.7 * FT, 0.0, 0.0])
CM_SM_SEPARATION_GET = parse_get("194:49:12.7")  # SP-4029 transearth phase

STEP_BURN_S = 0.2     # RK4 step during spacecraft burns
GUIDANCE_BURN_S = 2.0  # attitude update period during burns (2 s servicer cycle [UNVERIFIED])
RCS_MAX_DV_MPS = 3.0   # corrections below this use the SM RCS instead of the SPS (modelling choice)


def tlc_slots():
    """Translunar MCC slots: name -> GET s. MCC-2 is the SP-4029 executed correction; the
    others follow the flight-plan rule of thumb TLI+9 h, LOI-22 h, LOI-5 h [UNVERIFIED]."""
    loi = get_of("loi1", "ignition")
    return {"MCC-1": get_of("tli", "cutoff") + 9 * 3600.0, "MCC-2": get_of("mcc1", "ignition"),
            "MCC-3": loi - 22 * 3600.0, "MCC-4": loi - 5 * 3600.0}


def tec_slots():
    """Transearth MCC slots: MCC-5 from SP-4029; MCC-6 = EI-15 h, MCC-7 = EI-3 h [UNVERIFIED]."""
    ei = parse_get(raw()["states"]["entry_interface"]["get"])
    return {"MCC-5": get_of("mcc5", "ignition"), "MCC-6": ei - 15 * 3600.0, "MCC-7": ei - 3 * 3600.0}


def entry_targets():
    """Entry-interface targets from 70-FM-30 (BET): flight-path angle, geodetic lat/lon (rad)."""
    e = raw()["states"]["entry_interface"]
    return {"fpa_rad": np.radians(e["fpa_inertial_deg"]), "lat_rad": np.radians(e["lat_deg"]),
            "lon_rad": np.radians(e["lon_deg"])}


# ---------------------------------------------------------------- helpers

def model_for(get_s, r_eci):
    """Burn model by region: Moon-centred near the Moon, else Earth-centred."""
    if cislunar._region(get_s, r_eci) == "near-M":
        return moon_centred_nbody()
    return earth_centred_nbody()


def coast_all(state, get_end, record_every_s=600.0):
    """Coast every vehicle of a HandoffState to get_end with cislunar.coast. Output: (HandoffState, segments)."""
    if get_end == state.get_s:
        return state, []
    vehicles, segs = {}, []
    for name, vs in state.vehicles.items():
        res = cislunar.coast(vs.get_s, vs.r_m, vs.v_mps, vs.mass_kg, get_end=get_end,
                             record_every_s=record_every_s)
        vehicles[name] = vs.with_motion(get_end, res.r_m, res.v_mps)
        segs += res.segments(name)
    return HandoffState(float(get_end), vehicles, state.primary), segs


def fly_burn_then_coast(vs, dv_lvlh, engine, **stop):
    """Finite burn at vs.get_s then coast to the stop. Output: (CoastResult, VehicleState at cutoff)."""
    model = model_for(vs.get_s, vs.r_m)
    after, _, _, _ = burn_vehicle(vs, model, dv_lvlh, engine, "trial", step_s=STEP_BURN_S,
                                  guidance_period_s=GUIDANCE_BURN_S)
    res = cislunar.coast(after.get_s, after.r_m, after.v_mps, after.mass_kg, record_every_s=1e9, **stop)
    return res, after


def arrival_residual(res, targets):
    """[perilune alt error m, perilune GET error s, site crossrange m] of a CoastResult."""
    from mission.constants import R_MOON
    if res.reason != "perilune":
        raise RuntimeError("trajectory did not reach a perilune")
    r, v = cislunar.perilune_state(res)
    return np.array([np.linalg.norm(r) - R_MOON - targets["perilune_alt_m"],
                     res.get_s - targets["perilune_get_s"],
                     site_crossrange_m(r, v) - targets["site_crossrange_m"]])


def entry_conditions(res):
    """(flight-path angle rad, geodetic lat rad, lon rad, speed m/s) at a CoastResult stopped at EI."""
    pole = earth_pole_eci(res.get_s)
    speed, fpa, heading = flight_angles(res.r_m, res.v_mps, pole)
    r_f, _ = eci_to_ecef(res.get_s, res.r_m, res.v_mps)
    lat, lon, h = ecef_to_geodetic(r_f)
    return fpa, lat, lon, speed, heading, h


def entry_residual(res, targets):
    if res.reason != "entry":
        raise RuntimeError("trajectory did not reach entry interface")
    fpa, lat, lon, *_ = entry_conditions(res)
    dlon = (lon - targets["lon_rad"] + np.pi) % (2 * np.pi) - np.pi
    return np.array([fpa - targets["fpa_rad"], lat - targets["lat_rad"], dlon])


def solve_mcc(vs, engine, residual_fn, stop, tol, guess=(0.0, 0.05, 0.0), name="MCC"):
    """Newton-shoot the LVLH Δv (m/s) of a finite burn at vs.get_s. Output: (ShootResult, log dict)."""
    def g(dv):
        if np.linalg.norm(dv) < 1e-6:
            dv = np.array([0.0, 1e-6, 0.0])
        return residual_fn(fly_burn_then_coast(vs, dv, engine, **stop)[0])
    sol = shoot(g, np.asarray(guess, float), [0.01, 0.01, 0.01], tol, max_iter=20)
    log = {"name": f"{name} targeting at GET {vs.get_s:.1f} s", "status": sol.status,
           "iterations": sol.iterations, "dv_lvlh_mps": sol.p.tolist(), "residual": sol.residual.tolist()}
    return sol, log


def _event(t, name, phase, vehicle, description="", **data):
    return Event(float(t), name, phase, "simulated", description, "this project's simulation", vehicle, data)


# ---------------------------------------------------------------- MCC sequence

def run_mcc_sequence(state, slots, executed, vehicle, residual_fn, stop, tol, phase_id, opts, ref_keys,
                     t_end_fn):
    """Coast through the MCC slots, computing each correction and executing those selected.

    executed: set of slot names flown (mode "as_flown") unless opts["mode"] == "threshold".
    t_end_fn(state) -> GET s at which the phase ends (called after the last slot).
    Output: (state at the end, segments, burns, events, solver_log, metrics).
    """
    engine = sps_engine()
    segs, burns, events, log, metrics = [], [], [], [], {}
    mode = opts.get("mode", "as_flown")
    threshold = float(opts.get("threshold_mps", 3.0 * FT))
    guess = np.array([0.0, 0.05, 0.0])
    if set(state.vehicles) != {vehicle}:
        raise ValueError("MCC sequence expects a single tracked vehicle")
    for name, t_slot in sorted(slots.items(), key=lambda kv: kv[1]):
        state, s = coast_all(state, t_slot)
        segs += s
        vs = state.vehicles[vehicle]
        sol, entry = solve_mcc(vs, engine, residual_fn, stop, tol, guess, name)
        log.append(entry)
        dv = float(np.linalg.norm(sol.p))
        do = (dv > threshold) if mode == "threshold" else (name in executed)
        key = name.lower().replace("-", "")
        metrics[f"{key}_get_s"] = t_slot
        metrics[f"{key}_dv_computed_mps"] = dv
        metrics[f"{key}_executed"] = bool(do)
        if do:
            ref_key = ref_keys.get(name)
            eng = engine if dv > RCS_MAX_DV_MPS else rcs_engine()
            if eng is not engine:
                sol, entry = solve_mcc(vs, eng, residual_fn, stop, tol, sol.p, name + " (RCS)")
                log.append(entry)
            after, prop, burn, reason = burn_vehicle(vs, model_for(vs.get_s, vs.r_m), sol.p, eng, name,
                                                     reference_key=ref_key, step_s=STEP_BURN_S,
                                                     guidance_period_s=GUIDANCE_BURN_S)
            burns.append(burn)
            segs.append(propagation_to_segment(prop, vehicle))
            state = HandoffState(after.get_s, {vehicle: after}, state.primary)
            events.append(_event(burn.get_ignition_s, f"{name} ignition ({eng.name})", phase_id, vehicle,
                                 f"Δv {dv:.2f} m/s computed by targeting", dv_mps=dv,
                                 dv_lvlh_mps=list(map(float, sol.p))))
            metrics[f"{key}_burn_s"] = burn.duration_s
            metrics[f"{key}_propellant_kg"] = burn.propellant_kg
            if ref_key:
                metrics[f"{key}_dv_hist_mps"] = maneuver(ref_key)["dv_mps"]
            guess = np.array([0.0, 0.05, 0.0])
        else:
            events.append(_event(t_slot, f"{name} cancelled", phase_id, vehicle,
                                 f"computed Δv {dv:.2f} m/s not executed ({mode})", dv_mps=dv))
            guess = sol.p if sol.converged else guess
    t_end = t_end_fn(state)
    state, s = coast_all(state, t_end)
    segs += s
    return state, segs, burns, events, log, metrics


# ---------------------------------------------------------------- translunar coast

class TranslunarCoast:
    """TLI cutoff to LOI-1 ignition (see module docstring). Options: mode, threshold_mps."""

    phase_id = "translunar_coast"

    def run(self, start, ctx):
        pid = self.phase_id
        opts = ctx.options(pid)
        segs, burns, events, log = [], [], [], []
        state = start
        # Transposition and docking: SLA panels jettisoned; the stack stays one vehicle.
        state, s = coast_all(state, SLA_JETTISON_GET)
        segs += s
        sat = state.vehicles["SATURN"]
        sat = VehicleState("SATURN", sat.get_s, sat.r_m, sat.v_mps, tuple(m for m in sat.modules if m.name != "SLA"))
        state = HandoffState(state.get_s, {"SATURN": sat}, "SATURN")
        events.append(_event(SLA_JETTISON_GET, "CSM separates from S-IVB; SLA panels jettisoned", pid, "SATURN",
                             "transposition begins (relative motion not modelled)"))
        state, s = coast_all(state, DOCKING_GET)
        segs += s
        events.append(_event(DOCKING_GET, "CSM docked with LM", pid, "SATURN"))
        # LM extraction: split into CSM_LM and S-IVB.
        state, s = coast_all(state, LM_EXTRACTION_GET)
        segs += s
        sat = state.vehicles["SATURN"]
        sc = tuple(sat.module(k) for k in ("CM", "SM", "LM_DS", "LM_AS"))
        lv = tuple(sat.module(k) for k in ("S-IVB", "IU"))
        state = HandoffState(state.get_s, {
            "CSM_LM": VehicleState("CSM_LM", state.get_s, sat.r_m, sat.v_mps, sc),
            "S-IVB": VehicleState("S-IVB", state.get_s, sat.r_m, sat.v_mps, lv)}, "CSM_LM")
        events.append(_event(LM_EXTRACTION_GET, "CSM/LM extracted from the S-IVB", pid, "CSM_LM",
                             "separation velocity not modelled"))
        # Evasive maneuver (SPS).
        state, s = coast_all(state, EVASIVE_GET)
        segs += s
        vs = state.vehicles["CSM_LM"]
        after, prop, burn, _ = burn_vehicle(vs, model_for(vs.get_s, vs.r_m), EVASIVE_DV_LVLH, sps_engine(),
                                            "Evasive maneuver", "fixed Δv (flight plan)", "evasive_maneuver",
                                            step_s=STEP_BURN_S, guidance_period_s=GUIDANCE_BURN_S)
        burns.append(burn)
        segs.append(propagation_to_segment(prop, "CSM_LM"))
        ivb, s = coast_all(HandoffState(vs.get_s, {"S-IVB": state.vehicles["S-IVB"]}, "S-IVB"), after.get_s)
        segs += s
        state = HandoffState(after.get_s, {"CSM_LM": after, "S-IVB": ivb.vehicles["S-IVB"]}, "CSM_LM")
        events.append(_event(burn.get_ignition_s, "CSM/LM evasive maneuver (SPS)", pid, "CSM_LM",
                             "19.7 ft/s, radial out (direction assumed)", dv_mps=burn.dv_achieved_mps))
        state, s = coast_all(state, SIVB_TRACKING_END_GET)
        segs += s
        state = HandoffState(state.get_s, {"CSM_LM": state.vehicles["CSM_LM"]}, "CSM_LM")
        events.append(_event(SIVB_TRACKING_END_GET, "S-IVB tracking ends", pid, "S-IVB",
                             "the S-IVB slingshot (LOX dump and APS burns) is not modelled"))
        # Midcourse corrections.
        targets = lunar_arrival_targets()
        state, s, b, e, lg, metrics = run_mcc_sequence(
            state, tlc_slots(), {"MCC-2"}, "CSM_LM", lambda res: arrival_residual(res, targets),
            {"stop_perilune": True}, np.array([100.0, 1.0, 100.0]), pid, opts, {"MCC-2": "mcc1"},
            lambda st: get_of("loi1", "ignition"))
        segs += s
        burns += b
        events += e
        log += lg
        # Arrival prediction from the final state (for the report).
        vs = state.vehicles["CSM_LM"]
        res = cislunar.coast(vs.get_s, vs.r_m, vs.v_mps, vs.mass_kg, stop_perilune=True, record_every_s=1e9)
        err = arrival_residual(res, targets)
        metrics.update({"target_error_perilune_alt_m": float(err[0]), "target_error_perilune_get_s": float(err[1]),
                        "target_error_site_crossrange_m": float(err[2]),
                        "near_earth_step_s": cislunar.NEAR_EARTH_STEP_S, "far_step_s": cislunar.FAR_STEP_S,
                        "near_moon_step_s": cislunar.NEAR_MOON_STEP_S, "rk4_step_s": cislunar.FAR_STEP_S,
                        "burn_rk4_step_s": STEP_BURN_S, "burn_guidance_period_s": GUIDANCE_BURN_S,
                        "mcc_mode": opts.get("mode", "as_flown")})
        events.append(_event(state.get_s, "Coast ends at LOI-1 ignition", pid, "CSM_LM"))
        return PhaseResult(pid, start, state, segs, burns, events, metrics, log,
                           "n-body coast with T&D, evasive maneuver and targeted midcourse corrections")


# ---------------------------------------------------------------- transearth coast

class TransearthCoast:
    """TEI cutoff to entry interface (see module docstring). Options: mode, threshold_mps."""

    phase_id = "transearth_coast"

    def run(self, start, ctx):
        pid = self.phase_id
        opts = ctx.options(pid)
        targets = entry_targets()
        tol = np.array([np.radians(0.005), np.radians(0.005), np.radians(0.005)])
        state, segs, burns, events, log, metrics = run_mcc_sequence(
            start, tec_slots(), {"MCC-5"}, "CSM", lambda res: entry_residual(res, targets),
            {"stop_entry": True}, tol, pid, opts, {"MCC-5": "mcc5"}, lambda st: CM_SM_SEPARATION_GET)
        # CM/SM separation: the SM is dropped from tracking.
        csm = state.vehicles["CSM"]
        cm = VehicleState("CM", csm.get_s, csm.r_m, csm.v_mps, (csm.module("CM"),))
        state = HandoffState(csm.get_s, {"CM": cm}, "CM")
        events.append(_event(CM_SM_SEPARATION_GET, "CM/SM separation", pid, "CM",
                             "SM dropped from tracking; separation Δv not modelled"))
        res = cislunar.coast(cm.get_s, cm.r_m, cm.v_mps, cm.mass_kg, stop_entry=True, record_every_s=10.0)
        if res.reason != "entry":
            log.append({"name": "coast to entry interface", "status": "failed", "reason": res.reason})
        segs += res.segments("CM")
        end = HandoffState(res.get_s, {"CM": cm.with_motion(res.get_s, res.r_m, res.v_mps)}, "CM")
        fpa, lat, lon, speed, heading, h = entry_conditions(res)
        e = raw()["states"]["entry_interface"]
        metrics.update({
            "ei_get_s": res.get_s, "ei_get_hist_s": parse_get(e["get"]),
            "ei_fpa_deg": float(np.degrees(fpa)), "ei_fpa_hist_deg": e["fpa_inertial_deg"],
            "ei_lat_deg": float(np.degrees(lat)), "ei_lat_hist_deg": e["lat_deg"],
            "ei_lon_deg": float(np.degrees(lon)), "ei_lon_hist_deg": e["lon_deg"],
            "ei_speed_mps": speed, "ei_speed_hist_mps": e["v_inertial_fps"] * FT,
            "ei_azimuth_deg": float(np.degrees(heading)), "ei_azimuth_hist_deg": e["azimuth_inertial_deg"],
            "ei_height_m": h,
            "target_error_ei_fpa_deg": float(np.degrees(fpa - targets["fpa_rad"])),
            "target_error_ei_lat_deg": float(np.degrees(lat - targets["lat_rad"])),
            "target_error_ei_lon_deg": float(np.degrees((lon - targets["lon_rad"] + np.pi) % (2 * np.pi) - np.pi)),
            "rk4_step_s": cislunar.FAR_STEP_S, "near_earth_step_s": cislunar.NEAR_EARTH_STEP_S,
            "near_moon_step_s": cislunar.NEAR_MOON_STEP_S, "burn_rk4_step_s": STEP_BURN_S,
            "mcc_mode": opts.get("mode", "as_flown")})
        events.append(_event(res.get_s, "Entry interface (400,000 ft)", pid, "CM"))
        return PhaseResult(pid, start, end, segs, burns, events, metrics, log,
                           "n-body coast with targeted midcourse corrections to the 70-FM-30 entry state")
