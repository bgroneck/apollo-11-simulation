"""Phase lunar_orbit_insertion: LOI-1 and LOI-2 SPS burns.

Model (docs/derivation_2A_translunar.md, "LOI"):
- Both burns are finite SPS burns (maneuver.burn_vehicle) at the SP-4029
  ignition times, in the Moon-centred n-body model, attitude held in LVLH,
  cutoff on sensed Δv.
- LOI-1: LVLH Δv (3 components) solved by Newton shooting so that the
  osculating orbit at cutoff has the SP-4029 LOI-1 apolune and perilune
  (169.7 x 60.0 n mi) and the landing site lies in the orbit plane at the
  historical touchdown time. This is only feasible because the translunar
  targeting aims the arrival perilune higher by the amount the finite burn
  lowers it (spacecraft.LOI1_PERILUNE_DROP_M).
- LOI-2: in-plane Δv (x, y; z = 0) solved for the SP-4029 LOI-2 orbit
  (66.1 x 54.5 n mi).
Altitudes are above R_MOON = 1,737.4 km; NASA's lunar altitudes are referred
to the landing-site radius, so a ~2 km offset in definitions remains
(docs/ASSUMPTIONS.md, Mission 2A).
Options: none beyond the defaults.
"""

import numpy as np

from mission.constants import MU_MOON, NMI, R_MOON
from mission.contract import Event, HandoffState, PhaseResult
from mission.ephemeris import moon_state
from mission.forces import moon_centred_nbody
from mission.kepler import apsides
from mission.phasekit import coast_handoff, orbit_summary, propagation_to_segment
from mission.phases.coast import GUIDANCE_BURN_S, STEP_BURN_S, coast_all
from mission.phases.maneuver import burn_vehicle
from mission.phases.spacecraft import site_crossrange_m, sps_engine
from mission.reference import get_of, lb, maneuver, raw
from mission.targeting import shoot

PHASE_ID = "lunar_orbit_insertion"


def lunar_apsides_alt(vs):
    """(perilune alt m, apolune alt m) of a VehicleState (ECI) about the Moon, two-body osculating."""
    rm, vm = moon_state(vs.get_s)
    rp, ra = apsides(vs.r_m - rm, vs.v_mps - vm, MU_MOON)
    return rp - R_MOON, ra - R_MOON


def mci(vs):
    rm, vm = moon_state(vs.get_s)
    return vs.r_m - rm, vs.v_mps - vm


def coast_vehicle(vs, get_end):
    """One vehicle coasted (Moon-centred n-body, 10 s step) to get_end. Output: VehicleState."""
    if get_end == vs.get_s:
        return vs
    st = HandoffState(vs.get_s, {vs.name: vs}, vs.name)
    return coast_handoff(st, get_end, step_s=10.0, models={vs.name: moon_centred_nbody()})[0].vehicles[vs.name]


def targeted_burn(vs, name, residual, guess, tol, to_dv, steps):
    """Solve and fly an SPS burn from vs (at or before ignition).

    to_dv(p) -> (ignition GET offset s from vs.get_s, LVLH Δv (3,) m/s) maps the solved parameters.
    residual(VehicleState at cutoff) -> array. Output: (state at ignition, after, prop, burn, log).
    """
    model, eng = moon_centred_nbody(), sps_engine()

    def fly(p):
        dt, dv = to_dv(p)
        at_tig = coast_vehicle(vs, vs.get_s + dt)
        return at_tig, burn_vehicle(at_tig, model, dv, eng, name, reference_key=name.lower().replace("-", ""),
                                    step_s=STEP_BURN_S, guidance_period_s=GUIDANCE_BURN_S)

    sol = shoot(lambda p: residual(fly(p)[1][0]), np.asarray(guess, float), steps, tol, max_iter=20)
    dt, dv = to_dv(sol.p)
    log = {"name": f"{name} targeting", "status": sol.status, "iterations": sol.iterations,
           "ignition_offset_s": float(dt), "dv_lvlh_mps": list(map(float, dv)), "residual": sol.residual.tolist()}
    at_tig, (after, prop, burn, reason) = fly(sol.p)
    if reason != "dv":
        log["status"] = "failed: propellant"
    return at_tig, after, prop, burn, log


class LunarOrbitInsertion:
    phase_id = PHASE_ID

    def run(self, start, ctx):
        rows = raw()["states"]
        t1 = rows["loi1_cutoff"]
        t2 = rows["loi2_cutoff"]
        tgt1 = np.array([t1["perilune_nmi"] * NMI, t1["apolune_nmi"] * NMI])
        tgt2 = np.array([t2["perilune_nmi"] * NMI, t2["apolune_nmi"] * NMI])
        segs, burns, events, log = [], [], [], []
        vs = start.vehicles["CSM_LM"]

        def res1(after):
            rp, ra = lunar_apsides_alt(after)
            return np.r_[np.array([rp, ra]) - tgt1, site_crossrange_m(*mci(after))]

        guess = [0.0, -maneuver("loi1")["dv_mps"], 0.0]
        _, after, prop, burn, lg = targeted_burn(vs, "LOI-1", res1, guess, [100.0, 100.0, 100.0],
                                                 lambda p: (0.0, np.asarray(p)), [0.01, 0.01, 0.01])
        burns.append(burn)
        log.append(lg)
        segs.append(propagation_to_segment(prop, "CSM_LM"))
        events.append(Event(burn.get_ignition_s, "LOI-1 ignition (SPS)", PHASE_ID, "simulated", "", "this project's simulation", "CSM_LM"))
        events.append(Event(burn.get_cutoff_s, "LOI-1 cutoff", PHASE_ID, "simulated", "", "this project's simulation", "CSM_LM"))
        o1 = orbit_summary(after.get_s, after.r_m, after.v_mps, "moon")
        state = HandoffState(after.get_s, {"CSM_LM": after}, "CSM_LM")

        state, s = coast_all(state, get_of("loi2", "ignition"), record_every_s=60.0)
        segs += s
        vs = state.vehicles["CSM_LM"]

        def res2(after):
            rp, ra = lunar_apsides_alt(after)
            return np.array([rp, ra]) - tgt2

        guess = [0.0, -maneuver("loi2")["dv_mps"]]
        _, after, prop, burn, lg = targeted_burn(vs, "LOI-2", res2, guess, [100.0, 100.0],
                                                 lambda p: (0.0, np.array([p[0], p[1], 0.0])), [0.01, 0.01])
        burns.append(burn)
        log.append(lg)
        segs.append(propagation_to_segment(prop, "CSM_LM"))
        events.append(Event(burn.get_ignition_s, "LOI-2 ignition (SPS)", PHASE_ID, "simulated", "", "this project's simulation", "CSM_LM"))
        events.append(Event(burn.get_cutoff_s, "LOI-2 cutoff", PHASE_ID, "simulated", "", "this project's simulation", "CSM_LM"))
        end = HandoffState(after.get_s, {"CSM_LM": after}, "CSM_LM")
        o2 = orbit_summary(after.get_s, after.r_m, after.v_mps, "moon")

        b1, b2 = burns
        metrics = {
            "loi1_dv_mps": b1.dv_achieved_mps, "loi1_dv_hist_mps": maneuver("loi1")["dv_mps"],
            "loi1_duration_s": b1.duration_s, "loi1_duration_hist_s": maneuver("loi1")["duration_s"],
            "loi1_propellant_kg": b1.propellant_kg,
            "loi1_propellant_hist_kg": lb("csm_lm_loi_ignition") - lb("csm_lm_loi_cutoff"),
            "loi1_perilune_alt_m": o1["periapsis_alt_m"], "loi1_apolune_alt_m": o1["apoapsis_alt_m"],
            "loi1_perilune_hist_m": tgt1[0], "loi1_apolune_hist_m": tgt1[1],
            "loi1_inclination_deg": o1["inclination_deg"],
            "loi2_dv_mps": b2.dv_achieved_mps, "loi2_dv_hist_mps": maneuver("loi2")["dv_mps"],
            "loi2_duration_s": b2.duration_s, "loi2_duration_hist_s": maneuver("loi2")["duration_s"],
            "loi2_propellant_kg": b2.propellant_kg,
            "loi2_propellant_hist_kg": lb("csm_lm_loi2_ignition") - lb("csm_lm_loi2_cutoff"),
            "loi2_perilune_alt_m": o2["periapsis_alt_m"], "loi2_apolune_alt_m": o2["apoapsis_alt_m"],
            "loi2_perilune_hist_m": tgt2[0], "loi2_apolune_hist_m": tgt2[1],
            "loi2_inclination_deg": o2["inclination_deg"], "loi2_period_s": o2["period_s"],
            "target_error_loi1_perilune_m": o1["periapsis_alt_m"] - tgt1[0],
            "target_error_loi1_apolune_m": o1["apoapsis_alt_m"] - tgt1[1],
            "target_error_loi2_perilune_m": o2["periapsis_alt_m"] - tgt2[0],
            "target_error_loi2_apolune_m": o2["apoapsis_alt_m"] - tgt2[1],
            "target_error_site_crossrange_m": site_crossrange_m(*mci(after)),
            "loi1_ignition_get_s": b1.get_ignition_s, "loi1_ignition_hist_get_s": get_of("loi1", "ignition"),
            "loi1_cutoff_get_s": b1.get_cutoff_s, "loi1_cutoff_hist_get_s": get_of("loi1_cutoff"),
            "loi2_cutoff_get_s": b2.get_cutoff_s, "loi2_cutoff_hist_get_s": get_of("loi2_cutoff"),
            "rk4_step_s": STEP_BURN_S, "guidance_period_s": GUIDANCE_BURN_S, "coast_rk4_step_s": 10.0,
        }
        return PhaseResult(PHASE_ID, start, end, segs, burns, events, metrics, log,
                           "Targeted finite SPS burns, LVLH attitude hold, Moon-centred n-body model")
