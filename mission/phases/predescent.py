"""Phase lunar_orbit_predescent: lunar-orbit coast, undocking, CSM separation, DOI, coast to PDI.

Model (docs/derivation_2A_translunar.md, "Undocking, DOI and PDI"):
- Undocking at the SP-4029 GET: CSM_LM splits into CSM (CM, SM) and LM
  (LM_DS, LM_AS); separation velocity not modelled.
- CSM separation maneuver at the SP-4029 GET: SM RCS, 2.7 ft/s (SP-4029),
  direction radially downward [UNVERIFIED: direction from model knowledge].
- DOI: LM DPS finite burn, 10 % throttle for 15 s then 40 % [UNVERIFIED:
  from model knowledge], attitude held in LVLH, cutoff on sensed Δv.
  Ignition-time offset and along-track / out-of-plane Δv are solved by
  Newton shooting so that the following perilune is at the descent
  scenario's PDI conditions (descent/scenarios/lm_pdi_nominal.json:
  altitude 15,240 m, 480 km uprange of the site along the arc) and the
  site lies in the LM's orbit plane at the expected touchdown time
  (perilune + SP-4029 powered-descent duration).
- PDI is placed at that perilune; the phase ends there with CSM and LM.
Options: none beyond the defaults.
"""

import numpy as np

from mission.constants import FT, NMI, R_MOON
from mission.contract import Event, HandoffState, PhaseResult, VehicleState
from mission.forces import moon_centred_nbody
from mission.frames import eci_to_landing, mci_to_mcmf_matrix
from mission.phasekit import orbit_summary, propagation_to_segment
from mission.phases import cislunar
from mission.phases.coast import GUIDANCE_BURN_S, STEP_BURN_S, coast_all
from mission.phases.loi import coast_vehicle, mci
from mission.phases.maneuver import burn_vehicle
from mission.phases.spacecraft import descent_scenario, dps_engine, rcs_engine, site_crossrange_m, site_unit_mci
from mission.reference import get_of, lb, maneuver, parse_get, raw, site_deg
from mission.targeting import shoot

PHASE_ID = "lunar_orbit_predescent"
UNDOCKING_GET = parse_get("100:12:00.0")           # SP-4029 timeline
SEPARATION_DV_LVLH = np.array([-2.7 * FT, 0.0, 0.0])  # SP-4029 magnitude; radial-down direction [UNVERIFIED]
DOI_THROTTLE = [(15.0, 0.10), (1.0, 0.40)]          # [UNVERIFIED: from model knowledge]


def perilune_after(vs, skip_s=600.0):
    """Coast a VehicleState past skip_s then to its next perilune. Output: CoastResult."""
    v1 = coast_vehicle(vs, vs.get_s + skip_s)
    res = cislunar.coast(v1.get_s, v1.r_m, v1.v_mps, v1.mass_kg, get_end=v1.get_s + 3 * 3600.0,
                         stop_perilune=True, record_every_s=60.0)
    if res.reason != "perilune":
        raise RuntimeError("no perilune within 3 h")
    return res


def arc_to_site_m(get_s, r_mci):
    """Great-circle distance (m, on R_MOON) from the sub-vehicle point to the site at GET."""
    return float(R_MOON * np.arccos(np.clip(r_mci @ site_unit_mci(get_s) / np.linalg.norm(r_mci), -1, 1)))


def approach_azimuth_rad(get_s, r_mci, v_mci):
    """Heading (rad from north, clockwise) at the site of the great circle traced by the orbit
    plane, in the Moon-fixed frame (ignores the Moon's rotation during the descent)."""
    lat, lon = (np.radians(x) for x in site_deg("landing_site"))
    C = mci_to_mcmf_matrix(get_s)
    n = C @ np.cross(r_mci, v_mci)
    up = np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
    east = np.array([-np.sin(lon), np.cos(lon), 0.0])
    north = np.cross(up, east)
    t = np.cross(n, up)
    return float(np.arctan2(t @ east, t @ north) % (2 * np.pi))


def _ev(t, name, vehicle, description="", **data):
    return Event(float(t), name, PHASE_ID, "simulated", description, "this project's simulation", vehicle, data)


class LunarOrbitPredescent:
    phase_id = PHASE_ID

    def run(self, start, ctx):
        scen = descent_scenario()["initial"]
        pdi_alt, pdi_arc = float(scen["altitude_m"]), -float(scen["downrange_arc_m"])
        descent_s = maneuver("powered_descent")["duration_s"]
        segs, burns, events, log = [], [], [], []

        state, s = coast_all(start, UNDOCKING_GET, record_every_s=60.0)
        segs += s
        stack = state.vehicles["CSM_LM"]
        csm = VehicleState("CSM", state.get_s, stack.r_m, stack.v_mps, (stack.module("CM"), stack.module("SM")))
        lm = VehicleState("LM", state.get_s, stack.r_m, stack.v_mps, (stack.module("LM_DS"), stack.module("LM_AS")))
        state = HandoffState(state.get_s, {"CSM": csm, "LM": lm}, "LM")
        lm_undock_kg = lm.mass_kg
        events.append(_ev(UNDOCKING_GET, "CSM/LM undocking", "LM", "separation velocity not modelled",
                          csm_mass_kg=csm.mass_kg, lm_mass_kg=lm.mass_kg))

        # CSM separation maneuver (SM RCS).
        state, s = coast_all(state, get_of("csm_lm_separation", "ignition"), record_every_s=60.0)
        segs += s
        model = moon_centred_nbody()
        c_after, prop, burn, _ = burn_vehicle(state.vehicles["CSM"], model, SEPARATION_DV_LVLH, rcs_engine(),
                                              "CSM separation", "fixed Δv (flight plan)", "csm_lm_separation",
                                              step_s=STEP_BURN_S, guidance_period_s=GUIDANCE_BURN_S)
        burns.append(burn)
        segs.append(propagation_to_segment(prop, "CSM"))
        lm = coast_vehicle(state.vehicles["LM"], c_after.get_s)
        state = HandoffState(c_after.get_s, {"CSM": c_after, "LM": lm}, "LM")
        events.append(_ev(burn.get_ignition_s, "CSM separation maneuver (SM RCS)", "CSM", "radially down (assumed)"))

        # DOI targeting: (ignition offset s, Δv_y, Δv_z) -> perilune altitude, arc to site, site crossrange.
        t_doi_hist = get_of("doi", "ignition")
        state, s = coast_all(state, t_doi_hist - 600.0, record_every_s=60.0)
        segs += s
        lm0 = state.vehicles["LM"]
        eng = dps_engine()

        def fly(p):
            at = coast_vehicle(lm0, lm0.get_s + p[0])
            return burn_vehicle(at, model, np.array([0.0, p[1], p[2]]), eng, "DOI", "LVLH-held External ΔV",
                                "doi", step_s=STEP_BURN_S, guidance_period_s=GUIDANCE_BURN_S,
                                throttle_profile=DOI_THROTTLE)

        def residual(p):
            res = perilune_after(fly(p)[0])
            r, v = cislunar.perilune_state(res)
            return np.array([np.linalg.norm(r) - R_MOON - pdi_alt, arc_to_site_m(res.get_s, r) - pdi_arc,
                             site_crossrange_m(r, v, res.get_s + descent_s)])

        sol = shoot(residual, np.array([600.0, -maneuver("doi")["dv_mps"], 0.0]), [0.1, 0.01, 0.01],
                    [10.0, 100.0, 10.0], max_iter=20)
        log.append({"name": "DOI targeting", "status": sol.status, "iterations": sol.iterations,
                    "ignition_get_s": lm0.get_s + float(sol.p[0]), "dv_lvlh_mps": [0.0, float(sol.p[1]), float(sol.p[2])],
                    "residual": sol.residual.tolist()})
        lm_after, prop, burn, reason = fly(sol.p)
        if reason != "dv":
            log.append({"name": "DOI cutoff", "status": "failed", "reason": reason})
        burns.append(burn)
        pre, s = coast_all(HandoffState(lm0.get_s, {"LM": lm0}, "LM"), burn.get_ignition_s, record_every_s=60.0)
        segs += s + [propagation_to_segment(prop, "LM")]
        events.append(_ev(burn.get_ignition_s, "DOI ignition (LM DPS)", "LM", "10 % for 15 s, then 40 %"))
        events.append(_ev(burn.get_cutoff_s, "DOI cutoff", "LM"))

        # Coast to PDI (the targeted perilune).
        res = perilune_after(lm_after)
        t_pdi = res.get_s
        lm_end, s = coast_all(HandoffState(lm_after.get_s, {"LM": lm_after}, "LM"), t_pdi, record_every_s=60.0)
        segs += s
        csm_end, s = coast_all(HandoffState(state.get_s, {"CSM": state.vehicles["CSM"]}, "CSM"), t_pdi,
                               record_every_s=60.0)
        segs += s
        end = HandoffState(t_pdi, {"CSM": csm_end.vehicles["CSM"], "LM": lm_end.vehicles["LM"]}, "LM")
        events.append(_ev(t_pdi, "PDI point reached (hand-off to powered descent)", "LM"))

        lm_v = end.vehicles["LM"]
        r, v = mci(lm_v)
        az = approach_azimuth_rad(t_pdi, r, v)
        lat, lon = (np.radians(x) for x in site_deg("landing_site"))
        rL, vL = eci_to_landing(t_pdi, lm_v.r_m, lm_v.v_mps, lat, lon, az)
        o_lm = orbit_summary(lm_after.get_s, lm_after.r_m, lm_after.v_mps, "moon")
        o_csm = orbit_summary(t_pdi, end.vehicles["CSM"].r_m, end.vehicles["CSM"].v_mps, "moon")
        pdi_row = raw()["states"]["pdi"]
        b_sep, b_doi = burns
        metrics = {
            "undocking_csm_mass_kg": csm.mass_kg, "undocking_csm_mass_hist_kg": lb("csm_after_undocking"),
            "undocking_lm_mass_kg": lm_undock_kg,
            "undocking_lm_mass_hist_kg": lb("lm_after_undocking"),
            "separation_dv_mps": b_sep.dv_achieved_mps, "separation_duration_s": b_sep.duration_s,
            "separation_duration_hist_s": maneuver("csm_lm_separation")["duration_s"],
            "doi_ignition_get_s": b_doi.get_ignition_s, "doi_ignition_hist_get_s": t_doi_hist,
            "doi_dv_mps": b_doi.dv_achieved_mps, "doi_dv_hist_mps": maneuver("doi")["dv_mps"],
            "doi_duration_s": b_doi.duration_s, "doi_duration_hist_s": maneuver("doi")["duration_s"],
            "doi_propellant_kg": b_doi.propellant_kg,
            "doi_propellant_hist_kg": lb("lm_doi_ignition") - lb("lm_doi_cutoff"),
            "descent_orbit_perilune_alt_m": o_lm["periapsis_alt_m"], "descent_orbit_apolune_alt_m": o_lm["apoapsis_alt_m"],
            "csm_perilune_alt_m": o_csm["periapsis_alt_m"], "csm_apolune_alt_m": o_csm["apoapsis_alt_m"],
            "pdi_get_s": t_pdi, "pdi_get_hist_s": get_of("powered_descent", "ignition"),
            "pdi_alt_m": float(np.linalg.norm(r) - R_MOON), "pdi_alt_hist_m": pdi_row["alt_nmi"] * NMI,
            "pdi_speed_inertial_mps": float(np.linalg.norm(v)), "pdi_speed_hist_mps": pdi_row["v_space_fps"] * FT,
            "pdi_arc_to_site_m": arc_to_site_m(t_pdi, r), "pdi_lm_mass_kg": lm_v.mass_kg,
            "pdi_lm_ds_propellant_kg": lm_v.module("LM_DS").propellant_kg,
            "pdi_approach_azimuth_deg": float(np.degrees(az)),
            "pdi_L_x_m": float(rL[0]), "pdi_L_y_m": float(rL[1]), "pdi_L_z_m": float(rL[2]),
            "pdi_L_vx_mps": float(vL[0]), "pdi_L_vy_mps": float(vL[1]), "pdi_L_vz_mps": float(vL[2]),
            "target_error_pdi_alt_m": float(sol.residual[0]), "target_error_pdi_arc_m": float(sol.residual[1]),
            "target_error_site_crossrange_m": float(sol.residual[2]),
            "rk4_step_s": STEP_BURN_S, "coast_rk4_step_s": cislunar.NEAR_MOON_STEP_S,
            "guidance_period_s": GUIDANCE_BURN_S,
        }
        return PhaseResult(PHASE_ID, start, end, segs, burns, events, metrics, log,
                           "Undocking, CSM separation (RCS), targeted DOI (DPS), coast to the PDI perilune")
