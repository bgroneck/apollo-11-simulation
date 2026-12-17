"""Phase `lunar_orbit_postdocking` (mission Phase 2B): from docking to TEI ignition.

Derivation, sources and options: docs/derivation_2B_lm_ascent_rendezvous_tei.md, section 4.

Sequence (times after docking are the Apollo 11 intervals from SP-4029):
1. Docked coast (crew and sample transfer are not modelled as mass moves).
2. LM ascent stage jettison at docking + 2 h 06 min 31.2 s (SP-4029
   timeline 130:09:31.2 - 128:03:00): the vehicle splits into CSM and LM_AS
   with the same position and velocity.
3. CSM separation burn at docking + 2 h 27 min 1.0 s (130:30:01.0): 2.2 ft/s
   (SP-4029), SM RCS, radially upward [direction: this project's choice;
   the source gives only the size].
4. Coast to TEI ignition. The ignition GET is chosen here with tei.plan_tei
   (ignition time and in-plane Δv shooting to the EI time, flight-path
   angle and longitude), first guess within half a CSM period of the
   historical TEI. The LM ascent stage is coasted along and stops being
   tracked at the end of the phase.

Frames: ECI hand-off, MCI internally. Units SI.
"""

import numpy as np

from mission.constants import FT, MU_MOON
from mission.contract import Event, HandoffState, Module, PhaseResult, VehicleState
from mission.forces import moon_centred_nbody
from mission.phasekit import burn_from_propagation, coast_handoff, eci_to_model, model_to_eci
from mission.timescales import parse_get
from mission import reference as ref
from mission.phases import rendezvous, tei

JETTISON_AFTER_DOCKING_S = parse_get("130:09:31.2") - parse_get("128:03:00")
SEPARATION_AFTER_DOCKING_S = parse_get("130:30:01.0") - parse_get("128:03:00")
SEPARATION_DV_MPS = ref.maneuver("csm_final_separation")["dv_mps"]
# SM RCS thrust implied by SP-4029 (2.2 ft/s in 7.2 s with the CSM after jettison); Isp unverified.
SM_RCS_THRUST_N = (ref.lb("csm_after_lm_jettison") * SEPARATION_DV_MPS
                   / ref.maneuver("csm_final_separation")["duration_s"])
SM_RCS_ISP_S = 290.0   # [UNVERIFIED: from model knowledge]


def _with_burn_mass(vs, module_name, used_kg, get_s, r, v):
    mods = tuple(Module(m.name, m.dry_kg, m.propellant_kg - used_kg) if m.name == module_name else m
                 for m in vs.modules)
    return VehicleState(vs.name, get_s, r, v, mods)


class PostDockingPhase:
    """Phase `lunar_orbit_postdocking`: start vehicle CSM_LM_AS at docking; end vehicle CSM at
    TEI ignition. Options (ctx.options("lunar_orbit_postdocking")):
        tei_ignition_get_s: fix the TEI ignition GET instead of planning it.
    """

    phase_id = "lunar_orbit_postdocking"

    def run(self, start, ctx):
        opts = ctx.options(self.phase_id)
        t0 = start.get_s
        docked = start.vehicles["CSM_LM_AS"]
        model = moon_centred_nbody()
        segs, ev, burns, log = [], [], [], []

        # 1-2: docked coast, jettison.
        t_j = t0 + JETTISON_AFTER_DOCKING_S
        s1, sg = coast_handoff(start, t_j, step_s=10.0)
        segs += sg
        d = s1.vehicles["CSM_LM_AS"]
        csm = VehicleState("CSM", t_j, d.r_m, d.v_mps, tuple(m for m in d.modules if m.name in ("CM", "SM")))
        lm = VehicleState("LM_AS", t_j, d.r_m, d.v_mps, (d.module("LM_AS"),))
        ev.append(Event(t_j, "LM ascent stage jettisoned", self.phase_id, "simulated",
                        "CSM and LM ascent stage separate (same state at the split)",
                        "this project's simulation", "CSM", {"lm_as_mass_kg": lm.mass_kg}))

        # 3: separation burn by the CSM (radially upward, fixed attitude).
        t_s = t0 + SEPARATION_AFTER_DOCKING_S
        s2, sg = coast_handoff(HandoffState(t_j, {"CSM": csm, "LM_AS": lm}, "CSM"), t_s, step_s=10.0)
        segs += sg
        csm, lm = s2.vehicles["CSM"], s2.vehicles["LM_AS"]
        r, v = eci_to_model(t_s, model, csm.r_m, csm.v_mps)
        dv = SEPARATION_DV_MPS * r / np.linalg.norm(r)
        prop = rendezvous.fixed_direction_burn(model, t_s, np.r_[r, v, csm.mass_kg], dv, SM_RCS_THRUST_N,
                                               SM_RCS_ISP_S, step_s=0.5)
        b = burn_from_propagation(prop, "CSM separation", "CSM", "SM RCS", "fixed attitude, radial",
                                  "csm_final_separation")
        burns.append(b)
        t_s1 = float(prop.t[-1])
        rs, vs_ = model_to_eci(t_s1, model, prop.states[-1, 0:3], prop.states[-1, 3:6])
        csm = _with_burn_mass(csm, "SM", b.propellant_kg, t_s1, rs, vs_)
        lm_s, sg = coast_handoff(HandoffState(t_s, {"LM_AS": lm}, "LM_AS"), t_s1, step_s=0.5)
        lm = lm_s.vehicles["LM_AS"]
        ev.append(Event(b.get_ignition_s, "CSM final separation burn", self.phase_id, "simulated",
                        "SM RCS, 2.2 ft/s radially upward", "this project's simulation", "CSM",
                        {"dv_mps": b.dv_ideal_mps}))

        # 4: plan TEI and coast to its ignition.
        if "tei_ignition_get_s" in opts:
            t_ign = float(opts["tei_ignition_get_s"])
            log.append({"name": "tei_ignition_time", "status": "converged", "note": "fixed by option"})
            metrics_plan = {}
        else:
            ephem = rendezvous.csm_ephemeris(csm, ref.get_of("tei", "ignition") + 3 * 3600.0)
            period = 2 * np.pi * np.sqrt(np.linalg.norm(ephem(t_s1)[0]) ** 3 / MU_MOON)
            t_hist = ref.get_of("tei", "ignition")
            lo = max(t_s1 + 600.0, t_hist - 0.5 * period)
            res, entry = tei.plan_tei(ephem, csm.mass_kg, lo, t_hist + 0.5 * period)
            log.append(entry)
            t_ign = float(res.p[0])
            metrics_plan = {"planned_tei_dv_lvlh_mps": res.p[1:].tolist(),
                            "planned_tei_dv_mps": float(np.linalg.norm(res.p[1:]))}
        if t_ign <= t_s1:
            raise RuntimeError("TEI ignition before the end of the separation burn")
        s3, sg = coast_handoff(HandoffState(t_s1, {"CSM": csm, "LM_AS": lm}, "CSM"), t_ign, step_s=10.0)
        segs += sg
        end = HandoffState(t_ign, {"CSM": s3.vehicles["CSM"]}, "CSM")
        ev.append(Event(t_ign, "LM ascent stage no longer tracked", self.phase_id, "simulated",
                        "Left in lunar orbit (it later impacted the Moon; not simulated)",
                        "this project's simulation", "LM_AS"))
        metrics = {"rk4_step_coast_s": 10.0, "rk4_step_burn_s": 0.5, "sm_rcs_thrust_N": SM_RCS_THRUST_N,
                   "sm_rcs_isp_s": SM_RCS_ISP_S, "jettison_get_s": t_j, "separation_get_s": t_s,
                   "tei_ignition_get_s": t_ign, "hist_tei_ignition_get_s": ref.get_of("tei", "ignition"),
                   "diff_tei_ignition_get_s": t_ign - ref.get_of("tei", "ignition"),
                   "separation_dv_mps": b.dv_ideal_mps, "hist_separation_dv_mps": SEPARATION_DV_MPS,
                   "csm_mass_at_tei_kg": s3.vehicles["CSM"].mass_kg,
                   "hist_csm_mass_at_tei_kg": ref.lb("csm_tei_ignition")}
        metrics.update(metrics_plan)
        return PhaseResult(self.phase_id, start, end, segs, burns, ev, metrics, log,
                           "Docked coast, LM jettison, CSM separation, TEI ignition time planned by shooting "
                           "to the historical entry interface")
