"""Phase `lunar_surface` (mission Phase 2B): the LM sits on the surface while the CSM
orbits, from touchdown to LM liftoff.

Derivation, sources and options: docs/derivation_2B_lm_ascent_rendezvous_tei.md, section 1.

- The LM is held at its touchdown position in the Moon-fixed frame (MCMF):
  its ECI state at any GET is that fixed point carried by the Moon's
  rotation and orbit (no surface dynamics).
- The CSM coasts (Moon-centred n-body).
- The liftoff GET is chosen by rendezvous.plan_liftoff (the "launch
  window"): Δh = 15 n mi at CDH and TPI at the planned time after insertion,
  searched within half a CSM period of the guess (default: the Apollo 11
  liftoff GET 124:22:00.79, SP-4029). Option `liftoff_get_s` fixes it instead.

Frames: ECI hand-off; MCMF for the fixed LM position. Units SI.
"""

import numpy as np

from mission.contract import Event, HandoffState, PhaseResult, TrajectorySegment, VehicleState
from mission.frames import eci_to_mci, mci_to_eci, mci_to_mcmf, mcmf_to_mci, selenographic
from mission.phasekit import coast_handoff, model_to_eci
from mission.forces import moon_centred_nbody
from mission.phases import lm_ascent, rendezvous
from mission import reference as ref

SAMPLE_S = 120.0   # LM surface-track sample spacing for the trajectory segment, s


def surface_point(get_s, lm):
    """MCMF position (m) of a vehicle state `lm` (ECI) at get_s, treated as fixed to the Moon."""
    r_f, _ = mci_to_mcmf(get_s, *eci_to_mci(get_s, lm.r_m, lm.v_mps))
    return r_f


def on_surface(r_f, get_s, template):
    """VehicleState like `template` at GET get_s, at MCMF point r_f at rest on the Moon (ECI)."""
    r, v = mci_to_eci(get_s, *mcmf_to_mci(get_s, r_f, np.zeros(3)))
    return template.with_motion(get_s, r, v)


class LunarSurfacePhase:
    """Phase `lunar_surface`: start vehicles LM (landed) and CSM; end at liftoff with the same vehicles.

    Options (ctx.options("lunar_surface")):
        liftoff_get_s: fix the liftoff GET (s) instead of planning it.
        liftoff_guess_get_s: first guess for the planner (default: Apollo 11 liftoff, SP-4029).
    """

    phase_id = "lunar_surface"

    def run(self, start, ctx):
        opts = ctx.options(self.phase_id)
        t0 = start.get_s
        lm, csm = start.vehicles["LM"], start.vehicles["CSM"]
        r_f = surface_point(t0, lm)
        solver_log, metrics = [], {}

        if "liftoff_get_s" in opts:
            t_lo = float(opts["liftoff_get_s"])
            solver_log.append({"name": "liftoff_time", "status": "converged", "note": "fixed by option"})
        else:
            guess = float(opts.get("liftoff_guess_get_s", ref.get_of("lm_ascent", "ignition")))
            ephem = rendezvous.csm_ephemeris(csm, guess + 8 * 3600.0)
            model = moon_centred_nbody()

            def csm_at(t):
                r, v = model_to_eci(t, model, *ephem(t))
                return csm.with_motion(t, r, v)

            def lm_as_at(t):
                s = on_surface(r_f, t, lm)
                return VehicleState("LM_AS", t, s.r_m, s.v_mps, (lm.module("LM_AS"),))

            plan = rendezvous.plan_liftoff(guess, lm_as_at, csm_at, ephem, lm_ascent.simulate_ascent)
            solver_log += plan["solver_log"]
            t_lo = plan["liftoff_get_s"]
            metrics["planned_csi_mps"] = plan["csi_mps"]
            metrics["liftoff_guess_get_s"] = guess
        if t_lo <= t0:
            raise ValueError("liftoff must be after touchdown")

        csm_end, csm_segs = coast_handoff(HandoffState(t0, {"CSM": csm}, "CSM"), t_lo, step_s=10.0)
        lm_end = on_surface(r_f, t_lo, lm)
        end = HandoffState(t_lo, {"LM": lm_end, "CSM": csm_end.vehicles["CSM"]}, start.primary)

        ts = np.unique(np.r_[np.arange(t0, t_lo, SAMPLE_S), t_lo])
        states = [on_surface(r_f, t, lm) for t in ts]
        seg = TrajectorySegment("LM", ts, np.array([s.r_m for s in states]), np.array([s.v_mps for s in states]),
                                np.full(len(ts), lm.mass_kg))
        lat, lon, h = selenographic(r_f)
        metrics.update({"liftoff_get_s": t_lo, "hist_liftoff_get_s": ref.get_of("lm_ascent", "ignition"),
                        "diff_liftoff_get_s": t_lo - ref.get_of("lm_ascent", "ignition"),
                        "surface_stay_s": t_lo - t0, "site_lat_deg": np.degrees(lat),
                        "site_lon_deg": np.degrees(lon), "site_height_m": h, "csm_rk4_step_s": 10.0})
        ev = [Event(t_lo, "Liftoff time selected", self.phase_id, "simulated",
                    "Liftoff GET from the rendezvous planner (15 n mi coelliptic height, TPI at the planned time)",
                    "this project's simulation", "LM", {"liftoff_get_s": t_lo})]
        return PhaseResult(self.phase_id, start, end, [seg] + csm_segs, [], ev, metrics, solver_log,
                           "LM fixed on the rotating Moon; CSM coasts; liftoff time planned for the rendezvous")
