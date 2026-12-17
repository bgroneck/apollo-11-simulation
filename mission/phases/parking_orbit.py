"""Phase earth_parking_orbit: coast from insertion to TLI ignition.

TLI ignition is at the historical GET (SP-4029: 002:44:16.2), i.e. the second
TLI opportunity, taken as a mission-plan input. The coast uses the
Earth-centred n-body model with J2 (forces.earth_centred_nbody), RK4 step
10 s. S-IVB venting and attitude-control thrust in orbit are not modelled.
Options: get_tli_ignition_s (default historical), step_s (default 10).
"""

from mission.contract import Event, PhaseResult
from mission.phasekit import coast_handoff, orbit_summary
from mission.reference import get_of

PHASE_ID = "earth_parking_orbit"


class EarthParkingOrbit:
    phase_id = PHASE_ID

    def run(self, start, ctx):
        opts = ctx.options(PHASE_ID)
        t_end = float(opts.get("get_tli_ignition_s", get_of("tli", "ignition")))
        step = float(opts.get("step_s", 10.0))
        end, segs = coast_handoff(start, t_end, step_s=step, record_every=3)
        sat0, sat1 = start.vehicles["SATURN"], end.vehicles["SATURN"]
        o0 = orbit_summary(start.get_s, sat0.r_m, sat0.v_mps, "earth")
        o1 = orbit_summary(t_end, sat1.r_m, sat1.v_mps, "earth")
        metrics = {"rk4_step_s": step, "duration_s": t_end - start.get_s,
                   "revolutions": (t_end - start.get_s) / o0["period_s"]}
        for k in ("periapsis_alt_m", "apoapsis_alt_m", "inclination_deg", "period_s"):
            metrics[f"start_{k}"] = o0[k]
            metrics[f"end_{k}"] = o1[k]
        ev = [Event(t_end, "Parking orbit coast ends at TLI ignition", PHASE_ID, "simulated",
                    f"{metrics['revolutions']:.2f} revolutions in parking orbit", "this project's simulation",
                    "SATURN")]
        return PhaseResult(PHASE_ID, start, end, segs, [], ev, metrics, [],
                           "n-body coast (Earth J2, Moon, Sun) to the historical TLI ignition time")
