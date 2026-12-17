"""Full mission chain, pad to splashdown (mission Phase 3).

All 14 phases run in contract order from the historical pad state; each
starts from exactly the previous phase's end (docs/MISSION_CONTRACT.md).
No reference start state other than `reference.pad_state()` is used.

    run = run_full_mission()            # about 7-8 minutes on 2 cores
    doc = datafile.build(run, reference.raw(), generator="mission.full_run")
"""

from mission import reference
from mission.contract import MissionContext
from mission.phases.coast import TranslunarCoast, TransearthCoast
from mission.phases.descent_adapter import PoweredDescentPhase
from mission.phases.entry import EntryPhase
from mission.phases.launch import LaunchAscent
from mission.phases.lm_ascent import LMAscentPhase
from mission.phases.loi import LunarOrbitInsertion
from mission.phases.parking_orbit import EarthParkingOrbit
from mission.phases.postdocking import PostDockingPhase
from mission.phases.predescent import LunarOrbitPredescent
from mission.phases.rendezvous import RendezvousPhase
from mission.phases.surface import LunarSurfacePhase
from mission.phases.tei import TEIPhase
from mission.phases.tli import TranslunarInjection
from mission.runner import run_mission


def all_phases():
    """The 14 phase objects in mission order (defaults for every option)."""
    return [LaunchAscent(), EarthParkingOrbit(), TranslunarInjection(), TranslunarCoast(),
            LunarOrbitInsertion(), LunarOrbitPredescent(), PoweredDescentPhase(), LunarSurfacePhase(),
            LMAscentPhase(), RendezvousPhase(), PostDockingPhase(), TEIPhase(), TransearthCoast(), EntryPhase()]


def run_full_mission(config=None, phases=None, start=None):
    """Run the chain. config: dict phase_id -> options. Returns runner.MissionRun."""
    ctx = MissionContext(reference=reference, config=config or {})
    return run_mission(phases or all_phases(), start or reference.pad_state(), ctx)


# ---------------------------------------------------------------- summary for the data file and report

import numpy as np  # noqa: E402

from mission import datafile  # noqa: E402
from mission.contract import PHASES  # noqa: E402
from mission.frames import eci_to_ecef_matrix, mci_to_mcmf_matrix  # noqa: E402
from mission.reference import lb, maneuver, raw  # noqa: E402

# Historical propellant per maneuver = SP-4029 mass before minus mass after (lb keys in
# apollo11_reference.json "masses_lb"/"events"). Only where both weights are printed.
HIST_MASS_KEYS = {
    "mcc1": ("csm_lm_mcc1_ignition", "csm_lm_mcc1_cutoff"),
    "loi1": ("csm_lm_loi_ignition", "csm_lm_loi_cutoff"),
    "loi2": ("csm_lm_loi2_ignition", "csm_lm_loi2_cutoff"),
    "doi": ("lm_doi_ignition", "lm_doi_cutoff"),
    "powered_descent": ("lm_doi_cutoff", "lm_landing"),
    "lm_ascent": ("lm_as_liftoff", "lm_as_orbit_insertion"),
    "tei": ("csm_tei_ignition", "csm_tei_cutoff"),
}


def historical_burn(key):
    """Historical Δv (m/s), duration (s), ignition GET (s) and propellant (kg) of a reference
    maneuver, None where SP-4029 does not give the value."""
    if not key or key not in raw()["maneuvers"]:
        return {}
    m = maneuver(key)
    out = {"dv_mps": m.get("dv_mps"), "duration_s": m.get("duration_s"), "get_ignition_s": m.get("get_ignition_s")}
    if key in HIST_MASS_KEYS:
        a, b = HIST_MASS_KEYS[key]
        out["propellant_kg"] = lb(a) - lb(b)
    return out


def burn_table(run):
    """One row per simulated burn with its historical counterpart (SI units)."""
    rows = []
    for res in run.results:
        for b in res.burns:
            h = historical_burn(b.reference_key)
            rows.append({"phase_id": res.phase_id, "name": b.name, "vehicle": b.vehicle, "engine": b.engine,
                         "reference_key": b.reference_key, "get_ignition_s": b.get_ignition_s,
                         "duration_s": b.duration_s, "dv_mps": b.dv_achieved_mps,
                         "propellant_kg": b.propellant_kg, "hist_get_ignition_s": h.get("get_ignition_s"),
                         "hist_duration_s": h.get("duration_s"), "hist_dv_mps": h.get("dv_mps"),
                         "hist_propellant_kg": h.get("propellant_kg")})
    return rows


def handoff_table(run):
    """Continuity error at every boundary: max position (m), velocity (m/s), mass (kg) over vehicles."""
    rows = []
    for h in run.handoffs:
        c = h["continuity"]
        vals = list(c["vehicles"].values()) or [{"position_m": 0.0, "velocity_mps": 0.0, "mass_kg": 0.0}]
        rows.append({"from": h["from"], "to": h["to"], "ok": h["ok"], "time_s": c["time_s"],
                     "position_m": max(v["position_m"] for v in vals),
                     "velocity_mps": max(v["velocity_mps"] for v in vals),
                     "mass_kg": max(v["mass_kg"] for v in vals),
                     "vehicles": sorted(c["vehicles"])})
    return rows


def phase_table(run, historical):
    """Per phase: simulated GET span, historical span (first/last historical event of the phase),
    targeting errors (metrics named target_error_*), solver entries and failures."""
    hist = {}
    for e in historical:
        lo, hi = hist.get(e.phase, (e.get_s, e.get_s))
        hist[e.phase] = (min(lo, e.get_s), max(hi, e.get_s))
    titles = {p[0]: p[2] for p in PHASES}
    rows = []
    for res in run.results:
        h = hist.get(res.phase_id, (None, None))
        rows.append({"phase_id": res.phase_id, "title": titles[res.phase_id],
                     "get_start_s": res.start.get_s, "get_end_s": res.end.get_s,
                     "hist_first_event_get_s": h[0], "hist_last_event_get_s": h[1],
                     "vehicles_end": sorted(res.end.vehicles), "primary_end": res.end.primary,
                     "mass_end_kg": {k: v.mass_kg for k, v in res.end.vehicles.items()},
                     "target_errors": {k: v for k, v in res.metrics.items() if k.startswith("target_error_")},
                     "solver_entries": len(res.solver_log), "solver_failures": run.solver_failures[res.phase_id]})
    return rows


def body_orientation(t_s):
    """Earth rotation angle (rad, ECEF x axis from ECI x about the pole, for drawing) and the
    Moon's MCI->MCMF matrix (row-major 9 numbers) at each GET in t_s."""
    earth, moon = [], []
    for t in t_s:
        C = eci_to_ecef_matrix(t)
        earth.append(float(np.arctan2(C[0, 1], C[0, 0])))
        moon.append(mci_to_mcmf_matrix(t).reshape(9).tolist())
    return earth, moon


def build_datafile(run, generator="scripts/run_mission.py", wall_time_s=None):
    """Data-file dict (docs/MISSION_DATA_FORMAT.md, v1.1) for a full-chain MissionRun."""
    doc = datafile.build(run, raw(), generator=generator)
    t = doc["bodies"]["t_s"]
    doc["bodies"]["earth_rotation_angle_rad"], doc["bodies"]["moon_mci_to_mcmf"] = body_orientation(t)
    doc["summary"] = datafile._clean({
        "ok": run.ok, "problems": run.problems, "solver_failures": run.solver_failures,
        "phases": phase_table(run, run.historical_events), "burns": burn_table(run),
        "handoffs": handoff_table(run), "wall_time_s": wall_time_s,
        "site": {"landing_lat_deg": raw()["sites"]["landing_site"]["lat_deg"],
                 "landing_lon_deg": raw()["sites"]["landing_site"]["lon_deg"]}})
    return doc
