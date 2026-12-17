"""Run the phase-2A mission chain and write its data file and a metrics summary.

Usage:
    python3 scripts/run_mission_2a.py [--out=results/mission_2a.json.gz]

Chain: pad -> launch_ascent -> earth_parking_orbit -> tli -> translunar_coast
-> lunar_orbit_insertion -> lunar_orbit_predescent (ends at PDI), then,
separately, transearth_coast from the constructed reference TEI-cutoff state
(mission.reference.tei_cutoff_state) because phases 2B/3 provide the real
TEI cutoff only in the full chain. Deterministic; about 2 minutes on the
development container. Writes the mission data file (docs/MISSION_DATA_FORMAT.md)
and results/mission_2a_metrics.json (per-phase metrics, burns, solver logs).
"""

import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from mission import datafile, reference  # noqa: E402
from mission.contract import MissionContext  # noqa: E402
from mission.phases.coast import TranslunarCoast, TransearthCoast  # noqa: E402
from mission.phases.launch import LaunchAscent  # noqa: E402
from mission.phases.loi import LunarOrbitInsertion  # noqa: E402
from mission.phases.parking_orbit import EarthParkingOrbit  # noqa: E402
from mission.phases.predescent import LunarOrbitPredescent  # noqa: E402
from mission.phases.tli import TranslunarInjection  # noqa: E402
from mission.runner import run_mission  # noqa: E402


def outbound_phases():
    return [LaunchAscent(), EarthParkingOrbit(), TranslunarInjection(), TranslunarCoast(),
            LunarOrbitInsertion(), LunarOrbitPredescent()]


def summary(run):
    out = {}
    for r in run.results:
        out[r.phase_id] = {"get_start_s": r.start.get_s, "get_end_s": r.end.get_s, "metrics": r.metrics,
                           "burns": [b.to_dict() for b in r.burns], "solver_log": r.solver_log,
                           "solver_failures": run.solver_failures.get(r.phase_id)}
    return out


def main(argv):
    out = Path(next((a.split("=", 1)[1] for a in argv if a.startswith("--out=")), "results/mission_2a.json.gz"))
    ctx = MissionContext(reference=reference)
    t0 = time.time()
    run = run_mission(outbound_phases(), reference.pad_state(), ctx)
    t1 = time.time()
    tec = run_mission([TransearthCoast()], reference.tei_cutoff_state(), ctx)
    t2 = time.time()
    print(f"outbound chain: ok={run.ok} problems={run.problems} solver failures={run.solver_failures} "
          f"({t1 - t0:.0f} s)")
    print(f"transearth coast: ok={tec.ok} problems={tec.problems} solver failures={tec.solver_failures} "
          f"({t2 - t1:.0f} s)")
    datafile.write(datafile.build(run, reference.raw(), generator="scripts/run_mission_2a.py"), out)
    datafile.write(datafile.build(tec, reference.raw(), generator="scripts/run_mission_2a.py"),
                   out.with_name(out.name.replace("2a", "2a_tec")))
    metrics = {"outbound": summary(run), "transearth": summary(tec),
               "handoffs": run.handoffs, "wall_time_s": {"outbound": t1 - t0, "transearth": t2 - t1}}
    path = out.with_name("mission_2a_metrics.json")
    path.write_text(json.dumps(metrics, indent=1, default=float))
    print(f"wrote {out}, {path}")
    return 0 if run.ok and tec.ok and not any(run.solver_failures.values()) and \
        not any(tec.solver_failures.values()) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
