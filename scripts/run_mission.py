"""Run the full Apollo 11 mission chain (pad to splashdown) and write the mission data file.

Usage:
    python3 scripts/run_mission.py [--out=results/mission.json.gz]

Runs the 14 phases of mission.full_run from the historical pad state, each
starting from the previous phase's end. Deterministic (no randomness, no
dispersions: docs/ASSUMPTIONS.md M12). About 5 minutes on the 2-core
development container. Writes:
  results/mission.json.gz         versioned data file (docs/MISSION_DATA_FORMAT.md), read by
                                  the walkthrough and by scripts/make_mission_report.py
  results/mission_summary.json    the data file's "summary" block plus every phase's metrics
Exit status 0 only if every hand-off is continuous, every result passes the
contract checks and no solver failed.
"""

import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from mission import datafile  # noqa: E402
from mission.full_run import build_datafile, run_full_mission  # noqa: E402


def main(argv):
    out = Path(next((a.split("=", 1)[1] for a in argv if a.startswith("--out=")), ROOT / "results" / "mission.json.gz"))
    t0 = time.time()
    run = run_full_mission()
    wall = time.time() - t0
    print(f"full chain: ok={run.ok} problems={run.problems} solver failures={run.solver_failures} ({wall:.0f} s)")
    doc = build_datafile(run, wall_time_s=wall)
    datafile.write(doc, out)
    summary = dict(doc["summary"])
    summary["metrics"] = {p["phase_id"]: p["metrics"] for p in doc["phases"]}
    summary["solver_logs"] = {p["phase_id"]: p["solver_log"] for p in doc["phases"]}
    summary["git_commit"] = doc["meta"]["git_commit"]
    path = out.with_name("mission_summary.json")
    path.write_text(json.dumps(summary, indent=1))
    print(f"wrote {out} ({out.stat().st_size / 1e6:.1f} MB), {path}")
    return 0 if run.ok and not any(run.solver_failures.values()) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
