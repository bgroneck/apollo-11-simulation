"""Fly the convex (lossless-convexification) guidance on a scenario and print metrics as JSON.

Usage: python scripts/run_convex.py [scenario_name] [--pointing-deg=VALUE]
(default scenario: lm_pdi_nominal; no pointing constraint)

Besides the shared metrics, prints the solver statistics (number of solves,
statuses, fallback updates) and the time-to-go chosen at the first update.
"""

import json
import sys
from dataclasses import asdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from descent.guidance.convex import convex_from_scenario  # noqa: E402
from descent.guidance.convex_problem import SOLVER, SOLVER_OPTS  # noqa: E402
from descent.metrics import compute_metrics  # noqa: E402
from descent.scenarios import load_scenario  # noqa: E402
from descent.sim import run_scenario  # noqa: E402


def main(argv):
    names = [a for a in argv[1:] if not a.startswith("--")]
    pointing = None
    for a in argv[1:]:
        if a.startswith("--pointing-deg="):
            pointing = float(a.split("=", 1)[1])
    scenario = load_scenario(names[0] if names else "lm_pdi_nominal")
    guidance = convex_from_scenario(scenario, pointing_max_deg=pointing)
    result = run_scenario(guidance, scenario)
    first = guidance.log[0]
    out = {
        "scenario": scenario.name,
        "scenario_sha256": scenario.file_sha256,
        "guidance": "ConvexGuidance (lossless-convexification minimum-fuel SOCP, re-solved each update)",
        "solver": {"name": SOLVER, "options": SOLVER_OPTS},
        "tuning": asdict(guidance.tuning),
        "pointing_max_deg": pointing,
        "first_plan": {"tgo_s": first.tgo, "fuel_kg": first.plan_fuel_kg, "solves": first.n_solves},
        "solver_stats": guidance.stats,
        "metrics": compute_metrics(result, scenario),
    }
    print(json.dumps(out, indent=2, default=float))


if __name__ == "__main__":
    main(sys.argv)
