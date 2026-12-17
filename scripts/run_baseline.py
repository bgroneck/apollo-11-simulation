"""Fly the baseline guidance on a scenario and print its metrics as JSON.

Usage: python scripts/run_baseline.py [scenario_name]   (default: lm_pdi_nominal)
"""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from descent.guidance.baseline import BASELINE_TUNING, baseline_from_scenario  # noqa: E402
from descent.metrics import compute_metrics  # noqa: E402
from descent.scenarios import load_scenario  # noqa: E402
from descent.sim import run_scenario  # noqa: E402


def main(argv):
    scenario = load_scenario(argv[1] if len(argv) > 1 else "lm_pdi_nominal")
    result = run_scenario(baseline_from_scenario(scenario), scenario)
    out = {
        "scenario": scenario.name,
        "scenario_sha256": scenario.file_sha256,
        "guidance": "VelocityFieldGuidance (baseline)",
        "tuning": BASELINE_TUNING,
        "metrics": compute_metrics(result, scenario),
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main(sys.argv)
