"""Fly the Apollo-style guidance on a scenario and print targets, phase events, and metrics as JSON.

Usage: python scripts/run_apollo.py [scenario_name] [--no-band-avoid]
(default scenario: lm_pdi_nominal; the forbidden throttle band is avoided by default)
"""

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from descent.guidance.apollo import apollo_from_scenario  # noqa: E402
from descent.metrics import compute_metrics  # noqa: E402
from descent.scenarios import load_scenario  # noqa: E402
from descent.sim import run_scenario  # noqa: E402


def phase_events(guidance, result, gravity_model):
    """First update of each phase and each throttle-mode change, with altitude (m) and state."""
    log, events = guidance.log, []
    for i, t in enumerate(log["t"]):
        for key in ("phase", "mode"):
            if i == 0 or log[key][i] != log[key][i - 1]:
                k = int(np.argmin(np.abs(result.t - t)))
                x = result.states[k]
                events.append({"t_s": t, key: log[key][i], "altitude_m": round(gravity_model.altitude(x[0:3]), 1),
                               "position_m": np.round(x[0:3], 1).tolist(),
                               "velocity_mps": np.round(x[3:6], 2).tolist(), "mass_kg": round(x[6], 1)})
    return events


def main(argv):
    names = [a for a in argv[1:] if not a.startswith("--")]
    scenario = load_scenario(names[0] if names else "lm_pdi_nominal")
    avoid_band = "--no-band-avoid" not in argv
    guidance = apollo_from_scenario(scenario, avoid_band=avoid_band)
    result = run_scenario(guidance, scenario)
    t = guidance.targets
    out = {
        "scenario": scenario.name,
        "scenario_sha256": scenario.file_sha256,
        "guidance": "ApolloGuidance (reconstructed P63/P64 quadratic guidance + terminal descent)",
        "avoid_band": avoid_band,
        "design": {k: v for k, v in vars(t.design).items()},
        "braking_T0_s": t.braking_T0_s,
        "targets": {"braking": t.braking.to_dict(), "approach": t.approach.to_dict()},
        "events": phase_events(guidance, result, scenario.gravity_model),
        "metrics": compute_metrics(result, scenario),
    }
    print(json.dumps(out, indent=2, default=float))


if __name__ == "__main__":
    main(sys.argv)
