"""Fly every method once on the nominal scenario and write results/nominal.json.

Usage: python3 scripts/run_nominal.py [scenario_name]   (default lm_pdi_nominal)

Deterministic (no randomness). Output: per method, the shared metrics, the
Phase 3 margin metrics, convex solver statistics, wall time, and time
histories at the guidance update times (descent/comparison.py).
"""

import json
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from descent.comparison import LABELS, METHODS, fly, nominal_setup  # noqa: E402


def git_hash():
    """Current commit hash plus '-dirty' if the working tree has changes ('unknown' outside git)."""
    try:
        h = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
        dirty = subprocess.call(["git", "diff", "--quiet", "HEAD", "--", "descent", "scripts"], cwd=ROOT)
        return h + ("-dirty" if dirty else "")
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def main(argv):
    name = argv[1] if len(argv) > 1 else "lm_pdi_nominal"
    nominal, targets = nominal_setup(name)
    runs = {}
    for method in METHODS:
        runs[method] = fly(method, name, keep_trajectory=True)
        runs[method]["label"] = LABELS[method]
        print(f"{method}: {runs[method]['metrics']['propellant_used_kg']:.1f} kg, "
              f"{runs[method]['wall_time_s']:.1f} s wall", file=sys.stderr)
    out = {
        "scenario": name, "scenario_sha256": nominal.file_sha256,
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "git_hash": git_hash(),
        "glide_slope_deg": nominal.glide_slope_deg, "glide_slope_range_m": nominal.glide_slope_range_m,
        "max_thrust_N": nominal.vehicle.max_thrust_N, "isp_s": nominal.vehicle.isp_s,
        "initial_mass_kg": nominal.m0_kg, "dry_mass_kg": nominal.vehicle.dry_mass_kg, "min_throttle": nominal.vehicle.min_throttle,
        "forbidden_throttle_band": list(nominal.vehicle.forbidden_throttle_band or []),
        "apollo_high_gate_m": list(targets.design.high_gate_position_m),
        "runs": runs,
    }
    path = ROOT / "results" / "nominal.json"
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out, indent=1, default=float))
    print(f"wrote {path.relative_to(ROOT)}", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv)
