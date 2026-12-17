"""Dispersion Monte Carlo with matched seeds; writes results/monte_carlo.json and
results/mc_trajectories.json.gz.

Usage:
    python3 scripts/run_monte_carlo.py [--trials=100] [--base-seed=20261217]
        [--workers=4] [--methods=baseline,apollo_band,apollo_noband,convex,convex_reserve]
        [--scenario=lm_pdi_nominal]

Trial i of every method flies the same dispersed truth, drawn from
numpy.random.default_rng([base_seed, i]) (descent/dispersions.py); the seed
pair of every trial is logged. Work items (method, trial) are spread over a
process pool; the result does not depend on the number of workers. A run
that raises is recorded with its error and counted, not dropped.
"""

import gzip
import json
import multiprocessing as mp
import os
import sys
import time
from dataclasses import asdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from descent.comparison import METHODS, fly_trial, nominal_setup  # noqa: E402
from descent.dispersions import DEFAULT_SIGMAS  # noqa: E402
from scripts.run_nominal import git_hash  # noqa: E402

# Expected cost ordering, so the slow convex items start first (better load balance).
_COST = {"convex": 0, "convex_reserve": 0, "apollo_band": 1, "apollo_noband": 1, "baseline": 2}


def parse_args(argv):
    opts = {"trials": 100, "base-seed": 20261217, "workers": min(4, os.cpu_count() or 1),
            "methods": ",".join(METHODS), "scenario": "lm_pdi_nominal"}
    for a in argv[1:]:
        key, _, value = a.lstrip("-").partition("=")
        if key not in opts:
            raise SystemExit(f"unknown option {a}")
        opts[key] = type(opts[key])(value)
    return opts


def main(argv):
    o = parse_args(argv)
    methods = o["methods"].split(",")
    nominal, _ = nominal_setup(o["scenario"])
    items = [(m, o["scenario"], o["base-seed"], i, DEFAULT_SIGMAS, True)
             for m in methods for i in range(o["trials"])]
    items.sort(key=lambda it: (_COST.get(it[0], 9), it[3]))
    start = time.perf_counter()
    results = []
    with mp.Pool(o["workers"]) as pool:
        for k, res in enumerate(pool.imap_unordered(fly_trial, items, chunksize=1), 1):
            results.append(res)
            if k % 20 == 0 or k == len(items):
                print(f"{k}/{len(items)} done, {time.perf_counter() - start:.0f} s", file=sys.stderr)
    wall = time.perf_counter() - start
    results.sort(key=lambda r: (methods.index(r["method"]), r["trial"]))

    trajectories = {m: {} for m in methods}
    for r in results:
        traj = r.pop("trajectory", None)
        if traj is not None:
            trajectories[r["method"]][str(r["trial"])] = traj

    out = {
        "scenario": o["scenario"], "scenario_sha256": nominal.file_sha256,
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "git_hash": git_hash(),
        "base_seed": o["base-seed"], "n_trials": o["trials"], "methods": methods,
        "seed_rule": "numpy.random.default_rng([base_seed, trial])",
        "sigmas": asdict(DEFAULT_SIGMAS),
        "workers": o["workers"], "cpu_count": os.cpu_count(), "wall_time_s": wall,
        "runs": results,
    }
    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "results" / "monte_carlo.json").write_text(json.dumps(out, indent=1, default=float))
    with gzip.open(ROOT / "results" / "mc_trajectories.json.gz", "wt") as f:
        json.dump(trajectories, f, separators=(",", ":"))
    n_err = sum(r["error"] is not None for r in results)
    print(f"wrote results/monte_carlo.json and results/mc_trajectories.json.gz "
          f"({len(results)} runs, {n_err} errors, {wall:.0f} s wall)", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv)
