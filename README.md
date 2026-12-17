# Apollo descent guidance vs. convex powered-descent guidance

A simulation study that flies a reconstructed Apollo-style lunar descent
guidance law (target-referenced polynomial guidance for the braking and
approach phases, after Klumpp) and a modern convex-optimization
(lossless-convexification, minimum-fuel) guidance law in closed loop on the
same LM-like vehicle, scenario and constraints, and compares propellant,
accuracy, touchdown conditions and margins, nominally and under dispersions.

Results: [`report/index.md`](report/index.md) (with `report/meta.json`,
`report/stats.json`, `report/figures/`). Interactive viewer:
[`interactive/index.html`](interactive/index.html), a single self-contained
file (open it in a browser; it makes no network requests).

No primary source documents were available: the Apollo-style law is a
reconstruction with designed targets, and every vehicle and scenario number
is an UNVERIFIED placeholder (`docs/SOURCES.md`).

## Run everything from a clean checkout

```bash
python3 -m pip install -r requirements.txt   # numpy, scipy, cvxpy, clarabel, matplotlib, pytest
python3 -m pytest -q                         # all tests (about 35 s)
python3 scripts/run_nominal.py               # nominal run of every method -> results/nominal.json (about 30 s)
python3 scripts/run_monte_carlo.py --trials=100   # matched-seed Monte Carlo -> results/ (about 15 min, 4 workers)
python3 scripts/make_report.py               # report/ and interactive/index.html from results/
```

`run_monte_carlo.py` options: `--trials=N`, `--base-seed=S` (default
20261217), `--workers=W` (default min(4, CPU count)), `--methods=a,b,...`.
Runtime scales with the convex law, about 13 s of CPU per run on the
development container; 1000 trials of all five methods would take roughly
2.5 h with 4 workers. `results/mc_trajectories.json.gz` (about 4 MB) is not
committed; it is only needed to rebuild the interactive page's Monte Carlo
cases.

Single-method runs that print metrics as JSON:

```bash
python3 scripts/run_baseline.py
python3 scripts/run_apollo.py [--no-band-avoid]
python3 scripts/run_convex.py [--pointing-deg=VALUE]
```

## Layout

- `descent/dynamics.py`: equations of motion, RK4 step
- `descent/gravity.py`: spherical rotating Moon (used everywhere) and uniform gravity (tests)
- `descent/vehicle.py`: engine limits, Isp, dry mass, thrust scale
- `descent/sim.py`: closed-loop simulator for any `command(t, state) -> thrust` guidance
- `descent/metrics.py`: shared metric definitions
- `descent/scenarios/`: JSON scenarios and loader
- `descent/guidance/`: baseline, Apollo-style (`apollo.py`, `apollo_targets.py`) and convex (`convex_problem.py`, `convex.py`) laws
- `descent/dispersions.py`: seeded Monte Carlo dispersions
- `descent/comparison.py`: method registry, margin metrics, one-run and one-trial runners
- `descent/stats.py`, `descent/reporting.py`, `descent/figures.py`, `descent/interactive.py`: statistics, tables, figures, viewer
- `scripts/`: run and report scripts (above)
- `docs/`: `CONVENTIONS.md` (frames, units, metric definitions), `ASSUMPTIONS.md`,
  `SOURCES.md` (all UNVERIFIED values), `apollo_guidance.md`, `convex_guidance.md` (derivations)

## Limitations

- No primary sources. The Apollo-style law follows the recalled structure of
  Klumpp's guidance with targets designed in this project and a simplified
  terminal descent; it is not the flight software. The size of the propellant
  difference depends on that target design.
- One scenario: one PDI state, one equatorial site, one approach direction.
- 3-DOF point mass: no attitude dynamics or thrust-pointing limits, no
  crew-visibility constraint, no terrain, no navigation errors, no landing-site
  redesignation. Both laws see the true state and gravity model; neither knows
  the true thrust or Isp under dispersions.
- The 65-92.5 % throttle band is not enforced by the simulator; the
  Apollo-style law is run with and without avoiding it, the convex law does
  not avoid it.
- Monte Carlo: 100 trials per method, dispersion sigmas are modelling choices.
  See `report/index.md` sections 6 and 7 and `docs/ASSUMPTIONS.md`.
