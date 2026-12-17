# Apollo descent guidance vs. convex powered-descent guidance

Work in progress. Phase 1 provides the shared simulation core: 3-DOF
point-mass dynamics, an RK4 closed-loop simulator, a vehicle model,
metrics, JSON scenarios, and a trivial baseline guidance law. Phase 2A adds
a reconstructed Apollo braking/approach guidance (target-referenced quartic
guidance, `docs/apollo_guidance.md`). Phase 2B adds a convex
(lossless-convexification) minimum-fuel guidance re-solved every guidance
cycle (`docs/convex_guidance.md`). The comparison report comes in Phase 3.

## Setup and run (from a clean checkout)

```bash
python3 -m pip install -r requirements.txt   # numpy, scipy, cvxpy, clarabel, pytest
python3 -m pytest -q                         # run all tests
python3 scripts/run_baseline.py              # fly the baseline on lm_pdi_nominal, print metrics JSON
python3 scripts/run_apollo.py                # fly the Apollo-style guidance, print targets, events, metrics JSON
python3 scripts/run_convex.py                # fly the convex guidance (about 20 s), print solver stats and metrics JSON
```

## Layout

- `descent/dynamics.py`: equations of motion, RK4 step
- `descent/gravity.py`: spherical rotating Moon (baseline) and uniform gravity (tests)
- `descent/vehicle.py`: engine limits, Isp, dry mass
- `descent/sim.py`: closed-loop simulator for any `command(t, state) -> thrust` guidance
- `descent/metrics.py`: metric definitions
- `descent/scenarios/`: JSON scenarios and loader
- `descent/guidance/baseline.py`: trivial baseline guidance
- `descent/guidance/apollo.py`, `apollo_targets.py`: Apollo-style P63/P64 guidance and its target design
- `descent/guidance/convex_problem.py`, `convex.py`: convex minimum-fuel SOCP and the closed-loop law
- `docs/`: `CONVENTIONS.md` (frames, units, metric definitions),
  `ASSUMPTIONS.md`, `SOURCES.md` (including all UNVERIFIED values),
  `apollo_guidance.md` (derivation of the Apollo-style law),
  `convex_guidance.md` (derivation of the convex law)

## Limitations (Phase 1)

All vehicle and scenario numbers are UNVERIFIED placeholders (see
`docs/SOURCES.md`). Gravity is a point-mass spherical Moon (no mascons or
terrain). See `docs/ASSUMPTIONS.md` for the full list.
