# Apollo descent guidance vs. convex powered-descent guidance

Work in progress. Phase 1 provides the shared simulation core: 3-DOF
point-mass dynamics, an RK4 closed-loop simulator, a vehicle model,
metrics, JSON scenarios, and a trivial baseline guidance law. The Apollo
(P63/P64) and convex guidance laws and the comparison report come in later
phases.

## Setup and run (from a clean checkout)

```bash
python3 -m pip install -r requirements.txt   # numpy, pytest
python3 -m pytest -q                         # run all tests
python3 scripts/run_baseline.py              # fly the baseline on lm_pdi_nominal, print metrics JSON
```

## Layout

- `descent/dynamics.py`: equations of motion, RK4 step
- `descent/gravity.py`: spherical rotating Moon (baseline) and uniform gravity (tests)
- `descent/vehicle.py`: engine limits, Isp, dry mass
- `descent/sim.py`: closed-loop simulator for any `command(t, state) -> thrust` guidance
- `descent/metrics.py`: metric definitions
- `descent/scenarios/`: JSON scenarios and loader
- `descent/guidance/baseline.py`: trivial baseline guidance
- `docs/`: `CONVENTIONS.md` (frames, units, metric definitions),
  `ASSUMPTIONS.md`, `SOURCES.md` (including all UNVERIFIED values)

## Limitations (Phase 1)

All vehicle and scenario numbers are UNVERIFIED placeholders (see
`docs/SOURCES.md`). Gravity is a point-mass spherical Moon (no mascons or
terrain). See `docs/ASSUMPTIONS.md` for the full list.
