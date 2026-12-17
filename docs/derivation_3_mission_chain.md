# Mission Phase 3: full chain, powered-descent adapter, data file and report

Code: `mission/full_run.py`, `mission/phases/descent_adapter.py`, `scripts/run_mission.py`,
`scripts/make_mission_report.py`, `scripts/investigate_tli_plane.py`. Tests:
`tests/test_mission_3_chain.py`. Report: `report/mission/index.md`. Conventions: `docs/CONVENTIONS.md`
(ECI, MCI, MCMF and the landing frame L). Assumptions: `docs/ASSUMPTIONS.md` "Mission 3" (P1-P6).

## 1. Chain

The 14 phases of `docs/MISSION_CONTRACT.md` run in order through `mission.runner.run_mission`, starting
from `reference.pad_state()` (historical pad position and ground-ignition weights). Each phase starts
from exactly the previous phase's end state. No other reference start state is used: the constructed
`touchdown_state()` and `tei_cutoff_state()` that phases 2B and 2A used for parallel development are
replaced by the chained states. All phase options are left at their defaults (no tuning in Phase 3).

The runner checks every result against the contract and records the continuity error at each boundary;
`scripts/run_mission.py` exits non-zero if any boundary is discontinuous, any result violates the
contract, or any targeting solve reports a status other than converged/optimal.

## 2. Powered-descent adapter (`descent_adapter.py`)

The adapter flies the existing `descent/` simulator and the reconstructed P63/P64 guidance
(`docs/apollo_guidance.md`) from the chained PDI state. Steps:

1. **Site frame.** Site latitude φ and longitude λ from SP-4029 (`reference.site_deg`); approach azimuth
   ψ = heading, at the site, of the great circle traced by the LM's orbit plane in MCMF
   (`predescent.approach_azimuth_rad`). Frame L has x = cos ψ n̂ + sin ψ ê, z = û (site up), y = z × x
   (`frames.landing_frame_matrix`, matching `descent/gravity.moon_rotation_in_L`).
2. **State conversion.** `frames.eci_to_landing`:
   r_MCI = r_ECI - r_Moon(t), v_MCI = v_ECI - v_Moon(t);
   r_MCMF = C(t) r_MCI, v_MCMF = C(t) (v_MCI - ω × r_MCI) (C from the IAU rotation model);
   r_L = Cᴸᵀ r_MCMF - (0, 0, R_MOON), v_L = Cᴸᵀ v_MCMF.
   The inverse (`landing_to_eci`) is applied to every recorded sample at its own GET. Round trip
   ECI → L → ECI is exact to 1 mm / 1 µm/s (test).
3. **Gravity in L.** The descent simulator's `SphericalMoonGravity` with the Moon's spin vector
   ω_L = Cᴸᵀ ω_MCMF(t_PDI), i.e. the IAU rotation at PDI expressed in L, held constant over the descent.
   Acceleration a = -μ p/|p|³ - 2 ω × v - ω × (ω × p), p = r - (0, 0, -R_MOON) (`descent/gravity.py`).
   No Earth or Sun terms. Model error: an unpowered 60 s coast from the chained PDI state differs from the
   mission's Moon-centred n-body model by 3.4 cm (metric `model_mismatch_60s_coast_m`).
4. **Vehicle.** Engine limits, Isp, throttle band, guidance period (2 s) and RK4 step (0.1 s) from
   `descent/scenarios/lm_pdi_nominal.json`, unchanged; initial mass = LM mass at PDI; usable propellant =
   the LM_DS module's propellant (dry mass = LM mass - LM_DS propellant, so the ascent stage is part of
   the "dry" mass of the descent problem).
5. **Targets.** Designed once with `apollo_targets_for_scenario` on the *nominal* PDI state (the scenario
   file's curvilinear block: 480 km uprange, 15,240 m, 1,690 m/s horizontal, 0 vertical) with the same
   gravity and mass, then held fixed while the guidance flies the actual state. This mirrors the flight
   practice of loading precomputed targets; the chained PDI state is 262 m and 11.5 m/s from that
   nominal (metrics `pdi_state_diff_from_nominal_*`).
6. **Outputs.** End state: LM at touchdown (ECI), LM_DS propellant reduced by the propellant used; CSM
   coasted over the same interval with the mission's lunar n-body model (10 s RK4). One `Burn` record
   (sensed Δv = Σ |T|/m Δt over the RK4 steps). Simulated events: PDI, throttle-mode changes, high gate
   (P64), low gate (P66-like), touchdown. Segment channels: see `docs/MISSION_DATA_FORMAT.md`.

## 3. Data file (schema 1.1)

`mission.full_run.build_datafile` calls `datafile.build` and adds two optional items (minor version
bump 1.0 → 1.1, `docs/MISSION_DATA_FORMAT.md`): Earth-rotation and Moon-orientation samples in `bodies`
for drawing, and a `summary` block (phase spans, burn table with historical counterparts, hand-off table,
target errors, solver counts). Historical propellant per burn is the difference of SP-4029 printed
weights (`full_run.HIST_MASS_KEYS`); where SP-4029 prints no weight pair the value is `null`.

## 4. Report

`scripts/make_mission_report.py` reads only the data file and writes `report/mission/index.md` (from
`index_template.md`), `meta.json` (same contract as `report/meta.json`, checked by
`descent.reporting.validate_meta`), `results.json` and eight figures. Event-timing pairs and the curated
comparison table are defined in the script (`EVENT_PAIRS`, `comparisons`). The findings prose in the
template was written from the run at the commit stated in the report; regenerate and re-read it if
the models change.

## 5. TLI out-of-plane investigation

See report finding F1. `scripts/investigate_tli_plane.py` prints the orbit planes using the AS-506
evaluation-report convention (descending node measured eastward from the launch-site meridian at GET 0;
the agreement at insertion, 123.06° vs 123.088°, confirms the convention reading) and re-solves the
impulsive TLI design without the evasive maneuver and with the out-of-plane Δv forced to zero.

## 6. Runtime

Full chain 284 s wall time on the 2-core container (launch to PDI about 140 s; touchdown to splashdown
about 135 s, most of it the liftoff planner and the TEI/MCC targeting); report 15 s; fast Phase 3 tests
10 s; full-chain test (`MISSION_FULL=1`) about 5 minutes.
