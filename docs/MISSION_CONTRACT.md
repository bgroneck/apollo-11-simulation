# Mission phase interface and hand-off contract

This is the contract between the mission framework (`mission/`, Phase 1)
and the phase implementations built in parallel by threads 2A, 2B and 2C
and chained in Phase 3. Code: `mission/contract.py`, `mission/runner.py`,
`mission/phasekit.py`. Frames, time and equations: `docs/CONVENTIONS.md`
("Mission conventions"). Data file: `docs/MISSION_DATA_FORMAT.md`.

## 1. Phase interface

```python
class SomePhase:
    phase_id = "translunar_coast"          # one of contract.PHASE_IDS
    def run(self, start: HandoffState, ctx: MissionContext) -> PhaseResult: ...
```

- `start` is the previous phase's `result.end` (or a reference start state).
- `ctx.reference` is the historical reference (`mission.reference`), and
  `ctx.options(phase_id)` the phase's options dict. Options and their
  defaults are documented in the phase's derivation doc.
- A phase is deterministic: no randomness (no Monte Carlo in this project,
  docs/ASSUMPTIONS.md M12).

## 2. Data types (`mission/contract.py`)

| Type | Contents |
|---|---|
| `Module(name, dry_kg, propellant_kg)` | one mass element; names in `contract.MODULES` |
| `VehicleState(name, get_s, r_m, v_mps, modules)` | one vehicle at one GET, ECI; `mass_kg` = sum of modules |
| `HandoffState(get_s, vehicles, primary)` | all tracked vehicles at one GET; `primary` = the vehicle the crew is in |
| `Burn` | one maneuver: ignition/cutoff GET, m0, mf, Isp, Δv ideal and achieved, guidance name, `reference_key` into `apollo11_reference.json` "maneuvers" |
| `TrajectorySegment` | samples of one vehicle: `t_s`, `r_m`, `v_mps` (ECI), `mass_kg`, `guidance` {name: {unit, values}}, optional `local` frames |
| `Event` | `get_s`, `name`, `phase`, `kind` ("historical" or "simulated"), description, source, vehicle, data |
| `PhaseResult` | `phase_id`, `start`, `end`, `segments`, `burns`, `events`, `metrics` (units in key names), `solver_log`, `notes` |

## 3. Rules

1. Hand-off states are in **ECI** (m, m/s) with masses in kg, all vehicles at
   the hand-off GET.
2. `result.start` is the state the phase was given (`validate_result` checks).
3. `result.end.get_s >= result.start.get_s`.
4. The next phase starts from exactly the previous end. Continuity
   tolerances (`CONTINUITY_TOL`): 1 mm, 1 µm/s, 1 mg, 1 µs. The runner
   records the continuity error at every boundary; with ECI hand-offs it
   is exactly zero unless a phase alters its input.
5. Vehicles are created, joined, split or dropped **inside** phases only
   (staging, separation, docking, jettison) and each change is a simulated
   `Event`. Vehicle names come from `contract.VEHICLES`.
6. Every targeting solve or optimization appends to `solver_log` a dict
   with at least `name` and `status`. Any status other than "converged" or
   "optimal" is counted as a failure (`runner` reports per phase); a phase
   must not hide a failed solve by falling back silently.
7. Every burn is recorded as a `Burn`; propellant and Δv budgets in the
   report are computed from these records only.
8. Historical and simulated content are kept apart: historical events come
   only from `mission/data/apollo11_events.json` (sourced), simulated events
   only from phase results.
9. A phase returns new objects; it never edits its input or another
   phase's output.

## 4. Phases, owners and boundaries

| # | phase_id | Owner | Starts at | Ends at | Vehicles at end |
|---|---|---|---|---|---|
| 1 | `launch_ascent` | 2A | GET 0 on the pad | Earth orbit insertion | SATURN |
| 2 | `earth_parking_orbit` | 2A | insertion | TLI ignition | SATURN |
| 3 | `tli` | 2A | TLI ignition | TLI cutoff | SATURN |
| 4 | `translunar_coast` | 2A | TLI cutoff | LOI-1 ignition (T&D, S-IVB separation, MCCs inside) | CSM_LM (S-IVB optional) |
| 5 | `lunar_orbit_insertion` | 2A | LOI-1 ignition | LOI-2 cutoff | CSM_LM |
| 6 | `lunar_orbit_predescent` | 2A | LOI-2 cutoff | PDI (undocking, separation, DOI inside) | CSM, LM |
| 7 | `powered_descent` | 3 | PDI | touchdown (existing `descent/` + Apollo P63/P64 law) | CSM, LM |
| 8 | `lunar_surface` | 2B | touchdown | LM liftoff (LM held fixed on the surface, CSM coasts) | CSM, LM |
| 9 | `lm_ascent` | 2B | liftoff | LM orbit insertion (descent stage left behind) | CSM, LM_AS |
| 10 | `rendezvous` | 2B | insertion | docking (CSI, CDH, TPI, MCCs, braking) | CSM_LM_AS |
| 11 | `lunar_orbit_postdocking` | 2B | docking | TEI ignition (LM jettison, separation) | CSM |
| 12 | `tei` | 2B | TEI ignition | TEI cutoff | CSM |
| 13 | `transearth_coast` | 2A | TEI cutoff | entry interface (MCCs, CM/SM separation inside) | CM |
| 14 | `entry` | 2C | entry interface (400,000 ft) | splashdown (drogue/main events inside) | CM |

Notes:
- `transearth_coast` belongs to 2A because it shares the n-body coast and
  midcourse-correction machinery with the translunar coast. 2B's TEI
  targeting may call that machinery read-only once 2A merges; until then
  2B targets the entry-interface conditions with `mission.propagate` and
  `mission.targeting` directly.
- `powered_descent` is chained in Phase 3 with an adapter that converts the
  LM's ECI state at PDI to frame L (`frames.eci_to_landing`) and builds a
  descent scenario for the Apollo 11 site (latitude 0.674°, longitude
  23.473°, approach azimuth from the LM's ground track), and converts the
  touchdown state back with `frames.landing_to_eci`. The CSM coasts in MCI
  over the same interval.

## 5. Reference start states (for parallel development)

`mission/reference.py` provides states at the boundaries where each thread
starts, so no thread waits on another:

| Function | Used by | Historical or constructed |
|---|---|---|
| `pad_state()` | 2A start | Historical site (SP-4029 liftoff row) and ground-ignition weights |
| `eoi_state()` | 2A check of its ascent | Historical position/velocity (SP-4029); S-IVB propellant a placeholder |
| `touchdown_state()` | 2B start | LM at the historical site and landing weight; **CSM orbit constructed** (circular, overhead at touchdown) |
| `tei_cutoff_state()` | 2A transearth coast development | **Constructed**: historical entry state coasted back to TEI cutoff |
| `entry_interface_state()` | 2C start | Historical BET state (70-FM-30) and CM entry weight (SP-4029) |

In Phase 3 all of these are replaced by the chained states.

## 6. Hand-off errors and budgets (reported per phase)

Two different "hand-off errors" are reported, and must not be confused:

- **Continuity error** (numerical): difference between one phase's end and
  the next phase's start. Expected zero (rule 4); non-zero only where a
  frame conversion happens inside the chain (descent adapter), and then
  reported with its cause.
- **Targeting error** (physical): achieved boundary quantities minus the
  target, e.g. parking-orbit apsides and inclination, perilune altitude at
  LOI, PDI state, LM insertion orbit, entry-interface flight-path angle and
  speed, splashdown miss. Each phase defines its targets in its derivation
  doc and puts the errors in `metrics` (keys `target_error_<quantity>_<unit>`),
  and compares with the historical values in `apollo11_reference.json`.

Budgets: per burn, `Burn.propellant_kg`, `dv_ideal_mps`, `dv_achieved_mps`,
duration; compared with the reference maneuver (`reference_key`), whose
SP-4029 Δv is in ft/s (`reference.maneuver(key)` converts to m/s).

## 7. File ownership (to avoid collisions between parallel threads)

| Thread | Creates / edits |
|---|---|
| 2A | `mission/phases/launch.py`, `parking_orbit.py`, `tli.py`, `coast.py` (TLC and TEC, MCCs), `loi.py`, `predescent.py`; `docs/derivation_2A_*.md`; `tests/test_mission_2a_*.py` |
| 2B | `mission/phases/surface.py`, `lm_ascent.py`, `rendezvous.py`, `postdocking.py`, `tei.py`; `docs/derivation_2B_*.md`; `tests/test_mission_2b_*.py` |
| 2C | `mission/phases/entry.py` (and e.g. `mission/atmosphere.py`, `mission/aero.py`); `docs/derivation_2C_*.md`; `tests/test_mission_2c_*.py` |
| 3 | `mission/phases/descent_adapter.py`, `mission/full_run.py`, `scripts/run_mission.py`, `report/mission/` |

Shared files (`mission/*.py` outside `phases/`, `mission/data/*`,
`docs/CONVENTIONS.md`, `docs/MISSION_CONTRACT.md`) change only for a bug
fix, in its own small commit, stated in the PR. `docs/SOURCES.md`,
`docs/ASSUMPTIONS.md` and `README.md` are appended to in a section per
thread (headings "Mission 2A", "Mission 2B", "Mission 2C") so merges do
not conflict line by line.

## 8. Running a chain

```python
from mission.contract import MissionContext
from mission.reference import pad_state
from mission.runner import run_mission
from mission import datafile, reference

run = run_mission([...phases in order...], pad_state(), MissionContext(reference=reference))
assert run.ok, (run.problems, run.handoffs)
datafile.write(datafile.build(run, reference.raw()), "results/mission.json.gz")
```
