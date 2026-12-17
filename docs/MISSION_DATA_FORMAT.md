# Mission data file format (schema `apollo-mission-data`, version 1.0)

Written by `mission/datafile.py` (`build`, `write`), read by `read`, which
checks the schema name and major version. JSON, optionally gzip
(`.json.gz`). The walkthrough (`interactive/mission.html`, mission Phase 4)
is generated from this file only; it does not run the simulation.

Version rule: renaming or removing a field, or changing a unit, increments
the major version; adding an optional field increments the minor version.

## Top level

| Key | Type | Contents |
|---|---|---|
| `schema` | object | `{"name": "apollo-mission-data", "version": "1.0"}` |
| `meta` | object | `generator`, `git_commit`, `created_utc`, `epoch` (GET 0 = 1969-07-16T13:32:00Z), `frames`, `units` |
| `phases` | array | one object per phase, in mission order (below) |
| `events` | object | `historical`: array of Event; `simulated`: array of Event |
| `handoffs` | array | `{from, to, continuity, ok}` per boundary; `continuity` = `contract.continuity_errors` output |
| `bodies` | object | `t_s` (GET, every 1800 s), `moon_r_m` and `sun_r_m` (ECI) for drawing |
| `reference` | object | `mission/data/apollo11_reference.json` as loaded (source units) |

## Phase object

| Key | Unit | Contents |
|---|---|---|
| `phase_id`, `owner`, `title` | | from `contract.PHASES` |
| `get_start_s`, `get_end_s` | s | GET span |
| `start`, `end` | | `HandoffState.to_dict()`: `{get_s, primary, vehicles: {name: {name, get_s, r_m, v_mps, mass_kg, modules: [{name, dry_kg, propellant_kg}]}}}` |
| `burns` | | `Burn.to_dict()`: `name, vehicle, engine, get_ignition_s, get_cutoff_s, duration_s, m0_kg, mf_kg, propellant_kg, isp_s, dv_ideal_mps, dv_achieved_mps, guidance, reference_key` |
| `metrics` | per key | scalars, unit in the key name |
| `solver_log` | | list of `{name, status, ...}` |
| `notes` | | text |
| `segments` | | list of `{vehicle, t_s, r_m, v_mps, mass_kg, guidance, local}`; `r_m`/`v_mps` are N×3 ECI; `guidance` = `{name: {unit, values (N)}}`; `local` = `{frame: {r_m, v_mps}}` |

Rounding on write: times 1 ms, positions 0.1 m, velocities 1 mm/s, masses
1 g. NaN and infinity are written as `null`.

## Event object

`{get_s, name, phase, kind, description, source, vehicle, data}`.
`kind` is `"historical"` (from sources; `source` is an id in
`reference.sources`) or `"simulated"` (this project's run). The walkthrough
must label the two differently.
