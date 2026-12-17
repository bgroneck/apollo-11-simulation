# Mission data file format (schema `apollo-mission-data`, version 1.1)

Written by `mission/datafile.py` (`build`, `write`), read by `read`, which
checks the schema name and major version. JSON, optionally gzip
(`.json.gz`). The walkthrough (`interactive/mission.html`, mission Phase 4)
is generated from this file only; it does not run the simulation.

Version rule: renaming or removing a field, or changing a unit, increments
the major version; adding an optional field increments the minor version.

## Top level

| Key | Type | Contents |
|---|---|---|
| `schema` | object | `{"name": "apollo-mission-data", "version": "1.1"}` |
| `meta` | object | `generator`, `git_commit`, `created_utc`, `epoch` (GET 0 = 1969-07-16T13:32:00Z), `frames`, `units` |
| `phases` | array | one object per phase, in mission order (below) |
| `events` | object | `historical`: array of Event; `simulated`: array of Event |
| `handoffs` | array | `{from, to, continuity, ok}` per boundary; `continuity` = `contract.continuity_errors` output |
| `bodies` | object | `t_s` (GET, every 1800 s), `moon_r_m` and `sun_r_m` (ECI) for drawing; v1.1 adds `earth_rotation_angle_rad` (angle of the ECEF x axis from ECI x about the pole, for spinning a globe; ignores polar motion and the pole's tilt from ECI z) and `moon_mci_to_mcmf` (row-major 3×3 MCI→MCMF matrix) at the same times |
| `reference` | object | `mission/data/apollo11_reference.json` as loaded (source units) |
| `summary` | object | v1.1, optional; written by `mission.full_run.build_datafile`: `ok`, `problems`, `solver_failures`, `phases` (per phase: GET span, historical event span, end vehicles and masses, `target_errors`, solver counts), `burns` (per burn: simulated and historical ignition GET, duration, Δv, propellant; `null` where SP-4029 has no value), `handoffs` (max continuity error per boundary), `wall_time_s`, `site` |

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

## Version history

- 1.0: Phase 1 framework.
- 1.1 (mission Phase 3): optional `summary` block and `bodies` orientation
  samples added. Readers of 1.0 files keep working (minor version).

## Channels useful to the walkthrough (full chain, v1.1)

`segments[].guidance` holds per-sample guidance and navigation quantities;
units are in each channel's `unit` string. Main ones: launch and TLI
(`launch.py`: `thrust_elevation_deg`, `thrust_heading_deg`, `altitude_m`,
`dynamic_pressure_Pa`, `mach`), powered descent
(`descent_adapter.py`: `throttle`, `throttle_demand`,
`thrust_pitch_from_vertical_deg`, `program_code` 0/1/2 = P63/P64/P66-like,
`time_to_go_s`, `altitude_m`, `range_to_site_m`, `vertical_speed_mps`,
`horizontal_speed_mps`, `throttle_mode_hi`; `local.L` = frame L), LM ascent
(`altitude_m`, velocities, pitch, time-to-go), rendezvous (`range_m`,
`range_rate_mps`, `elevation_angle_deg`, `thrust_N`), entry (`bank_deg`,
`bank_cmd_deg`, `ld_cmd`, `load_g`, `program`, `altitude_m`,
`range_to_target_m`, `crossrange_m`).
