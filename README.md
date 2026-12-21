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

## Website

GitHub Pages serves the repository root of `main` (Settings > Pages > Deploy from
a branch, `main`, `/ (root)`) at <https://bgroneck.github.io/apollo-11-simulation/>.
`index.html` is the landing page, `_config.yml` leaves source code out of the site,
and Pages renders the Markdown reports and docs to HTML. A push to `main` updates it.

## Commit hashes in the results

The commit history was rewritten on 2026-12-21 to change commit author
addresses; file contents and results did not change. Results and reports
generated before then cite the old hashes:

| Hash in results | Commit in this repository | Used for |
|---|---|---|
| `a3a7f04` | `8ef0afa` | descent Monte Carlo, report and viewer |
| `314b2ec` | `6d7ba90` | `results/nominal.json` |
| `d4e3fd5` | `be5105f` | full mission data file, report and walkthrough |

## Run everything from a clean checkout

```bash
python3 -m pip install -r requirements.txt   # numpy, scipy, cvxpy, clarabel, matplotlib, pyerfa, pytest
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

## Apollo 11 mission, launch to splashdown: quick start

```bash
python3 -m pip install -r requirements.txt
python3 -m pytest -q                         # every test (about 2.5 min on 2 cores; MISSION_FULL=1 adds the 5 min full chain)
python3 scripts/run_mission.py               # simulate pad -> splashdown (about 5 min) -> results/mission.json.gz
python3 scripts/make_mission_report.py       # report/mission/ (per-phase results vs. history, hand-offs, budgets)
python3 scripts/make_mission_html.py         # interactive/mission.html from the data file (about 2 s)
```

- Walkthrough: open [`interactive/mission.html`](interactive/mission.html) in a browser
  (double-click; no server or network needed). See "Mission walkthrough" below.
- Lander minigame: open [`interactive/lander_game.html`](interactive/lander_game.html).
- Report: [`report/mission/index.md`](report/mission/index.md).

`results/mission.json.gz` and both HTML pages are committed, so the pages
work without running anything. After a new simulation run, regenerate the
report and the walkthrough; `tests/test_mission_html.py` fails while the
committed walkthrough is out of date with the data file.

## Full mission framework

`mission/` is the framework for a launch-to-splashdown simulation of an
Apollo 11-style mission (mission Phase 1). It provides time scales and
frames, an analytic Moon/Sun ephemeris for July 1969, restricted n-body and
conic models, a fixed-step RK4 propagator, targeting, the phase interface
and hand-off contract, the historical event timeline, and the versioned
mission data file. The phases themselves (ascent through entry) are added
by mission phases 2A-2C and chained in mission Phase 3 (below). Docs: `docs/MISSION_CONTRACT.md` (interface, owners,
hand-off rules), `docs/MISSION_DATA_FORMAT.md`, `docs/CONVENTIONS.md`
("Mission conventions"), `docs/ASSUMPTIONS.md` (M items),
`docs/SOURCES.md` ("Full mission").

```bash
python3 -m pytest -q tests/test_mission_*.py   # mission framework tests only (about 5 s)
```

Historical reference data with sources: `mission/data/apollo11_reference.json`
(trajectory rows, maneuvers, masses, sites) and
`mission/data/apollo11_events.json` (event timeline).

## Mission simulation: pad to splashdown (mission Phase 3)

All 14 phases chained from the historical pad state, each starting from the
previous phase's end. Report with per-phase results vs. history, hand-off
errors and Δv/propellant budgets: [`report/mission/index.md`](report/mission/index.md).
Derivation of the chain and the powered-descent adapter:
`docs/derivation_3_mission_chain.md`; assumptions P1-P6.

```bash
python3 scripts/run_mission.py            # full chain (about 5 min) -> results/mission.json.gz (data file, schema 1.1)
                                          #                            and results/mission_summary.json
python3 scripts/make_mission_report.py    # report/mission/ from the data file (about 15 s)
python3 -m pytest -q tests/test_mission_3_chain.py          # adapter + data-file + report tests (about 10 s)
MISSION_FULL=1 python3 -m pytest -q tests/test_mission_3_chain.py   # adds the full chain (about 5 min more)
python3 scripts/investigate_tli_plane.py  # TLI plane investigation, report finding F1 (about 3 min)
```

`results/mission.json.gz` (about 0.9 MB, committed) is the interface to the
walkthrough: trajectories of every vehicle in ECI, guidance channels,
historical and simulated events (labelled), burns, hand-offs, Moon/Sun
positions and orientations (`docs/MISSION_DATA_FORMAT.md`).

Limitations: one nominal run, no dispersions; 3-DOF point masses, perfect
navigation, point-mass Moon; reconstructed or simplified guidance in every
phase except entry; no crew actions or program alarms in the simulation;
RCS and consumables not modelled. Open findings (report section 6): the TLI
needs a -441 m/s out-of-plane component (twice the historical plane
change), and the transearth MCC-5 costs 54 m/s (history 1.5 m/s) because
TEI is planned in-plane from a lunar orbit 2.1° off the historical
departure plane.

## Mission 2A: launch to PDI, and the transearth coast

Phases `launch_ascent`, `earth_parking_orbit`, `tli`, `translunar_coast`,
`lunar_orbit_insertion`, `lunar_orbit_predescent` (pad to powered-descent
initiation) and `transearth_coast` (TEI cutoff to entry interface), in
`mission/phases/`. Derivations with sources per equation and results
against history: `docs/derivation_2A_ascent.md`,
`docs/derivation_2A_translunar.md`; assumptions T1-T10 in
`docs/ASSUMPTIONS.md`; sources in `docs/SOURCES.md` ("Mission 2A").

```bash
python3 scripts/run_mission_2a.py        # pad -> PDI, plus transearth coast from the reference TEI state (about 2 min)
                                         # -> results/mission_2a.json.gz, mission_2a_tec.json.gz, mission_2a_metrics.json
python3 -m pytest -q tests/test_mission_2a_*.py                  # 2A tests (about 25 s)
MISSION_SLOW=1 python3 -m pytest -q tests/test_mission_2a_phases.py   # adds the full pad-to-PDI chain (about 100 s more)
```

Limitations: simplified (not flight-software) Saturn and spacecraft
guidance; propulsion calibrated to historical cutoff times; perfect
navigation; point-mass Moon (no mascons); several times and directions
UNVERIFIED (listed in `docs/SOURCES.md`). The transearth coast is
exercised from a constructed TEI state until phases 2B and 3 chain it.

## Mission 2C: entry and splashdown

`mission/phases/entry.py` flies the command module from entry interface to
splashdown with the Apollo 11 CM computer's entry guidance (Colossus 2A),
reconstructed from the flight program listing in `mission/entry_guidance.py`,
a trimmed-CM aerodynamic model (`mission/aero.py`), the 1976 standard
atmosphere (`mission/atmosphere.py`), and drogue and main parachutes.
Derivation, sources per equation and results against Apollo 11:
`docs/derivation_2C_entry.md`.

```bash
python3 -m mission.phases.entry                  # nominal entry from the historical EI state, about 7 s
python3 -m pytest -q tests/test_mission_2c_entry.py   # about 25 s
```

Limitations: 3-DOF, perfect navigation, constant drag coefficient,
unverified atmosphere and parachute data (docs/ASSUMPTIONS.md E1-E10).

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
- `mission/`: full-mission framework (see above); `mission/phases/` holds phase implementations;
  `mission/full_run.py` chains them
- `report/mission/`: full-mission report (generated)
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

## Mission 2B: lunar surface stay, LM ascent, rendezvous, post-docking, TEI

Phases in `mission/phases/` (`surface.py`, `lm_ascent.py`, `rendezvous.py`,
`postdocking.py`, `tei.py`); derivation and results vs. history in
`docs/derivation_2B_lm_ascent_rendezvous_tei.md`; assumptions MB1-MB14.

```bash
python3 -m pytest -q tests/test_mission_2b_tools.py   # unit tests (under 1 s)
python3 -m pytest -q tests/test_mission_2b_chain.py   # the five phases chained from the reference touchdown state (about 60 s)
```

## Lander minigame (`interactive/lander_game.html`)

An original, playable final-descent game: fly from the P64-style "high gate"
(about 2.2 km up, 7.7 km short of the site) to touchdown with throttle and
thrust-axis tilt. One self-contained HTML file, no network requests. Open it
in a browser (double-click, or `python3 -m http.server` and browse to
`interactive/lander_game.html`). Keyboard: W/S throttle, A/D tilt (Shift for
fine), P autopilot, G guidance assist, Space pause, R restart, T time warp.
On touch screens on-screen buttons appear.

- Physics, engine limits and the guidance assist/autopilot are a JavaScript
  port of `descent/dynamics.py`, `descent/gravity.py` (spherical rotating
  Moon), `descent/vehicle.py`, `descent/sim.py` and the approach and terminal
  phases of `descent/guidance/apollo.py`, run at the scenario's 0.1 s RK4 step
  with 2 s guidance updates (zero-order hold). Player input is sampled every
  0.1 s step.
- Start states, propellant, guidance targets and the drawn nominal path come
  from the nominal Python run via `scripts/export_lander_game_data.py`, which
  rewrites the data block embedded in the HTML. Re-run it after changing the
  scenario or the Apollo-style design:

```bash
python3 scripts/export_lander_game_data.py --write
python3 -m pytest -q tests/test_lander_game_parity.py   # needs node on PATH (about 5 s)
```

- The parity test runs the HTML's physics block under Node and compares it with
  the Python code: autopilot trajectories from both starts (largest differences
  seen: 7e-10 m, 3e-9 kg), an open-loop throttle/tilt schedule through
  propellant exhaustion, and 200 seeded guidance commands. The game autopilot
  from high gate lands 138.7 s later with 1,001 kg left and 3.4 m from the
  target, the same as the Python nominal run from that point.
- Game-only (not in the simulation): seeded procedural terrain and rocks (the
  simulation uses a smooth sphere), the rate-limited attitude model (no
  rotational dynamics), landing limits and scoring, difficulty levels, the
  1201/1202 alarm display events and the 60/30 s propellant call-outs. The
  in-game tables list which values are UNVERIFIED.

## Mission walkthrough (`interactive/mission.html`)

One self-contained HTML file (about 1.7 MB: the mission data, three.js r147
and Natural Earth coastlines are inlined); it makes no network requests.
Built by `scripts/make_mission_html.py` from `results/mission.json.gz`
(schema 1.1), `interactive/src/mission_template.html` (layout and script),
`interactive/src/mission_panels.html` (history and GNC text per phase) and
`interactive/vendor/` (three.js, MIT licence; Natural Earth 1:110m land,
public domain). It runs no simulation.

- Timeline across the whole mission with play/pause, automatic speed (each
  phase in about a minute, slower during burns), phase and event stepping,
  and historical (above) and simulated (below) event ticks.
- Figure 1, 3D: Earth (coastlines, rotating), Moon (oriented with the
  simulation's lunar frame), Sun lighting, every vehicle's path, enlarged
  vehicle models with engine plumes during burns, parachutes in entry,
  labels. Frames: Earth-centred inertial, Earth-Moon rotating,
  Moon-centred inertial; an automatic camera picks one per phase.
- Figure 2, per-phase close-up: Saturn ascent profile, ground track,
  rotating-frame coast plan, Moon-centred orbit plane with day/night and
  Earth direction, powered descent with P63/P64/P66 segments, LM ascent,
  rendezvous in the CSM's LVLH frame, entry with bank-angle dial and
  ground track. Figure 3: time histories of the guidance channels.
- Side panels: History (with source ids), GNC (guidance law, navigation,
  control, equations, how the AGC/LVDC ran them), Simulation vs history
  (burns, targeting errors, hand-offs), Events, About (all sources).
  Labels distinguish HISTORICAL, SIMULATION, RECONSTRUCTED and UNVERIFIED.
- `#t=<GET seconds>` in the URL opens the page at that time.

```bash
python3 scripts/make_mission_html.py                 # rebuild after changing the data file or the src/ files
python3 -m pytest -q tests/test_mission_html.py      # build, data fidelity, no-network checks, script syntax (node) (about 2 s)
```

Limitations: the 3D view needs WebGL (the rest of the page works without
it); vehicle attitude is illustrative outside Saturn ascent, powered
descent and LM ascent; the Moon's surface markings are approximate, not a
map; display choices are listed as W1-W6 in `docs/ASSUMPTIONS.md` and the
page-only UNVERIFIED statements in `docs/SOURCES.md` ("Mission walkthrough").
Checked in headless Chromium only (not Firefox, Safari or a phone).
