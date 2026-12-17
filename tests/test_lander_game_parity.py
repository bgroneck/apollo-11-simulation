"""Parity between the minigame's JavaScript physics/guidance and the Python simulation.

interactive/lander_game.html carries a port of descent/dynamics.py,
descent/gravity.py, descent/vehicle.py, descent/sim.py and the approach and
terminal phases of descent/guidance/apollo.py (its SHARED PHYSICS block). These
tests run that block under Node (tests/js/lander_parity_harness.js) and compare
it with the Python code on the same inputs:

1. the embedded data block equals a fresh export from the Python nominal run;
2. the autopilot (P64-style approach + terminal descent) flown closed loop
   from the high-gate and cadet starts: trajectories, guidance phases and
   time-to-go agree step by step, and touchdown time agrees;
3. an open-loop scripted throttle/tilt schedule, including propellant
   exhaustion and a fall to the surface (tests the dry-mass cutoff, the
   game's attitude-to-thrust mapping and the touchdown bisection);
4. single guidance commands at seeded random states around the nominal path.

Requires `node` on PATH; the tests are skipped (with the reason shown) without it.
Largest differences seen in development (closed loop, both starts): position
7e-10 m, velocity 2e-13 m/s, mass 3e-9 kg, touchdown time 7e-10 s; they come
from floating-point operation order (numpy vs JS). The tolerances below are
about 1,000 times those values.
"""

import json
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from descent.gravity import SphericalMoonGravity
from descent.guidance.apollo import APPROACH, ApolloGuidance
from descent.guidance.apollo_targets import ApolloDesign, ApolloTargets, PhaseTargets
from descent.sim import simulate
from descent.vehicle import Vehicle
from scripts.export_lander_game_data import HTML_PATH, build_game_data, embedded_data

ROOT = Path(__file__).resolve().parent.parent
HARNESS = ROOT / "tests" / "js" / "lander_parity_harness.js"
NODE = shutil.which("node")
BASE_SEED = 20261217  # seed for the random states of test 4

pytestmark = pytest.mark.skipif(NODE is None, reason="node not found on PATH; JS parity cannot run")


def _block(text, begin, end):
    m = re.search(re.escape(begin) + r".*?" + re.escape(end), text, re.S)
    assert m, f"block {begin!r} not found"
    return m.group(0)


@pytest.fixture(scope="module")
def html():
    return HTML_PATH.read_text()


@pytest.fixture(scope="module")
def data(html):
    return embedded_data(html)


@pytest.fixture(scope="module")
def run_js(html, tmp_path_factory):
    """Run the harness on a list of cases; returns the list of results."""
    src = "\n".join([
        _block(html, "/* BEGIN GAME DATA", "/* END GAME DATA */"),
        _block(html, "/* BEGIN SHARED PHYSICS */", "/* END SHARED PHYSICS */"),
        HARNESS.read_text(),
    ])
    path = tmp_path_factory.mktemp("js") / "parity.js"
    path.write_text(src)

    def run(cases):
        out = subprocess.run([NODE, str(path)], input=json.dumps({"cases": cases}), capture_output=True,
                             text=True, timeout=120, check=True)
        return json.loads(out.stdout)

    return run


# ---- Python models built from the same embedded numbers ----

def py_models(data):
    g, v = data["gravity"], data["vehicle"]
    grav = SphericalMoonGravity(g["mu_m3ps2"], g["radius_m"], g["omega_L_radps"])
    veh = Vehicle(max_thrust_N=v["max_thrust_N"], min_throttle=v["min_throttle"], isp_s=v["isp_s"],
                  dry_mass_kg=v["dry_mass_kg"], forbidden_throttle_band=tuple(v["forbidden_throttle_band"]),
                  thrust_scale=v["thrust_scale"])
    return grav, veh


def py_approach_guidance(data, grav, veh, ttg_guess):
    """ApolloGuidance starting in the approach phase with the given time-to-go guess."""
    gd = data["guidance"]
    a = gd["approach"]
    ph = PhaseTargets(*(np.array(a[k], dtype=float) for k in ("R_m", "V_mps", "A_mps2", "J_mps3", "S_mps4")),
                      a["T_switch_s"])
    targets = ApolloTargets(braking=ph, approach=ph, braking_T0_s=ttg_guess,
                            design=ApolloDesign(approach_duration_s=gd["approach_duration_s"]))

    class ApproachStart(ApolloGuidance):
        def reset(self):
            super().reset()
            self.phase, self.T = APPROACH, ttg_guess

    return ApproachStart(targets, grav, veh.max_thrust_N, veh.min_throttle, veh.forbidden_throttle_band,
                         avoid_band=gd["avoid_band"], lead_s=gd["lead_s"],
                         terminal_descent_rate_mps=gd["terminal_descent_rate_mps"], terminal_tau_s=gd["terminal_tau_s"])


def _compare_runs(py, js, pos_tol_m, vel_tol_mps, mass_tol_kg):
    t_js, x_js = np.array(js["t"]), np.array(js["x"])
    assert js["termination"] == py.termination
    assert len(t_js) == len(py.t)
    np.testing.assert_allclose(t_js, py.t, rtol=0, atol=1e-6)
    err = np.abs(x_js - py.states)
    assert err[:, 0:3].max() < pos_tol_m, err[:, 0:3].max()
    assert err[:, 3:6].max() < vel_tol_mps, err[:, 3:6].max()
    assert err[:, 6].max() < mass_tol_kg, err[:, 6].max()
    np.testing.assert_allclose(np.array(js["cmd"]), py.update_commands, rtol=1e-6, atol=1e-3)


def test_embedded_data_matches_fresh_export(data):
    fresh = build_game_data()
    assert data["version"] == fresh["version"]
    assert data["scenario_sha256"] == fresh["scenario_sha256"], "scenario changed: re-run the export with --write"

    def flat(d, prefix=""):
        if isinstance(d, dict):
            for k, v in d.items():
                yield from flat(v, f"{prefix}/{k}")
        elif isinstance(d, list):
            for i, v in enumerate(d):
                yield from flat(v, f"{prefix}[{i}]")
        else:
            yield prefix, d

    a, b = dict(flat(data)), dict(flat(fresh))
    assert a.keys() == b.keys()
    for k in a:
        if isinstance(a[k], float):
            assert a[k] == pytest.approx(b[k], rel=1e-8, abs=1e-9), k
        else:
            assert a[k] == b[k], k


@pytest.mark.parametrize("start", ["high_gate", "cadet"])
def test_autopilot_trajectory_matches_python(data, run_js, start):
    grav, veh = py_models(data)
    st = data["starts"][start]
    x0 = np.array(st["state"], dtype=float)
    py_g = py_approach_guidance(data, grav, veh, st["ttg_s"])
    timing = data["timing"]
    py = simulate(py_g, x0, veh, grav, timing["integration_step_s"], timing["guidance_period_s"], 400.0)
    js = run_js([{"kind": "autopilot", "x0": x0.tolist(), "ttg_guess_s": st["ttg_s"], "t_max_s": 400.0}])[0]
    assert py.termination == "touchdown"
    _compare_runs(py, js, pos_tol_m=1e-6, vel_tol_mps=1e-9, mass_tol_kg=1e-6)
    assert js["phases"] == py_g.log["phase"]
    ttg_py = np.array(py_g.log["ttg_s"], dtype=float)
    ttg_js = np.array([np.nan if p == "terminal" else T for p, T in zip(js["phases"], js["ttg"])])
    np.testing.assert_allclose(ttg_js, ttg_py, rtol=0, atol=1e-7, equal_nan=True)
    if start == "high_gate":
        # The game's start reproduces the nominal Python run from high gate to touchdown.
        assert py.t[-1] == pytest.approx(data["nominal"]["touchdown_t_s"] - data["nominal"]["t_high_gate_s"], abs=1e-4)


def test_open_loop_schedule_with_propellant_exhaustion(data, run_js):
    grav, veh = py_models(data)
    x0 = np.array(data["starts"]["cadet"]["state"], dtype=float)
    x0[6] = veh.dry_mass_kg + 60.0  # about 4 s at full thrust, then the engine stops
    deg = np.pi / 180
    schedule = [(0.3, -20 * deg), (1.0, -45 * deg), (1.0, 10 * deg), (0.5, 0.0), (0.05, 5 * deg)]

    class Scripted:
        def __init__(self):
            self.i = 0

        def command(self, t, x):
            thr, tilt = schedule[min(self.i, len(schedule) - 1)]
            self.i += 1
            up = grav.local_up(x[0:3])
            fwd = np.array([up[2], 0.0, -up[0]])  # local horizontal toward +x in the x-z plane
            return thr * veh.max_thrust_N * (np.cos(tilt) * up + np.sin(tilt) * fwd)

    py = simulate(Scripted(), x0, veh, grav, data["timing"]["integration_step_s"],
                  data["timing"]["guidance_period_s"], 300.0)
    js = run_js([{"kind": "open_loop", "x0": x0.tolist(), "schedule": schedule, "t_max_s": 300.0}])[0]
    assert py.termination == "touchdown"
    assert py.states[-1, 6] <= veh.dry_mass_kg  # the case does exhaust the propellant
    _compare_runs(py, js, pos_tol_m=1e-6, vel_tol_mps=1e-9, mass_tol_kg=1e-6)


def test_guidance_commands_at_random_states(data, run_js):
    grav, veh = py_models(data)
    rng = np.random.default_rng(BASE_SEED)
    path = np.array(data["nominal"]["path_t_s_arc_m_alt_m"])
    states, guesses = [], []
    for _ in range(200):
        t_rel, s, h = path[rng.integers(0, len(path) - 1)]
        r, v = grav.state_from_arc(s + rng.normal(0, 300), max(5.0, h + rng.normal(0, 100)),
                                   rng.normal(0, 1) * 20 + 140 * (1 - t_rel / 140), rng.normal(0, 8) - 20)
        m = rng.uniform(veh.dry_mass_kg + 100, 8800)
        states.append(np.concatenate([r, v, [m]]))
        guesses.append(-data["guidance"]["approach_duration_s"] + t_rel + rng.normal(0, 20))
    js = run_js([{"kind": "commands", "states": [x.tolist() for x in states], "guesses": guesses}])[0]["out"]
    n_err = n_roots = 0
    for x, guess, j in zip(states, guesses, js):
        g = py_approach_guidance(data, grav, veh, guess)
        try:
            cmd = g.command(0.0, x)
        except ValueError:
            assert "error" in j
            n_err += 1
            continue
        assert "error" not in j, j
        assert j["phase"] == g.phase and j["method"] == g.log["ttg_method"][-1]
        n_roots += j["method"] == "roots"
        np.testing.assert_allclose(j["thrust"], cmd, rtol=1e-9, atol=1e-6)
        if g.phase != "terminal":
            assert j["T"] == pytest.approx(g.T, abs=1e-7)
    assert n_err < len(states) // 4  # most random states are guidable
    print(f"seed {BASE_SEED}: {len(states)} states, {n_err} without a time-to-go root, {n_roots} via cubic roots")
