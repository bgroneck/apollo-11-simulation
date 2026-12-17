"""Mission Phase 3: powered-descent adapter, full-chain data file and report generator.

Fast tests (about 30 s): the descent adapter on a constructed PDI state, and
checks of the committed data file results/mission.json.gz (written by
scripts/run_mission.py). The full chain itself takes about 5 minutes; it runs
only when MISSION_FULL=1 is set (README, "Mission simulation").
"""

import os
from pathlib import Path

import numpy as np
import pytest

from mission import datafile, reference
from mission.constants import MU_MOON, R_MOON
from mission.contract import PHASE_IDS, HandoffState, MissionContext, validate_result
from mission.frames import eci_to_landing, landing_to_eci, mci_to_eci, eci_to_mci
from mission.phases.descent_adapter import PoweredDescentPhase, build_scenarios
from mission.phases.spacecraft import descent_scenario
from mission.reference import get_of

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "results" / "mission.json.gz"
AZ = np.radians(265.6)     # approach azimuth of the chained run (any westward heading would do)


def constructed_pdi_state():
    """LM at the descent scenario's nominal PDI block (frame L, rotating Moon) at the historical
    PDI GET, converted to ECI; CSM in a circular 100 km orbit above it. Masses from the reference."""
    t = get_of("powered_descent", "ignition")
    lat, lon = (np.radians(x) for x in reference.site_deg("landing_site"))
    touchdown = reference.touchdown_state()
    lm_td = touchdown.vehicles["LM"]
    lm0 = lm_td.with_propellant("LM_DS", 8000.0)
    # Nominal block in L: build via the adapter's scenario helper (needs a state; use a provisional one).
    from descent.gravity import SphericalMoonGravity
    ini = descent_scenario()["initial"]
    g = SphericalMoonGravity(MU_MOON, R_MOON)
    rL, vL = g.state_from_arc(ini["downrange_arc_m"], ini["altitude_m"], ini["horizontal_speed_mps"], 0.0)
    r, v = landing_to_eci(t, rL, vL, lat, lon, AZ)
    lm = lm0.with_motion(t, r, v)
    rm, vm = eci_to_mci(t, r, v)
    rc = rm / np.linalg.norm(rm) * (R_MOON + 100e3)
    vc = vm / np.linalg.norm(vm) * np.sqrt(MU_MOON / np.linalg.norm(rc))
    csm = touchdown.vehicles["CSM"].with_motion(t, *mci_to_eci(t, rc, vc))
    return HandoffState(t, {"CSM": csm, "LM": lm}, "LM")


@pytest.fixture(scope="module")
def descent():
    start = constructed_pdi_state()
    return start, PoweredDescentPhase().run(start, MissionContext(reference=reference))


def test_landing_frame_round_trip():
    start = constructed_pdi_state()
    lm = start.vehicles["LM"]
    lat, lon = (np.radians(x) for x in reference.site_deg("landing_site"))
    rL, vL = eci_to_landing(start.get_s, lm.r_m, lm.v_mps, lat, lon, AZ)
    r, v = landing_to_eci(start.get_s, rL, vL, lat, lon, AZ)
    assert np.linalg.norm(r - lm.r_m) < 1e-3 and np.linalg.norm(v - lm.v_mps) < 1e-6


def test_adapter_scenario_matches_input_state():
    start = constructed_pdi_state()
    lm = start.vehicles["LM"]
    lat, lon = (np.radians(x) for x in reference.site_deg("landing_site"))
    from mission.phases.descent_adapter import site_geometry
    _, _, az = site_geometry(start.get_s, lm)
    actual, nominal = build_scenarios(start.get_s, lm, lat, lon, az)
    r, v = landing_to_eci(start.get_s, actual.r0_m, actual.v0_mps, lat, lon, az)
    assert np.linalg.norm(r - lm.r_m) < 1e-3
    assert actual.m0_kg == pytest.approx(lm.mass_kg)
    assert actual.vehicle.dry_mass_kg == pytest.approx(lm.mass_kg - lm.module("LM_DS").propellant_kg)
    # Engine limits and timing are the shared scenario's, unchanged.
    assert actual.vehicle.max_thrust_N == nominal.vehicle.max_thrust_N == descent_scenario()["vehicle"]["max_thrust_N"]
    assert actual.guidance_period_s == 2.0 and actual.integration_step_s == 0.1


def test_descent_lands_and_obeys_contract(descent):
    start, res = descent
    assert validate_result(res, start) == []
    assert all(s["status"] == "converged" for s in res.solver_log)
    m = res.metrics
    assert m["touchdown_vertical_speed_mps"] < 3.0 and m["touchdown_horizontal_speed_mps"] < 1.0
    assert m["target_error_landing_position_m"] < 50.0
    assert set(res.end.vehicles) == {"CSM", "LM"}


def test_descent_mass_and_dv_bookkeeping(descent):
    start, res = descent
    lm0, lm1 = start.vehicles["LM"], res.end.vehicles["LM"]
    used = lm0.mass_kg - lm1.mass_kg
    assert used == pytest.approx(res.burns[0].propellant_kg, abs=1e-6)
    assert lm0.module("LM_DS").propellant_kg - lm1.module("LM_DS").propellant_kg == pytest.approx(used, abs=1e-6)
    assert lm1.module("LM_AS") == lm0.module("LM_AS")
    # One Isp for the whole burn, so sensed Δv equals the rocket-equation Δv (RK4 accuracy).
    b = res.burns[0]
    assert b.dv_achieved_mps == pytest.approx(b.dv_ideal_mps, rel=1e-4)


def test_touchdown_on_the_surface_at_the_site(descent):
    _, res = descent
    lm = res.end.vehicles["LM"]
    rm, _ = eci_to_mci(lm.get_s, lm.r_m, lm.v_mps)
    assert abs(np.linalg.norm(rm) - R_MOON) < 1e-3
    lat, lon = (np.radians(x) for x in reference.site_deg("landing_site"))
    rL, _ = eci_to_landing(lm.get_s, lm.r_m, lm.v_mps, lat, lon, AZ)
    assert np.hypot(rL[0], rL[1]) < 50.0


def test_descent_model_matches_mission_lunar_model(descent):
    # Spherical Moon in frame L vs the mission's Moon-centred n-body model, 60 s unpowered.
    assert descent[1].metrics["model_mismatch_60s_coast_m"] < 1.0


def test_descent_segment_channels(descent):
    _, res = descent
    seg = res.segments[0]
    assert seg.vehicle == "LM" and "L" in seg.local
    codes = np.asarray(seg.guidance["program_code"]["values"])
    assert codes[0] == 0 and codes[-1] == 2 and np.all(np.diff(codes) >= 0)
    thr = np.asarray(seg.guidance["throttle"]["values"])
    assert np.all((thr >= 0.1 - 1e-9) & (thr <= 1.0 + 1e-9))


# ---------------------------------------------------------------- committed full-chain data file

@pytest.fixture(scope="module")
def doc():
    if not DATA.exists():
        pytest.skip("results/mission.json.gz not generated (python3 scripts/run_mission.py)")
    return datafile.read(DATA)


def test_datafile_has_all_phases_in_order(doc):
    assert [p["phase_id"] for p in doc["phases"]] == list(PHASE_IDS)
    assert doc["schema"]["version"] == datafile.SCHEMA_VERSION
    for a, b in zip(doc["phases"], doc["phases"][1:]):
        assert a["get_end_s"] == pytest.approx(b["get_start_s"], abs=1e-6)


def test_datafile_chain_ok(doc):
    s = doc["summary"]
    assert s["ok"] and not s["problems"]
    assert all(n == 0 for n in s["solver_failures"].values())
    assert len(s["handoffs"]) == 13 and all(h["ok"] for h in s["handoffs"])


def test_datafile_starts_on_pad_and_ends_at_splashdown(doc):
    pad = reference.pad_state()
    first = doc["phases"][0]["start"]["vehicles"]["SATURN"]
    assert np.linalg.norm(np.array(first["r_m"]) - pad.vehicles["SATURN"].r_m) < 0.1
    e = doc["phases"][-1]["metrics"]
    assert e["target_error_splashdown_miss_nmi"] < 2.0


def test_datafile_events_are_labelled(doc):
    assert all(e["kind"] == "historical" for e in doc["events"]["historical"])
    assert all(e["kind"] == "simulated" for e in doc["events"]["simulated"])
    names = {e["name"] for e in doc["events"]["historical"]}
    assert {"1202 program alarm", "1201 program alarm", "P64 (approach phase)", "P66 (rate of descent)"} <= names


def test_datafile_body_orientation_samples(doc):
    b = doc["bodies"]
    n = len(b["t_s"])
    assert len(b["earth_rotation_angle_rad"]) == n and len(b["moon_mci_to_mcmf"]) == n
    C = np.array(b["moon_mci_to_mcmf"][0]).reshape(3, 3)
    assert np.allclose(C @ C.T, np.eye(3), atol=1e-9)


def test_datafile_burn_budget_consistent(doc):
    for b in doc["summary"]["burns"]:
        assert b["propellant_kg"] >= 0.0 and b["duration_s"] >= 0.0
    mass = {p["phase_id"]: p for p in doc["phases"]}
    pd = mass["powered_descent"]
    used = pd["start"]["vehicles"]["LM"]["mass_kg"] - pd["end"]["vehicles"]["LM"]["mass_kg"]
    assert used == pytest.approx(pd["burns"][0]["propellant_kg"], abs=1e-2)


def test_report_generator_runs(doc, tmp_path, monkeypatch):
    import scripts.make_mission_report as rep
    monkeypatch.setattr(rep, "REPORT", tmp_path)
    monkeypatch.setattr(rep, "FIG", tmp_path / "figures")
    # The template lives in the real report folder.
    (tmp_path / "index_template.md").write_text((ROOT / "report" / "mission" / "index_template.md").read_text())
    assert rep.main(["x", f"--data={DATA}"]) == 0
    text = (tmp_path / "index.md").read_text()
    assert "{{" not in text and "F1. TLI out-of-plane" in text
    assert len(list((tmp_path / "figures").glob("*.png"))) == 8


@pytest.mark.skipif(os.environ.get("MISSION_FULL") != "1", reason="full chain takes ~5 min; set MISSION_FULL=1")
def test_full_chain_reproduces_committed_file(doc):
    from mission.full_run import run_full_mission
    run = run_full_mission()
    assert run.ok and not any(run.solver_failures.values())
    for res, p in zip(run.results, doc["phases"]):
        assert res.end.get_s == pytest.approx(p["get_end_s"], abs=1e-3)
