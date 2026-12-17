"""Phase-2A phases run through the contract: launch ascent and transearth coast (default),
and the full outbound chain pad -> PDI (slow, about 100 s; set MISSION_SLOW=1 to run)."""

import os

import pytest

from mission import reference as ref
from mission.contract import MissionContext, validate_result
from mission.phases.coast import TransearthCoast
from mission.phases.launch import LaunchAscent
from mission.runner import run_mission

CTX = MissionContext(reference=ref)


@pytest.fixture(scope="module")
def launch():
    start = ref.pad_state()
    return start, LaunchAscent().run(start, CTX)


def test_launch_obeys_contract_and_all_solves_converge(launch):
    start, res = launch
    assert validate_result(res, start) == []
    assert all(s["status"] == "converged" for s in res.solver_log)
    assert set(res.end.vehicles) == {"SATURN"}
    names = {m.name for m in res.end.vehicles["SATURN"].modules}
    assert names == {"S-IVB", "IU", "SLA", "CM", "SM", "LM_DS", "LM_AS"}


def test_launch_mass_bookkeeping(launch):
    """End mass = start mass - propellant of every burn record - jettisoned modules."""
    start, res = launch
    s0 = start.vehicles["SATURN"]
    jettisoned = sum(m.dry_kg for m in s0.modules if m.name in
                     ("S-IC", "S-IC/S-II_interstage", "LES", "S-II", "S-II/S-IVB_interstage"))
    residuals = (s0.module("S-IC").propellant_kg - sum(b.propellant_kg for b in res.burns if b.name.startswith("S-IC"))
                 + s0.module("S-II").propellant_kg - next(b.propellant_kg for b in res.burns if b.name == "S-II"))
    expected = s0.mass_kg - sum(b.propellant_kg for b in res.burns) - jettisoned - residuals
    assert res.end.vehicles["SATURN"].mass_kg == pytest.approx(expected, abs=1e-3)
    # Calibration: the S-IC and S-II leave exactly the AS-506 residuals.
    assert residuals == pytest.approx(31995.0 + 3388.0, abs=1.0)


def test_launch_reaches_the_historical_parking_orbit(launch):
    _, res = launch
    m = res.metrics
    assert abs(m["eoi_perigee_alt_m"] - m["eoi_perigee_hist_m"]) < 2000.0
    assert abs(m["eoi_apogee_alt_m"] - m["eoi_apogee_hist_m"]) < 2000.0
    assert abs(m["eoi_inclination_deg"] - m["eoi_inclination_hist_deg"]) < 0.02
    # S-IC cutoff state is close to SP-4029 (fpa is the solved quantity; altitude and speed are results).
    assert abs(m["s_ic_oeco_fpa_deg"] - m["s_ic_oeco_fpa_hist_deg"]) < 0.01
    assert abs(m["s_ic_oeco_alt_m"] - m["s_ic_oeco_alt_hist_m"]) < 5000.0
    assert abs(m["s_ic_oeco_speed_mps"] - m["s_ic_oeco_speed_hist_mps"]) < 100.0
    # Cutoff within 15 s of history; the IGM re-solves converge with zero extra iterations late on.
    assert abs(m["s_ivb_cutoff_get_s"] - m["s_ivb_cutoff_hist_get_s"]) < 15.0
    q = res.segments[0].guidance["dynamic_pressure_Pa"]["values"]
    assert 25e3 < q.max() < 45e3


def test_transearth_coast_reaches_the_entry_corridor():
    start = ref.tei_cutoff_state()
    res = TransearthCoast().run(start, CTX)
    assert validate_result(res, start) == []
    assert all(s["status"] == "converged" for s in res.solver_log)
    assert set(res.end.vehicles) == {"CM"}
    m = res.metrics
    assert abs(m["target_error_ei_fpa_deg"]) < 0.01
    assert abs(m["target_error_ei_lat_deg"]) < 0.01 and abs(m["target_error_ei_lon_deg"]) < 0.01
    assert m["ei_height_m"] == pytest.approx(400000.0 * 0.3048, abs=50.0)
    assert m["mcc5_executed"] and not m["mcc6_executed"] and not m["mcc7_executed"]


@pytest.mark.skipif(os.environ.get("MISSION_SLOW") != "1", reason="slow (~100 s); set MISSION_SLOW=1")
def test_outbound_chain_pad_to_pdi():
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    from run_mission_2a import outbound_phases
    run = run_mission(outbound_phases(), ref.pad_state(), CTX)
    assert run.ok, (run.problems, run.handoffs)
    assert not any(run.solver_failures.values())
    by = {r.phase_id: r for r in run.results}
    assert abs(by["tli"].metrics["c3_km2ps2"] - by["tli"].metrics["c3_hist_km2ps2"]) < 0.1
    tlc = by["translunar_coast"].metrics
    assert abs(tlc["target_error_perilune_alt_m"]) < 200 and abs(tlc["target_error_perilune_get_s"]) < 2
    loi = by["lunar_orbit_insertion"].metrics
    for k in ("loi1_perilune", "loi1_apolune", "loi2_perilune", "loi2_apolune"):
        assert abs(loi[f"target_error_{k}_m"]) < 200.0
    pre = by["lunar_orbit_predescent"]
    assert set(pre.end.vehicles) == {"CSM", "LM"}
    assert abs(pre.metrics["target_error_pdi_alt_m"]) < 20 and abs(pre.metrics["target_error_pdi_arc_m"]) < 200
    assert abs(pre.metrics["pdi_L_y_m"]) < 1000.0
    assert pre.metrics["pdi_lm_ds_propellant_kg"] > 7000.0
