"""Phase interface, hand-off continuity, timeline, data file, and reference states."""

from dataclasses import replace

import numpy as np
import pytest

from mission import datafile
from mission import reference as ref
from mission.constants import FT, LBM, NMI
from mission.contract import (PHASE_IDS, HandoffState, Module, PhaseResult, VehicleState,
                              continuity_errors, continuity_ok, validate_result)
from mission.frames import earth_pole_eci, ecef_to_geodetic, eci_to_ecef, flight_angles
from mission.phasekit import orbit_summary
from mission.phases.coast_phase import CoastPhase
from mission.runner import run_mission
from mission.timeline import historical_events, match_simulated, merge
from mission.contract import Event, MissionContext


def test_vehicle_and_handoff_dict_round_trip():
    s = ref.touchdown_state()
    s2 = HandoffState.from_dict(s.to_dict())
    err = continuity_errors(s, s2)
    assert continuity_ok(err)
    assert s2.vehicles["LM"].modules == s.vehicles["LM"].modules


def test_handoff_rejects_inconsistent_times_and_names():
    vs = VehicleState("CSM", 10.0, np.zeros(3) + 1e6, np.zeros(3), (Module("CM", 5000.0),))
    with pytest.raises(ValueError):
        HandoffState(11.0, {"CSM": vs}, "CSM")
    with pytest.raises(ValueError):
        HandoffState(10.0, {"LM": vs}, "LM")
    with pytest.raises(ValueError):
        HandoffState(10.0, {"CSM": vs}, "LM")


def test_with_propellant_and_mass():
    vs = VehicleState("CSM", 0.0, [1e6, 0, 0], [0, 1e3, 0], (Module("CM", 5000.0), Module("SM", 6000.0, 17000.0)))
    assert vs.mass_kg == pytest.approx(28000.0)
    assert vs.with_propellant("SM", 1000.0).mass_kg == pytest.approx(12000.0)
    with pytest.raises(KeyError):
        vs.with_propellant("LM_DS", 1.0)


def csm_only():
    """Reference touchdown state with only the orbiting CSM (a generic coast
    would let the LM fall through the surface)."""
    s = ref.touchdown_state()
    return HandoffState(s.get_s, {"CSM": s.vehicles["CSM"]}, "CSM")


def test_coast_phases_chain_with_zero_handoff_error():
    # Two generic coast phases: the runner must report exact continuity and
    # no contract problems.
    start = csm_only()
    phases = [CoastPhase("lunar_surface", start.get_s + 1800.0, step_s=10.0),
              CoastPhase("lm_ascent", start.get_s + 2400.0, step_s=10.0)]
    run = run_mission(phases, start, MissionContext())
    assert run.ok, run.problems
    assert run.handoffs[0]["continuity"]["vehicles"]["CSM"]["position_m"] == 0.0
    assert run.results[-1].end.get_s == pytest.approx(start.get_s + 2400.0)
    # CSM stays in a near-circular lunar orbit during the coast.
    c = run.results[-1].end.vehicles["CSM"]
    o = orbit_summary(c.get_s, c.r_m, c.v_mps, "moon")
    assert 90e3 < o["periapsis_alt_m"] < o["apoapsis_alt_m"] < 130e3


class _BadPhase:
    phase_id = "tei"

    def run(self, start, ctx):
        csm = start.vehicles["CSM"]
        moved = csm.with_motion(start.get_s, csm.r_m + 1.0, csm.v_mps)
        bad_start = HandoffState(start.get_s, {**start.vehicles, "CSM": moved}, start.primary)
        return PhaseResult("tei", bad_start, bad_start)


def test_runner_detects_start_state_tampering():
    run = run_mission([_BadPhase()], csm_only(), MissionContext())
    assert not run.ok
    assert any("differs" in p for _, p in run.problems)


def test_runner_rejects_out_of_order_phases():
    s = csm_only()
    with pytest.raises(ValueError):
        run_mission([CoastPhase("tei", s.get_s + 10), CoastPhase("lm_ascent", s.get_s + 20)], s, MissionContext())


def test_validate_result_flags_bad_segments_and_modules():
    s = csm_only()
    res = CoastPhase("lunar_surface", s.get_s + 60.0).run(s, MissionContext())
    assert validate_result(res, s) == []
    res.segments[0] = replace(res.segments[0], mass_kg=res.segments[0].mass_kg[:-1])
    res.end = HandoffState(res.end.get_s, {"CSM": replace(
        res.end.vehicles["CSM"], modules=(Module("WARP", 1.0),))}, "CSM")
    problems = validate_result(res, s)
    assert any("shapes" in p for p in problems) and any("WARP" in p for p in problems)


def test_historical_timeline_is_sourced_sorted_and_in_known_phases():
    ev = historical_events()
    assert len(ev) > 50
    assert all(e.source for e in ev)
    assert all(e.phase in PHASE_IDS for e in ev)
    assert [e.get_s for e in ev] == sorted(e.get_s for e in ev)
    names = {e.name for e in ev}
    for key in ("1202 program alarm", "1201 program alarm", "P66 (rate of descent)", "Lunar landing", "Splashdown"):
        assert key in names
    sim = [Event(ev[-1].get_s + 30.0, "Splashdown", "entry", "simulated")]
    m = match_simulated(ev, sim)
    assert m[0]["difference_s"] == pytest.approx(30.0)
    assert merge(sim, ev)[-1].kind == "simulated"


def test_datafile_round_trip(tmp_path):
    start = csm_only()
    run = run_mission([CoastPhase("lunar_surface", start.get_s + 600.0)], start, MissionContext())
    doc = datafile.build(run, ref.raw(), generator="test")
    for name in ("m.json", "m.json.gz"):
        path = datafile.write(doc, tmp_path / name)
        back = datafile.read(path)
        assert back["schema"]["version"] == datafile.SCHEMA_VERSION
        assert back["phases"][0]["phase_id"] == "lunar_surface"
        assert len(back["events"]["historical"]) == len(run.historical_events)
        seg = back["phases"][0]["segments"][0]
        assert len(seg["t_s"]) == len(seg["r_m"]) == len(seg["mass_kg"])
    with pytest.raises(ValueError):
        datafile.check_schema({"schema": {"name": "apollo-mission-data", "version": "2.0"}})


def test_module_masses_sum_to_ground_ignition_total():
    # SP-4029 notes the components do not sum exactly to the printed total.
    total = sum(m.mass_kg for m in ref.module_masses().values())
    assert total / LBM == pytest.approx(6477875, rel=1e-3)
    assert ref.pad_state().vehicles["SATURN"].mass_kg / LBM == pytest.approx(total / LBM)


def test_reference_masses_reproduce_mission_weights():
    m = ref.module_masses()
    lm = m["LM_DS"].mass_kg + m["LM_AS"].mass_kg
    assert lm / LBM == pytest.approx(33278.0, abs=0.5)               # LM at launch
    csm = m["CM"].mass_kg + m["SM"].mass_kg
    assert csm / LBM == pytest.approx(63507.0, abs=0.5)              # CSM at launch
    td = ref.touchdown_state()
    assert td.vehicles["LM"].mass_kg / LBM == pytest.approx(16153.2, abs=0.5)
    assert td.vehicles["CSM"].mass_kg / LBM == pytest.approx(37076.8, abs=0.5)


def test_entry_interface_state_reproduces_source_values():
    s = ref.entry_interface_state().vehicles["CM"]
    speed, fpa, az = flight_angles(s.r_m, s.v_mps, earth_pole_eci(s.get_s))
    assert speed / FT == pytest.approx(36194.368, abs=1e-6)
    assert np.degrees(fpa) == pytest.approx(-6.48, abs=1e-9)
    assert np.degrees(az) == pytest.approx(50.1761, abs=1e-9)
    lat, lon, h = ecef_to_geodetic(eci_to_ecef(s.get_s, s.r_m, s.v_mps)[0])
    assert np.degrees(lat) == pytest.approx(-3.1933, abs=1e-8)
    assert np.degrees(lon) == pytest.approx(171.9603, abs=1e-8)
    assert h / FT == pytest.approx(400000.72, abs=1e-3)


def test_entry_interface_coasted_back_reaches_tei_cutoff_conditions():
    # Cross-check of frames, time scales, ephemeris and n-body coast: the
    # historical entry state, coasted back 59.6 h without the 4.8 ft/s
    # midcourse correction, must land close to the SP-4029 TEI cutoff row
    # (58.1 n mi, 8589.0 ft/s, selenocentric). Measured on first run:
    # 55.5 n mi and 8599.7 ft/s. Tolerances (10 n mi, 0.5 %) were set after
    # that run to allow for the ignored correction and the unstated altitude
    # reference; they are a regression guard, not an accuracy claim.
    s = ref.tei_cutoff_state().vehicles["CSM"]
    o = orbit_summary(s.get_s, s.r_m, s.v_mps, "moon")
    alt = (o["radius_m"] - 1737400.0) / NMI
    assert alt == pytest.approx(58.1, abs=10.0)
    assert o["speed_mps"] / FT == pytest.approx(8589.0, rel=5e-3)
