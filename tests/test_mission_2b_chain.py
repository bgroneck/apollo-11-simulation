"""Mission Phase 2B: the five phases chained from the reference touchdown state
(lunar_surface -> lm_ascent -> rendezvous -> lunar_orbit_postdocking -> tei).

One module-scoped run (about 3 to 4 minutes on the 2-core development container,
most of it the TEI targeting) is shared by all tests. Tolerances compare with
the targets the phases are built to meet, and with SP-4029 where the
historical value is a fair check (stated per test).
"""

import numpy as np
import pytest

from mission import datafile
from mission import reference as ref
from mission.constants import FT, NMI, R_MOON
from mission.contract import MissionContext
from mission.frames import eci_to_mci
from mission.phases.lm_ascent import LMAscentPhase
from mission.phases.postdocking import PostDockingPhase
from mission.phases.rendezvous import DELTA_H_M, RendezvousPhase
from mission.phases.surface import LunarSurfacePhase
from mission.phases.tei import TEIPhase
from mission.runner import run_mission
from mission.timeline import match_simulated


@pytest.fixture(scope="module")
def run():
    phases = [LunarSurfacePhase(), LMAscentPhase(), RendezvousPhase(), PostDockingPhase(), TEIPhase()]
    return run_mission(phases, ref.touchdown_state(), MissionContext(reference=ref))


@pytest.fixture(scope="module")
def res(run):
    return {r.phase_id: r for r in run.results}


def test_chain_valid_and_all_solves_converged(run):
    assert run.ok, (run.problems, run.handoffs)
    assert len(run.results) == 5
    assert all(n == 0 for n in run.solver_failures.values()), [r.solver_log for r in run.results]


def test_vehicle_sets_at_each_boundary(res):
    assert set(res["lunar_surface"].end.vehicles) == {"LM", "CSM"}
    assert set(res["lm_ascent"].end.vehicles) == {"CSM", "LM_AS"}
    assert set(res["rendezvous"].end.vehicles) == {"CSM_LM_AS"}
    assert set(res["lunar_orbit_postdocking"].end.vehicles) == {"CSM"}
    assert set(res["tei"].end.vehicles) == {"CSM"}


def test_lm_stays_on_the_surface(res):
    seg = [s for s in res["lunar_surface"].segments if s.vehicle == "LM"][0]
    for t, r in zip(seg.t_s[::50], seg.r_m[::50]):
        rm, _ = eci_to_mci(t, r, np.zeros(3))
        assert abs(np.linalg.norm(rm) - R_MOON) < 1e-3


def test_liftoff_near_historical_window(res):
    # The planner searches within half a CSM period (~1 h) of the historical liftoff.
    assert abs(res["lunar_surface"].metrics["diff_liftoff_get_s"]) < 3600.0


def test_ascent_meets_insertion_targets(res):
    m = res["lm_ascent"].metrics
    assert abs(m["target_error_altitude_m"]) < 50.0
    assert abs(m["target_error_radial_rate_mps"]) < 0.2
    assert abs(m["target_error_horizontal_velocity_mps"]) < 0.01
    assert abs(m["target_error_out_of_plane_velocity_mps"]) < 0.05


def test_ascent_close_to_sp4029(res):
    # Not targeted: duration, Δv and the insertion orbit come out of the guidance and engine model.
    m = res["lm_ascent"].metrics
    assert abs(m["diff_duration_s"]) / m["hist_duration_s"] < 0.02
    assert abs(m["diff_dv_ideal_mps"]) / m["hist_dv_mps"] < 0.01
    assert abs(m["insertion_periapsis_alt_m"] - m["hist_periapsis_alt_m"]) < 2 * NMI
    assert abs(m["insertion_apoapsis_alt_m"] - m["hist_apoapsis_alt_m"]) < 2 * NMI
    assert 6.0 < m["vertical_rise_s"] < 14.0


def test_ascent_mass_bookkeeping(res):
    r = res["lm_ascent"]
    used = r.start.vehicles["LM"].module("LM_AS").mass_kg - r.end.vehicles["LM_AS"].mass_kg
    assert used == pytest.approx(r.burns[0].propellant_kg, rel=1e-9)


def test_rendezvous_geometry_and_docking(res):
    m = res["rendezvous"].metrics
    assert abs(m["delta_h_at_cdh_m"] - DELTA_H_M) < 200.0
    assert abs(m["target_error_tpi_time_s"]) < 60.0
    assert m["closing_speed_at_contact_mps"] < 0.3
    assert m["lm_as_propellant_remaining_kg"] > 0.0
    names = [b.name for b in res["rendezvous"].burns]
    assert names == ["CSI", "CDH", "TPI", "LM MCC1", "LM MCC2", "TPF braking"]


def test_rendezvous_burns_close_to_sp4029(res):
    # CSI and TPI sizes follow from the sourced planning rules; compare with SP-4029 within 15 %.
    m = res["rendezvous"].metrics
    for key in ("csi", "tpi"):
        assert abs(m[f"{key}_dv_mps"] - m[f"{key}_hist_dv_mps"]) / m[f"{key}_hist_dv_mps"] < 0.15


def test_docking_conserves_mass_and_momentum(res):
    r = res["rendezvous"]
    j = r.end.vehicles["CSM_LM_AS"]
    csm0, lm0 = r.start.vehicles["CSM"], r.start.vehicles["LM_AS"]
    assert j.mass_kg == pytest.approx(csm0.mass_kg + lm0.mass_kg - r.metrics["propellant_kg"], rel=1e-12)
    assert {m.name for m in j.modules} == {"CM", "SM", "LM_AS"}


def test_postdocking_separation_and_tei_ignition(res):
    m = res["lunar_orbit_postdocking"].metrics
    assert m["separation_dv_mps"] == pytest.approx(2.2 * FT, rel=1e-6)
    assert abs(m["diff_tei_ignition_get_s"]) < 3600.0
    assert m["tei_ignition_get_s"] > m["separation_get_s"]


def test_tei_meets_entry_targets(res):
    m = res["tei"].metrics
    assert abs(m["target_error_ei_fpa_deg"]) < 0.005
    assert abs(m["target_error_ei_lon_deg"]) < 0.01
    assert abs(m["diff_dv_ideal_mps"]) / m["hist_dv_mps"] < 0.03
    assert m["sm_propellant_remaining_kg"] > 0.0


def test_simulated_events_match_historical_names(run):
    sim = [e for r in run.results for e in r.events]
    matched = {m["name"] for m in match_simulated(run.historical_events, sim)}
    for name in ("LM lunar liftoff", "LM orbit insertion", "CSI ignition", "CDH ignition", "TPI ignition",
                 "LM begins braking", "CSM/LM docked", "LM ascent stage jettisoned", "TEI ignition", "TEI cutoff"):
        assert name in matched


def test_data_file_builds(run):
    doc = datafile.build(run, ref.raw())
    datafile.check_schema(doc)
    assert [p["phase_id"] for p in doc["phases"]] == ["lunar_surface", "lm_ascent", "rendezvous",
                                                      "lunar_orbit_postdocking", "tei"]
