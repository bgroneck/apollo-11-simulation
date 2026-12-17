"""Mission thread 2C: atmosphere, CM aerodynamics, Apollo entry guidance and the entry phase.

The nominal entry (from the historical entry-interface state) is run once per
module (about 7 s) and shared by the phase-level tests.
"""

import numpy as np
import pytest

from mission import datafile, reference
from mission.aero import CMAero, Parachutes, aero_acceleration, lift_axes
from mission.atmosphere import density
from mission.constants import FT, G0, NMI, OMEGA_EARTH
from mission.contract import HandoffState, MissionContext, Module, VehicleState, validate_result
from mission.entry_guidance import (C16, C17, FINAL_PHASE_TABLE, HS, NM, EntryGuidance,
                                    final_phase_reference)
from mission.frames import earth_pole_eci, flight_angles, velocity_from_flight_angles
from mission.phases.entry import EntryPhase, RollLoop, comparison_table, wrap_pi
from mission.runner import run_mission


# ---------------------------------------------------------------- atmosphere

def test_atmosphere_standard_values_and_continuity():
    # U.S. Standard Atmosphere 1976 sea-level and 11 km densities [UNVERIFIED reference values].
    assert density(0.0) == pytest.approx(1.2250, rel=1e-4)
    assert density(11000.0) == pytest.approx(0.36480, rel=2e-3)
    # The hydrostatic layers and the upper table meet at 86 km.
    assert density(85999.0) == pytest.approx(density(86000.0), rel=2e-3)
    h = np.linspace(0.0, 149000.0, 500)
    rho = np.array([density(x) for x in h])
    assert np.all(np.diff(rho) < 0.0)
    assert density(150001.0) == 0.0


# ---------------------------------------------------------------- aerodynamics

def test_lift_geometry_and_lift_to_drag():
    r = np.array([6.478e6, 0.0, 0.0])
    v = np.array([-500.0, 7000.0, 1000.0])
    omega = np.zeros(3)
    aero = CMAero()
    a0, mag = aero_acceleration(r, v, 5000.0, 60000.0, 0.0, aero.cda_m2, aero.lift_to_drag, omega)
    v_hat, up, right = lift_axes(r, v)
    drag = -(a0 @ v_hat)
    lift = a0 - (a0 @ v_hat) * v_hat
    assert np.linalg.norm(lift) / drag == pytest.approx(aero.lift_to_drag, rel=1e-12)
    assert lift @ up > 0.0 and abs(lift @ right) < 1e-12 * drag     # bank 0: lift straight up
    a90, _ = aero_acceleration(r, v, 5000.0, 60000.0, np.pi / 2, aero.cda_m2, aero.lift_to_drag, omega)
    lift90 = a90 - (a90 @ v_hat) * v_hat
    assert lift90 @ right == pytest.approx(np.linalg.norm(lift90), rel=1e-12)   # bank +90: lift right
    assert mag == pytest.approx(np.hypot(drag, np.linalg.norm(lift)), rel=1e-12)
    # Right is to the right of the velocity seen from above: for v north and r up, right is east.
    _, _, rr = lift_axes(np.array([0.0, 0.0, 1.0]), np.array([0.0, 1.0, 0.0]))
    np.testing.assert_allclose(rr, [1.0, 0.0, 0.0], atol=1e-15)


def test_drag_uses_air_relative_velocity():
    # A body at rest in the rotating atmosphere feels no aerodynamic force.
    pole = np.array([0.0, 0.0, 1.0])
    omega = OMEGA_EARTH * pole
    r = np.array([6.4e6, 0.0, 0.0])
    v = np.cross(omega, r)
    a, mag = aero_acceleration(r, v + 1e-9, 5000.0, 1000.0, 0.0, CMAero().cda_m2, 0.0, omega)
    assert mag < 1e-12


def test_parachute_terminal_descent_rate():
    # Sea-level terminal speed under the mains at the CM landing weight: about 9.4 m/s (31 ft/s).
    m = reference.lb("cm_landing")
    cda = CMAero().cda_m2 + Parachutes().main_cda_m2
    v = np.sqrt(2.0 * m * G0 / (density(0.0) * cda))
    assert 8.5 < v < 10.5


# ---------------------------------------------------------------- guidance pieces

def test_final_phase_table_decoding():
    t = FINAL_PHASE_TABLE
    assert np.all(np.diff(t["v_mps"]) > 0.0)
    # Comments in the listing give the first range-to-go entries as 2.18 (0.0008067 x 2700),
    # 8.9 and 22.1 n mi; the first velocity is 994 ft/s.
    np.testing.assert_allclose(t["range_to_go_rad"][:3] / NM, [2.178, 8.9, 22.1], atol=0.01)
    assert t["v_mps"][0] / FT == pytest.approx(994.0, abs=1.0)
    # Physical signs: more drag -> shorter range; climbing faster or more L/D -> longer range.
    assert np.all(t["dr_dd_rad_per_mps2"] < 0.0)
    assert np.all(t["dr_drdot_rad_per_mps"] > 0.0)
    assert np.all(t["dr_dlod_rad"] > 0.0)
    assert np.all(t["drag_ref_mps2"] > 0.0) and np.all(t["rdot_ref_mps"] < 0.0)
    mid = final_phase_reference(0.5 * (t["v_mps"][3] + t["v_mps"][4]))
    assert mid["range_to_go_rad"] == pytest.approx(0.5 * (t["range_to_go_rad"][3] + t["range_to_go_rad"][4]))


def _nav_guidance(V, rdot, D, mode="INITROLL"):
    g = EntryGuidance()
    g.V, g.vsq, g.rdot, g.D = V, (V / 7853.5) ** 2, rdot, D
    g.leq = (g.vsq - 1.0) * 32.2 * FT
    g.latang, g.thetah, g.goneby = 0.0, 0.1, False
    g.mode = mode
    return g


def test_constant_drag_law_on_reference_is_equilibrium_glide():
    # At D = D0 and rdot = RDOTREF the commanded L/D is -LEQ/D0 (the lift that balances
    # the excess of centrifugal over gravitational acceleration), and the gains act with
    # the documented signs: more drag -> more lift up; sinking faster -> more lift up.
    g = _nav_guidance(10000.0, 0.0, 30.0)
    g.d0 = 35.0
    rdotref = -2.0 * HS * g.d0 / g.V
    g.D, g.rdot = g.d0, rdotref
    g._constd()
    assert g.ld == pytest.approx(-g.leq / g.d0, rel=1e-12)
    base = g.ld
    g.D = g.d0 + 1.0
    g._constd()
    assert g.ld - base == pytest.approx(C16 * 1.0, rel=1e-9)
    g.D, g.rdot = g.d0, rdotref - 10.0
    g._constd()
    assert g.ld - base == pytest.approx(C17 * 10.0, rel=1e-9)


def test_final_phase_on_reference_commands_lod():
    v = 5000.0
    ref = final_phase_reference(v)
    g = _nav_guidance(v, ref["rdot_ref_mps"], ref["drag_ref_mps2"], mode="PREDICT3")
    g.gonepast = False
    g.thetah = ref["range_to_go_rad"]
    g._predict3()
    assert g.ld == pytest.approx(g.lod, abs=1e-12)
    # 10 n mi short of the target: L/D rises by 4 x 10 n mi / (dR/d(L/D)).
    g.thetah = ref["range_to_go_rad"] + 10 * NM
    g._predict3()
    assert g.ld == pytest.approx(min(g.lod + 4 * 10 * NM / ref["dr_dlod_rad"], g.lad), abs=1e-12)


def test_lateral_switch_reverses_bank_outside_corridor():
    g = _nav_guidance(7000.0, 0.0, 30.0)
    g.gonepast = False
    g.ld = 0.1
    g.latang = 0.001                      # target slightly right: first bank to the right
    assert g._limit() > 0.0
    g.latang = -0.05                      # far outside the corridor on the other side
    assert g._limit() < 0.0
    assert g.lateral_switches == 1
    assert abs(g.rollc) == pytest.approx(np.arccos(0.1 / g.lad), rel=1e-12)


def test_roll_loop_limits_and_wrap():
    loop = RollLoop(np.radians(20.0), np.radians(9.1))
    rates = []
    for _ in range(200):
        loop.step(np.radians(170.0), False, 0.1)
        rates.append(loop.rate)
    assert max(np.abs(rates)) <= np.radians(20.0) + 1e-12
    assert loop.bank == pytest.approx(np.radians(170.0), abs=np.radians(0.5))
    # From +170 to -170 deg: shortest way is through 180 (20 deg), over the top is 340 deg.
    short = RollLoop(np.radians(20.0), np.radians(9.1), bank=np.radians(170.0))
    short.step(np.radians(-170.0), False, 0.1)
    assert short.rate > 0.0
    top = RollLoop(np.radians(20.0), np.radians(9.1), bank=np.radians(170.0))
    top.step(np.radians(-170.0), True, 0.1)
    assert top.rate < 0.0
    assert wrap_pi(np.radians(190.0)) == pytest.approx(np.radians(-170.0))


# ---------------------------------------------------------------- the phase

@pytest.fixture(scope="module")
def nominal():
    start = reference.entry_interface_state()
    run = run_mission([EntryPhase()], start, MissionContext(reference=reference))
    return start, run


def test_entry_phase_obeys_contract(nominal):
    start, run = nominal
    assert run.ok, run.problems
    res = run.results[0]
    assert validate_result(res, start) == []
    assert run.solver_failures["entry"] == 0
    assert set(res.end.vehicles) == {"CM"}
    seg = res.segments[0]
    assert seg.t_s[0] == start.get_s and seg.t_s[-1] == res.end.get_s
    np.testing.assert_array_equal(seg.r_m[0], start.vehicles["CM"].r_m)
    doc = datafile.build(run, reference.raw())
    datafile.check_schema(doc)


def test_entry_ends_at_sea_level_with_sp4029_landing_mass(nominal):
    _, run = nominal
    res = run.results[0]
    alt = res.segments[0].guidance["altitude_m"]["values"]
    assert abs(alt[-1]) < 1e-3
    assert res.end.vehicles["CM"].mass_kg == pytest.approx(reference.lb("cm_landing"), abs=1e-6)
    names = [e.name for e in res.events]
    order = ["Entry interface", "P64 post-0.05 g (0.05 g sensed)", "P65 up-control", "P67 final phase",
             "Drogue parachutes deployed", "Main parachutes deployed", "Splashdown"]
    assert [n for n in names if n in order] == order


def test_nominal_entry_reaches_target_like_apollo_11(nominal):
    # Loose bounds around the historical values (70-FM-30); the exact numbers are
    # reported in docs/derivation_2C_entry.md, not tuned to.
    m = nominal[1].results[0].metrics
    assert m["target_error_splashdown_miss_m"] < 5 * NMI
    assert 5.5 < m["max_load_g"] < 8.0
    assert 70.0 < m["ei_to_max_load_s"] < 95.0
    assert abs(m["relative_range_nmi"] - 1497.0) < 20.0
    assert m["huntest_final_lewd"] > 0.0
    assert len(comparison_table(m)) > 10


def test_entry_drops_other_vehicles_with_an_event():
    ei = reference.entry_interface_state()
    cm = ei.vehicles["CM"]
    sm = VehicleState("SM", ei.get_s, cm.r_m + 100.0, cm.v_mps, (Module("SM", 6000.0),))
    start = HandoffState(ei.get_s, {"CM": cm, "SM": sm}, "CM")
    phase = EntryPhase(t_max_s=3000.0)
    res = phase.run(start, MissionContext(reference=reference))
    assert set(res.end.vehicles) == {"CM"}
    assert any(e.name == "SM not simulated in entry" for e in res.events)


def test_steeper_entry_still_guided_to_target():
    # A deterministic off-nominal check (not a dispersion study): EI flight-path
    # angle 0.4 deg steeper than the reference.
    ei = reference.entry_interface_state()
    cm = ei.vehicles["CM"]
    pole = earth_pole_eci(ei.get_s)
    s, fpa, hdg = flight_angles(cm.r_m, cm.v_mps, pole)
    v = velocity_from_flight_angles(cm.r_m, s, fpa - np.radians(0.4), hdg, pole)
    start = HandoffState(ei.get_s, {"CM": cm.with_motion(ei.get_s, cm.r_m, v)}, "CM")
    m = EntryPhase().run(start, MissionContext(reference=reference)).metrics
    assert m["target_error_splashdown_miss_m"] < 5 * NMI
    assert m["max_load_g"] > 7.0          # steeper entry, higher peak load
