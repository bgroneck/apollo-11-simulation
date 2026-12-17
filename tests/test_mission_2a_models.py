"""Phase-2A building blocks: atmosphere, engine calibration, steering law, finite burns,
multi-leg cislunar coasts, entry-interface height and landing-site geometry."""

import numpy as np
import pytest

from mission import reference as ref
from mission.constants import FT, G0, MU_MOON, R_MOON
from mission.forces import TwoBody, earth_centred_nbody
from mission.frames import (earth_pole_eci, ecef_to_geodetic, eci_to_ecef, lvlh_matrix)
from mission.phases import cislunar, saturn_v as sv
from mission.phases.maneuver import Engine, burn_propagation, burn_record
from mission.phases.spacecraft import site_crossrange_m, site_unit_mci, sps_engine
from mission.propagate import coast


def test_us76_atmosphere_reference_points():
    rho0, p0, a0 = sv.atmosphere(0.0)
    assert p0 == pytest.approx(101325.0)
    assert rho0 == pytest.approx(1.225, rel=1e-3)
    assert a0 == pytest.approx(340.29, abs=0.05)
    # Tropopause (geopotential 11 km): T = 216.65 K, p = 22632 Pa.
    h11 = 11000.0 * 6356766.0 / (6356766.0 - 11000.0)
    _, p11, a11 = sv.atmosphere(h11)
    assert p11 == pytest.approx(22632.06, rel=1e-4)
    assert a11 == pytest.approx(np.sqrt(1.4 * 287.053 * 216.65), rel=1e-6)
    # Density decreases monotonically through the layers and above 86 km.
    rhos = [sv.atmosphere(h)[0] for h in np.linspace(0, 150e3, 61)]
    assert np.all(np.diff(rhos) < 0)


def test_engine_calibration_uses_usable_propellant_at_historical_cutoffs():
    e = sv.calibrated_engines()
    m = ref.module_masses()
    ic_burned = e["S-IC x5"].mdot_kgps * sv.S_IC_CECO_S + e["S-IC x4"].mdot_kgps * (sv.S_IC_OECO_S - sv.S_IC_CECO_S)
    assert ic_burned == pytest.approx(m["S-IC"].propellant_kg - sv.S_IC_HOLDDOWN_PROP_KG - sv.S_IC_RESIDUAL_KG)
    ii_burned = (e["S-II x5"].mdot_kgps * (sv.S_II_CECO_S - sv.S_II_ESC_S)
                 + e["S-II x4"].mdot_kgps * (sv.S_II_OECO_S - sv.S_II_CECO_S))
    assert ii_burned == pytest.approx(m["S-II"].propellant_kg - sv.S_II_RESIDUAL_KG)
    # Sea-level thrust equals mdot g0 Isp_sl by construction of the exit area.
    f1 = e["S-IC x5"]
    assert f1.thrust_N(sv.P0_PA) == pytest.approx(f1.mdot_kgps * G0 * sv.S_IC_ISP_SL_S)
    assert f1.thrust_N(0.0) == pytest.approx(f1.mdot_kgps * G0 * sv.F1_ISP_VAC_S)
    # The calibrated F-1 sea-level thrust is within 5 % of the AS-506 predicted 6,727 kN per engine.
    assert f1.thrust_N(sv.P0_PA) / 5 == pytest.approx(6727e3, rel=0.05)


def test_sps_engine_reproduces_sp4029_loi1_record():
    eng = sps_engine()
    m0, mf = ref.lb("csm_lm_loi_ignition"), ref.lb("csm_lm_loi_cutoff")
    loi = ref.maneuver("loi1")
    assert eng.isp_s * G0 * np.log(m0 / mf) == pytest.approx(loi["dv_mps"])
    assert (m0 - mf) / eng.mdot_kgps == pytest.approx(loi["duration_s"])


def test_steering_basis_is_orthonormal_and_downrange_is_along_motion():
    eoi = ref.eoi_state().vehicles["SATURN"]
    h = np.cross(eoi.r_m, eoi.v_mps)
    B = sv.basis_from(eoi.r_m, h)
    assert B @ B.T == pytest.approx(np.eye(3), abs=1e-12)
    # (downrange, radial, orbit normal) is left-handed: x cross y = -z for prograde motion.
    assert np.cross(B[0], B[1]) == pytest.approx(-B[2], abs=1e-12)
    assert B[0] @ eoi.v_mps > 0.99 * np.linalg.norm(eoi.v_mps)
    law = sv.LinearTangent(B, 100.0, np.array([0.5, -1e-3, 0.01, 0.0]))
    u = law.direction(200.0)
    assert np.linalg.norm(u) == pytest.approx(1.0)
    # tan(pitch in the basis) is linear in time: A + B tau.
    assert (B[1] @ u) / (B[0] @ u) == pytest.approx(0.5 - 1e-3 * 100.0)


def _circular_moon_orbit(alt=110e3):
    r = np.array([R_MOON + alt, 0.0, 0.0])
    v = np.array([0.0, np.sqrt(MU_MOON / r[0]), 0.0])
    return r, v


@pytest.mark.parametrize("dv", [[0.0, -30.0, 0.0], [5.0, 20.0, -3.0]])
def test_finite_burn_cuts_off_at_requested_sensed_dv(dv):
    r, v = _circular_moon_orbit()
    eng = Engine("test", 45000.0, 311.0, "LM_DS")
    model = TwoBody(MU_MOON, "MCI")
    prop, reason = burn_propagation(model, 0.0, r, v, 15000.0, dv, eng, step_s=0.2, guidance_period_s=2.0)
    assert reason == "dv"
    rec = burn_record(prop, "b", "LM", eng, "test")
    # Rocket equation and the integral of |T|/m agree with the requested magnitude, to the
    # cutoff-time tolerance (1e-4 s at up to 3 m/s^2 -> 3e-4 m/s).
    assert rec.dv_ideal_mps == pytest.approx(np.linalg.norm(dv), abs=5e-4)
    assert rec.dv_achieved_mps == pytest.approx(rec.dv_ideal_mps, abs=1e-6)
    assert rec.duration_s == pytest.approx(rec.propellant_kg / eng.mdot_kgps, rel=1e-9)
    # Thrust direction held in LVLH: its LVLH components are constant during the burn.
    d0 = lvlh_matrix(prop.states[0, :3], prop.states[0, 3:6]) @ prop.thrust[0]
    d1 = lvlh_matrix(prop.states[-2, :3], prop.states[-2, 3:6]) @ prop.thrust[-1]
    assert d0 / np.linalg.norm(d0) == pytest.approx(np.array(dv) / np.linalg.norm(dv), abs=0.02)
    assert d1 / np.linalg.norm(d1) == pytest.approx(np.array(dv) / np.linalg.norm(dv), abs=0.02)


def test_finite_burn_stops_when_propellant_runs_out():
    r, v = _circular_moon_orbit()
    eng = Engine("test", 45000.0, 311.0, "LM_DS")
    prop, reason = burn_propagation(TwoBody(MU_MOON, "MCI"), 0.0, r, v, 15000.0, [0, -500.0, 0], eng,
                                    min_mass_kg=14900.0)
    assert reason == "propellant"
    assert prop.states[-1, 6] == pytest.approx(14900.0, abs=1e-3)


def test_multileg_coast_matches_single_model_integration():
    """Switching step between regions (far 60 s -> near-Earth 10 s) must not change the trajectory.

    Start: the entry-interface state coasted back 12 h (about 100,000 km out); reference: one
    Earth-centred integration at 10 s, which is accurate away from the Moon."""
    ei = ref.entry_interface_state().vehicles["CM"]
    t0 = ei.get_s - 12 * 3600.0
    back = coast(earth_centred_nbody(), ei.get_s, np.r_[ei.r_m, ei.v_mps, ei.mass_kg], t0, 10.0)
    x0 = back.states[-1]
    t_end = ei.get_s - 600.0
    res = cislunar.coast(t0, x0[:3], x0[3:6], x0[6], get_end=t_end)
    assert len(res.props) == 2   # far leg (60 s) then near-Earth leg (10 s)
    one = coast(earth_centred_nbody(), t0, x0, t_end, 10.0)
    assert np.linalg.norm(res.r_m - one.states[-1, :3]) < 5.0
    assert np.linalg.norm(res.v_mps - one.states[-1, 3:6]) < 5e-3


def test_entry_height_approximation_matches_geodetic_height():
    ei = ref.entry_interface_state().vehicles["CM"]
    pole = earth_pole_eci(ei.get_s)
    r_f, _ = eci_to_ecef(ei.get_s, ei.r_m, ei.v_mps)
    h = ecef_to_geodetic(r_f)[2]
    assert cislunar.ellipsoid_height(ei.r_m, pole) == pytest.approx(h, abs=20.0)
    assert h == pytest.approx(400000.72 * FT, abs=1.0)


def test_site_crossrange_is_zero_for_a_plane_through_the_site_and_signed():
    t = 369000.0
    s = site_unit_mci(t)
    n = np.cross(s, [0.0, 0.0, 1.0])
    n /= np.linalg.norm(n)
    r = (R_MOON + 15e3) * s
    v = 1700.0 * np.cross(n, s)
    assert site_crossrange_m(r, v, t) == pytest.approx(0.0, abs=1e-6)
    # Tilting the plane by 0.01 rad about the site's direction leaves it in the plane;
    # tilting about the along-track direction moves the site off it by R_MOON * 0.01.
    along = np.cross(n, s)
    rot = np.cos(0.01) * s + np.sin(0.01) * n
    assert abs(site_crossrange_m((R_MOON + 15e3) * rot, v, t)) == pytest.approx(R_MOON * 0.01, rel=1e-3)
    assert along @ v > 0
