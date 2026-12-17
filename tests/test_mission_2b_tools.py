"""Mission Phase 2B: unit tests of the guidance and planning tools (fast, no full phases)."""

import numpy as np
import pytest

from mission.constants import MU_EARTH, MU_MOON, R_MOON
from mission.forces import TwoBody
from mission.kepler import Elements, apsides, eccentricity_vector, kepler_propagate, state_from_elements
from mission.phasekit import burn_from_propagation
from mission.phases import lm_ascent, rendezvous, tei


def test_linear_accel_command_meets_both_end_conditions():
    # Integrate a(s) = A + B s exactly over tgo and compare with the requested dv, dr.
    dv, dr, tgo = 12.0, -350.0, 80.0
    A = lm_ascent.linear_accel_command(dv, dr, tgo)
    B = 6.0 * dv / tgo**2 - 12.0 * dr / tgo**3
    assert A * tgo + B * tgo**2 / 2 == pytest.approx(dv, rel=1e-12)
    assert A * tgo**2 / 2 + B * tgo**3 / 6 == pytest.approx(dr, rel=1e-12)


def test_insertion_targets_from_tn_d6846():
    r, vr, vh = lm_ascent.insertion_targets()
    assert r - R_MOON == pytest.approx(18288.0)
    assert np.hypot(vr, vh) == pytest.approx(5535.6 * 0.3048)


def test_hermite_ephemeris_matches_kepler():
    r0 = np.array([R_MOON + 110e3, 0.0, 0.0])
    v0 = np.array([0.0, np.sqrt(MU_MOON / r0[0]) * 1.01, 30.0])
    t = np.arange(0.0, 3000.0 + 1e-9, 10.0)
    rv = [kepler_propagate(r0, v0, ti, MU_MOON) for ti in t]
    eph = rendezvous.HermiteEphemeris(t, np.array([a for a, _ in rv]), np.array([b for _, b in rv]))
    for s in (3.3, 1234.5, 2999.9):
        r_true, v_true = kepler_propagate(r0, v0, s, MU_MOON)
        r, v = eph(s)
        assert np.linalg.norm(r - r_true) < 1e-3
        assert np.linalg.norm(v - v_true) < 1e-5
    with pytest.raises(ValueError):
        eph(3100.0)


@pytest.mark.parametrize("e", [0.0, 0.02])
def test_time_to_travel_half_orbit(e):
    el = Elements(R_MOON + 100e3, e, 0.3, 0.1, 0.7, 2.0)
    r, v = state_from_elements(el, MU_MOON)
    dt = rendezvous.time_to_travel(r, v, np.pi)
    r2, _ = kepler_propagate(r, v, dt, MU_MOON)
    h = np.cross(r, v)
    ang = np.arctan2(np.cross(r, r2) @ h / np.linalg.norm(h), r @ r2)
    assert abs(abs(ang) - np.pi) < 1e-7


def test_coelliptic_velocity_gives_coelliptic_orbit():
    csm = Elements(R_MOON + 112e3, 0.004, 0.02, 0.5, 1.0, 0.3)
    r_c, v_c = state_from_elements(csm, MU_MOON)
    # LM on a lower, more eccentric orbit, 4 deg behind the CSM.
    lm = Elements(R_MOON + 82e3, 0.01, 0.02, 0.5, 1.0, 0.3 - np.radians(4.0))
    r_l, v_l = state_from_elements(lm, MU_MOON)
    v_new, dh = rendezvous.coelliptic_velocity(r_l, v_l, r_c, v_c)
    rp_c, ra_c = apsides(r_c, v_c, MU_MOON)
    rp_l, ra_l = apsides(r_l, v_new, MU_MOON)
    assert rp_c - rp_l == pytest.approx(dh, abs=0.1)   # 0.1 m: round-off in the apsides (1e-8 relative)
    assert ra_c - ra_l == pytest.approx(dh, abs=0.1)
    e_c, e_l = eccentricity_vector(r_c, v_c, MU_MOON), eccentricity_vector(r_l, v_new, MU_MOON)
    # Apse lines parallel (to round-off amplified by the small eccentricity, ~1e-8 / 0.004).
    assert np.degrees(np.arccos(np.clip(e_c @ e_l / np.linalg.norm(e_c) / np.linalg.norm(e_l), -1, 1))) < 1e-3
    assert 30e3 < dh < 50e3


def test_elevation_angle_geometry():
    r_l = np.array([R_MOON + 80e3, 0.0, 0.0])
    v_l = np.array([0.0, 1600.0, 0.0])
    # CSM 30 km above and 60 km ahead (+y is the direction of motion).
    e, ahead = rendezvous.elevation_angle(r_l, v_l, r_l + np.array([30e3, 60e3, 0.0]))
    assert ahead and np.degrees(e) == pytest.approx(np.degrees(np.arctan2(30, 60)), abs=1e-9)
    assert not rendezvous.elevation_angle(r_l, v_l, r_l + np.array([30e3, -60e3, 0.0]))[1]


def test_fixed_direction_burn_delivers_requested_dv():
    model = TwoBody(MU_MOON, "MCI")
    r = np.array([R_MOON + 100e3, 0.0, 0.0])
    v = np.array([0.0, 1630.0, 0.0])
    dv = np.array([0.0, 12.0, 3.0])
    prop = rendezvous.fixed_direction_burn(model, 0.0, np.r_[r, v, 2600.0], dv, 900.0, 290.0)
    b = burn_from_propagation(prop, "x", "LM_AS", "RCS")
    assert b.dv_ideal_mps == pytest.approx(np.linalg.norm(dv), rel=1e-9)
    assert b.dv_achieved_mps == pytest.approx(np.linalg.norm(dv), rel=1e-6)
    assert b.duration_s == pytest.approx(rendezvous.burn_duration(2600.0, np.linalg.norm(dv), 900.0, 290.0))


def test_braking_law_commands_toward_target_and_respects_limits():
    eph = lambda t: (np.zeros(3), np.zeros(3))   # target at rest at the origin
    law = rendezvous.BrakingLaw(eph, thrust_N=900.0, isp_s=290.0)
    x = np.r_[[1000.0, 0.0, 0.0], [0.0, 0.0, 0.0], 2500.0]     # at rest 1 km away
    thrust, isp = law(0.0, x)
    assert thrust[0] < 0.0 and np.linalg.norm(thrust) <= 900.0 + 1e-9
    v_cmd = -1000.0 / rendezvous.BRAKE_TIME_CONSTANT_S
    x[3] = v_cmd   # exactly on the schedule: inside the deadband
    assert law(0.0, x) is None


def test_conic_perigee_of_known_orbit():
    el = Elements(-60e6, 1.1, 0.4, 0.2, 0.3, np.radians(-60.0))   # incoming hyperbola
    r, v = state_from_elements(el, MU_EARTH)
    p = tei.conic_perigee(1000.0, r, v)
    assert p["rp_m"] == pytest.approx(60e6 * 0.1, rel=1e-9)
    rp_vec, vp_vec = kepler_propagate(r, v, p["get_s"] - 1000.0, MU_EARTH)
    assert np.linalg.norm(rp_vec) == pytest.approx(p["rp_m"], rel=1e-9)
    assert abs(rp_vec @ vp_vec) / np.linalg.norm(rp_vec) < 1e-6


def test_ei_residual_wraps_longitude_and_flags_misses():
    targets = {"get_s": 0.0, "fpa_deg": -6.48, "lat_deg": 0.0, "lon_deg": 179.9}
    ei = {"get_s": 5.0, "fpa_deg": -6.0, "lat_deg": 1.0, "lon_deg": -179.9}
    np.testing.assert_allclose(tei.ei_residual(ei, targets, ("get_s", "lon_deg")), [5.0, 0.2], atol=1e-9)
    assert np.all(tei.ei_residual(None, targets, ("fpa_deg",)) >= 1e3)
    assert np.all(tei.ei_residual({"rp_m": 1.0, "get_s": 0.0, "lat_deg": 0.0, "lon_deg": 0.0},
                                  targets, ("fpa_deg",)) >= 1e3)


def test_engine_values_derived_from_sp4029():
    # Derived effective Isp must reproduce the SP-4029 Δv from the SP-4029 weights (by construction),
    # and the derived APS thrust check: m_dot * ve within 2 % of the press-kit 3,500 lbf.
    from mission import reference as ref
    from mission.constants import G0
    m0, mf = ref.lb("lm_as_liftoff"), ref.lb("lm_as_orbit_insertion")
    mdot = (m0 - mf) / ref.maneuver("lm_ascent")["duration_s"]
    assert mdot * lm_ascent.APS_ISP_S * G0 == pytest.approx(lm_ascent.APS_THRUST_N, rel=0.02)
    assert 300.0 < tei.SPS_ISP_S < 330.0
    assert 800.0 < rendezvous.LM_RCS_THRUST_N < 1000.0
