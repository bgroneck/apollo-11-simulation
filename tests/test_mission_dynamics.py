"""Force models, RK4 propagation, conics, Lambert and targeting: invariants and cross-checks."""

import numpy as np
import pytest

from mission import kepler as K
from mission.constants import G0, MU_EARTH, MU_MOON, R_EARTH_EQ
from mission.ephemeris import moon_state
from mission.forces import NBody, TwoBody, j2_acceleration, third_body
from mission.phasekit import burn_from_propagation, eci_to_model, model_to_eci
from mission.propagate import coast, propagate
from mission.targeting import shoot


def circular(mu, radius):
    return np.array([radius, 0.0, 0.0, 0.0, np.sqrt(mu / radius), 0.0, 1000.0])


def test_two_body_energy_and_momentum_conserved():
    # Eccentric LEO-like orbit, 2 revolutions at a 10 s step.
    x0 = np.array([6.7e6, 0.0, 0.0, 0.0, 8.2e3, 1.0e3, 1000.0])
    prop = coast(TwoBody(MU_EARTH), 0.0, x0, 2 * 2 * np.pi * np.sqrt(8e6**3 / MU_EARTH), 10.0)
    e = [K.specific_energy(s[0:3], s[3:6], MU_EARTH) for s in prop.states]
    h = [np.linalg.norm(K.angular_momentum(s[0:3], s[3:6])) for s in prop.states]
    assert np.ptp(e) / abs(e[0]) < 1e-8
    assert np.ptp(h) / h[0] < 1e-8


def test_rk4_fourth_order_and_matches_kepler():
    x0 = np.array([6.7e6, 0.0, 0.0, 0.0, 8.2e3, 1.0e3, 1000.0])
    T = 6000.0
    rk, _ = K.kepler_propagate(x0[0:3], x0[3:6], T, MU_EARTH)
    errs = [np.linalg.norm(coast(TwoBody(MU_EARTH), 0.0, x0, T, h).states[-1, 0:3] - rk) for h in (20.0, 10.0)]
    assert errs[1] < 0.1                         # m, at the 10 s step
    assert 12.0 < errs[0] / errs[1] < 20.0       # ratio 16 for a 4th-order method


def test_forward_backward_coast_round_trip():
    x0 = circular(MU_EARTH, 6.9e6)
    model = NBody("earth", ("moon", "sun"))
    fwd = coast(model, 1000.0, x0, 1000.0 + 20000.0, 10.0)
    back = coast(model, 21000.0, fwd.states[-1], 1000.0, 10.0)
    # RK4 is not time-symmetric: the round trip returns twice the one-way
    # truncation error (about 2 cm here), not round-off.
    np.testing.assert_allclose(back.states[-1, 0:3], x0[0:3], atol=0.1)
    np.testing.assert_allclose(back.t[-1], 1000.0)


def test_kepler_round_trip_and_elements():
    r0, v0 = np.array([7.0e6, 1e5, -2e5]), np.array([100.0, 7600.0, 1000.0])
    r, v = K.kepler_propagate(r0, v0, 3000.0, MU_EARTH)
    rb, vb = K.kepler_propagate(r, v, -3000.0, MU_EARTH)
    np.testing.assert_allclose(rb, r0, atol=1e-6)
    np.testing.assert_allclose(vb, v0, atol=1e-9)
    el = K.elements_from_state(r0, v0, MU_EARTH)
    r2, v2 = K.state_from_elements(el, MU_EARTH)
    np.testing.assert_allclose(r2, r0, atol=1e-6)
    np.testing.assert_allclose(v2, v0, atol=1e-9)


@pytest.mark.parametrize("dt,scale", [(800.0, 1.0), (3000.0, 1.0), (5500.0, 1.0), (20000.0, 1.6)])
def test_lambert_reproduces_kepler_arc(dt, scale):
    # Short way, long way (> 180 deg) and hyperbolic transfers.
    r0, v0 = np.array([7.0e6, 1e5, -2e5]), np.array([100.0, 7600.0, 1000.0]) * scale
    r1, v1 = K.kepler_propagate(r0, v0, dt, MU_EARTH)
    va, vb = K.lambert(r0, r1, dt, MU_EARTH, normal=np.cross(r0, v0))
    np.testing.assert_allclose(va, v0, atol=1e-6)
    np.testing.assert_allclose(vb, v1, atol=1e-6)


def test_j2_is_gradient_of_potential():
    # U = -mu/r * [1 - J2 (R/r)^2 (3 sin^2(phi) - 1)/2]; a = -grad U (central term removed).
    from mission.constants import J2_EARTH
    pole = np.array([0.1, -0.2, 1.0])
    pole /= np.linalg.norm(pole)

    def U(r):
        rn = np.linalg.norm(r)
        s = (r @ pole) / rn
        return MU_EARTH / rn * J2_EARTH * (R_EARTH_EQ / rn) ** 2 * (3 * s * s - 1) / 2

    r = np.array([5.0e6, 3.0e6, 4.0e6])
    h = 1.0
    grad = np.array([(U(r + h * e) - U(r - h * e)) / (2 * h) for e in np.eye(3)])
    np.testing.assert_allclose(j2_acceleration(r, pole), -grad, rtol=1e-6)


def test_third_body_vanishes_far_from_perturber_and_is_tidal():
    s = np.array([3.84e8, 0.0, 0.0])
    a_near = third_body(MU_MOON, s, np.array([7e6, 0.0, 0.0]))
    # Tidal approximation along the line: 2 mu r / s^3.
    assert a_near[0] == pytest.approx(2 * MU_MOON * 7e6 / 3.84e8**3, rel=0.06)
    assert np.linalg.norm(third_body(MU_MOON, s, np.zeros(3))) == 0.0


def test_earth_and_moon_centred_models_agree():
    # The same physics expressed about two origins must give the same ECI
    # trajectory (checks the indirect terms and the frame shifts).
    t0 = 3.0e5
    rm, vm = moon_state(t0)
    r = rm + np.array([1.85e6, 0.0, 0.0])
    v = vm + np.array([0.0, -1.63e3, 0.0])
    earth = NBody("earth", ("moon", "sun"), earth_j2=False)
    moon = NBody("moon", ("earth", "sun"))
    pe = coast(earth, t0, np.r_[r, v, 1.0], t0 + 7200.0, 5.0)
    rr, vv = eci_to_model(t0, moon, r, v)
    pm = coast(moon, t0, np.r_[rr, vv, 1.0], t0 + 7200.0, 5.0)
    r_m_eci, _ = model_to_eci(t0 + 7200.0, moon, pm.states[-1, 0:3], pm.states[-1, 3:6])
    # Limited by the ~3 mm/s mismatch between moon98's velocity and the
    # derivative of its position (test_mission_time_ephemeris) times 2 h, plus
    # round-off in the Earth-centred lunar orbit: allow 50 m.
    assert np.linalg.norm(r_m_eci - pe.states[-1, 0:3]) < 50.0


def test_patched_conic_equals_kepler_outside_soi_and_tracks_nbody():
    # LEO state far from the Moon: one geocentric leg, identical to Kepler.
    x = circular(MU_EARTH, 6.9e6)
    legs, r, v = K.patched_conic(0.0, x[0:3], x[3:6], 6000.0)
    rk, vk = K.kepler_propagate(x[0:3], x[3:6], 6000.0, MU_EARTH)
    assert len(legs) == 1 and legs[0].body == "earth"
    np.testing.assert_allclose(r, rk, atol=1e-3)
    # A lunar orbit stays selenocentric and agrees with n-body to within the
    # Earth's tidal effect over 2 h (a few km).
    t0 = 3.0e5
    rm, vm = moon_state(t0)
    r0, v0 = rm + np.array([1.85e6, 0.0, 0.0]), vm + np.array([0.0, -1.63e3, 0.0])
    legs, r1, _ = K.patched_conic(t0, r0, v0, t0 + 7200.0)
    assert [leg.body for leg in legs] == ["moon"]
    moon = NBody("moon", ("earth", "sun"))
    rr, vv = eci_to_model(t0, moon, r0, v0)
    pm = coast(moon, t0, np.r_[rr, vv, 1.0], t0 + 7200.0, 5.0)
    r_nb, _ = model_to_eci(t0 + 7200.0, moon, pm.states[-1, 0:3], pm.states[-1, 3:6])
    assert np.linalg.norm(r1 - r_nb) < 20e3


def test_soi_radius():
    assert K.R_SOI_MOON == pytest.approx(66.2e6, rel=0.01)


class _NoGravity:
    frame = "ECI"

    def acceleration(self, t, r, v):
        return np.zeros(3)


def test_constant_thrust_burn_matches_rocket_equation():
    isp, thrust, m0 = 314.0, 91e3, 30e3
    prop = propagate(_NoGravity(), 0.0, np.r_[0, 0, 0, 0, 0, 0, m0], 100.0, 0.5,
                     controller=lambda t, x: (np.array([thrust, 0.0, 0.0]), isp), guidance_period_s=2.0)
    mf = m0 - thrust / (isp * G0) * 100.0
    assert prop.states[-1, 6] == pytest.approx(mf, rel=1e-12)
    assert prop.states[-1, 3] == pytest.approx(isp * G0 * np.log(m0 / mf), rel=1e-10)
    burn = burn_from_propagation(prop, "test", "CSM", "SPS")
    assert burn.dv_ideal_mps == pytest.approx(prop.states[-1, 3], rel=1e-10)
    assert burn.dv_achieved_mps == pytest.approx(prop.states[-1, 3], rel=1e-5)
    assert burn.isp_s == pytest.approx(isp)
    assert len(prop.update_times) == 50


def test_event_stops_on_crossing():
    # Free fall from 1000 m at 1.62 m/s^2 crosses z = 0 at sqrt(2000/1.62) s.
    class Flat:
        frame = "MCI"

        def acceleration(self, t, r, v):
            return np.array([0.0, 0.0, -1.62])

    prop = propagate(Flat(), 0.0, np.r_[0, 0, 1000.0, 0, 0, 0, 1.0], 100.0, 1.0,
                     event=lambda t, x: x[2], event_tol_s=1e-9)
    assert prop.stop == "event"
    assert prop.t[-1] == pytest.approx(np.sqrt(2000 / 1.62), abs=1e-6)
    assert abs(prop.states[-1, 2]) < 1e-5


def test_shoot_solves_lambert_like_problem_and_reports_status():
    # Find v0 that reaches r1 after dt (answer known from Kepler).
    r0, v_true = np.array([7.0e6, 0.0, 0.0]), np.array([0.0, 7.8e3, 500.0])
    r1, _ = K.kepler_propagate(r0, v_true, 2000.0, MU_EARTH)
    g = lambda p: K.kepler_propagate(r0, p, 2000.0, MU_EARTH)[0] - r1
    res = shoot(g, v_true + np.array([30.0, -20.0, 10.0]), steps=1e-3, tol=1e-3)
    assert res.converged
    np.testing.assert_allclose(res.p, v_true, atol=1e-5)
    bad = shoot(lambda p: np.array([p[0] ** 2 + 1.0]), np.array([0.3]), steps=1e-6, tol=1e-6, max_iter=5)
    assert not bad.converged
