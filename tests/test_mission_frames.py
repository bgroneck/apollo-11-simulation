"""Frame transformations: round trips, consistency with descent/, and checks against NASA tables and Horizons."""

import numpy as np
import pytest

from descent.gravity import moon_rotation_in_L
from mission import frames as F
from mission import reference as ref
from mission.constants import FT, NMI, R_MOON
from mission.ephemeris import moon_state
from mission.phasekit import orbit_summary
from mission.timescales import parse_get, utc_to_get

RNG = np.random.default_rng(20261217)


def _random_state(scale_r, scale_v):
    return RNG.normal(size=3) * scale_r, RNG.normal(size=3) * scale_v


def test_eci_ecef_round_trip():
    for get in (0.0, 1.0e4, 7.0e5):
        r, v = _random_state(7e6, 7e3)
        r2, v2 = F.ecef_to_eci(get, *F.eci_to_ecef(get, r, v))
        np.testing.assert_allclose(r2, r, atol=1e-7)
        np.testing.assert_allclose(v2, v, atol=1e-10)


def test_eci_to_ecef_matrix_is_rotation():
    M = F.eci_to_ecef_matrix(12345.0)
    np.testing.assert_allclose(M @ M.T, np.eye(3), atol=1e-14)
    assert np.linalg.det(M) == pytest.approx(1.0, abs=1e-14)


def test_ecef_velocity_of_fixed_point_is_rotation():
    # A point fixed on Earth: its ECI velocity equals the finite difference of its ECI position.
    r_f = F.geodetic_to_ecef(np.radians(28.6), np.radians(-80.6), 0.0)
    t, h = 5000.0, 1.0
    rp, _ = F.ecef_to_eci(t + h, r_f, np.zeros(3))
    rm, _ = F.ecef_to_eci(t - h, r_f, np.zeros(3))
    _, v = F.ecef_to_eci(t, r_f, np.zeros(3))
    np.testing.assert_allclose(v, (rp - rm) / (2 * h), atol=1e-4)


def test_geodetic_round_trip():
    for lat, lon, h in ((28.6, -80.6, 59.0), (-89.0, 10.0, 1e5), (0.0, 179.0, -50.0), (45.0, 0.0, 1.2e7)):
        r = F.geodetic_to_ecef(np.radians(lat), np.radians(lon), h)
        lat2, lon2, h2 = F.ecef_to_geodetic(r)
        assert np.degrees(lat2) == pytest.approx(lat, abs=1e-10)
        assert np.degrees(lon2) == pytest.approx(lon, abs=1e-10)
        assert h2 == pytest.approx(h, abs=1e-5)


def test_pad_matches_sp4029_liftoff_row():
    # SP-4029 prints geocentric latitude 28.4470 deg; on WGS-84 this is
    # geodetic 28.6085 deg (LC-39A). The printed space-fixed velocity at
    # liftoff, 1340.7 ft/s due east, is the Earth's rotation at the pad.
    pad = ref.pad_state().vehicles["SATURN"]
    lat, _, _ = F.ecef_to_geodetic(F.eci_to_ecef(0.0, pad.r_m, pad.v_mps)[0])
    assert np.degrees(lat) == pytest.approx(28.6085, abs=1e-3)
    speed, fpa, heading = F.flight_angles(pad.r_m, pad.v_mps, F.earth_pole_eci(0.0))
    assert speed / FT == pytest.approx(1340.7, abs=0.5)
    assert np.degrees(heading) == pytest.approx(90.0, abs=1e-6)


def test_eoi_state_reproduces_sp4029_orbit():
    # The insertion row (position, speed, flight angles) must give the
    # printed orbit: 98.9 x 100.4 n mi, 32.521 deg, 88.18 min. Tolerances
    # cover the unstated altitude reference (sphere vs ellipsoid).
    s = ref.eoi_state().vehicles["SATURN"]
    o = orbit_summary(s.get_s, s.r_m, s.v_mps, "earth")
    assert o["periapsis_alt_m"] / NMI == pytest.approx(98.9, abs=0.3)
    assert o["apoapsis_alt_m"] / NMI == pytest.approx(100.4, abs=0.3)
    assert o["inclination_deg"] == pytest.approx(32.521, abs=0.01)
    assert o["period_s"] / 60 == pytest.approx(88.18, abs=0.05)


def test_flight_angles_round_trip():
    r = np.array([6.5e6, 1e6, 2e6])
    pole = np.array([0.0, 0.0, 1.0])
    v = F.velocity_from_flight_angles(r, 11000.0, np.radians(-6.5), np.radians(50.0), pole)
    speed, fpa, heading = F.flight_angles(r, v, pole)
    assert speed == pytest.approx(11000.0)
    assert np.degrees(fpa) == pytest.approx(-6.5)
    assert np.degrees(heading) == pytest.approx(50.0)


def test_moon_orientation_against_horizons_sub_earth_points():
    # Horizons MOON_ME sub-Earth longitude/latitude (DE441). IAU 2009 model
    # differs from ME by < 1 km; measured agreement 0.003 deg.
    for row in ref.raw()["horizons_check"]["moon_sub_earth_point"]:
        y, mo, d = (int(x) for x in row["utc"][:10].split("-"))
        g = utc_to_get(y, mo, d)
        r_moon, _ = moon_state(g)
        lat, lon, _ = F.selenographic(F.mci_to_mcmf_matrix(g) @ (-r_moon))
        assert np.degrees(lat) == pytest.approx(row["lat_deg"], abs=0.01)
        assert (np.degrees(lon) - row["lon_deg"] + 180) % 360 - 180 == pytest.approx(0.0, abs=0.01)


def test_moon_rotation_rate():
    w = F.moon_angular_velocity_mcmf(3.6e5)
    # Mean rate 13.17635815 deg/day about the pole, small physical-libration terms.
    assert w[2] == pytest.approx(np.radians(13.17635815) / 86400, rel=2e-3)
    assert np.hypot(w[0], w[1]) < 1e-3 * w[2]


def test_mci_mcmf_round_trip_and_fixed_point_velocity():
    g = parse_get("102:45:39.9")
    r, v = _random_state(1.8e6, 1.6e3)
    r2, v2 = F.mcmf_to_mci(g, *F.mci_to_mcmf(g, r, v))
    np.testing.assert_allclose(r2, r, atol=1e-7)
    np.testing.assert_allclose(v2, v, atol=1e-10)
    p = F.selenographic_to_mcmf(0.0118, 0.41, 0.0)
    h = 5.0
    rp, _ = F.mcmf_to_mci(g + h, p, np.zeros(3))
    rm, _ = F.mcmf_to_mci(g - h, p, np.zeros(3))
    _, vi = F.mcmf_to_mci(g, p, np.zeros(3))
    np.testing.assert_allclose(vi, (rp - rm) / (2 * h), atol=1e-6)


def test_landing_frame_round_trip_and_site_origin():
    lat, lon, az = np.radians(0.67408), np.radians(23.47297), np.radians(270.0)
    site = F.selenographic_to_mcmf(lat, lon, 0.0)
    rL, vL = F.mcmf_to_landing(site, np.zeros(3), lat, lon, az)
    np.testing.assert_allclose(rL, 0.0, atol=1e-8)
    g = parse_get("102:33:05.01")
    r, v = F.landing_to_eci(g, np.array([-480e3, 3e3, -50e3]), np.array([1690.0, 1.0, -2.0]), lat, lon, az)
    r2, v2 = F.eci_to_landing(g, r, v, lat, lon, az)
    np.testing.assert_allclose(r2, [-480e3, 3e3, -50e3], atol=1e-6)
    np.testing.assert_allclose(v2, [1690.0, 1.0, -2.0], atol=1e-9)


def test_landing_frame_matches_descent_conventions():
    # descent/gravity.py: omega in L = rate (cos lat cos az, cos lat sin az, sin lat)
    # for a spin axis along the body pole. The L axes here must reproduce it.
    lat, lon, az = np.radians(0.67408), np.radians(23.47297), np.radians(270.0)
    C = F.landing_frame_matrix(lat, lon, az)
    w = C.T @ np.array([0.0, 0.0, 1.0])
    np.testing.assert_allclose(w, moon_rotation_in_L(1.0, 0.67408, 270.0), atol=1e-14)
    np.testing.assert_allclose(C.T @ C, np.eye(3), atol=1e-14)
    # Site at radius R: Moon centre at (0, 0, -R) in L, as in descent/.
    rL, _ = F.mcmf_to_landing(np.zeros(3), np.zeros(3), lat, lon, az)
    np.testing.assert_allclose(rL, [0.0, 0.0, -R_MOON], atol=1e-8)


def test_lvlh_round_trip_and_co_orbiting_point():
    mu = 4.9028e12
    rt = np.array([1.85e6, 0.0, 0.0])
    vt = np.array([0.0, np.sqrt(mu / 1.85e6), 0.0])
    rc, vc = rt + np.array([100.0, -2000.0, 50.0]), vt + np.array([0.3, -1.0, 0.2])
    rr, vr = F.to_lvlh(rt, vt, rc, vc)
    rc2, vc2 = F.from_lvlh(rt, vt, rr, vr)
    np.testing.assert_allclose(rc2, rc, atol=1e-8)
    np.testing.assert_allclose(vc2, vc, atol=1e-10)
    # A point on the same circular orbit, 1 deg ahead: relative velocity in LVLH ~ 0.
    th = np.radians(1.0)
    rc = 1.85e6 * np.array([np.cos(th), np.sin(th), 0.0])
    vc = np.sqrt(mu / 1.85e6) * np.array([-np.sin(th), np.cos(th), 0.0])
    rr, vr = F.to_lvlh(rt, vt, rc, vc)
    assert rr[1] > 0  # ahead = +y
    assert np.linalg.norm(vr) < 1e-9
