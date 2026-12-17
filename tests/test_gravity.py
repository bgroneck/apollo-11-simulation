"""Spherical-Moon gravity in the landing-site frame: geometry, orbit invariants, rotating-frame terms."""

import numpy as np
import pytest

from descent.dynamics import derivatives, propagate
from descent.gravity import SphericalMoonGravity, moon_rotation_in_L

MU = 4.9028e12   # m^3/s^2, value only needs to be realistic for these checks
R = 1737400.0    # m


def coast(gravity):
    return lambda t, x: derivatives(x, np.zeros(3), gravity, isp_s=300.0)


def rotation_matrix(axis, angle):
    """Rodrigues rotation matrix about unit axis by angle (rad)."""
    k = axis / np.linalg.norm(axis)
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + np.sin(angle) * K + (1 - np.cos(angle)) * K @ K


def test_surface_gravity_at_site_points_down():
    grav = SphericalMoonGravity(MU, R)
    a = grav.acceleration(np.zeros(3), np.zeros(3))
    np.testing.assert_allclose(a, [0.0, 0.0, -MU / R**2], rtol=1e-12)
    assert grav.altitude(np.zeros(3)) == pytest.approx(0.0, abs=1e-9)


def test_state_from_arc_geometry():
    grav = SphericalMoonGravity(MU, R)
    r, v = grav.state_from_arc(-480e3, 15240.0, 1690.0, -3.0)
    assert grav.altitude(r) == pytest.approx(15240.0, abs=1e-6)
    assert grav.surface_distance(r, np.zeros(3)) == pytest.approx(480e3, rel=1e-12)
    up = grav.local_up(r)
    assert v @ up == pytest.approx(-3.0, abs=1e-9)
    assert np.linalg.norm(v - (v @ up) * up) == pytest.approx(1690.0, abs=1e-9)
    # Far uprange the vehicle is below the site's tangent plane z = 0.
    assert r[2] < -50e3


def test_circular_orbit_keeps_radius_and_energy():
    """Non-rotating frame: a circular orbit stays circular; energy is conserved."""
    grav = SphericalMoonGravity(MU, R)
    r0, _ = grav.state_from_arc(0.0, 15240.0, 0.0, 0.0)
    rad = R + 15240.0
    _, v0 = grav.state_from_arc(0.0, 15240.0, np.sqrt(MU / rad), 0.0)
    x0 = np.concatenate([r0, v0, [15000.0]])
    x = propagate(coast(grav), 0.0, x0, 1.0, 2000)  # about 0.3 of an orbit
    p = x[0:3] - grav.center
    assert np.linalg.norm(p) == pytest.approx(rad, abs=1e-3)
    energy = lambda r, v: 0.5 * v @ v - MU / np.linalg.norm(r - grav.center)
    assert energy(x[0:3], x[3:6]) == pytest.approx(energy(r0, v0), rel=1e-11)


def test_rotating_frame_matches_inertial_propagation():
    """Propagate in the rotating frame and in a non-rotating frame; map and compare.

    The spin rate is exaggerated (1e-3 rad/s, about 380 times the Moon's) so
    the Coriolis and centrifugal terms change the result by kilometres.
    """
    omega = moon_rotation_in_L(1e-3, site_latitude_deg=30.0, approach_azimuth_deg=250.0)
    rot = SphericalMoonGravity(MU, R, omega)
    inert = SphericalMoonGravity(MU, R)
    r0, v0_L = rot.state_from_arc(-200e3, 12000.0, 1500.0, -10.0)
    p0 = r0 - rot.center
    v0_I = v0_L + np.cross(omega, p0)  # velocity seen in the non-rotating frame
    t_end, h = 300.0, 0.1
    n = int(round(t_end / h))
    x_L = propagate(coast(rot), 0.0, np.concatenate([r0, v0_L, [1.0]]), h, n)
    x_I = propagate(coast(inert), 0.0, np.concatenate([r0, v0_I, [1.0]]), h, n)
    # Frames coincide at t = 0; afterwards L has turned by |omega| t about omega.
    Q = rotation_matrix(omega, -np.linalg.norm(omega) * t_end)  # inertial -> rotating components
    p_L = Q @ (x_I[0:3] - inert.center)
    v_L = Q @ x_I[3:6] - np.cross(omega, p_L)
    np.testing.assert_allclose(x_L[0:3] - rot.center, p_L, atol=1e-5)
    np.testing.assert_allclose(x_L[3:6], v_L, atol=1e-7)
    # Sanity: the rotating terms matter at this rate.
    x_no_rot = propagate(coast(inert), 0.0, np.concatenate([r0, v0_L, [1.0]]), h, n)
    assert np.linalg.norm(x_no_rot[0:3] - x_L[0:3]) > 1e3


def test_moon_rotation_vector_components():
    w = moon_rotation_in_L(2.0, site_latitude_deg=0.0, approach_azimuth_deg=90.0)  # x east
    np.testing.assert_allclose(w, [0.0, 2.0, 0.0], atol=1e-12)  # y = north
    w = moon_rotation_in_L(2.0, site_latitude_deg=0.0, approach_azimuth_deg=270.0)  # x west
    np.testing.assert_allclose(w, [0.0, -2.0, 0.0], atol=1e-12)  # y = south
    w = moon_rotation_in_L(2.0, site_latitude_deg=90.0, approach_azimuth_deg=0.0)
    np.testing.assert_allclose(w, [0.0, 0.0, 2.0], atol=1e-12)
