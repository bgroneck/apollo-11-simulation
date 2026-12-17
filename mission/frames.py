"""Reference frames and transformations for the mission simulation.

Frame definitions are in docs/CONVENTIONS.md ("Mission frames"). Summary:

    ECI   Earth-centred inertial, GCRS / J2000 axes (ephemeris.py).
    ECEF  Earth-centred, Earth-fixed: ECI rotated by IAU 1976/1980
          precession-nutation (erfa.pnm80) and Greenwich apparent sidereal
          time (erfa.gst94). Polar motion is ignored (about 10 m).
    GEO   WGS-84 geodetic latitude, longitude (east positive), height.
    MCI   Moon-centred inertial: ECI axes, origin at the Moon (ephemeris).
    MCMF  Moon-centred, Moon-fixed: IAU WGCCRE 2009 lunar orientation model
          (Archinal et al. 2011), the "mean Earth / polar axis" frame to
          within about 1 km.
    L     Landing-site frame of descent/ (docs/CONVENTIONS.md, "Frame L"):
          origin at the site on a sphere of radius R, x along the approach
          azimuth, y = z cross x, z up.
    LVLH  Target-centred local frame for rendezvous: x radial (out), y
          completes the triad (along-track for circular orbits), z along the
          target's orbital angular momentum. Rotates with the target.

All angles inside functions are radians unless the name ends in _deg.
Positions m, velocities m/s. Velocities in a rotating frame are relative to
that frame: v_rot = C v_in - omega_rot x r_rot, with C the rotation matrix
that takes inertial components to rotating components.
"""

import erfa
import numpy as np

from mission.constants import F_EARTH, OMEGA_EARTH, R_EARTH_EQ, R_MOON
from mission.ephemeris import moon_state
from mission.timescales import get_to_jd_tt, get_to_jd_ut1


# ---------------------------------------------------------------- basics

def rot1(angle):
    """Axis rotation about x by angle (rad): components in the rotated axes."""
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]])


def rot3(angle):
    """Axis rotation about z by angle (rad): components in the rotated axes."""
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]])


def to_rotating(C, omega_rot, r_in, v_in):
    """Inertial (r, v) -> rotating-frame (r, v).

    C: (3,3) takes inertial components to rotating components.
    omega_rot: (3,) angular velocity of the rotating frame, rad/s, rotating axes.
    """
    r = C @ r_in
    return r, C @ v_in - np.cross(omega_rot, r)


def from_rotating(C, omega_rot, r_rot, v_rot):
    """Inverse of to_rotating."""
    return C.T @ r_rot, C.T @ (v_rot + np.cross(omega_rot, r_rot))


# ---------------------------------------------------------------- Earth

def eci_to_ecef_matrix(get_s):
    """(3,3) matrix taking ECI components to ECEF components at GET (s).

    M = R3(GAST) N P, with N P = erfa.pnm80 (J2000 mean -> true of date) and
    GAST = erfa.gst94 (UT1 taken equal to UTC, timescales.get_to_jd_ut1).
    """
    tt1, tt2 = get_to_jd_tt(get_s)
    ut1, ut2 = get_to_jd_ut1(get_s)
    return rot3(erfa.gst94(ut1, ut2)) @ erfa.pnm80(tt1, tt2)


EARTH_OMEGA_ECEF = np.array([0.0, 0.0, OMEGA_EARTH])  # rad/s, ECEF axes


def eci_to_ecef(get_s, r_eci, v_eci):
    """ECI (r m, v m/s) -> ECEF (r m, v m/s relative to the rotating Earth)."""
    return to_rotating(eci_to_ecef_matrix(get_s), EARTH_OMEGA_ECEF, r_eci, v_eci)


def ecef_to_eci(get_s, r_ecef, v_ecef):
    """ECEF (r m, v m/s relative to Earth) -> ECI (r m, v m/s)."""
    return from_rotating(eci_to_ecef_matrix(get_s), EARTH_OMEGA_ECEF, r_ecef, v_ecef)


def earth_pole_eci(get_s):
    """Unit vector of the true-of-date Earth spin axis in ECI components."""
    return eci_to_ecef_matrix(get_s)[2, :]


_E2 = F_EARTH * (2.0 - F_EARTH)  # first eccentricity squared


def geodetic_to_ecef(lat, lon, h):
    """WGS-84 geodetic latitude, east longitude (rad) and height (m) -> ECEF position (m)."""
    n = R_EARTH_EQ / np.sqrt(1.0 - _E2 * np.sin(lat) ** 2)
    return np.array([(n + h) * np.cos(lat) * np.cos(lon),
                     (n + h) * np.cos(lat) * np.sin(lon),
                     (n * (1.0 - _E2) + h) * np.sin(lat)])


def ecef_to_geodetic(r_ecef, tol=1e-13, max_iter=20):
    """ECEF position (m) -> (geodetic latitude rad, east longitude rad, height m), WGS-84.

    Fixed-point iteration on latitude; converges to tol (rad) in a few
    iterations for any point outside a few km of the Earth's centre.
    """
    x, y, z = r_ecef
    lon = np.arctan2(y, x)
    p = np.hypot(x, y)
    lat = np.arctan2(z, p * (1.0 - _E2))
    for _ in range(max_iter):
        n = R_EARTH_EQ / np.sqrt(1.0 - _E2 * np.sin(lat) ** 2)
        h = p / np.cos(lat) - n if abs(lat) < np.pi / 4 else z / np.sin(lat) - n * (1.0 - _E2)
        new = np.arctan2(z, p * (1.0 - _E2 * n / (n + h)))
        if abs(new - lat) < tol:
            lat = new
            break
        lat = new
    n = R_EARTH_EQ / np.sqrt(1.0 - _E2 * np.sin(lat) ** 2)
    h = p / np.cos(lat) - n if abs(lat) < np.pi / 4 else z / np.sin(lat) - n * (1.0 - _E2)
    return float(lat), float(lon), float(h)


def geocentric_latitude(r):
    """Angle (rad) between r and the equatorial plane of the frame r is expressed in."""
    return float(np.arctan2(r[2], np.hypot(r[0], r[1])))


# ---------------------------------------------------------------- flight angles

def local_axes(r, pole):
    """Local (east, north, up) unit vectors at position r about the spin axis `pole`.

    'Up' is radial (geocentric / selenocentric), as in the NASA trajectory
    tables used for reference states. Undefined exactly on the pole.
    """
    up = r / np.linalg.norm(r)
    east = np.cross(pole, up)
    east /= np.linalg.norm(east)
    north = np.cross(up, east)
    return east, north, up


def velocity_from_flight_angles(r, speed, fpa, heading, pole):
    """Velocity (m/s) from speed (m/s), flight-path angle and heading (rad).

    fpa: angle above the local horizontal (radial 'up' convention).
    heading: azimuth of the horizontal component, clockwise from north.
    pole: spin axis (unit) in the same frame as r.
    """
    east, north, up = local_axes(r, pole)
    horiz = np.cos(heading) * north + np.sin(heading) * east
    return speed * (np.cos(fpa) * horiz + np.sin(fpa) * up)


def flight_angles(r, v, pole):
    """(speed m/s, flight-path angle rad, heading rad in [0, 2 pi)) of v at r."""
    east, north, up = local_axes(r, pole)
    speed = float(np.linalg.norm(v))
    fpa = float(np.arcsin(np.clip(v @ up / speed, -1.0, 1.0)))
    heading = float(np.arctan2(v @ east, v @ north) % (2.0 * np.pi))
    return speed, fpa, heading


# ---------------------------------------------------------------- Moon

def _moon_orientation_angles(get_s):
    """IAU WGCCRE 2009 lunar pole (alpha0, delta0) and prime meridian W, in rad.

    Archinal et al. (2011), Celest. Mech. Dyn. Astron. 109, Table 2
    [UNVERIFIED: from model knowledge; checked against JPL Horizons
    sub-Earth points in tests/test_mission_frames.py]. d = TDB days and
    T = Julian centuries from J2000.0.
    """
    jd1, jd2 = get_to_jd_tt(get_s)
    d = (jd1 - 2451545.0) + jd2
    T = d / 36525.0
    E = np.radians([
        125.045 - 0.0529921 * d, 250.089 - 0.1059842 * d, 260.008 + 13.0120009 * d,
        176.625 + 13.3407154 * d, 357.529 + 0.9856003 * d, 311.589 + 26.4057084 * d,
        134.963 + 13.0649930 * d, 276.617 + 0.3287146 * d, 34.226 + 1.7484877 * d,
        15.134 - 0.1589763 * d, 119.743 + 0.0036096 * d, 239.961 + 0.1643573 * d,
        25.053 + 12.9590088 * d])
    s, c = np.sin(E), np.cos(E)
    alpha = (269.9949 + 0.0031 * T - 3.8787 * s[0] - 0.1204 * s[1] + 0.0700 * s[2]
             - 0.0172 * s[3] + 0.0072 * s[5] - 0.0052 * s[9] + 0.0043 * s[12])
    delta = (66.5392 + 0.0130 * T + 1.5419 * c[0] + 0.0239 * c[1] - 0.0278 * c[2]
             + 0.0068 * c[3] - 0.0029 * c[5] + 0.0009 * c[6] + 0.0008 * c[9] - 0.0009 * c[12])
    W = (38.3213 + 13.17635815 * d - 1.4e-12 * d * d + 3.5610 * s[0] + 0.1208 * s[1]
         - 0.0642 * s[2] + 0.0158 * s[3] + 0.0252 * s[4] - 0.0066 * s[5] - 0.0047 * s[6]
         - 0.0046 * s[7] + 0.0028 * s[8] + 0.0052 * s[9] + 0.0040 * s[10] + 0.0019 * s[11]
         - 0.0044 * s[12])
    return np.radians(alpha), np.radians(delta), np.radians(W)


def mci_to_mcmf_matrix(get_s):
    """(3,3) matrix taking MCI (= ECI axes) components to MCMF components.

    Standard IAU form: R3(W) R1(90 deg - delta0) R3(90 deg + alpha0).
    """
    a, dlt, W = _moon_orientation_angles(get_s)
    return rot3(W) @ rot1(np.pi / 2 - dlt) @ rot3(np.pi / 2 + a)


def moon_angular_velocity_mcmf(get_s, dt_s=60.0):
    """Moon's angular velocity (rad/s) in MCMF axes, from a central difference of the
    orientation matrix: with C(t) taking inertial to body components,
    dC/dt C^T = -[omega x]."""
    Cp, Cm, C = mci_to_mcmf_matrix(get_s + dt_s), mci_to_mcmf_matrix(get_s - dt_s), mci_to_mcmf_matrix(get_s)
    S = -((Cp - Cm) / (2.0 * dt_s)) @ C.T
    return np.array([S[2, 1] - S[1, 2], S[0, 2] - S[2, 0], S[1, 0] - S[0, 1]]) / 2.0


def eci_to_mci(get_s, r_eci, v_eci):
    """ECI -> MCI (translate to the Moon's centre; axes unchanged)."""
    rm, vm = moon_state(get_s)
    return r_eci - rm, v_eci - vm


def mci_to_eci(get_s, r_mci, v_mci):
    """MCI -> ECI."""
    rm, vm = moon_state(get_s)
    return r_mci + rm, v_mci + vm


def mci_to_mcmf(get_s, r_mci, v_mci):
    """MCI (r, v) -> MCMF (r, v relative to the rotating Moon)."""
    return to_rotating(mci_to_mcmf_matrix(get_s), moon_angular_velocity_mcmf(get_s), r_mci, v_mci)


def mcmf_to_mci(get_s, r_mcmf, v_mcmf):
    """MCMF (r, v relative to Moon) -> MCI (r, v)."""
    return from_rotating(mci_to_mcmf_matrix(get_s), moon_angular_velocity_mcmf(get_s), r_mcmf, v_mcmf)


def selenographic(r_mcmf):
    """MCMF position -> (latitude rad, east longitude rad, height above R_MOON m), spherical Moon."""
    rad = float(np.linalg.norm(r_mcmf))
    return float(np.arcsin(r_mcmf[2] / rad)), float(np.arctan2(r_mcmf[1], r_mcmf[0])), rad - R_MOON


def selenographic_to_mcmf(lat, lon, h, radius=R_MOON):
    """Selenographic latitude, east longitude (rad), height (m) -> MCMF position (m)."""
    return (radius + h) * np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])


# ---------------------------------------------------------------- landing frame L

def landing_frame_matrix(site_lat, site_lon, approach_azimuth):
    """(3,3) matrix C whose columns are L's x, y, z axes in MCMF components.

    Inputs in rad. x = cos(az) north + sin(az) east, z = up, y = z cross x
    (matches descent/gravity.py moon_rotation_in_L).
    """
    up = np.array([np.cos(site_lat) * np.cos(site_lon), np.cos(site_lat) * np.sin(site_lon), np.sin(site_lat)])
    east = np.array([-np.sin(site_lon), np.cos(site_lon), 0.0])
    north = np.cross(up, east)
    x = np.cos(approach_azimuth) * north + np.sin(approach_azimuth) * east
    y = np.cross(up, x)
    return np.column_stack([x, y, up])


def mcmf_to_landing(r_mcmf, v_mcmf, site_lat, site_lon, approach_azimuth, radius=R_MOON):
    """MCMF (r, v rel. Moon) -> frame L (r, v rel. surface). Origin at the site at `radius`."""
    C = landing_frame_matrix(site_lat, site_lon, approach_azimuth)
    return C.T @ r_mcmf - np.array([0.0, 0.0, radius]), C.T @ v_mcmf


def landing_to_mcmf(r_L, v_L, site_lat, site_lon, approach_azimuth, radius=R_MOON):
    """Frame L (r, v) -> MCMF (r, v)."""
    C = landing_frame_matrix(site_lat, site_lon, approach_azimuth)
    return C @ (r_L + np.array([0.0, 0.0, radius])), C @ v_L


def eci_to_landing(get_s, r_eci, v_eci, site_lat, site_lon, approach_azimuth, radius=R_MOON):
    """ECI -> frame L at GET (s), via MCI and MCMF."""
    r, v = mci_to_mcmf(get_s, *eci_to_mci(get_s, r_eci, v_eci))
    return mcmf_to_landing(r, v, site_lat, site_lon, approach_azimuth, radius)


def landing_to_eci(get_s, r_L, v_L, site_lat, site_lon, approach_azimuth, radius=R_MOON):
    """Frame L -> ECI at GET (s)."""
    r, v = landing_to_mcmf(r_L, v_L, site_lat, site_lon, approach_azimuth, radius)
    return mci_to_eci(get_s, *mcmf_to_mci(get_s, r, v))


# ---------------------------------------------------------------- LVLH

def lvlh_matrix(r_target, v_target):
    """(3,3) matrix taking inertial components to LVLH (x radial, z angular momentum)."""
    x = r_target / np.linalg.norm(r_target)
    h = np.cross(r_target, v_target)
    z = h / np.linalg.norm(h)
    y = np.cross(z, x)
    return np.vstack([x, y, z])


def to_lvlh(r_target, v_target, r_chaser, v_chaser):
    """Chaser position and velocity relative to the target, in the rotating LVLH frame.

    The frame's angular velocity is h / r^2 along z (exact for the
    instantaneous osculating orbit; the out-of-plane rotation caused by
    perturbations is neglected).
    """
    C = lvlh_matrix(r_target, v_target)
    omega = np.array([0.0, 0.0, np.linalg.norm(np.cross(r_target, v_target)) / (r_target @ r_target)])
    return to_rotating(C, omega, r_chaser - r_target, v_chaser - v_target)


def from_lvlh(r_target, v_target, r_rel, v_rel):
    """Inverse of to_lvlh: chaser inertial (r, v) from its LVLH relative state."""
    C = lvlh_matrix(r_target, v_target)
    omega = np.array([0.0, 0.0, np.linalg.norm(np.cross(r_target, v_target)) / (r_target @ r_target)])
    dr, dv = from_rotating(C, omega, r_rel, v_rel)
    return r_target + dr, v_target + dv
