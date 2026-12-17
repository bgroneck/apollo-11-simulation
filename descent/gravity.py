"""Gravity models expressed in the landing-site frame L (docs/CONVENTIONS.md).

Every model provides:
    acceleration(r, v) -> (3,) non-thrust acceleration, m/s^2, frame L
        (gravity plus any rotating-frame terms; r in m, v in m/s, both frame L)
    altitude(r)        -> height above the surface, m
    local_up(r)        -> (3,) unit vector along the local vertical at r
    surface_distance(r1, r2) -> distance along the surface between the
        sub-vehicle points of r1 and r2, m

SphericalMoonGravity is the baseline model. UniformGravity (flat surface
z = surface_z_m, constant g) is kept for analytic tests.
"""

import numpy as np


class UniformGravity:
    """Constant gravity vector over a flat surface z = surface_z_m."""

    def __init__(self, g_mps2, surface_z_m=0.0):
        self.g = np.asarray(g_mps2, dtype=float).reshape(3)
        self.surface_z = float(surface_z_m)

    def acceleration(self, r, v):
        return self.g

    def altitude(self, r):
        return r[2] - self.surface_z

    def local_up(self, r):
        return np.array([0.0, 0.0, 1.0])

    def surface_distance(self, r1, r2):
        return float(np.hypot(r2[0] - r1[0], r2[1] - r1[1]))


class SphericalMoonGravity:
    """Central inverse-square gravity of a spherical Moon, in the rotating frame L.

    Frame L is fixed to the surface at the landing site: origin at the site,
    z along the site's local vertical, so the Moon's centre is at (0, 0, -R).
    Because L rotates with the Moon at angular velocity omega (expressed in L),
    the acceleration includes the Coriolis and centrifugal terms:

        a = -mu p / |p|^3 - 2 omega x v - omega x (omega x p),   p = r - c

    where c is the Moon's centre and v is velocity relative to L. The Euler
    term is zero because omega is constant.

    Inputs: mu_m3ps2 gravitational parameter, radius_m surface radius,
    omega_L_radps (3,) Moon angular velocity in frame L (zeros = inertial).
    """

    def __init__(self, mu_m3ps2, radius_m, omega_L_radps=(0.0, 0.0, 0.0)):
        self.mu = float(mu_m3ps2)
        self.radius = float(radius_m)
        self.omega = np.asarray(omega_L_radps, dtype=float).reshape(3)
        self.center = np.array([0.0, 0.0, -self.radius])

    def acceleration(self, r, v):
        p = np.asarray(r, dtype=float) - self.center
        dist = np.linalg.norm(p)
        a = -self.mu * p / dist**3
        a -= 2.0 * np.cross(self.omega, v)
        a -= np.cross(self.omega, np.cross(self.omega, p))
        return a

    def altitude(self, r):
        return float(np.linalg.norm(np.asarray(r, dtype=float) - self.center) - self.radius)

    def local_up(self, r):
        p = np.asarray(r, dtype=float) - self.center
        return p / np.linalg.norm(p)

    def surface_distance(self, r1, r2):
        u1, u2 = self.local_up(r1), self.local_up(r2)
        # atan2 form is accurate for both small and large angles.
        angle = np.arctan2(np.linalg.norm(np.cross(u1, u2)), np.dot(u1, u2))
        return float(self.radius * angle)

    def state_from_arc(self, downrange_arc_m, altitude_m, horizontal_speed_mps, vertical_speed_mps):
        """Position and velocity in L for a point in the x-z plane of L.

        downrange_arc_m: surface arc from the site, along +x (negative = uprange), m.
        altitude_m: height above the sphere, m.
        horizontal_speed_mps: local-horizontal speed toward +x, m/s (relative to L).
        vertical_speed_mps: speed along the local vertical, m/s (positive up).
        Returns (r (3,) m, v (3,) m/s), frame L.
        """
        theta = downrange_arc_m / self.radius
        up = np.array([np.sin(theta), 0.0, np.cos(theta)])
        forward = np.array([np.cos(theta), 0.0, -np.sin(theta)])
        r = self.center + (self.radius + altitude_m) * up
        v = horizontal_speed_mps * forward + vertical_speed_mps * up
        return r, v


def moon_rotation_in_L(rate_radps, site_latitude_deg, approach_azimuth_deg):
    """Moon angular velocity vector in frame L.

    The x axis of L points along approach_azimuth_deg (clockwise from north),
    y = z cross x, z = local up. In local east-north-up axes the spin vector is
    rate * (0, cos(lat), sin(lat)); projecting onto x, y, z gives
    rate * (cos(lat) cos(az), cos(lat) sin(az), sin(lat)).
    """
    lat = np.radians(site_latitude_deg)
    az = np.radians(approach_azimuth_deg)
    return rate_radps * np.array([np.cos(lat) * np.cos(az), np.cos(lat) * np.sin(az), np.sin(lat)])
