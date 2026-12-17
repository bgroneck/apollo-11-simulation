"""Gravity models for the mission phases.

Every model has

    acceleration(get_s, r, v) -> (3,) m/s^2

with r (m) and v (m/s) in the model's own inertial frame (`frame`
attribute: "ECI" or "MCI"; both use ECI axes). Thrust and drag are added by
the propagator or the phase, not here.

Models:
    TwoBody            point-mass central body (conic reference, tests)
    NBody              restricted n-body: central body (Earth with optional
                       J2, or Moon) plus third-body point masses (Moon,
                       Earth, Sun) from mission/ephemeris.py

Third-body acceleration on a spacecraft in a frame centred on body C, from
body B at position s relative to C (the "direct minus indirect" form):

    a_B = mu_B * ( (s - r) / |s - r|^3  -  s / |s|^3 )

The indirect term is the acceleration of the central body itself, because
the frame's origin moves with it [standard result; UNVERIFIED: from model
knowledge]. Near the Moon the difference of two nearly equal terms for the
Sun loses a few digits; at |r| / |s| ~ 3e-3 the loss is about 3 digits out of
16, which is harmless.

Earth J2 (zonal, about the true-of-date spin axis k):

    a_J2 = -(3/2) J2 mu R^2 / r^5 * [ (1 - 5 (r.k)^2 / r^2) r + 2 (r.k) k ]

[standard result; UNVERIFIED: from model knowledge]. The pole k is taken from
frames.earth_pole_eci and refreshed at most once per `pole_refresh_s`
seconds of GET to save time (its motion is ~0.006 arcsec per hour).
"""

import numpy as np

from mission.constants import J2_EARTH, MU_EARTH, MU_MOON, MU_SUN, R_EARTH_J2
from mission.ephemeris import moon_state, sun_state
from mission.frames import earth_pole_eci


def point_mass(mu, r):
    """Central point-mass acceleration -mu r / |r|^3 (m/s^2)."""
    d = np.linalg.norm(r)
    return -mu * r / d**3


def third_body(mu_b, s, r):
    """Perturbing acceleration from body at s (relative to the frame's origin) on a craft at r."""
    d = s - r
    return mu_b * (d / np.linalg.norm(d) ** 3 - s / np.linalg.norm(s) ** 3)


def j2_acceleration(r, pole, mu=MU_EARTH, j2=J2_EARTH, radius=R_EARTH_J2):
    """Zonal J2 acceleration (m/s^2) at r (m) for spin-axis unit vector `pole`."""
    rn2 = r @ r
    rn = np.sqrt(rn2)
    z = r @ pole
    factor = -1.5 * j2 * mu * radius**2 / rn**5
    return factor * ((1.0 - 5.0 * z * z / rn2) * r + 2.0 * z * pole)


class TwoBody:
    """Point-mass central body. frame: label of the inertial frame ("ECI" or "MCI")."""

    def __init__(self, mu, frame="ECI"):
        self.mu = float(mu)
        self.frame = frame

    def acceleration(self, get_s, r, v):
        return point_mass(self.mu, r)


class NBody:
    """Restricted n-body gravity in ECI (central="earth") or MCI (central="moon").

    Inputs:
        central: "earth" or "moon".
        bodies: perturbing bodies, subset of {"earth", "moon", "sun"} (not the central one).
        earth_j2: include Earth's J2 (applied only when Earth is central; as a
            perturbation of a lunar orbit it is negligible).
        pole_refresh_s: GET interval for refreshing Earth's spin axis.
    """

    def __init__(self, central="earth", bodies=("moon", "sun"), earth_j2=True, pole_refresh_s=3600.0):
        if central not in ("earth", "moon"):
            raise ValueError("central must be 'earth' or 'moon'")
        if central in bodies:
            raise ValueError("the central body cannot also be a perturber")
        self.central = central
        self.bodies = tuple(bodies)
        self.earth_j2 = bool(earth_j2) and central == "earth"
        self.frame = "ECI" if central == "earth" else "MCI"
        self.mu = MU_EARTH if central == "earth" else MU_MOON
        self._pole_refresh = float(pole_refresh_s)
        self._pole_time = None
        self._pole = None

    def _earth_pole(self, get_s):
        if self._pole_time is None or abs(get_s - self._pole_time) > self._pole_refresh:
            self._pole_time, self._pole = get_s, earth_pole_eci(get_s)
        return self._pole

    def acceleration(self, get_s, r, v):
        a = point_mass(self.mu, r)
        if self.earth_j2:
            a = a + j2_acceleration(r, self._earth_pole(get_s))
        moon_r = None
        if "moon" in self.bodies or self.central == "moon":
            moon_r = moon_state(get_s)[0]
        for body in self.bodies:
            if body == "moon":
                a = a + third_body(MU_MOON, moon_r, r)
            elif body == "earth":
                # Earth relative to the Moon is -moon_r.
                a = a + third_body(MU_EARTH, -moon_r, r)
            elif body == "sun":
                s = sun_state(get_s)[0]
                if self.central == "moon":
                    s = s - moon_r
                a = a + third_body(MU_SUN, s, r)
            else:
                raise ValueError(f"unknown body {body!r}")
        return a


def earth_centred_nbody():
    """Default coast model in ECI: Earth (with J2) + Moon + Sun."""
    return NBody("earth", ("moon", "sun"), earth_j2=True)


def moon_centred_nbody():
    """Default lunar-orbit model in MCI: Moon + Earth + Sun (point masses)."""
    return NBody("moon", ("earth", "sun"), earth_j2=False)
