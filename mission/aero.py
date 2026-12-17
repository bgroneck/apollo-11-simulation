"""Command module aerodynamics and parachutes for entry (point mass, trimmed).

The CM flies at its hypersonic trim angle of attack, so its aerodynamics
reduce to a drag coefficient and a lift-to-drag ratio; the crew (or the
entry autopilot) controls only the bank angle sigma, the rotation of the
lift vector about the Earth-relative velocity. No attitude dynamics are
modelled (3-DOF), see docs/ASSUMPTIONS.md E1.

Aerodynamic acceleration (ECI components), with the atmosphere rotating
rigidly with the Earth:

    v_rel  = v - omega_E x r                     air-relative velocity
    q      = rho |v_rel|^2 / 2                   dynamic pressure
    a_D    = -(q CD S / m) v_rel/|v_rel|         drag
    a_L    = (L/D) |a_D| (cos(sigma) u_perp + sin(sigma) (v_hat x u_perp))
    u_perp = unit(r_hat - (r_hat . v_hat) v_hat) lift-up direction

sigma = 0 is full lift up, sigma > 0 rolls the lift vector to the right of
the velocity (v_hat x u_perp points to the right when looking along v_hat
with u_perp up). r_hat is the geocentric radial direction.

Values and their sources (docs/SOURCES.md, "Mission 2C"):
    S = 129.35 ft^2 (12.017 m^2), reference area: Hillje 1969, Apollo 4 entry
        aerodynamics, symbols list (HILLJE69).
    L/D = 0.282: Apollo 11 hypersonic trim L/D, 70-FM-30 section 4.
    CD = 1.29: [UNVERIFIED: from model knowledge] hypersonic trim drag
        coefficient; held constant at all Mach numbers (assumption E2).
    Parachutes: drogue 2 x 16.5 ft and main 3 x 83.5 ft nominal diameters,
        drag coefficients 0.55 and 0.60 on the nominal area, deploy at
        24,000 ft and 10,000 ft: all [UNVERIFIED: from model knowledge].
"""

from dataclasses import dataclass

import numpy as np

from mission.atmosphere import density
from mission.constants import FT


@dataclass(frozen=True)
class CMAero:
    """Trimmed CM: reference area (m^2), drag coefficient, lift-to-drag ratio."""

    area_m2: float = 129.35 * FT**2     # HILLJE69 symbols list
    cd: float = 1.29                    # [UNVERIFIED: from model knowledge]
    lift_to_drag: float = 0.282         # 70-FM-30 section 4 (Apollo 11, Mach 29.5)

    @property
    def cda_m2(self):
        return self.cd * self.area_m2


@dataclass(frozen=True)
class Parachutes:
    """Drogue and main parachute drag areas (m^2) and deploy altitudes (m, geodetic).

    Drag area = count * CD0 * pi D0^2 / 4. Inflation and reefing are not
    modelled: the full drag area acts from the deploy instant (E5).
    """

    drogue_count: int = 2
    drogue_d0_m: float = 16.5 * FT      # [UNVERIFIED: from model knowledge]
    drogue_cd0: float = 0.55            # [UNVERIFIED: from model knowledge]
    drogue_alt_m: float = 24000.0 * FT  # [UNVERIFIED: from model knowledge] baroswitch
    main_count: int = 3
    main_d0_m: float = 83.5 * FT        # [UNVERIFIED: from model knowledge]
    main_cd0: float = 0.60              # [UNVERIFIED: from model knowledge]
    main_alt_m: float = 10000.0 * FT    # [UNVERIFIED: from model knowledge] baroswitch

    @property
    def drogue_cda_m2(self):
        return self.drogue_count * self.drogue_cd0 * np.pi * self.drogue_d0_m**2 / 4.0

    @property
    def main_cda_m2(self):
        return self.main_count * self.main_cd0 * np.pi * self.main_d0_m**2 / 4.0


def air_relative_velocity(r, v, omega_e):
    """v - omega_E x r (m/s); omega_e is the Earth's angular velocity vector (rad/s, ECI)."""
    return v - np.cross(omega_e, r)


def lift_axes(r, v_rel):
    """(v_hat, u_perp, right) unit vectors: velocity, lift-up and lift-right directions."""
    v_hat = v_rel / np.linalg.norm(v_rel)
    r_hat = r / np.linalg.norm(r)
    up = r_hat - (r_hat @ v_hat) * v_hat
    up /= np.linalg.norm(up)
    return v_hat, up, np.cross(v_hat, up)


def aero_acceleration(r, v, mass_kg, h_m, bank_rad, cda_m2, lift_to_drag, omega_e):
    """Aerodynamic acceleration (m/s^2, ECI) and drag-plus-lift magnitude (m/s^2).

    Inputs: r (m), v (m/s) ECI; mass_kg; h_m geodetic altitude (m) for the
    density; bank_rad (rad, convention in the module docstring); cda_m2 =
    CD S (m^2); lift_to_drag (0 for parachutes); omega_e (rad/s, ECI vector).
    The second output is |a_aero|, what an accelerometer reads (the "D" of
    the Apollo entry guidance, which used the total sensed acceleration).
    """
    rho = density(h_m)
    if rho == 0.0:
        return np.zeros(3), 0.0
    v_rel = air_relative_velocity(r, v, omega_e)
    speed = np.linalg.norm(v_rel)
    drag = 0.5 * rho * speed**2 * cda_m2 / mass_kg
    v_hat, up, right = lift_axes(r, v_rel)
    a = -drag * v_hat
    if lift_to_drag != 0.0:
        a = a + lift_to_drag * drag * (np.cos(bank_rad) * up + np.sin(bank_rad) * right)
    return a, float(np.linalg.norm(a))
