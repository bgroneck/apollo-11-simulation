"""Physical constants for the mission simulation (SI units).

Each value names its source. Values not checked against an uploaded or
fetched primary source are marked [UNVERIFIED: from model knowledge] and are
listed in docs/SOURCES.md.
"""

import numpy as np

# Gravitational parameters, m^3/s^2.
MU_EARTH = 3.986004418e14   # WGS-84 / IERS value [UNVERIFIED: from model knowledge]
MU_MOON = 4.9028e12         # same value as descent/scenarios/lm_pdi_nominal.json [UNVERIFIED: from model knowledge]
MU_SUN = 1.32712440018e20   # [UNVERIFIED: from model knowledge]

# Earth shape and rotation.
R_EARTH_EQ = 6378137.0                 # m, WGS-84 semi-major axis [UNVERIFIED: from model knowledge]
F_EARTH = 1.0 / 298.257223563          # WGS-84 flattening [UNVERIFIED: from model knowledge]
J2_EARTH = 1.08262668e-3               # Earth J2 (EGM96-class value) [UNVERIFIED: from model knowledge]
R_EARTH_J2 = R_EARTH_EQ                # reference radius for J2, m
# Earth rotation rate implied by IAU 1982 GMST (1.00273790935 rev per UT1 day),
# rad/s. Used only for velocity transformations; the angle itself comes from
# erfa.gmst82. [UNVERIFIED: from model knowledge]
OMEGA_EARTH = 1.00273790935 * 2.0 * np.pi / 86400.0

# Moon.
R_MOON = 1737400.0          # m, mean radius, same as the descent scenario [UNVERIFIED: from model knowledge]

# Unit conversions (exact by definition).
FT = 0.3048                 # m per international foot
NMI = 1852.0                # m per nautical mile
LBM = 0.45359237            # kg per pound mass
G0 = 9.80665                # m/s^2, standard gravity (Isp conversion)
AU = 149597870700.0         # m, IAU 2012 astronomical unit
DAY = 86400.0               # s
