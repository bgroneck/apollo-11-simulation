"""Geocentric Moon and Sun states for July 1969 (analytic theories via ERFA).

Frame: ECI = Earth-centred, axes of the GCRS / mean equator and equinox of
J2000 (docs/CONVENTIONS.md, "Mission frames"; the ~23 mas frame bias between
GCRS and EME2000 is ignored). Units m and m/s. Time argument: GET in s.

Moon: erfa.moon98, the ERFA implementation of the Meeus (1998) lunar series
(ELP-2000/82 truncation). Sun: minus the heliocentric Earth state from
erfa.epv00 (VSOP2000-based fit). Accuracy against JPL Horizons DE441 at three
epochs in July 1969 (tests/test_mission_ephemeris.py): Moon within about
12 km, Sun within about 1,000 km. These are analytic approximations, not a
numerically integrated ephemeris; the spacecraft dynamics use them as given
(restricted n-body problem), so the mission is self-consistent with this
Moon even where it differs from the real one by a few km.

Cost: about 6 us (Moon) and 30 us (Sun) per call on the development
container, so no tabulation is needed.
"""

import erfa
import numpy as np

from mission.constants import AU, DAY
from mission.timescales import get_to_jd_tt

_AU_PER_DAY = AU / DAY  # m/s per (au/day)


def moon_state(get_s):
    """Geocentric Moon state at GET (s): (r (3,) m, v (3,) m/s), ECI."""
    jd1, jd2 = get_to_jd_tt(get_s)
    pv = erfa.moon98(jd1, jd2)
    return np.array(pv["p"]) * AU, np.array(pv["v"]) * _AU_PER_DAY


def sun_state(get_s):
    """Geocentric Sun state at GET (s): (r (3,) m, v (3,) m/s), ECI."""
    jd1, jd2 = get_to_jd_tt(get_s)
    pvh, _pvb = erfa.epv00(jd1, jd2)
    return -np.array(pvh["p"]) * AU, -np.array(pvh["v"]) * _AU_PER_DAY
