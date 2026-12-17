"""Mission time: ground elapsed time (GET) and astronomical time scales.

Definitions (docs/CONVENTIONS.md, "Mission time"):
    GET   seconds since range zero, 1969-07-16 13:32:00 UTC
          (NASA SP-4029, Apollo 11 summary and timeline tables).
    TT    Terrestrial Time; TDB is taken equal to TT (difference below 2 ms,
          negligible here).
    The simulation treats GET as uniform (SI) seconds, so
        JD_TT(GET) = JD_TT(range zero) + GET / 86400.
    TT - UTC at range zero = (TAI - UTC) + 32.184 s, with TAI - UTC from
    erfa.dat (7.562 s on 1969-07-16, from the 1968-72 drift formula). UTC in
    1969 ran at a rate offset from TAI; over the 8.1-day mission this changes
    TAI - UTC by about 0.02 s, which is ignored (GET is not re-mapped).

All Julian dates are returned as two-part (jd1, jd2) pairs as ERFA expects,
or as a single float where noted.
"""

import erfa

from mission.constants import DAY

# Range zero, UTC calendar (NASA SP-4029, Apollo 11 summary).
RANGE_ZERO_UTC = (1969, 7, 16, 13, 32, 0.0)

TT_MINUS_TAI = 32.184  # s, by definition


def utc_to_jd(year, month, day, hour=0, minute=0, second=0.0):
    """UTC calendar date to a two-part UTC Julian date (jd1, jd2)."""
    return erfa.dtf2d("UTC", year, month, day, hour, minute, second)


def tt_minus_utc(year, month, day, fraction_of_day=0.0):
    """TT - UTC in seconds on a UTC date (TAI - UTC from erfa.dat, plus 32.184 s)."""
    return float(erfa.dat(year, month, day, fraction_of_day)) + TT_MINUS_TAI


def _range_zero_tt():
    y, mo, d, h, mi, s = RANGE_ZERO_UTC
    jd1, jd2 = utc_to_jd(y, mo, d, h, mi, s)
    frac = (h * 3600 + mi * 60 + s) / DAY
    return jd1, jd2 + tt_minus_utc(y, mo, d, frac) / DAY


RANGE_ZERO_JD_TT = _range_zero_tt()  # (jd1, jd2), TT


def get_to_jd_tt(get_s):
    """GET in s -> two-part TT Julian date (jd1, jd2)."""
    return RANGE_ZERO_JD_TT[0], RANGE_ZERO_JD_TT[1] + float(get_s) / DAY


def get_to_jd_ut1(get_s):
    """GET in s -> two-part UT1 Julian date, taking UT1 = UTC.

    In 1969 UTC was kept within about 0.1 s of UT2 [UNVERIFIED: from model
    knowledge]; an error of 0.1 s in UT1 moves Earth-fixed points by at most
    about 47 m.
    """
    y, mo, d, h, mi, s = RANGE_ZERO_UTC
    jd1, jd2 = utc_to_jd(y, mo, d, h, mi, s)
    return jd1, jd2 + float(get_s) / DAY


def jd_tt_to_get(jd1, jd2):
    """Two-part TT Julian date -> GET in s."""
    return ((jd1 - RANGE_ZERO_JD_TT[0]) + (jd2 - RANGE_ZERO_JD_TT[1])) * DAY


def utc_to_get(year, month, day, hour=0, minute=0, second=0.0):
    """UTC calendar time -> GET in s (UT-based, so exact for UTC timestamps)."""
    jd1, jd2 = utc_to_jd(year, month, day, hour, minute, second)
    y, mo, d, h, mi, s = RANGE_ZERO_UTC
    r1, r2 = utc_to_jd(y, mo, d, h, mi, s)
    return ((jd1 - r1) + (jd2 - r2)) * DAY


def get_to_utc_string(get_s):
    """GET in s -> 'YYYY-MM-DDTHH:MM:SS.sssZ' UTC string (UT-based)."""
    y, mo, d, h, mi, s = RANGE_ZERO_UTC
    jd1, jd2 = utc_to_jd(y, mo, d, h, mi, s)
    yy, mm, dd, ihmsf = erfa.d2dtf("UTC", 3, jd1, jd2 + float(get_s) / DAY)
    hh, mn, ss, fr = (int(v) for v in ihmsf)
    return f"{int(yy):04d}-{int(mm):02d}-{int(dd):02d}T{hh:02d}:{mn:02d}:{ss:02d}.{fr:03d}Z"


def parse_get(text):
    """'hhh:mm:ss.s' (as in NASA tables) -> GET in s. Also accepts 'hhh:mm'."""
    parts = [float(p) for p in text.strip().split(":")]
    if len(parts) == 2:
        parts.append(0.0)
    if len(parts) != 3:
        raise ValueError(f"bad GET string {text!r}")
    h, m, s = parts
    return h * 3600.0 + m * 60.0 + s


def format_get(get_s, decimals=0):
    """GET in s -> 'hhh:mm:ss' (with optional decimals on the seconds)."""
    sign = "-" if get_s < 0 else ""
    t = abs(float(get_s))
    h = int(t // 3600)
    m = int((t - 3600 * h) // 60)
    s = t - 3600 * h - 60 * m
    width = 2 if decimals == 0 else 3 + decimals
    return f"{sign}{h:03d}:{m:02d}:{s:0{width}.{decimals}f}"
