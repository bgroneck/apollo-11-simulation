"""Mission time scales and the analytic Moon/Sun ephemeris against JPL Horizons (DE441)."""

import numpy as np
import pytest

from mission import reference as ref
from mission.ephemeris import moon_state, sun_state
from mission.timescales import (RANGE_ZERO_JD_TT, format_get, get_to_utc_string, jd_tt_to_get,
                                parse_get, tt_minus_utc, utc_to_get)


def test_tt_minus_utc_july_1969():
    # TAI-UTC from the 1968-72 drift formula (via erfa.dat) is 7.562 s on
    # 1969-07-16; TT-TAI = 32.184 s.
    assert tt_minus_utc(1969, 7, 16) == pytest.approx(39.746, abs=1e-3)


def test_get_round_trips_and_formatting():
    for text in ("000:00:00.63", "102:45:39.9", "195:18:35"):
        g = parse_get(text)
        assert parse_get(format_get(g, 2)) == pytest.approx(g, abs=1e-6)
    assert jd_tt_to_get(*RANGE_ZERO_JD_TT) == pytest.approx(0.0, abs=1e-6)


def test_get_matches_sp4029_gmt_column():
    # SP-4029 timeline: landing 102:45:39.9 GET = 20:17:39 GMT 20 Jul; splashdown 195:18:35 = 16:50:35 GMT 24 Jul.
    assert get_to_utc_string(parse_get("102:45:39.9")).startswith("1969-07-20T20:17:39")
    assert get_to_utc_string(parse_get("195:18:35")) == "1969-07-24T16:50:35.000Z"
    assert utc_to_get(1969, 7, 24, 16, 50, 35) == pytest.approx(parse_get("195:18:35"), abs=1e-3)


def _get_from_jd_tdb(jd):
    # TDB taken equal to TT.
    return jd_tt_to_get(jd, 0.0)


def test_moon_against_horizons():
    # Horizons DE441 geocentric Moon (ICRF). The analytic series (Meeus via
    # erfa.moon98) was measured at 7-12 km; tolerance 25 km.
    for row in ref.raw()["horizons_check"]["moon"]:
        r, v = moon_state(_get_from_jd_tdb(row["jd_tdb"]))
        assert np.linalg.norm(r - np.array(row["r_km"]) * 1e3) < 25e3
        if "v_kmps" in row:
            assert np.linalg.norm(v - np.array(row["v_kmps"]) * 1e3) < 0.05  # m/s


def test_sun_against_horizons():
    # Sun direction error ~1e-5 rad (about 1,500 km at 1 au) is irrelevant for
    # third-body perturbations of a cislunar spacecraft.
    for row in ref.raw()["horizons_check"]["sun"]:
        r, _ = sun_state(_get_from_jd_tdb(row["jd_tdb"]))
        assert np.linalg.norm(r - np.array(row["r_km"]) * 1e3) < 3e6


def test_moon_velocity_is_derivative_of_position():
    # erfa.moon98 evaluates the velocity from its own truncated series, so it
    # matches the derivative of the position only to about 3 mm/s (measured);
    # this bounds the frame-velocity inconsistency of MCI <-> ECI.
    t, h = 3.0e5, 10.0
    r_p, _ = moon_state(t + h)
    r_m, _ = moon_state(t - h)
    _, v = moon_state(t)
    np.testing.assert_allclose(v, (r_p - r_m) / (2 * h), atol=1e-2)
