"""Multi-leg n-body coasting through cislunar space, with perilune and entry-interface stops.

A coast is split into legs by region, each with its own origin and fixed
RK4 step (docs/derivation_2A_translunar.md, "Coast propagation"):

    region   condition                                     model                 step
    near-E   |r_E| < 50,000 km and far from the Moon       Earth-centred n-body  NEAR_EARTH_STEP_S
    far      otherwise                                     Earth-centred n-body  FAR_STEP_S
    near-M   |r - r_Moon| < 66,000 km                      Moon-centred n-body   NEAR_MOON_STEP_S

The models are those of mission.forces (Earth with J2, Moon, Sun); only the
origin and step change between legs. Region boundaries have about 2,000 km
of hysteresis so a leg does not end immediately after it starts.

Stops (any combination): a fixed GET, perilune (first minimum of the
distance to the Moon inside the near-Moon region), or Earth entry
interface (height 400,000 ft above the WGS-84 ellipsoid, computed from the
geocentric radius and the ellipsoid radius at the geocentric latitude; the
difference from the true geodetic height is under 20 m at that height).
"""

from dataclasses import dataclass, field

import numpy as np

from mission.constants import F_EARTH, FT, R_EARTH_EQ
from mission.ephemeris import moon_state
from mission.forces import earth_centred_nbody, moon_centred_nbody
from mission.frames import earth_pole_eci
from mission.phasekit import model_to_eci, propagation_to_segment
from mission.propagate import propagate

NEAR_EARTH_STEP_S = 10.0
FAR_STEP_S = 60.0
NEAR_MOON_STEP_S = 10.0
NEAR_EARTH_IN_M, NEAR_EARTH_OUT_M = 48.0e6, 50.0e6
NEAR_MOON_IN_M, NEAR_MOON_OUT_M = 66.0e6, 68.0e6
ENTRY_INTERFACE_ALT_M = 400000.0 * FT


@dataclass
class CoastResult:
    """get_s, r_m, v_mps (ECI), mass_kg at the stop; reason: "time", "perilune" or "entry".
    props: list of Propagation (one per leg, in its model's frame)."""

    get_s: float
    r_m: np.ndarray
    v_mps: np.ndarray
    mass_kg: float
    reason: str
    props: list = field(default_factory=list)

    def segments(self, vehicle):
        return [propagation_to_segment(p, vehicle) for p in self.props]


def ellipsoid_height(r_eci, pole):
    """Approximate height (m) above WGS-84: |r| minus the ellipsoid radius at r's geocentric latitude."""
    rn = np.linalg.norm(r_eci)
    s = (r_eci @ pole) / rn
    b = R_EARTH_EQ * (1.0 - F_EARTH)
    rad = R_EARTH_EQ * b / np.sqrt((b * np.sqrt(1.0 - s * s)) ** 2 + (R_EARTH_EQ * s) ** 2)
    return rn - rad


def _region(get_s, r_eci, previous=None):
    dm = np.linalg.norm(r_eci - moon_state(get_s)[0])
    de = np.linalg.norm(r_eci)
    if dm < (NEAR_MOON_OUT_M if previous == "near-M" else NEAR_MOON_IN_M):
        return "near-M"
    if de < (NEAR_EARTH_OUT_M if previous == "near-E" else NEAR_EARTH_IN_M):
        return "near-E"
    return "far"


def coast(get0, r_eci, v_eci, mass_kg, get_end=None, stop_perilune=False, stop_entry=False,
          record_every_s=600.0, max_legs=20):
    """Coast from (get0, r, v) ECI until the first requested stop.

    Inputs: GET s, r m, v m/s (ECI), mass kg; get_end GET s (optional);
        stop_perilune, stop_entry: booleans; record_every_s: sample spacing
        (s, rounded to whole steps) of the returned trajectories.
    Output: CoastResult. Raises RuntimeError if no stop is reached within
    max_legs legs or 30 days.
    """
    if get_end is None and not (stop_perilune or stop_entry):
        raise ValueError("no stop condition")
    t_cap = get_end if get_end is not None else get0 + 30.0 * 86400.0
    t, r, v = float(get0), np.asarray(r_eci, float), np.asarray(v_eci, float)
    pole = earth_pole_eci(get0)
    region, props = None, []
    for _ in range(max_legs):
        region = _region(t, r, region)
        if region == "near-M":
            model, step = moon_centred_nbody(), NEAR_MOON_STEP_S
            rm, vm = moon_state(t)
            x0 = np.r_[r - rm, v - vm, mass_kg]
        else:
            model = earth_centred_nbody()
            step = NEAR_EARTH_STEP_S if region == "near-E" else FAR_STEP_S
            x0 = np.r_[r, v, mass_kg]
        event = _leg_event(region, x0, stop_perilune, stop_entry, pole)
        every = max(1, int(round(record_every_s / step)))
        prop = propagate(model, t, x0, t_cap, step, event=event, event_tol_s=1e-3, record_every=every)
        props.append(prop)
        t = float(prop.t[-1])
        r, v = model_to_eci(t, model, prop.states[-1, 0:3], prop.states[-1, 3:6])
        if prop.stop == "t_end":
            return CoastResult(t, r, v, mass_kg, "time", props)
        if region == "near-M" and stop_perilune and _is_perilune(prop.states[-1]):
            return CoastResult(t, r, v, mass_kg, "perilune", props)
        if region == "near-E" and stop_entry and ellipsoid_height(r, pole) <= ENTRY_INTERFACE_ALT_M + 1.0:
            return CoastResult(t, r, v, mass_kg, "entry", props)
    raise RuntimeError("coast did not reach a stop condition")


def _is_perilune(x_mci):
    return abs(x_mci[0:3] @ x_mci[3:6]) / (np.linalg.norm(x_mci[0:3]) * np.linalg.norm(x_mci[3:6])) < 1e-3


def _leg_event(region, x0, stop_perilune, stop_entry, pole):
    """Event function g(t, x) for one leg: region exit, perilune or entry interface (stop at g <= 0)."""
    def dist_moon_eci(t, x):
        return np.linalg.norm(x[0:3] - moon_state(t)[0])

    if region == "near-M":
        approaching = x0[0:3] @ x0[3:6] < 0.0

        def g(t, x):
            out = NEAR_MOON_OUT_M - np.linalg.norm(x[0:3])
            if stop_perilune and approaching:
                rv = x[0:3] @ x[3:6]
                # Positive while approaching; crosses zero at the distance minimum.
                out = min(out, -rv / (np.linalg.norm(x[0:3]) * np.linalg.norm(x[3:6])))
            return out
        return g
    if region == "near-E":
        def g(t, x):
            out = min(NEAR_EARTH_OUT_M - np.linalg.norm(x[0:3]), dist_moon_eci(t, x) - NEAR_MOON_IN_M)
            if stop_entry:
                out = min(out, ellipsoid_height(x[0:3], pole) - ENTRY_INTERFACE_ALT_M)
            return out
        return g

    def g(t, x):
        return min(np.linalg.norm(x[0:3]) - NEAR_EARTH_IN_M, dist_moon_eci(t, x) - NEAR_MOON_IN_M)
    return g


def perilune_state(res):
    """MCI (r, v) of a CoastResult that stopped at perilune."""
    rm, vm = moon_state(res.get_s)
    return res.r_m - rm, res.v_mps - vm
