"""Helpers shared by phase implementations: coasting all vehicles, building
trajectory segments and burn records from propagations, and orbit summaries.

These keep every phase's bookkeeping identical (docs/MISSION_CONTRACT.md).
"""

import numpy as np

from mission.constants import MU_EARTH, MU_MOON, R_EARTH_EQ, R_MOON
from mission.contract import Burn, HandoffState, TrajectorySegment
from mission.ephemeris import moon_state
from mission.forces import earth_centred_nbody, moon_centred_nbody
from mission.frames import earth_pole_eci, mci_to_mcmf_matrix
from mission.kepler import apsides, elements_from_state
from mission.propagate import coast

# Distance from the Moon (m) inside which coasts use the Moon-centred model.
# Equal to the Moon's sphere of influence radius rounded (kepler.R_SOI_MOON);
# the n-body model is the same physics either way, only the origin differs
# (better numerical conditioning near the central body).
MOON_CENTRED_WITHIN_M = 66.0e6


def eci_to_model(get_s, model, r, v):
    """ECI (r, v) -> the model's inertial frame (ECI or MCI)."""
    if model.frame == "ECI":
        return r, v
    rm, vm = moon_state(get_s)
    return r - rm, v - vm


def model_to_eci(get_s, model, r, v):
    """The model's frame (ECI or MCI) -> ECI."""
    if model.frame == "ECI":
        return r, v
    rm, vm = moon_state(get_s)
    return r + rm, v + vm


def default_model(get_s, r_eci):
    """Moon-centred n-body within MOON_CENTRED_WITHIN_M of the Moon, else Earth-centred."""
    if np.linalg.norm(r_eci - moon_state(get_s)[0]) < MOON_CENTRED_WITHIN_M:
        return moon_centred_nbody()
    return earth_centred_nbody()


def propagation_to_segment(prop, vehicle, every=1):
    """TrajectorySegment (ECI) from a mission.propagate.Propagation, keeping every n-th sample."""
    idx = np.unique(np.r_[np.arange(0, len(prop.t), every), len(prop.t) - 1])
    t = prop.t[idx]
    r, v = prop.states[idx, 0:3], prop.states[idx, 3:6]
    if prop.frame == "MCI":
        moon = [moon_state(tt) for tt in t]
        r = r + np.array([m[0] for m in moon])
        v = v + np.array([m[1] for m in moon])
    return TrajectorySegment(vehicle, t, r, v, prop.states[idx, 6].copy())


def coast_handoff(start, get_end, step_s=10.0, models=None, record_every=6):
    """Coast every vehicle of a HandoffState to get_end with no thrust (backwards if get_end < start).

    models: optional dict vehicle -> force model; otherwise default_model at
        the start state (kept for the whole coast; a coast that crosses the
        66,000 km switch distance should be split by the caller).
    Output: (HandoffState at get_end, list of TrajectorySegment).
    """
    vehicles, segments = {}, []
    for name, vs in start.vehicles.items():
        model = (models or {}).get(name) or default_model(start.get_s, vs.r_m)
        r, v = eci_to_model(start.get_s, model, vs.r_m, vs.v_mps)
        if get_end != start.get_s:
            prop = coast(model, start.get_s, np.r_[r, v, vs.mass_kg], get_end, step_s,
                         record_every=record_every)
            r_end, v_end = model_to_eci(get_end, model, prop.states[-1, 0:3], prop.states[-1, 3:6])
            segments.append(propagation_to_segment(prop, name))
        else:
            r_end, v_end = vs.r_m, vs.v_mps
        vehicles[name] = vs.with_motion(get_end, r_end, v_end)
    return HandoffState(float(get_end), vehicles, start.primary), segments


def burn_from_propagation(prop, name, vehicle, engine, guidance="", reference_key=None):
    """Burn record from a powered Propagation (thrust and Isp per step)."""
    t = prop.t
    m = prop.states[:, 6]
    tmag = np.linalg.norm(prop.thrust, axis=1)
    dt = np.diff(t)
    # |T|/m integrated with the trapezoid rule on the sampled masses.
    dv = float(np.sum(tmag * dt * 0.5 * (1.0 / m[:-1] + 1.0 / m[1:])))
    on = tmag > 0.0
    isp = float(np.average(prop.isp[on], weights=(tmag * dt)[on])) if np.any(on) else float("nan")
    return Burn(name, vehicle, engine, float(t[0]), float(t[-1]), float(m[0]), float(m[-1]),
                isp, dv, guidance, reference_key)


def orbit_summary(get_s, r_eci, v_eci, body):
    """Osculating orbit about "earth" or "moon": altitudes (m), inclination (deg), period (s).

    Inclination is measured from the body's equator of date: Earth's true
    equator (frames.earth_pole_eci) or the Moon's IAU equator (MCMF z axis).
    Altitudes are above R_EARTH_EQ or R_MOON (spheres; NASA tables quote
    altitudes above an Earth ellipsoid or the landing-site radius, so compare
    with care).
    """
    if body == "earth":
        mu, radius = MU_EARTH, R_EARTH_EQ
        r, v = r_eci, v_eci
        pole = earth_pole_eci(get_s)
    else:
        mu, radius = MU_MOON, R_MOON
        rm, vm = moon_state(get_s)
        r, v = r_eci - rm, v_eci - vm
        pole = mci_to_mcmf_matrix(get_s)[2, :]
    rp, ra = apsides(r, v, mu)
    h = np.cross(r, v)
    inc = float(np.degrees(np.arccos(np.clip(h @ pole / np.linalg.norm(h), -1.0, 1.0))))
    el = elements_from_state(r, v, mu)
    period = 2.0 * np.pi * np.sqrt(el.a**3 / mu) if el.a > 0 else float("inf")
    return {"periapsis_alt_m": float(rp - radius), "apoapsis_alt_m": float(ra - radius),
            "inclination_deg": inc, "period_s": float(period), "eccentricity": el.e,
            "radius_m": float(np.linalg.norm(r)), "speed_mps": float(np.linalg.norm(v))}
