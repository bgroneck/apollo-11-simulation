"""Finite burns with attitude held in the local-vertical frame and cutoff on sensed Δv.

Used by phase 2A for the spacecraft burns (evasive maneuver, midcourse
corrections, LOI-1, LOI-2, DOI) and available read-only to other phases.
Derivation: docs/derivation_2A_translunar.md, section "Finite burns".

Model (simplified, not the Apollo P40 cross-product steering):
- The burn is specified like an Apollo "External ΔV" maneuver: a Δv vector
  in LVLH axes at ignition (x radial out, y along-track, z orbit normal;
  mission.frames.lvlh_matrix), relative to the central body of the force model.
- During the burn the thrust direction is held fixed in the rotating LVLH
  frame (an orbital-rate attitude hold), re-evaluated every guidance period
  and held constant in between (zero-order hold).
- Cutoff when the accumulated sensed Δv, Isp g0 ln(m0/m), reaches |Δv|
  (the thrust direction is the only acceleration the accelerometers sense,
  so this is the accelerometer-integrated Δv magnitude). The event is
  located by bisection to `event_tol_s`.
Targeting (mission.targeting.shoot) is always done through this same finite
burn model, so finite-burn and steering losses are absorbed by the targets.
"""

from dataclasses import dataclass

import numpy as np

from mission.constants import G0
from mission.contract import Burn
from mission.frames import lvlh_matrix
from mission.phasekit import eci_to_model, model_to_eci
from mission.propagate import propagate


@dataclass(frozen=True)
class Engine:
    """A rocket engine with constant thrust (N, vacuum) and Isp (s), drawing on one module."""

    name: str
    thrust_N: float
    isp_s: float
    module: str

    @property
    def mdot_kgps(self):
        return self.thrust_N / (self.isp_s * G0)


def lvlh_direction(r, v, dv_lvlh):
    """Inertial unit vector of an LVLH direction at state (r, v) about the model's centre."""
    d = lvlh_matrix(r, v).T @ np.asarray(dv_lvlh, dtype=float)
    return d / np.linalg.norm(d)


def burn_propagation(model, get_tig, r, v, m, dv_lvlh, engine, step_s=0.5, guidance_period_s=1.0,
                     throttle_profile=None, min_mass_kg=None, event_tol_s=1e-4):
    """Fly one finite burn in the model's frame.

    Inputs: model (force model, frame ECI or MCI); get_tig GET s of ignition;
        r, v (m, m/s) in the model's frame; m kg; dv_lvlh (3,) m/s;
        engine: Engine; throttle_profile: optional list of (duration_s,
        fraction) applied from ignition, the last fraction held to cutoff
        (default full thrust); min_mass_kg: stop if the engine's module runs
        dry (mass reaches this value).
    Output: (Propagation, stop_reason) with stop_reason "dv" or "propellant".
    """
    dv_lvlh = np.asarray(dv_lvlh, dtype=float)
    dv_mag = float(np.linalg.norm(dv_lvlh))
    if dv_mag <= 0.0:
        raise ValueError("burn with zero Δv")
    c = engine.isp_s * G0

    def fraction(t):
        if not throttle_profile:
            return 1.0
        elapsed = 0.0
        for dur, f in throttle_profile:
            elapsed += dur
            if t - get_tig < elapsed - 1e-9:
                return f
        return throttle_profile[-1][1]

    def controller(t, x):
        u = lvlh_direction(x[0:3], x[3:6], dv_lvlh)
        return engine.thrust_N * fraction(t) * u, engine.isp_s

    m_floor = -np.inf if min_mass_kg is None else float(min_mass_kg)

    def event(t, x):
        sensed = c * np.log(m / x[6])
        return min(dv_mag - sensed, x[6] - m_floor)

    # A burn never lasts longer than this bound (all propellant at 10 % thrust).
    t_max = get_tig + 10.0 * m / engine.mdot_kgps + 10.0
    prop = propagate(model, get_tig, np.r_[r, v, m], t_max, step_s, controller=controller,
                     guidance_period_s=guidance_period_s, event=event, event_tol_s=event_tol_s)
    if prop.stop != "event":
        raise RuntimeError("burn did not reach cutoff")
    m_end = prop.states[-1, 6]
    reason = "propellant" if m_end - m_floor <= 1e-6 and dv_mag - c * np.log(m / m_end) > 1e-3 else "dv"
    return prop, reason


def burn_record(prop, name, vehicle, engine, guidance, reference_key=None):
    """Burn (contract record) from a burn Propagation; Δv achieved = ∫|T|/m dt (trapezoid)."""
    t, m = prop.t, prop.states[:, 6]
    tmag = np.linalg.norm(prop.thrust, axis=1)
    dv = float(np.sum(tmag * np.diff(t) * 0.5 * (1.0 / m[:-1] + 1.0 / m[1:])))
    return Burn(name, vehicle, engine.name, float(t[0]), float(t[-1]), float(m[0]), float(m[-1]),
                engine.isp_s, dv, guidance, reference_key)


def burn_vehicle(vs, model, dv_lvlh, engine, name, guidance="LVLH-held External ΔV", reference_key=None,
                 **kw):
    """Fly a finite burn on a VehicleState (ECI in, ECI out) and take the propellant from engine.module.

    Output: (VehicleState at cutoff, Propagation (model frame), Burn, stop_reason).
    """
    r, v = eci_to_model(vs.get_s, model, vs.r_m, vs.v_mps)
    mod = vs.module(engine.module)
    prop, reason = burn_propagation(model, vs.get_s, r, v, vs.mass_kg, dv_lvlh, engine,
                                    min_mass_kg=vs.mass_kg - mod.propellant_kg, **kw)
    t_end = float(prop.t[-1])
    r_e, v_e = model_to_eci(t_end, model, prop.states[-1, 0:3], prop.states[-1, 3:6])
    used = vs.mass_kg - prop.states[-1, 6]
    out = vs.with_motion(t_end, r_e, v_e).with_propellant(engine.module, max(mod.propellant_kg - used, 0.0))
    rec = burn_record(prop, name, vs.name, engine, guidance, reference_key)
    return out, prop, rec, reason
