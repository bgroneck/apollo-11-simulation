"""Scenario files (JSON) and their loader.

A scenario fixes everything both guidance laws must share: vehicle, initial
state, terminal target, gravity, glide-slope angle, guidance rate, RK4 step,
and time limit. Units are SI and the frame is L (docs/CONVENTIONS.md). Keys
starting with "_" are notes and are ignored by the loader.
"""

import hashlib
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from descent.dynamics import uniform_gravity
from descent.vehicle import Vehicle

SCENARIO_DIR = Path(__file__).resolve().parent


@dataclass(frozen=True)
class Scenario:
    """Shared descent scenario. Positions m, velocities m/s, mass kg, angles deg, times s."""

    name: str
    vehicle: Vehicle
    gravity_mps2: np.ndarray
    r0_m: np.ndarray
    v0_mps: np.ndarray
    m0_kg: float
    r_target_m: np.ndarray
    v_target_mps: np.ndarray
    glide_slope_deg: float
    guidance_period_s: float
    integration_step_s: float
    t_max_s: float
    ground_z_m: float
    file_sha256: str

    def initial_state(self):
        """(7,) initial state [r m, v m/s, m kg], frame L."""
        return np.concatenate([self.r0_m, self.v0_mps, [self.m0_kg]])


def _vec3(values):
    v = np.array(values, dtype=float)
    if v.shape != (3,):
        raise ValueError(f"expected 3 components, got {values}")
    return v


def load_scenario(name_or_path):
    """Load a scenario by file name in this folder (with or without .json) or by path."""
    path = Path(name_or_path)
    if not path.is_file():
        path = SCENARIO_DIR / (str(name_or_path).removesuffix(".json") + ".json")
    raw = path.read_bytes()
    d = json.loads(raw)
    veh = d["vehicle"]
    m0 = float(d["initial"]["mass_kg"])
    band = veh.get("forbidden_throttle_band")
    vehicle = Vehicle(
        max_thrust_N=float(veh["max_thrust_N"]),
        min_throttle=float(veh["min_throttle"]),
        isp_s=float(veh["isp_s"]),
        dry_mass_kg=m0 - float(veh["usable_propellant_kg"]),
        forbidden_throttle_band=tuple(band) if band else None,
        thrust_scale=float(veh.get("thrust_scale", 1.0)),
    )
    return Scenario(
        name=d["name"],
        vehicle=vehicle,
        gravity_mps2=uniform_gravity(d["gravity_mps2"]),
        r0_m=_vec3(d["initial"]["position_m"]),
        v0_mps=_vec3(d["initial"]["velocity_mps"]),
        m0_kg=m0,
        r_target_m=_vec3(d["target"]["position_m"]),
        v_target_mps=_vec3(d["target"]["velocity_mps"]),
        glide_slope_deg=float(d["constraints"]["glide_slope_deg"]),
        guidance_period_s=float(d["timing"]["guidance_period_s"]),
        integration_step_s=float(d["timing"]["integration_step_s"]),
        t_max_s=float(d["timing"]["t_max_s"]),
        ground_z_m=float(d.get("ground_z_m", 0.0)),
        file_sha256=hashlib.sha256(raw).hexdigest(),
    )
