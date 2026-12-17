"""Scenario files (JSON) and their loader.

A scenario fixes everything both guidance laws must share: vehicle, initial
state, terminal target, gravity model, glide-slope constraint, guidance rate,
RK4 step, and time limit. Units are SI and the frame is L
(docs/CONVENTIONS.md). Keys starting with "_" are notes and are ignored.

Gravity block, one of:
    {"model": "spherical_moon", "mu_m3ps2", "radius_m", "rotation_radps",
     "site_latitude_deg", "approach_azimuth_deg"}
    {"model": "uniform", "g_mps2"}
Initial block: "downrange_arc_m" (negative = uprange of the site, along the
surface), "altitude_m", "horizontal_speed_mps" (toward the site, relative to
the surface), "vertical_speed_mps" (positive up), "mass_kg". The loader
converts these to Cartesian r0_m, v0_mps in frame L.
"""

import hashlib
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from descent.dynamics import uniform_gravity
from descent.gravity import SphericalMoonGravity, UniformGravity, moon_rotation_in_L
from descent.vehicle import Vehicle

SCENARIO_DIR = Path(__file__).resolve().parent


@dataclass(frozen=True)
class Scenario:
    """Shared descent scenario. Positions m, velocities m/s, mass kg, angles deg, times s."""

    name: str
    vehicle: Vehicle
    gravity_model: object       # descent/gravity.py model used by the simulator
    gravity_mps2: np.ndarray    # (3,) gravity at the landing site (for constant-g guidance models)
    r0_m: np.ndarray
    v0_mps: np.ndarray
    m0_kg: float
    r_target_m: np.ndarray
    v_target_mps: np.ndarray
    glide_slope_deg: float
    glide_slope_range_m: float  # cone applies where surface distance to target <= this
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


def _gravity_model(d):
    kind = d["model"]
    if kind == "spherical_moon":
        omega = moon_rotation_in_L(d["rotation_radps"], d["site_latitude_deg"], d["approach_azimuth_deg"])
        return SphericalMoonGravity(d["mu_m3ps2"], d["radius_m"], omega)
    if kind == "uniform":
        return UniformGravity(uniform_gravity(d["g_mps2"]))
    raise ValueError(f"unknown gravity model {kind!r}")


def _initial_position_velocity(gravity, ini):
    """Convert the curvilinear initial block to Cartesian r, v in frame L."""
    s, h = float(ini["downrange_arc_m"]), float(ini["altitude_m"])
    vh, vu = float(ini["horizontal_speed_mps"]), float(ini["vertical_speed_mps"])
    if isinstance(gravity, SphericalMoonGravity):
        return gravity.state_from_arc(s, h, vh, vu)
    return np.array([s, 0.0, h]), np.array([vh, 0.0, vu])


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
    gravity = _gravity_model(d["gravity"])
    r_target = _vec3(d["target"]["position_m"])
    r0, v0 = _initial_position_velocity(gravity, d["initial"])
    return Scenario(
        name=d["name"],
        vehicle=vehicle,
        gravity_model=gravity,
        gravity_mps2=np.array(gravity.acceleration(r_target, np.zeros(3)), dtype=float),
        r0_m=r0,
        v0_mps=v0,
        m0_kg=m0,
        r_target_m=r_target,
        v_target_mps=_vec3(d["target"]["velocity_mps"]),
        glide_slope_deg=float(d["constraints"]["glide_slope_deg"]),
        glide_slope_range_m=float(d["constraints"]["glide_slope_range_m"]),
        guidance_period_s=float(d["timing"]["guidance_period_s"]),
        integration_step_s=float(d["timing"]["integration_step_s"]),
        t_max_s=float(d["timing"]["t_max_s"]),
        ground_z_m=float(d.get("ground_z_m", 0.0)),
        file_sha256=hashlib.sha256(raw).hexdigest(),
    )
