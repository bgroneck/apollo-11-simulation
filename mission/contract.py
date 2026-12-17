"""Phase interface and hand-off data types (docs/MISSION_CONTRACT.md).

Every mission phase is an object with

    phase_id: str                      # one of PHASE_IDS
    run(start: HandoffState, ctx: MissionContext) -> PhaseResult

and obeys the hand-off contract:

1. A hand-off state is a snapshot at one GET of every tracked vehicle, in
   ECI (r m, v m/s) with a module-level mass breakdown (kg).
2. result.start is the state the phase was given (unchanged object values).
3. result.end.get_s >= result.start.get_s, and every vehicle in result.end is
   propagated to result.end.get_s.
4. The next phase starts from exactly the previous phase's end state
   (continuity_errors(...) all zero to the tolerances in CONTINUITY_TOL).
5. Vehicles are created, joined, split or dropped only inside phases
   (separation, docking, staging, jettison), and each such change is logged
   as a simulated Event.
6. A phase never edits another phase's output; it returns new objects.
"""

from dataclasses import dataclass, field, replace

import numpy as np

from mission.constants import G0

# Phases in mission order, with the thread that owns each (docs/MISSION_CONTRACT.md).
PHASES = (
    ("launch_ascent", "2A", "Saturn V ascent from the pad to Earth parking orbit insertion"),
    ("earth_parking_orbit", "2A", "Coast in parking orbit to TLI ignition"),
    ("tli", "2A", "S-IVB second burn, translunar injection"),
    ("translunar_coast", "2A", "Transposition and docking, S-IVB separation, midcourse corrections, coast to LOI ignition"),
    ("lunar_orbit_insertion", "2A", "LOI-1 and LOI-2 (circularization) SPS burns"),
    ("lunar_orbit_predescent", "2A", "Lunar orbit coast, undocking, separation, DOI, coast to PDI"),
    ("powered_descent", "3", "PDI to touchdown, existing descent/ package and P63/P64 guidance"),
    ("lunar_surface", "2B", "LM on the surface, CSM in orbit, to LM liftoff"),
    ("lm_ascent", "2B", "LM ascent stage powered ascent to orbit insertion"),
    ("rendezvous", "2B", "CSI, CDH, TPI, midcourse corrections, braking, docking"),
    ("lunar_orbit_postdocking", "2B", "Crew transfer, LM jettison, separation, coast to TEI ignition"),
    ("tei", "2B", "Transearth injection SPS burn"),
    ("transearth_coast", "2A", "Transearth coast, midcourse corrections, CM/SM separation, coast to entry interface"),
    ("entry", "2C", "Entry guidance from entry interface to drogue deploy and splashdown"),
)
PHASE_IDS = tuple(p[0] for p in PHASES)

# Canonical vehicle names used as keys of HandoffState.vehicles.
VEHICLES = {
    "SATURN": "Saturn V with spacecraft, from the pad until CSM separation from the S-IVB",
    "CSM_LM": "Docked CSM and LM (descent + ascent stages)",
    "CSM": "Command and service module alone",
    "LM": "Lunar module (descent + ascent stages)",
    "LM_AS": "LM ascent stage alone",
    "CSM_LM_AS": "CSM docked with the LM ascent stage",
    "CM": "Command module alone (after CM/SM separation)",
    "S-IVB": "Spent S-IVB after spacecraft separation (optional, may be dropped)",
    "SM": "Service module after CM/SM separation (optional, may be dropped)",
}

# Module names for mass bookkeeping.
MODULES = ("S-IC", "S-IC/S-II_interstage", "S-II", "S-II/S-IVB_interstage", "S-IVB", "IU",
           "SLA", "LES", "CM", "SM", "LM_DS", "LM_AS")

# Tolerances for hand-off continuity: |dr| m, |dv| m/s, |dm| kg, |dt| s.
CONTINUITY_TOL = {"position_m": 1e-3, "velocity_mps": 1e-6, "mass_kg": 1e-6, "time_s": 1e-6}


@dataclass(frozen=True)
class Module:
    """One mass element: dry mass and usable propellant of its main propulsion, kg."""

    name: str
    dry_kg: float
    propellant_kg: float = 0.0

    @property
    def mass_kg(self):
        return self.dry_kg + self.propellant_kg


@dataclass(frozen=True)
class VehicleState:
    """State of one vehicle at one GET.

    name: key from VEHICLES. get_s: GET in s. r_m, v_mps: (3,) ECI.
    modules: tuple of Module (the vehicle's mass = their sum).
    """

    name: str
    get_s: float
    r_m: np.ndarray
    v_mps: np.ndarray
    modules: tuple

    def __post_init__(self):
        object.__setattr__(self, "r_m", np.asarray(self.r_m, dtype=float).reshape(3).copy())
        object.__setattr__(self, "v_mps", np.asarray(self.v_mps, dtype=float).reshape(3).copy())
        object.__setattr__(self, "modules", tuple(self.modules))

    @property
    def mass_kg(self):
        return float(sum(m.mass_kg for m in self.modules))

    def module(self, name):
        for m in self.modules:
            if m.name == name:
                return m
        raise KeyError(name)

    def state7(self):
        """(7,) [r m, v m/s, m kg] in ECI."""
        return np.concatenate([self.r_m, self.v_mps, [self.mass_kg]])

    def with_motion(self, get_s, r_m, v_mps):
        """Copy with a new time and ECI position/velocity (modules unchanged)."""
        return replace(self, get_s=float(get_s), r_m=r_m, v_mps=v_mps)

    def with_propellant(self, module_name, propellant_kg):
        """Copy with one module's propellant changed (kg)."""
        if module_name not in [m.name for m in self.modules]:
            raise KeyError(module_name)
        mods = tuple(replace(m, propellant_kg=float(propellant_kg)) if m.name == module_name else m
                     for m in self.modules)
        return replace(self, modules=mods)

    def to_dict(self):
        return {"name": self.name, "get_s": self.get_s, "r_m": self.r_m.tolist(),
                "v_mps": self.v_mps.tolist(), "mass_kg": self.mass_kg,
                "modules": [{"name": m.name, "dry_kg": m.dry_kg, "propellant_kg": m.propellant_kg}
                            for m in self.modules]}

    @staticmethod
    def from_dict(d):
        return VehicleState(d["name"], float(d["get_s"]), d["r_m"], d["v_mps"],
                            tuple(Module(m["name"], float(m["dry_kg"]), float(m["propellant_kg"]))
                                  for m in d["modules"]))


@dataclass(frozen=True)
class HandoffState:
    """Snapshot of all tracked vehicles at one GET.

    get_s: GET in s. vehicles: dict name -> VehicleState (all at get_s, ECI).
    primary: name of the vehicle the crew is in (used by the walkthrough).
    """

    get_s: float
    vehicles: dict
    primary: str

    def __post_init__(self):
        if self.primary not in self.vehicles:
            raise ValueError(f"primary vehicle {self.primary!r} not in vehicles")
        for name, vs in self.vehicles.items():
            if vs.name != name:
                raise ValueError(f"vehicle key {name!r} does not match its state name {vs.name!r}")
            if abs(vs.get_s - self.get_s) > CONTINUITY_TOL["time_s"]:
                raise ValueError(f"vehicle {name!r} is at GET {vs.get_s}, hand-off is at {self.get_s}")

    def to_dict(self):
        return {"get_s": self.get_s, "primary": self.primary,
                "vehicles": {k: v.to_dict() for k, v in self.vehicles.items()}}

    @staticmethod
    def from_dict(d):
        return HandoffState(float(d["get_s"]),
                            {k: VehicleState.from_dict(v) for k, v in d["vehicles"].items()},
                            d["primary"])


@dataclass
class Burn:
    """One propulsive maneuver.

    dv_ideal_mps: Isp g0 ln(m0/mf). dv_achieved_mps: integral of |T|/m dt.
    For a single-Isp burn the two agree; they differ if Isp changes.
    reference_key: key into apollo11_reference.json "maneuvers" (or None).
    """

    name: str
    vehicle: str
    engine: str
    get_ignition_s: float
    get_cutoff_s: float
    m0_kg: float
    mf_kg: float
    isp_s: float
    dv_achieved_mps: float
    guidance: str = ""
    reference_key: str = None

    @property
    def duration_s(self):
        return self.get_cutoff_s - self.get_ignition_s

    @property
    def propellant_kg(self):
        return self.m0_kg - self.mf_kg

    @property
    def dv_ideal_mps(self):
        return self.isp_s * G0 * float(np.log(self.m0_kg / self.mf_kg))

    def to_dict(self):
        return {"name": self.name, "vehicle": self.vehicle, "engine": self.engine,
                "get_ignition_s": self.get_ignition_s, "get_cutoff_s": self.get_cutoff_s,
                "duration_s": self.duration_s, "m0_kg": self.m0_kg, "mf_kg": self.mf_kg,
                "propellant_kg": self.propellant_kg, "isp_s": self.isp_s,
                "dv_ideal_mps": self.dv_ideal_mps, "dv_achieved_mps": self.dv_achieved_mps,
                "guidance": self.guidance, "reference_key": self.reference_key}


@dataclass
class TrajectorySegment:
    """Sampled trajectory of one vehicle over part of a phase.

    t_s (N,) GET; r_m (N,3), v_mps (N,3) ECI; mass_kg (N,).
    guidance: dict name -> {"unit": str, "values": (N,) array} of guidance or
    navigation quantities sampled at t_s (e.g. throttle, time-to-go).
    local: dict frame_name -> {"r_m": (N,3), "v_mps": (N,3)} optional
    phase-local representations (e.g. "L" for descent, "LVLH" for rendezvous).
    """

    vehicle: str
    t_s: np.ndarray
    r_m: np.ndarray
    v_mps: np.ndarray
    mass_kg: np.ndarray
    guidance: dict = field(default_factory=dict)
    local: dict = field(default_factory=dict)


@dataclass
class Event:
    """A point on the mission timeline.

    kind: "historical" (from sources) or "simulated" (from this project's run).
    data: free-form numbers with units in the key names (e.g. "alt_m").
    """

    get_s: float
    name: str
    phase: str
    kind: str
    description: str = ""
    source: str = ""
    vehicle: str = ""
    data: dict = field(default_factory=dict)

    def to_dict(self):
        return {"get_s": self.get_s, "name": self.name, "phase": self.phase, "kind": self.kind,
                "description": self.description, "source": self.source,
                "vehicle": self.vehicle, "data": self.data}


@dataclass
class PhaseResult:
    """Output of Phase.run.

    metrics: dict of scalar results, units in the key names.
    solver_log: list of dicts {"name", "status", ...} for every targeting
    solve or optimization; any status other than "converged"/"optimal" is
    counted as a failure by the mission runner.
    """

    phase_id: str
    start: HandoffState
    end: HandoffState
    segments: list = field(default_factory=list)
    burns: list = field(default_factory=list)
    events: list = field(default_factory=list)
    metrics: dict = field(default_factory=dict)
    solver_log: list = field(default_factory=list)
    notes: str = ""


@dataclass
class MissionContext:
    """Shared, read-only inputs for all phases.

    reference: mission.reference.Reference (historical values in SI).
    config: dict of phase options keyed by phase_id (documented per phase).
    """

    reference: object = None
    config: dict = field(default_factory=dict)

    def options(self, phase_id):
        return self.config.get(phase_id, {})


# ---------------------------------------------------------------- checks

def continuity_errors(prev_end, next_start):
    """Differences between a phase's end state and the next phase's start.

    Output: dict with "time_s" and per-vehicle {"position_m", "velocity_mps",
    "mass_kg"} magnitudes, plus "missing" / "extra" vehicle name lists.
    """
    out = {"time_s": abs(next_start.get_s - prev_end.get_s), "vehicles": {},
           "missing": sorted(set(prev_end.vehicles) - set(next_start.vehicles)),
           "extra": sorted(set(next_start.vehicles) - set(prev_end.vehicles))}
    for name in set(prev_end.vehicles) & set(next_start.vehicles):
        a, b = prev_end.vehicles[name], next_start.vehicles[name]
        out["vehicles"][name] = {
            "position_m": float(np.linalg.norm(b.r_m - a.r_m)),
            "velocity_mps": float(np.linalg.norm(b.v_mps - a.v_mps)),
            "mass_kg": abs(b.mass_kg - a.mass_kg),
        }
    return out


def continuity_ok(errors, tol=CONTINUITY_TOL):
    """True if continuity_errors output is within tolerances and the vehicle sets match."""
    if errors["missing"] or errors["extra"] or errors["time_s"] > tol["time_s"]:
        return False
    return all(e["position_m"] <= tol["position_m"] and e["velocity_mps"] <= tol["velocity_mps"]
               and e["mass_kg"] <= tol["mass_kg"] for e in errors["vehicles"].values())


def validate_result(result, start):
    """Check a PhaseResult against the contract. Returns a list of problems (empty if valid)."""
    problems = []
    if result.phase_id not in PHASE_IDS:
        problems.append(f"unknown phase_id {result.phase_id!r}")
    if not continuity_ok(continuity_errors(start, result.start)):
        problems.append("result.start differs from the state the phase was given")
    if result.end.get_s < result.start.get_s:
        problems.append("phase ends before it starts")
    for name in result.end.vehicles:
        if name not in VEHICLES:
            problems.append(f"unknown vehicle name {name!r}")
        for m in result.end.vehicles[name].modules:
            if m.name not in MODULES:
                problems.append(f"unknown module {m.name!r} in {name}")
            if m.propellant_kg < -1e-9 or m.dry_kg <= 0.0:
                problems.append(f"bad mass in module {m.name} of {name}")
    for seg in result.segments:
        n = len(seg.t_s)
        if seg.r_m.shape != (n, 3) or seg.v_mps.shape != (n, 3) or seg.mass_kg.shape != (n,):
            problems.append(f"segment of {seg.vehicle}: array shapes do not match t_s")
        if n > 1 and np.any(np.diff(seg.t_s) < 0):
            problems.append(f"segment of {seg.vehicle}: time not increasing")
        for key, g in seg.guidance.items():
            if np.asarray(g["values"]).shape[0] != n or "unit" not in g:
                problems.append(f"segment of {seg.vehicle}: guidance {key!r} malformed")
    for ev in result.events:
        if ev.kind not in ("historical", "simulated"):
            problems.append(f"event {ev.name!r} has kind {ev.kind!r}")
    return problems


def solver_failures(result):
    """Number of solver_log entries whose status is not 'converged' or 'optimal'."""
    return sum(1 for s in result.solver_log if s.get("status") not in ("converged", "optimal"))
