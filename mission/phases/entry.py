"""Mission phase 14, `entry`: entry interface (400,000 ft) to splashdown (thread 2C).

Vehicle: the command module "CM" (any other vehicle in the start state, such
as a tracked SM, is dropped with an event: it is not simulated through the
atmosphere). Three stages, each a fixed-step RK4 propagation in ECI:

    1. Guided entry: gravity (mission.forces.earth_centred_nbody) plus the
       trimmed CM's drag and lift (mission.aero). The Colossus 2A entry
       guidance (mission.entry_guidance) runs every guidance_period_s and
       commands the bank angle; a rate- and acceleration-limited roll loop
       (the entry DAP's 20 deg/s and 9.1 deg/s^2, CM_ENTRY_DIGITAL_AUTOPILOT.agc p. 1092)
       tracks it every rk4_step_s, and the bank is held over each step.
       Ends when the geodetic altitude falls to the drogue deploy altitude.
    2. Drogues: CM drag plus drogue drag, no lift, to the main deploy altitude.
    3. Mains: CM drag plus main-parachute drag, no lift, to altitude 0 (splashdown).

Options (ctx.options("entry") or constructor keywords), with defaults:
    rk4_step_s 0.1, guidance_period_s 2.0, record_every 10 (samples kept),
    lad 0.30 and lod 0.18 (the guidance's pad-loaded L/D values),
    aero CMAero(), chutes Parachutes(), roll_rate_dps 20.0, roll_accel_dps2 9.1,
    target_lat_deg / target_lon_deg (default: 70-FM-30 target), t_max_s 3000.

Derivation, sources and results: docs/derivation_2C_entry.md.
"""

from dataclasses import dataclass, field, replace

import numpy as np

from mission import reference as reference_module
from mission.aero import CMAero, Parachutes, aero_acceleration, air_relative_velocity
from mission.constants import FT, G0, NMI, OMEGA_EARTH
from mission.contract import Event, HandoffState, PhaseResult, TrajectorySegment
from mission.entry_guidance import EntryGuidance, EntryNavigation
from mission.forces import earth_centred_nbody
from mission.frames import (earth_pole_eci, ecef_to_eci, ecef_to_geodetic, eci_to_ecef, flight_angles,
                            geodetic_to_ecef)
from mission.propagate import rk4_step
from mission.timescales import parse_get

R_MEAN_EARTH = 6371008.8   # m, mean Earth radius for great-circle distances [UNVERIFIED: from model knowledge]

# Historical Apollo 11 entry values for comparison. Times are seconds after
# entry interface (EI, GET 195:03:05.66) unless marked GET.
ENTRY_HISTORY = {
    "ei_get": ("195:03:05.66", "70FM30 section 3"),
    "ei_to_005g_s": (30.0, "70FM30 section 5.1.1"),
    "ei_to_huntest_s": (52.0, "70FM30 section 5.1.2 (constant drag / HUNTEST entry)"),
    "max_load_g": (6.73, "70FM30 section 4.1 (6.74 in the reconstruction)"),
    "ei_to_max_load_s": (82.0, "70FM30 section 5.1.2"),
    "ei_to_upcontrol_s": (118.0, "70FM30 section 5.1.3 (reference trajectory defined)"),
    "ei_to_final_phase_s": (200.0, "70FM30 sections 5.1.3-5.1.4"),
    "v_final_phase_fps": (21311.4, "70FM30 section 5.1.4"),
    "lateral_switch_times_s": ([376.0, 436.0, 468.0], "70FM30 section 5.1.4"),
    "ei_to_drogue_s": (553.0, "70FM30 section 6.2 (E1 + 9 min 13 s)"),
    "drogue_get": ("195:12:06.9", "SP4029 Timeline"),
    "splashdown_get": ("195:18:35", "SP4029 Timeline"),
    "relative_range_nmi": (1497.0, "70FM30 section 5.1.1"),
    "first_min_altitude_ft": (182109.0, "70FM30 section 5.1.2"),
    "ei_to_first_min_altitude_s": (88.0, "70FM30 section 5.1.2"),
    "skip_peak_altitude_ft": (220000.0, "70FM30 section 5.1.4 (value partly illegible in the scan: about 220,000 ft)"),
    "ei_to_skip_peak_s": (256.0, "70FM30 section 5.1.4"),
    "target_lat_deg": (13.32, "70FM30 section 6.1"),
    "target_lon_deg": (-169.17, "70FM30 section 6.1"),
    "splashdown_lat_deg": (13.30, "SP4029 Summary; 70FM30 section 6.1"),
    "splashdown_lon_deg": (-169.15, "SP4029 Summary; 70FM30 section 6.1"),
    "miss_nmi": (1.7, "70FM30 section 1 (1.69-1.80 elsewhere in the note)"),
}


@dataclass
class EntryOptions:
    rk4_step_s: float = 0.1
    guidance_period_s: float = 2.0
    record_every: int = 10
    lad: float = 0.30
    lod: float = 0.18
    aero: CMAero = field(default_factory=CMAero)
    chutes: Parachutes = field(default_factory=Parachutes)
    roll_rate_dps: float = 20.0
    roll_accel_dps2: float = 9.1
    target_lat_deg: float = ENTRY_HISTORY["target_lat_deg"][0]
    target_lon_deg: float = ENTRY_HISTORY["target_lon_deg"][0]
    t_max_s: float = 3000.0


def wrap_pi(a):
    """Angle wrapped to (-pi, pi]."""
    return float(-((-a + np.pi) % (2.0 * np.pi) - np.pi))


@dataclass
class RollLoop:
    """Bank-angle tracking: time-optimal approach limited by rate and acceleration.

    Each step the desired rate is sign(e) min(rate_max, sqrt(2 accel |e|)) and
    the rate moves toward it by at most accel * dt. e is the bank error along
    the shortest way round, or along the path through 0 (lift up) when the
    guidance asked to roll over the top. Bank and limits in rad, rad/s, rad/s^2.
    """

    rate_max: float
    accel: float
    bank: float = 0.0
    rate: float = 0.0

    def step(self, command, over_top, dt):
        err = (command - self.bank) if over_top else wrap_pi(command - self.bank)
        want = np.sign(err) * min(self.rate_max, np.sqrt(2.0 * self.accel * abs(err)))
        self.rate += float(np.clip(want - self.rate, -self.accel * dt, self.accel * dt))
        self.bank = wrap_pi(self.bank + self.rate * dt)
        return self.bank


class EntryPhase:
    phase_id = "entry"

    def __init__(self, **options):
        self._options = options

    def _opts(self, ctx):
        merged = {**(ctx.options(self.phase_id) if ctx is not None else {}), **self._options}
        return EntryOptions(**merged)

    def run(self, start, ctx):
        opt = self._opts(ctx)
        ref = (ctx.reference if ctx is not None and ctx.reference is not None else reference_module)
        sim = _EntrySim(start, opt)
        sim.run()
        return sim.result(start, ref)


class _EntrySim:
    """One entry simulation; holds the bookkeeping shared by the three stages."""

    def __init__(self, start, opt):
        if "CM" not in start.vehicles:
            raise ValueError("entry needs a 'CM' vehicle in the start state")
        self.opt = opt
        self.start = start
        cm = start.vehicles["CM"]
        self.cm = cm
        self.t0 = start.get_s
        self.x = cm.state7()
        self.t = self.t0
        self.model = earth_centred_nbody()
        self.pole = earth_pole_eci(self.t0)                      # Earth's spin axis, fixed over the entry
        self.omega = OMEGA_EARTH * self.pole
        self.target_ecef = geodetic_to_ecef(np.radians(opt.target_lat_deg), np.radians(opt.target_lon_deg), 0.0)
        self.guidance = EntryGuidance(lad=opt.lad, lod=opt.lod)
        self.roll = RollLoop(np.radians(opt.roll_rate_dps), np.radians(opt.roll_accel_dps2))
        self.bank_cmd = 0.0
        self.over_top = False
        self.samples = []
        self.events = []
        self.stage = "guided"
        self.mass_offsets = []                                   # (get, delta kg) bookkeeping steps
        self.max_load = (0.0, self.t0)
        self.prev_program = None

    # ------------------------------------------------------------ geometry
    def altitude(self, r):
        """Geodetic height (m) of ECI position r, using the spin axis for the ECEF z axis."""
        z = r @ self.pole
        p = np.linalg.norm(r - z * self.pole)
        return ecef_to_geodetic(np.array([p, 0.0, z]))[2]

    def target_unit(self, t):
        def at(tgo):
            r = ecef_to_eci(t + tgo, self.target_ecef, np.zeros(3))[0]
            return r / np.linalg.norm(r)
        return at

    def stage_aero(self):
        """(CD S m^2, L/D) of the current stage."""
        a, c = self.opt.aero, self.opt.chutes
        if self.stage == "guided":
            return a.cda_m2, a.lift_to_drag
        if self.stage == "drogue":
            return a.cda_m2 + c.drogue_cda_m2, 0.0
        return a.cda_m2 + c.main_cda_m2, 0.0

    def rhs(self, bank):
        cda, lod = self.stage_aero()

        def f(t, x):
            r, v, m = x[0:3], x[3:6], x[6]
            a = self.model.acceleration(t, r, v)
            a_aero, _ = aero_acceleration(r, v, m, self.altitude(r), bank, cda, lod, self.omega)
            return np.concatenate([v, a + a_aero, [0.0]])

        return f

    def sensed(self, x, bank):
        cda, lod = self.stage_aero()
        r, v = x[0:3], x[3:6]
        return aero_acceleration(r, v, x[6], self.altitude(r), bank, cda, lod, self.omega)[1]

    # ------------------------------------------------------------ recording
    def record(self, force=False):
        load = self.sensed(self.x, self.roll.bank)
        if self.stage != "guided":
            self.max_chute_load = max(getattr(self, "max_chute_load", 0.0), load / G0)
        elif load / G0 > self.max_load[0]:
            self.max_load = (load / G0, self.t)
        if not force and self.k % self.opt.record_every != 0:
            return
        g = self.guidance
        r, v = self.x[0:3], self.x[3:6]
        v_rel = air_relative_velocity(r, v, self.omega)
        tu = self.target_unit(self.t)(0.0)
        rng = np.arccos(np.clip(tu @ (r / np.linalg.norm(r)), -1.0, 1.0)) * R_MEAN_EARTH
        self.samples.append({
            "t": self.t, "x": self.x.copy(), "bank_deg": np.degrees(self.roll.bank),
            "bank_cmd_deg": np.degrees(self.bank_cmd), "ld_cmd": g.ld if self.stage == "guided" else np.nan,
            "load_g": load / G0, "program": g.program if self.stage == "guided" else 0,
            "altitude_m": self.altitude(r), "speed_rel_mps": float(np.linalg.norm(v_rel)),
            "range_to_target_m": float(rng), "lewd": g.lewd if self.stage == "guided" else np.nan,
            "crossrange_m": g.latang * R_MEAN_EARTH})

    def event(self, name, description, data=None):
        self.events.append(Event(float(self.t), name, "entry", "simulated", description,
                                 "this project's simulation", "CM", data or {}))

    # ------------------------------------------------------------ main loop
    def run(self):
        opt = self.opt
        h = opt.rk4_step_s
        n_guid = int(round(opt.guidance_period_s / h))
        if n_guid < 1 or abs(n_guid * h - opt.guidance_period_s) > 1e-9:
            raise ValueError("guidance_period_s must be an integer multiple of rk4_step_s")
        c = opt.chutes
        self.k = 0
        self.event("Entry interface", "Start of the simulated entry (400,000 ft geodetic in the reference state).",
                   {"altitude_m": self.altitude(self.x[0:3])})
        self.record(force=True)
        while self.t - self.t0 < opt.t_max_s:
            if self.stage == "guided" and self.k % n_guid == 0 and self.guidance.mode != "STEEROFF":
                self.guide()
            bank = self.roll.step(self.bank_cmd, self.over_top, h) if self.stage == "guided" else self.roll.bank
            f = self.rhs(bank)
            threshold = {"guided": c.drogue_alt_m, "drogue": c.main_alt_m, "main": 0.0}[self.stage]
            x_new = rk4_step(f, self.t, self.x, h)
            if self.altitude(x_new[0:3]) <= threshold:
                dt, x_new = self._bisect(f, threshold, h)
                self.t, self.x, self.k = self.t + dt, x_new, self.k + 1
                self.record(force=True)
                if self.stage_change():
                    break
                continue
            self.t = self.t0 + (self.k + 1) * h if self.stage == "guided" else self.t + h
            self.x = x_new
            self.k += 1
            self.record()
        else:
            raise RuntimeError("entry did not reach splashdown within t_max_s")

    def _bisect(self, f, threshold, h, tol=1e-6):
        lo, hi = 0.0, h
        x_hi = rk4_step(f, self.t, self.x, hi)
        while hi - lo > tol:
            mid = 0.5 * (lo + hi)
            x_mid = rk4_step(f, self.t, self.x, mid)
            if self.altitude(x_mid[0:3]) <= threshold:
                hi, x_hi = mid, x_mid
            else:
                lo = mid
        return hi, x_hi

    def _mass_step(self, delta_kg, why):
        self.x = self.x.copy()
        self.x[6] -= delta_kg
        self.mass_offsets.append((self.t, delta_kg, why))

    def stage_change(self):
        """Advance guided -> drogue -> main -> splashdown. Returns True at splashdown."""
        lbk = lambda key: reference_module.lb(key)
        if self.stage == "guided":
            self.stage = "drogue"
            self._mass_step(lbk("cm_entry") - lbk("cm_drogue"), "SP-4029 weight change, entry to drogue deploy")
            self.event("Drogue parachutes deployed", "Altitude reaches the drogue deploy setting; guidance ends.",
                       {"altitude_m": self.opt.chutes.drogue_alt_m})
        elif self.stage == "drogue":
            self.stage = "main"
            self._mass_step(lbk("cm_drogue") - lbk("cm_main_chute"), "SP-4029 weight change, drogue to main deploy")
            self.event("Main parachutes deployed", "Drogues released, three mains deployed (reefing not modelled).",
                       {"altitude_m": self.opt.chutes.main_alt_m})
        else:
            v_rel = air_relative_velocity(self.x[0:3], self.x[3:6], self.omega)
            up = self.x[0:3] / np.linalg.norm(self.x[0:3])
            self.splash_descent_mps = float(-(v_rel @ up))
            self._mass_step(lbk("cm_main_chute") - lbk("cm_landing"), "SP-4029 weight change, main deploy to landing")
            self.event("Splashdown", "Altitude 0 on the WGS-84 ellipsoid.",
                       {"descent_rate_mps": self.splash_descent_mps})
            return True
        return False

    def guide(self):
        r, v = self.x[0:3], self.x[3:6]
        nav = EntryNavigation(self.t, r, v, air_relative_velocity(r, v, self.omega),
                              self.sensed(self.x, self.roll.bank), self.target_unit(self.t))
        g = self.guidance
        switches = g.lateral_switches
        self.bank_cmd = g.command(nav)
        self.over_top = g.roll_over_top
        if g.lateral_switches > switches:
            self.event("Roll reversal (lateral switch)", "Crossrange outside the corridor: bank sign reversed.",
                       {"crossrange_m": g.latang * R_MEAN_EARTH})
        if g.program != self.prev_program:
            names = {63: "P63 entry initialization", 64: "P64 post-0.05 g (0.05 g sensed)",
                     65: "P65 up-control", 66: "P66 ballistic (Kepler) phase", 67: "P67 final phase"}
            if self.prev_program is not None or g.program != 63:
                self.event(names[g.program], f"Entry guidance mode {g.mode}.",
                           {"speed_mps": float(np.linalg.norm(v)), "altitude_m": self.altitude(r)})
            self.prev_program = g.program
        if g.mode == "STEEROFF" and not getattr(self, "_steeroff_logged", False):
            self._steeroff_logged = True
            self.event("Steering off (V < 1000 ft/s)", "Roll commands stop; last bank angle held.")

    # ------------------------------------------------------------ result
    def result(self, start, ref):
        t = np.array([s["t"] for s in self.samples])
        xs = np.array([s["x"] for s in self.samples])
        keys = {"bank_deg": "deg", "bank_cmd_deg": "deg", "ld_cmd": "-", "load_g": "g0",
                "program": "-", "altitude_m": "m", "speed_rel_mps": "m/s", "range_to_target_m": "m",
                "lewd": "-", "crossrange_m": "m"}
        guidance = {k: {"unit": u, "values": np.array([s[k] for s in self.samples], dtype=float)}
                    for k, u in keys.items()}
        ecef = [eci_to_ecef(tt, x[0:3], x[3:6]) for tt, x in zip(t, xs)]
        local = {"ECEF": {"r_m": np.array([e[0] for e in ecef]), "v_mps": np.array([e[1] for e in ecef])}}
        seg = TrajectorySegment("CM", t, xs[:, 0:3].copy(), xs[:, 3:6].copy(), xs[:, 6].copy(), guidance, local)

        cm = self.cm
        total_loss = sum(d for _, d, _ in self.mass_offsets)
        cm_mod = cm.module("CM")
        mods = tuple(replace(m, dry_kg=m.dry_kg - total_loss) if m.name == "CM" else m for m in cm.modules)
        end_cm = cm.__class__("CM", float(self.t), self.x[0:3], self.x[3:6], mods)
        end = HandoffState(float(self.t), {"CM": end_cm}, "CM")
        events = list(self.events)
        for name in start.vehicles:
            if name != "CM":
                events.insert(0, Event(start.get_s, f"{name} not simulated in entry", "entry", "simulated",
                                       f"{name} is dropped at entry interface (not modelled through the atmosphere).",
                                       "this project's simulation", name))
        events.append(Event(float(self.max_load[1]), "Maximum load factor", "entry", "simulated",
                            f"{self.max_load[0]:.2f} g sensed (aerodynamic) acceleration before drogue deploy.",
                            "this project's simulation", "CM", {"load_g": self.max_load[0]}))
        events.sort(key=lambda e: e.get_s)
        metrics = self.metrics(seg, events, cm_mod)
        g = self.guidance
        solver_log = [{"name": "entry_huntest", "status": "converged" if g.huntest_failures == 0 else "not_converged",
                       "cycles": g.huntest_calls, "cycles_without_convergence": g.huntest_failures,
                       "final_lewd": g.lewd}]
        notes = ("Colossus 2A entry guidance reconstructed from the Comanche 055 listing; 3-DOF trimmed CM; "
                 "US 1976 atmosphere; masses stepped to SP-4029 weights at drogue, main and splashdown.")
        return PhaseResult("entry", start, end, [seg], [], events, metrics, solver_log, notes)

    def metrics(self, seg, events, cm_mod):
        hist = {k: v[0] for k, v in ENTRY_HISTORY.items()}
        ev = {}
        for e in events:
            ev.setdefault(e.name, e.get_s)
        t0 = self.t0
        lat, lon, _ = ecef_to_geodetic(eci_to_ecef(self.t, self.x[0:3], self.x[3:6])[0])
        lat_d, lon_d = np.degrees(lat), np.degrees(lon)
        miss = great_circle_m(lat_d, lon_d, self.opt.target_lat_deg, self.opt.target_lon_deg)
        vs_actual = great_circle_m(lat_d, lon_d, hist["splashdown_lat_deg"], hist["splashdown_lon_deg"])
        r0 = self.cm.r_m
        ei_lat, ei_lon, _ = ecef_to_geodetic(eci_to_ecef(t0, r0, self.cm.v_mps)[0])
        rel_range = great_circle_m(np.degrees(ei_lat), np.degrees(ei_lon), lat_d, lon_d)
        alt = seg.guidance["altitude_m"]["values"]
        tt = seg.t_s
        speed, fpa, az = flight_angles(r0, self.cm.v_mps, self.pole)
        # First dip: minimum altitude before the altitude starts rising; skip peak: max after it.
        i_min = int(np.argmax(np.diff(alt) > 0)) if np.any(np.diff(alt) > 0) else len(alt) - 1
        i_peak = i_min + int(np.argmax(alt[i_min:i_min + int(600 / max(np.diff(tt).min(), 1e-3))]))
        switch_times = [e.get_s - t0 for e in events if e.name.startswith("Roll reversal")]
        m = {
            "rk4_step_s": self.opt.rk4_step_s, "guidance_period_s": self.opt.guidance_period_s,
            "dap_period_s": self.opt.rk4_step_s,
            "ei_speed_inertial_mps": speed, "ei_fpa_inertial_deg": np.degrees(fpa),
            "ei_azimuth_inertial_deg": np.degrees(az), "ei_altitude_m": self.altitude(r0),
            "splashdown_lat_deg": lat_d, "splashdown_lon_deg": lon_d,
            "target_error_splashdown_miss_m": miss, "target_error_splashdown_miss_nmi": miss / NMI,
            "hist_miss_nmi": hist["miss_nmi"],
            "distance_to_actual_splashdown_m": vs_actual,
            "relative_range_m": rel_range, "relative_range_nmi": rel_range / NMI,
            "hist_relative_range_nmi": hist["relative_range_nmi"],
            "max_load_g": self.max_load[0], "ei_to_max_load_s": self.max_load[1] - t0,
            "max_load_parachute_stages_g": self.max_chute_load,
            "hist_max_load_g": hist["max_load_g"], "hist_ei_to_max_load_s": hist["ei_to_max_load_s"],
            "first_min_altitude_m": float(alt[i_min]), "ei_to_first_min_altitude_s": float(tt[i_min] - t0),
            "hist_first_min_altitude_m": hist["first_min_altitude_ft"] * FT,
            "hist_ei_to_first_min_altitude_s": hist["ei_to_first_min_altitude_s"],
            "skip_peak_altitude_m": float(alt[i_peak]), "ei_to_skip_peak_s": float(tt[i_peak] - t0),
            "hist_skip_peak_altitude_m": hist["skip_peak_altitude_ft"] * FT,
            "hist_ei_to_skip_peak_s": hist["ei_to_skip_peak_s"],
            "lateral_switch_count": len(switch_times),
            "hist_lateral_switch_count": len(hist["lateral_switch_times_s"]),
            "duration_s": self.t - t0,
            "hist_ei_to_splashdown_s": parse_get(hist["splashdown_get"]) - parse_get(hist["ei_get"]),
            "hist_ei_to_drogue_s_70fm30": hist["ei_to_drogue_s"],
            "hist_ei_to_drogue_s_sp4029": parse_get(hist["drogue_get"]) - parse_get(hist["ei_get"]),
            "splash_descent_rate_mps": self.splash_descent_mps,
            "mass_at_ei_kg": self.cm.mass_kg, "mass_at_splashdown_kg": float(self.x[6]),
            "huntest_final_lewd": self.guidance.lewd,
        }
        for key, name in (("ei_to_005g_s", "P64 post-0.05 g (0.05 g sensed)"), ("ei_to_upcontrol_s", "P65 up-control"),
                          ("ei_to_kepler_s", "P66 ballistic (Kepler) phase"), ("ei_to_final_phase_s", "P67 final phase"),
                          ("ei_to_drogue_s", "Drogue parachutes deployed"), ("ei_to_main_s", "Main parachutes deployed"),
                          ("ei_to_steering_off_s", "Steering off (V < 1000 ft/s)")):
            m[key] = ev[name] - t0 if name in ev else float("nan")
            if key in hist:
                m["hist_" + key] = hist[key]
        final = [e for e in events if e.name == "P67 final phase"]
        m["v_final_phase_mps"] = final[0].data["speed_mps"] if final else float("nan")
        m["hist_v_final_phase_mps"] = hist["v_final_phase_fps"] * FT
        return m


def great_circle_m(lat1_deg, lon1_deg, lat2_deg, lon2_deg):
    """Great-circle distance (m) on a sphere of radius R_MEAN_EARTH (haversine)."""
    p1, p2 = np.radians(lat1_deg), np.radians(lat2_deg)
    dl = np.radians(lon2_deg - lon1_deg)
    a = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    return float(2.0 * R_MEAN_EARTH * np.arcsin(np.sqrt(a)))


def comparison_table(metrics):
    """Rows (quantity, simulated, historical, unit) for the entry results vs. Apollo 11."""
    m = metrics
    rows = [
        ("EI to 0.05 g", m["ei_to_005g_s"], m["hist_ei_to_005g_s"], "s"),
        ("Maximum load factor", m["max_load_g"], m["hist_max_load_g"], "g"),
        ("EI to maximum load", m["ei_to_max_load_s"], m["hist_ei_to_max_load_s"], "s"),
        ("First minimum altitude", m["first_min_altitude_m"] / 1000, m["hist_first_min_altitude_m"] / 1000, "km"),
        ("EI to first minimum altitude", m["ei_to_first_min_altitude_s"], m["hist_ei_to_first_min_altitude_s"], "s"),
        ("EI to up-control (P65)", m["ei_to_upcontrol_s"], m["hist_ei_to_upcontrol_s"], "s"),
        ("EI to final phase (P67)", m["ei_to_final_phase_s"], m["hist_ei_to_final_phase_s"], "s"),
        ("Inertial speed at P67", m["v_final_phase_mps"], m["hist_v_final_phase_mps"], "m/s"),
        ("Second altitude maximum", m["skip_peak_altitude_m"] / 1000, m["hist_skip_peak_altitude_m"] / 1000, "km"),
        ("EI to second altitude maximum", m["ei_to_skip_peak_s"], m["hist_ei_to_skip_peak_s"], "s"),
        ("Lateral switches (roll reversals)", m["lateral_switch_count"], m["hist_lateral_switch_count"], "count"),
        ("EI to drogue deploy", m["ei_to_drogue_s"], m["hist_ei_to_drogue_s_70fm30"], "s"),
        ("EI to splashdown", m["duration_s"], m["hist_ei_to_splashdown_s"], "s"),
        ("Relative entry range", m["relative_range_nmi"], m["hist_relative_range_nmi"], "n mi"),
        ("Splashdown miss from target", m["target_error_splashdown_miss_nmi"], m["hist_miss_nmi"], "n mi"),
    ]
    return rows


if __name__ == "__main__":
    # Nominal entry from the historical entry-interface state; prints the comparison.
    from mission.contract import MissionContext
    from mission.timescales import format_get
    res = EntryPhase().run(reference_module.entry_interface_state(), MissionContext(reference=reference_module))
    print(f"{'quantity':38s} {'simulated':>10s} {'Apollo 11':>10s}  unit")
    for name, sim, hist, unit in comparison_table(res.metrics):
        print(f"{name:38s} {sim:10.2f} {hist:10.2f}  {unit}")
    print()
    for e in res.events:
        print(f"{format_get(e.get_s, 1)}  EI+{e.get_s - res.start.get_s:6.1f} s  {e.name}")
