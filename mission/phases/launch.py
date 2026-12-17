"""Phase launch_ascent: Saturn V from the pad to Earth parking orbit insertion.

Model (docs/derivation_2A_ascent.md):
- 3-DOF point mass in ECI; gravity = Earth (J2) + Moon + Sun
  (forces.earth_centred_nbody); drag from US 1976 atmosphere and a Cd(Mach)
  table on the air-relative velocity (atmosphere co-rotating with the Earth).
- S-IC: open-loop program, reconstructed and simplified: vertical rise to
  VERTICAL_RISE_S, a linear pitch-over of `kick_deg` toward the flight
  azimuth over PITCH_KICK_DURATION_S, then a zero-angle-of-attack gravity
  turn (thrust along the air-relative velocity) to OECO. `kick_deg` is
  solved so the space-fixed flight-path angle at OECO matches SP-4029.
- S-II and S-IVB: IGM-style closed-loop linear-tangent steering (saturn_v.LinearTangent),
  coefficients re-solved every IGM_RESOLVE_S by Newton shooting on a
  predictor (J2 gravity, no drag), frozen for the last IGM_FREEZE_S; S-IVB
  cutoff when the inertial speed reaches the target speed.
- Targets: the SP-4029 insertion state (radius, speed, flight-path angle,
  orbit plane from reference.eoi_state()); insertion = S-IVB cutoff + 10 s
  (the SP-4029 definition).

Options (ctx.options("launch_ascent")): step_s (RK4 step, default 0.2 s for
the S-IC, 0.5 s after), guidance_period_s (IGM, default 2 s).
"""

import numpy as np

from mission.constants import F_EARTH, FT, NMI, G0
from mission.contract import Burn, Event, HandoffState, PhaseResult, TrajectorySegment, VehicleState
from mission.forces import NBody, earth_centred_nbody
from mission.frames import earth_pole_eci, flight_angles
from mission.phasekit import coast_handoff, orbit_summary
from mission.phases import saturn_v as sv
from mission.propagate import propagate
from mission.reference import eoi_state, get_of, raw
from mission.targeting import shoot

PHASE_ID = "launch_ascent"
IGM_RESOLVE_S = 10.0     # re-solve period of the steering coefficients (modelling choice)
IGM_FREEZE_S = 40.0      # coefficients frozen when predicted time to cutoff is below this (modelling choice)
PREDICTOR_STEP_S = 2.0   # RK4 step of the IGM predictor
EOI_DELAY_S = 10.0       # insertion = cutoff + 10 s (SP-4029 ascent table)


# ---------------------------------------------------------------- shared helpers

def drag_accel_factory(reference_area_m2):
    """extra_accel(t, x) for aerodynamic drag on the air-relative velocity (m/s^2, ECI)."""
    def accel(t, x):
        h = sv.height_m(x[0:3])
        if h > 120000.0:
            return np.zeros(3)
        rho, _, a = sv.atmosphere(h)
        vrel = sv.air_relative_velocity(t, x[0:3], x[3:6])
        speed = np.linalg.norm(vrel)
        cd = sv.drag_coefficient(speed / a)
        return -0.5 * rho * speed * cd * reference_area_m2 / x[6] * vrel
    return accel


def geodetic_up(r, pole):
    """Unit normal to the WGS-84 ellipsoid through r (ECI), i.e. the local plumb-line 'up'
    (ignoring the small centrifugal tilt of the plumb line from the ellipsoid normal)."""
    rn = np.linalg.norm(r)
    sin_c = (r @ pole) / rn
    # Geodetic latitude from geocentric: tan(lat) = tan(lat_c) / (1 - f)^2 (on the ellipsoid surface).
    lat_c = np.arcsin(sin_c)
    lat = np.arctan(np.tan(lat_c) / (1.0 - F_EARTH) ** 2)
    east = np.cross(pole, r)
    east /= np.linalg.norm(east)
    eq = np.cross(east, pole)   # equatorial unit vector under r
    return np.cos(lat) * eq + np.sin(lat) * pole


def _local_dir(r, pole, elevation, azimuth):
    """Unit vector at elevation above the geodetic horizontal and azimuth from north (rad)."""
    up = geodetic_up(r, pole)
    east = np.cross(pole, up)
    east /= np.linalg.norm(east)
    north = np.cross(up, east)
    horiz = np.cos(azimuth) * north + np.sin(azimuth) * east
    return np.cos(elevation) * horiz + np.sin(elevation) * up


# ---------------------------------------------------------------- S-IC

def fly_s_ic(t0, x0, engines, kick_rad, azimuth_rad, pole, drag, step_s, record_every=1):
    """S-IC flight from GET t0 to OECO with the open-loop program. Output: list of Propagation."""
    def steering(t, x):
        r = x[0:3]
        up = _local_dir(r, pole, np.pi / 2, 0.0)
        if t < sv.VERTICAL_RISE_S:
            return up
        frac = min((t - sv.VERTICAL_RISE_S) / sv.PITCH_KICK_DURATION_S, 1.0)
        kick = _local_dir(r, pole, np.pi / 2 - frac * kick_rad, azimuth_rad)
        if frac < 1.0:
            return kick
        vrel = sv.air_relative_velocity(t, r, x[3:6])
        vhat = vrel / np.linalg.norm(vrel)
        # Hold the kick attitude until the air-relative velocity has tilted as far, then follow it.
        return vhat if vhat @ up <= kick @ up else kick

    model = earth_centred_nbody()
    props, t, x = [], t0, np.array(x0, dtype=float)
    for eng, t_end in ((engines["S-IC x5"], sv.S_IC_CECO_S), (engines["S-IC x4"], sv.S_IC_OECO_S)):
        def controller(tt, xx, eng=eng):
            thrust = eng.thrust_N(sv.atmosphere(sv.height_m(xx[0:3]))[1])
            return thrust * steering(tt, xx), thrust / (eng.mdot_kgps * G0)
        p = propagate(model, t, x, t_end, step_s, controller=controller, extra_accel=drag,
                      record_every=record_every)
        props.append(p)
        t, x = float(p.t[-1]), p.states[-1].copy()
    return props


# ---------------------------------------------------------------- IGM-style steering

class IGMSteering:
    """Closed-loop linear-tangent steering with periodic re-solution on a predictor.

    targets(x_cut) -> residual (4,), cutoff(t, x) -> event value; see module docstring.
    Every solve is appended to solver_log (status from targeting.shoot).
    """

    def __init__(self, law, legs, mass_drops, residual_fn, cutoff_fn, tol, steps, min_mass_kg, name):
        self.law, self.legs, self.mass_drops = law, legs, mass_drops
        self.residual_fn, self.cutoff_fn = residual_fn, cutoff_fn
        self.tol, self.steps, self.min_mass = np.asarray(tol), np.asarray(steps), min_mass_kg
        self.name = name
        self.model = NBody("earth", (), earth_j2=True)
        self.t_last = -np.inf
        self.t_go = np.inf
        self.frozen = False
        self.solver_log = []
        self.history = []

    def predict(self, t, x, law):
        legs, reason = sv.fly_powered_legs(self.model, self.legs, t, x, lambda tt, xx: law.direction(tt),
                                           PREDICTOR_STEP_S, PREDICTOR_STEP_S, self.cutoff_fn,
                                           mass_drops=self.mass_drops, min_mass_kg=self.min_mass)
        prop = legs[-1][1]
        return prop.t[-1], prop.states[-1], reason

    def solve(self, t, x):
        def g(p):
            t_cut, x_cut, reason = self.predict(t, x, self.law.with_p(p))
            res = self.residual_fn(x_cut)
            if reason != "cutoff":
                res = res + 1e3 * np.sign(res + 1e-12)   # strongly penalise running out of propellant
            return res
        sol = shoot(g, self.law.p, self.steps, self.tol, max_iter=15)
        t_cut, _, reason = self.predict(t, x, self.law.with_p(sol.p))
        self.solver_log.append({"name": f"{self.name} steering solve at GET {t:.1f} s", "status": sol.status,
                                "iterations": sol.iterations, "residual": sol.residual.tolist(),
                                "predicted_cutoff_get_s": float(t_cut), "predicted_stop": reason})
        if sol.converged:
            self.law = self.law.with_p(sol.p)
        self.t_go = t_cut - t
        self.history.append((t, self.law.p.copy(), self.t_go))

    def __call__(self, t, x):
        if not self.frozen and t - self.t_last >= IGM_RESOLVE_S - 1e-9:
            self.t_last = t
            self.solve(t, x)
            if self.t_go < IGM_FREEZE_S:
                self.frozen = True
        return self.law.direction(t)


def initial_coefficients(law, x, t_cut_guess):
    """Starting guess: the pitch and yaw tangents of the current velocity in the law's basis,
    decreasing linearly to zero at t_cut_guess (a rough cutoff time; only a starting point)."""
    v = law.basis @ x[3:6]
    a, c = v[1] / v[0], v[2] / v[0]
    T = t_cut_guess - law.t_ref
    return np.array([a, -a / T, c, -c / T])


# ---------------------------------------------------------------- phase

class LaunchAscent:
    """Saturn V ascent phase (see module docstring)."""

    phase_id = PHASE_ID

    def run(self, start, ctx):
        opts = ctx.options(PHASE_ID)
        step_ic = float(opts.get("s_ic_step_s", 0.2))
        step_up = float(opts.get("step_s", 0.5))
        gp = float(opts.get("guidance_period_s", 2.0))
        sat0 = start.vehicles["SATURN"]
        engines = sv.calibrated_engines()
        pole = earth_pole_eci(0.0)
        area = np.pi * (sv.SATURN_DIAMETER_M / 2.0) ** 2
        drag = drag_accel_factory(area)
        az = np.radians(raw()["sites"]["launch_azimuth"]["flight_azimuth_deg"])
        solver_log, events = [], []

        # Hold-down: propellant burned on the pad before release (AS-506 evaluation, section 5.2).
        sic = sat0.module("S-IC")
        sat = sat0.with_propellant("S-IC", sic.propellant_kg - sv.S_IC_HOLDDOWN_PROP_KG)
        holddown = Burn("S-IC hold-down (on pad, restrained)", "SATURN", engines["S-IC x5"].name, -6.4, 0.0,
                        sat0.mass_kg, sat.mass_kg, sv.S_IC_ISP_SL_S, 0.0,
                        "vehicle restrained; no Δv (dv_ideal is not meaningful for this record)")

        # S-IC: solve the pitch-kick angle for the SP-4029 OECO flight-path angle.
        target_fpa = np.radians(raw()["states"]["s_ic_oeco"]["fpa_deg"])
        x0 = np.r_[sat.r_m, sat.v_mps, sat.mass_kg]

        def sic_residual(p):
            props = fly_s_ic(0.0, x0, engines, np.radians(p[0]), az, pole, drag, step_ic, record_every=50)
            xe = props[-1].states[-1]
            return np.array([flight_angles(xe[0:3], xe[3:6], pole)[1] - target_fpa])

        kick = shoot(sic_residual, np.array([1.0]), np.array([0.01]), np.array([np.radians(0.01)]))
        solver_log.append({"name": "S-IC pitch-kick angle for OECO flight-path angle", "status": kick.status,
                           "iterations": kick.iterations, "kick_deg": float(kick.p[0]),
                           "residual_rad": kick.residual.tolist()})
        props_ic = fly_s_ic(0.0, x0, engines, np.radians(kick.p[0]), az, pole, drag, step_ic)
        x_oeco = props_ic[-1].states[-1].copy()
        sic_used = x0[6] - x_oeco[6]
        sat = sat.with_motion(sv.S_IC_OECO_S, x_oeco[0:3], x_oeco[3:6]).with_propellant(
            "S-IC", sat.module("S-IC").propellant_kg - sic_used)

        # Upper stages: IGM-style steering to the SP-4029 insertion conditions.
        ref = eoi_state().vehicles["SATURN"]
        r_t, v_t = float(np.linalg.norm(ref.r_m)), float(np.linalg.norm(ref.v_mps))
        gam_t = np.arcsin(ref.r_m @ ref.v_mps / (r_t * v_t))
        h_t = np.cross(ref.r_m, ref.v_mps)
        h_t /= np.linalg.norm(h_t)
        e1 = np.cross(h_t, ref.r_m) / np.linalg.norm(np.cross(h_t, ref.r_m))
        e2 = np.cross(h_t, e1)

        def residual(x):
            r, v = x[0:3], x[3:6]
            h = np.cross(r, v)
            h /= np.linalg.norm(h)
            gam = np.arcsin(r @ v / (np.linalg.norm(r) * np.linalg.norm(v)))
            return np.array([np.linalg.norm(r) - r_t, gam - gam_t, h @ e1, h @ e2])

        def cutoff(t, x):
            return v_t - np.linalg.norm(x[3:6])

        legs = sv.upper_stage_legs(engines)
        drops = {m.name: m.mass_kg for m in sat.modules}
        sivb = sat.module("S-IVB")
        min_mass = sivb.dry_kg + sum(sat.module(k).mass_kg for k in ("IU", "SLA", "CM", "SM", "LM_DS", "LM_AS"))
        drops_ii = dict(drops)
        drops_ii["S-II"] = sat.module("S-II").dry_kg + sv.S_II_RESIDUAL_KG  # residual at OECO (calibration)
        law = sv.LinearTangent(sv.basis_from(ref.r_m, h_t), sv.S_II_ESC_S, np.zeros(4))
        law = law.with_p(initial_coefficients(law, x_oeco, get_of("s_ivb_first_burn", "cutoff")))
        igm = IGMSteering(law, legs, drops_ii, residual, cutoff, tol=[50.0, 2e-5, 2e-6, 2e-6],
                          steps=[1e-4, 1e-6, 1e-4, 1e-6], min_mass_kg=min_mass, name="S-II/S-IVB IGM")
        model = earth_centred_nbody()
        legs_out, reason = sv.fly_powered_legs(model, legs, sv.S_IC_OECO_S, x_oeco, igm, step_up, gp, cutoff,
                                               extra_accel=drag, mass_drops=drops_ii, min_mass_kg=min_mass)
        solver_log += igm.solver_log
        if reason != "cutoff":
            solver_log.append({"name": "S-IVB first burn cutoff", "status": "failed", "reason": reason})
        prop_cut = legs_out[-1][1]
        t_cut, x_cut = float(prop_cut.t[-1]), prop_cut.states[-1]

        # Mass bookkeeping: what is left of the S-IVB after its first burn.
        ivb_used = legs_out[-1][1].states[0, 6] - x_cut[6]
        mods = [m for m in sat.modules if m.name in ("S-IVB", "IU", "SLA", "CM", "SM", "LM_DS", "LM_AS")]
        mods = tuple(m if m.name != "S-IVB" else type(m)(m.name, m.dry_kg, m.propellant_kg - ivb_used)
                     for m in mods)
        stack = VehicleState("SATURN", t_cut, x_cut[0:3], x_cut[3:6], mods)
        end, coast_segs = coast_handoff(HandoffState(t_cut, {"SATURN": stack}, "SATURN"), t_cut + EOI_DELAY_S,
                                        step_s=1.0, record_every=1)

        segment = _ascent_segment(props_ic + [p for _, p in legs_out], pole)
        burns = [holddown,
                 _burn_from_props(props_ic, "S-IC", engines["S-IC x5"].name, "open-loop pitch program"),
                 _burn_from_props([p for leg, p in legs_out if leg.engine is not None and leg.engine.module == "S-II"],
                                  "S-II", "S-II 5/4 x J-2", "IGM-style linear tangent"),
                 _burn_from_props([legs_out[-1][1]], "S-IVB first burn", engines["S-IVB"].name,
                                  "IGM-style linear tangent", "s_ivb_first_burn")]
        events += _ascent_events(segment, t_cut, end.get_s, kick.p[0])
        metrics = _ascent_metrics(segment, burns, end, t_cut, sic_used, kick.p[0], pole)
        metrics.update({"rk4_step_s": step_up, "s_ic_rk4_step_s": step_ic, "guidance_period_s": gp,
                        "igm_resolve_period_s": IGM_RESOLVE_S, "igm_freeze_s": IGM_FREEZE_S})
        return PhaseResult(PHASE_ID, start, end, [segment] + coast_segs, burns, events, metrics, solver_log,
                           "Saturn V ascent: open-loop S-IC program (reconstructed, kick angle solved), "
                           "IGM-style linear-tangent steering for S-II/S-IVB (simplified).")


def _burn_from_props(props, name, engine, guidance, reference_key=None):
    t = np.concatenate([p.t[:-1] for p in props] + [props[-1].t[-1:]])
    m = np.concatenate([p.states[:-1, 6] for p in props] + [props[-1].states[-1:, 6]])
    thr = np.concatenate([p.thrust for p in props])
    isp = np.concatenate([p.isp for p in props])
    tm = np.linalg.norm(thr, axis=1)
    dt = np.diff(t)
    dv = float(np.sum(tm * dt * 0.5 * (1.0 / m[:-1] + 1.0 / m[1:])))
    w = tm * dt
    isp_mean = float(np.average(isp, weights=w)) if w.sum() > 0 else float("nan")
    first_on = int(np.argmax(tm > 0))
    # Propellant = mass lost while thrusting; m0 is set to mf + propellant so that items
    # jettisoned during the burn (interstage, LES) do not count as propellant.
    burned = float(sum(p.states[0, 6] - p.states[-1, 6] for p in props))
    return Burn(name, "SATURN", engine, float(t[first_on]), float(t[-1]), float(m[-1]) + burned, float(m[-1]),
                isp_mean, dv, guidance, reference_key)


def _ascent_segment(props, pole):
    """One TrajectorySegment for the powered ascent with guidance channels."""
    t = np.concatenate([p.t for p in props])
    x = np.concatenate([p.states for p in props])
    thr = np.concatenate([np.vstack([p.thrust, p.thrust[-1:]]) if len(p.thrust) else np.zeros((len(p.t), 3))
                          for p in props])
    n = len(t)
    pitch, heading, alt, q, mach = (np.zeros(n) for _ in range(5))
    for i in range(n):
        r, v = x[i, 0:3], x[i, 3:6]
        alt[i] = sv.height_m(r)
        rho, _, a = sv.atmosphere(alt[i])
        vrel = sv.air_relative_velocity(t[i], r, v)
        q[i] = 0.5 * rho * vrel @ vrel
        mach[i] = np.linalg.norm(vrel) / a
        tn = np.linalg.norm(thr[i])
        if tn > 0:
            _, el, hd = flight_angles(r, thr[i], pole)
            pitch[i], heading[i] = np.degrees(el), np.degrees(hd)
        else:
            pitch[i] = heading[i] = np.nan
    g = {"thrust_N": {"unit": "N", "values": np.linalg.norm(thr, axis=1)},
         "thrust_elevation_deg": {"unit": "deg above local horizontal", "values": pitch},
         "thrust_heading_deg": {"unit": "deg from north", "values": heading},
         "altitude_m": {"unit": "m above WGS-84 (approx.)", "values": alt},
         "dynamic_pressure_Pa": {"unit": "Pa", "values": q},
         "mach": {"unit": "-", "values": mach}}
    return TrajectorySegment("SATURN", t, x[:, 0:3], x[:, 3:6], x[:, 6], g)


def _ascent_events(seg, t_cut, t_eoi, kick_deg):
    mach = seg.guidance["mach"]["values"]
    q = seg.guidance["dynamic_pressure_Pa"]["values"]
    i_m1 = int(np.argmax(mach >= 1.0))
    i_q = int(np.argmax(q))
    ev = [
        (0.0, "Liftoff (hold-down release)", {}),
        (sv.VERTICAL_RISE_S, "Pitch program start", {"kick_deg": float(kick_deg)}),
        (float(seg.t_s[i_m1]), "Mach 1", {}),
        (float(seg.t_s[i_q]), "Maximum dynamic pressure", {"q_Pa": float(q[i_q])}),
        (sv.S_IC_CECO_S, "S-IC center engine cutoff", {}),
        (sv.S_IC_OECO_S, "S-IC outboard engine cutoff", {}),
        (sv.S_IC_S_II_SEPARATION_S, "S-IC/S-II separation", {}),
        (sv.S_II_ESC_S, "S-II ignition; IGM steering starts", {}),
        (sv.S_II_INTERSTAGE_JETTISON_S, "S-II aft interstage jettison", {}),
        (sv.LES_JETTISON_S, "Launch escape tower jettison", {}),
        (sv.S_II_CECO_S, "S-II center engine cutoff", {}),
        (sv.S_II_OECO_S, "S-II outboard engine cutoff", {}),
        (sv.S_II_S_IVB_SEPARATION_S, "S-II/S-IVB separation", {}),
        (sv.S_IVB_IGNITION_S, "S-IVB first ignition", {}),
        (t_cut, "S-IVB first cutoff (target speed reached)", {}),
        (t_eoi, "Earth orbit insertion (cutoff + 10 s)", {}),
    ]
    return [Event(t, name, PHASE_ID, "simulated", "", "this project's simulation", "SATURN", d)
            for t, name, d in ev]


def _state_row(seg, get_s, pole):
    i = int(np.argmin(np.abs(seg.t_s - get_s)))
    r, v = seg.r_m[i], seg.v_mps[i]
    sp, fpa, hd = flight_angles(r, v, pole)
    return {"alt_m": float(sv.height_m(r)), "speed_mps": sp, "fpa_deg": float(np.degrees(fpa)),
            "heading_deg": float(np.degrees(hd))}


def _ascent_metrics(seg, burns, end, t_cut, sic_used, kick_deg, pole):
    rows = raw()["states"]
    out = {"pitch_kick_deg": float(kick_deg), "s_ic_propellant_burned_in_flight_kg": float(sic_used)}
    for key, t in (("s_ic_oeco", sv.S_IC_OECO_S), ("s_ii_oeco", sv.S_II_OECO_S)):
        sim = _state_row(seg, t, pole)
        hist = rows[key]
        out[f"{key}_alt_m"] = sim["alt_m"]
        out[f"{key}_alt_hist_m"] = hist["alt_nmi"] * NMI
        out[f"{key}_speed_mps"] = sim["speed_mps"]
        out[f"{key}_speed_hist_mps"] = hist["v_space_fps"] * FT
        out[f"{key}_fpa_deg"] = sim["fpa_deg"]
        out[f"{key}_fpa_hist_deg"] = hist["fpa_deg"]
    sat = end.vehicles["SATURN"]
    orb = orbit_summary(end.get_s, sat.r_m, sat.v_mps, "earth")
    eoi = rows["earth_orbit_insertion"]
    out.update({
        "s_ivb_cutoff_get_s": t_cut, "s_ivb_cutoff_hist_get_s": get_of("s_ivb_first_burn", "cutoff"),
        "s_ivb_burn1_duration_s": t_cut - sv.S_IVB_IGNITION_S, "s_ivb_burn1_duration_hist_s": 147.13,
        "eoi_mass_kg": sat.mass_kg, "eoi_mass_hist_kg": sv.EOI_VEHICLE_MASS_KG,
        "eoi_s_ivb_propellant_kg": sat.module("S-IVB").propellant_kg,
        "eoi_perigee_alt_m": orb["periapsis_alt_m"], "eoi_apogee_alt_m": orb["apoapsis_alt_m"],
        "eoi_perigee_hist_m": eoi["perigee_nmi"] * NMI, "eoi_apogee_hist_m": eoi["apogee_nmi"] * NMI,
        "eoi_inclination_deg": orb["inclination_deg"], "eoi_inclination_hist_deg": eoi["inclination_deg"],
        "eoi_period_s": orb["period_s"], "eoi_period_hist_s": eoi["period_min"] * 60.0,
    })
    ref = eoi_state().vehicles["SATURN"]
    out["target_error_eoi_position_m"] = float(np.linalg.norm(sat.r_m - ref.r_m))
    out["target_error_eoi_speed_mps"] = float(np.linalg.norm(sat.v_mps) - np.linalg.norm(ref.v_mps))
    out["target_error_eoi_radius_m"] = float(np.linalg.norm(sat.r_m) - np.linalg.norm(ref.r_m))
    h, hr = np.cross(sat.r_m, sat.v_mps), np.cross(ref.r_m, ref.v_mps)
    out["target_error_eoi_plane_deg"] = float(np.degrees(np.arccos(np.clip(
        h @ hr / np.linalg.norm(h) / np.linalg.norm(hr), -1, 1))))
    for b in burns:
        out[f"burn_{b.name.split(' (')[0].replace(' ', '_')}_propellant_kg"] = b.propellant_kg
    return out
