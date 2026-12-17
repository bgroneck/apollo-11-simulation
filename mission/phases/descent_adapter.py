"""Phase `powered_descent` (mission Phase 3): PDI to touchdown with the existing
`descent/` simulator and the reconstructed Apollo P63/P64 guidance.

This is an adapter, not a new guidance law (docs/MISSION_CONTRACT.md section 4,
docs/derivation_3_mission_chain.md section 2):

1. Frame L is built at the Apollo 11 site (SP-4029 coordinates) with x along
   the LM's approach azimuth (heading of its orbit plane at the site,
   predescent.approach_azimuth_rad) and the LM's ECI state at PDI is
   converted to L with frames.eci_to_landing (ECI -> MCI -> MCMF -> L).
2. A descent Scenario is built from descent/scenarios/lm_pdi_nominal.json
   with three changes: (a) the gravity model's Moon spin vector is the IAU
   rotation at PDI expressed in L (instead of the file's equatorial site),
   (b) the initial state is the converted PDI state, (c) the mass is the
   LM's mass at PDI and usable propellant is its LM_DS propellant.
   Engine limits, throttle band, guidance rate (2 s), RK4 step (0.1 s) and
   glide-slope settings are the file's, unchanged.
3. Guidance targets are designed once, as on the flight, on the *nominal*
   PDI state (the file's curvilinear initial block: 480 km uprange,
   15,240 m, 1,690 m/s) re-based to the same site geometry and mass, then
   held fixed while the guidance flies the actual state.
4. The descent model has a spherical Moon only (no Earth or Sun). Over the
   ~12-minute descent this differs from the mission's Moon-centred n-body
   model; the size of the difference is measured (metric
   `model_mismatch_60s_coast_m`) and reported.
5. Every sample is converted back with frames.landing_to_eci at its GET.
   The CSM coasts over the same interval in the mission's lunar model.

Inputs: HandoffState with CSM and LM at PDI. Output: PhaseResult ending at
touchdown with CSM and LM (LM_DS propellant reduced by the descent).
Options (ctx.options("powered_descent")): avoid_band (bool, default True,
the Apollo two-mode throttle), sample_every (RK4 steps per recorded sample,
default 10 = 1 s).
"""

from dataclasses import replace

import numpy as np

from descent.dynamics import derivatives, rk4_step
from descent.gravity import SphericalMoonGravity
from descent.guidance.apollo import APPROACH, BRAKING, TERMINAL, apollo_from_scenario, apollo_targets_for_scenario
from descent.metrics import compute_metrics
from descent.scenarios import load_scenario
from descent.sim import run_scenario
from mission.constants import LBM, MU_MOON, R_MOON
from mission.contract import Burn, Event, HandoffState, PhaseResult, TrajectorySegment
from mission.forces import moon_centred_nbody
from mission.frames import (eci_to_landing, eci_to_mci, landing_frame_matrix, landing_to_eci,
                            moon_angular_velocity_mcmf)
from mission.phasekit import coast_handoff, eci_to_model, model_to_eci
from mission.propagate import coast
from mission.phases.predescent import approach_azimuth_rad
from mission.phases.spacecraft import TOUCHDOWN_GET_S, descent_scenario
from mission.reference import get_of, maneuver, raw, site_deg

PHASE_ID = "powered_descent"
SCENARIO = "lm_pdi_nominal"
PROGRAM = {BRAKING: "P63", APPROACH: "P64", TERMINAL: "P66"}
PHASE_CODE = {BRAKING: 0, APPROACH: 1, TERMINAL: 2}


def site_geometry(get_s, lm):
    """(site lat rad, site lon rad, approach azimuth rad) for the LM's ECI state at GET."""
    lat, lon = (np.radians(x) for x in site_deg("landing_site"))
    r, v = eci_to_mci(get_s, lm.r_m, lm.v_mps)
    return lat, lon, approach_azimuth_rad(get_s, r, v)


def build_scenarios(get_s, lm, lat, lon, az):
    """(actual, nominal) descent Scenarios in frame L for the LM VehicleState at PDI.

    actual: initial state = the LM's converted state. nominal: the file's
    curvilinear PDI block with the same gravity and mass (for target design).
    """
    base = load_scenario(SCENARIO)
    C = landing_frame_matrix(lat, lon, az)
    omega_L = C.T @ moon_angular_velocity_mcmf(get_s)
    grav = SphericalMoonGravity(MU_MOON, R_MOON, omega_L)
    r0, v0 = eci_to_landing(get_s, lm.r_m, lm.v_mps, lat, lon, az)
    prop = lm.module("LM_DS").propellant_kg
    vehicle = replace(base.vehicle, dry_mass_kg=lm.mass_kg - prop)
    common = dict(vehicle=vehicle, gravity_model=grav, m0_kg=lm.mass_kg,
                  gravity_mps2=np.asarray(grav.acceleration(base.r_target_m, np.zeros(3)), dtype=float))
    actual = replace(base, name=SCENARIO + "_chained", r0_m=r0, v0_mps=v0, **common)
    ini = descent_scenario()["initial"]
    rn, vn = grav.state_from_arc(ini["downrange_arc_m"], ini["altitude_m"], ini["horizontal_speed_mps"],
                                 ini["vertical_speed_mps"])
    nominal = replace(base, name=SCENARIO + "_nominal_site", r0_m=rn, v0_mps=vn, **common)
    return actual, nominal


def model_mismatch(get_s, lm, scen, lat, lon, az, dt_s=60.0):
    """Position difference (m) after an unpowered dt_s coast from PDI: descent model (frame L,
    spherical Moon) vs the mission's Moon-centred n-body model. Measures the adapter's model error."""
    x = scen.initial_state()
    f = lambda t, xx: derivatives(xx, np.zeros(3), scen.gravity_model, 311.0, 0.0)  # noqa: E731
    for k in range(int(round(dt_s / 0.1))):
        x = rk4_step(f, k * 0.1, x, 0.1)
    r_desc, _ = landing_to_eci(get_s + dt_s, x[0:3], x[3:6], lat, lon, az)
    model = moon_centred_nbody()
    r, v = eci_to_model(get_s, model, lm.r_m, lm.v_mps)
    prop = coast(model, get_s, np.r_[r, v, lm.mass_kg], get_s + dt_s, 0.1, record_every=10 ** 6)
    r_nb, _ = model_to_eci(get_s + dt_s, model, prop.states[-1, 0:3], prop.states[-1, 3:6])
    return float(np.linalg.norm(r_desc - r_nb))


def held(update_times, values, t):
    """Zero-order-hold lookup of per-update values at times t."""
    idx = np.clip(np.searchsorted(update_times, t, side="right") - 1, 0, len(values) - 1)
    return np.asarray(values)[idx]


def descent_channels(res, guid, scen, every):
    """Sampled guidance/navigation channels (dict name -> {unit, values}) and sample indices."""
    n = len(res.t)
    idx = np.unique(np.r_[np.arange(0, n, every), n - 1])
    t = res.t[idx]
    X = res.states[idx]
    g = scen.gravity_model
    up = np.array([g.local_up(r) for r in X[:, 0:3]])
    v_up = np.einsum("ij,ij->i", X[:, 3:6], up)
    v_h = np.linalg.norm(X[:, 3:6] - v_up[:, None] * up, axis=1)
    # Applied thrust is held over [t_i, t_i+1]; the last sample takes the previous value.
    T = res.thrust_applied[np.minimum(idx, len(res.thrust_applied) - 1)]
    Tmag = np.linalg.norm(T, axis=1)
    cos_tilt = np.einsum("ij,ij->i", T, up) / np.where(Tmag > 0, Tmag, 1.0)
    # Pitch of the thrust axis from the local vertical, signed positive when it points back along +x.
    fwd = np.einsum("ij,j->i", T, np.array([1.0, 0.0, 0.0]))
    pitch = np.degrees(np.arccos(np.clip(cos_tilt, -1, 1))) * np.where(fwd < 0, 1.0, -1.0)
    log = guid.log
    ut = np.asarray(log["t"])
    phase = held(ut, [PHASE_CODE[p] for p in log["phase"]], t)
    ch = {
        "throttle": ("fraction of max thrust (applied)", Tmag / scen.vehicle.max_thrust_N),
        "throttle_demand": ("fraction of max thrust (guidance demand)", held(ut, log["demand_throttle"], t)),
        "thrust_pitch_from_vertical_deg": ("deg, + = thrust tilted back against +x (braking)", pitch),
        "program_code": ("0 = P63 braking, 1 = P64 approach, 2 = P66-like terminal", phase),
        "time_to_go_s": ("s (Klumpp sign: negative before target)", held(ut, log["ttg_s"], t)),
        "altitude_m": ("m above R_MOON", np.array([g.altitude(r) for r in X[:, 0:3]])),
        "range_to_site_m": ("m along the surface", np.array([g.surface_distance(r, scen.r_target_m) for r in X[:, 0:3]])),
        "vertical_speed_mps": ("m/s, + up, relative to surface", v_up),
        "horizontal_speed_mps": ("m/s relative to surface", v_h),
        "throttle_mode_hi": ("1 = full thrust mode, 0 = throttled mode", held(ut, [1.0 if m == "max" else 0.0
                                                                                   for m in log["mode"]], t)),
    }
    return idx, {k: {"unit": u, "values": np.asarray(v, dtype=float)} for k, (u, v) in ch.items()}


def _ev(t, name, description="", **data):
    return Event(float(t), name, PHASE_ID, "simulated", description, "this project's simulation", "LM", data)


class PoweredDescentPhase:
    phase_id = PHASE_ID

    def run(self, start, ctx):
        opts = ctx.options(PHASE_ID)
        every = int(opts.get("sample_every", 10))
        t0 = start.get_s
        lm = start.vehicles["LM"]
        lat, lon, az = site_geometry(t0, lm)
        scen, nominal = build_scenarios(t0, lm, lat, lon, az)
        targets = apollo_targets_for_scenario(nominal)
        guid = apollo_from_scenario(scen, targets=targets, avoid_band=bool(opts.get("avoid_band", True)))
        res = run_scenario(guid, scen)
        dm = compute_metrics(res, scen)
        log = [{"name": "Apollo descent targets (designed on the nominal PDI state at the actual site)",
                "status": "converged", "braking_T0_s": targets.braking_T0_s},
               {"name": "powered descent to touchdown", "status": "converged" if dm["landed"] else "failed",
                "termination": res.termination}]

        idx, channels = descent_channels(res, guid, scen, every)
        t_get = t0 + res.t[idx]
        X = res.states[idx]
        eci = [landing_to_eci(tg, x[0:3], x[3:6], lat, lon, az) for tg, x in zip(t_get, X)]
        seg = TrajectorySegment("LM", t_get, np.array([e[0] for e in eci]), np.array([e[1] for e in eci]),
                                X[:, 6].copy(), channels, {"L": {"r_m": X[:, 0:3].copy(), "v_mps": X[:, 3:6].copy()}})

        t_td = float(t0 + res.t[-1])
        xf = res.states[-1]
        r_td, v_td = landing_to_eci(t_td, xf[0:3], xf[3:6], lat, lon, az)
        used = float(lm.mass_kg - xf[6])
        ds = lm.module("LM_DS")
        lm_end = lm.with_motion(t_td, r_td, v_td).with_propellant("LM_DS", ds.propellant_kg - used)
        csm_state, csm_segs = coast_handoff(HandoffState(t0, {"CSM": start.vehicles["CSM"]}, "CSM"), t_td,
                                            step_s=10.0)
        end = HandoffState(t_td, {"CSM": csm_state.vehicles["CSM"], "LM": lm_end}, "LM")

        # Δv achieved = ∫ |T|/m dt over the RK4 steps (thrust held per step).
        dt = np.diff(res.t)
        acc = np.linalg.norm(res.thrust_applied, axis=1) / res.states[:-1, 6]
        burn = Burn("Powered descent (DPS)", "LM", "LM DPS", t0, t_td, lm.mass_kg, float(xf[6]),
                    scen.vehicle.isp_s, float(np.sum(acc * dt)),
                    "Apollo P63/P64 reconstruction + P66-like terminal descent", "powered_descent")

        events = [_ev(t0, "PDI: DPS ignition, P63 braking phase", "throttle 10 % then full per the guidance")]
        prev_phase, prev_mode = BRAKING, guid.log["mode"][0]
        program_get = {}
        for t, p, m in zip(guid.log["t"], guid.log["phase"], guid.log["mode"]):
            if p != prev_phase:
                program_get[PROGRAM[p]] = t0 + t
                text = {APPROACH: "High gate: P64 approach phase (LPD pitch-over)",
                        TERMINAL: "Low gate: P66-like terminal descent (rate of descent)"}[p]
                events.append(_ev(t0 + t, text, altitude_m=float(scen.gravity_model.altitude(
                    res.states[int(round(t / scen.integration_step_s))][0:3]))))
                prev_phase = p
            if m != prev_mode:
                events.append(_ev(t0 + t, f"Throttle mode: {m}", "Apollo two-mode throttle logic"))
                prev_mode = m
        events.append(_ev(t_td, "Touchdown (simulated)", **{k: dm[k] for k in (
            "touchdown_vertical_speed_mps", "touchdown_horizontal_speed_mps", "propellant_remaining_kg")}))

        ref = maneuver("powered_descent")
        hist_fuel = raw()["landing"]["fuel_remaining_lb_postflight"] * LBM
        metrics = {
            "approach_azimuth_deg": float(np.degrees(az)),
            "pdi_L_x_m": float(scen.r0_m[0]), "pdi_L_y_m": float(scen.r0_m[1]), "pdi_L_z_m": float(scen.r0_m[2]),
            "pdi_L_vx_mps": float(scen.v0_mps[0]), "pdi_L_vy_mps": float(scen.v0_mps[1]),
            "pdi_L_vz_mps": float(scen.v0_mps[2]),
            "pdi_state_diff_from_nominal_m": float(np.linalg.norm(scen.r0_m - nominal.r0_m)),
            "pdi_velocity_diff_from_nominal_mps": float(np.linalg.norm(scen.v0_mps - nominal.v0_mps)),
            "model_mismatch_60s_coast_m": model_mismatch(t0, lm, scen, lat, lon, az),
            "duration_s": float(res.t[-1]), "hist_duration_s": ref["duration_s"],
            "touchdown_get_s": t_td, "hist_touchdown_get_s": TOUCHDOWN_GET_S,
            "pdi_get_s": t0, "hist_pdi_get_s": get_of("powered_descent", "ignition"),
            "dv_achieved_mps": burn.dv_achieved_mps,
            "propellant_used_kg": used, "propellant_remaining_kg": dm["propellant_remaining_kg"],
            "hist_propellant_remaining_kg": hist_fuel,
            "touchdown_vertical_speed_mps": dm["touchdown_vertical_speed_mps"],
            "touchdown_horizontal_speed_mps": dm["touchdown_horizontal_speed_mps"],
            "target_error_landing_position_m": dm["terminal_position_error_m"],
            "forbidden_band_time_s": dm["forbidden_band_time_s"],
            "min_glide_slope_margin_m": dm["min_glide_slope_margin_m"],
            "p64_get_s": program_get.get("P64", np.nan), "p66_get_s": program_get.get("P66", np.nan),
            "rk4_step_s": scen.integration_step_s, "guidance_period_s": scen.guidance_period_s,
        }
        return PhaseResult(PHASE_ID, start, end, [seg] + csm_segs, [burn], events, metrics, log,
                           "Descent flown by descent/ (frame L, spherical rotating Moon) with the "
                           "reconstructed P63/P64 guidance; converted to/from ECI at the site")
