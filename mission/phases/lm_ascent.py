"""Phase `lm_ascent` (mission Phase 2B): LM ascent stage from lunar liftoff to orbit insertion.

Derivation, sources and options: docs/derivation_2B_lm_ascent_rendezvous_tei.md, section 2.

Model (all reconstructed or simplified; see the derivation doc):
- The ascent stage (module LM_AS) separates from the descent stage at
  liftoff; the descent stage stays on the surface and is no longer tracked.
- Ascent propulsion system (APS): constant thrust, not throttleable
  (TN D-6846 p. 13). Thrust 3,500 lbf (Apollo 11 press kit); effective Isp
  derived from SP-4029 (Δv 6,070.1 ft/s, 10,776.6 lb -> 5,928.6 lb).
- Guidance (TN D-6846 pp. 13-14): vertical rise until the radial rate
  reaches 40 ft/s, then "linear guidance": in the radial and out-of-plane
  channels an acceleration command linear in time (E-guidance form) that
  meets the target position and velocity at time-to-go; the horizontal
  channel takes the rest of the thrust; time-to-go from the velocity to be
  gained and the rocket equation; cutoff when the horizontal velocity
  reaches its target. Targets: 60,000 ft altitude, 32.2 ft/s radial rate,
  5,535.6 ft/s inertial speed, in the CSM orbit plane.

Frames: guidance and integration in MCI (Moon-centred inertial, ECI axes);
hand-off states in ECI. Units SI.
"""

import numpy as np

from mission.constants import FT, G0, LBM, MU_MOON, R_MOON
from mission.contract import Burn, Event, HandoffState, Module, PhaseResult, VehicleState
from mission.forces import moon_centred_nbody
from mission.phasekit import (burn_from_propagation, coast_handoff, eci_to_model, model_to_eci,
                              orbit_summary, propagation_to_segment)
from mission.propagate import propagate
from mission import reference as ref

# --- Engine (APS) -----------------------------------------------------------
LBF = 4.4482216152605            # N per pound-force (exact by definition)
APS_THRUST_N = 3500.0 * LBF      # Apollo 11 press kit, "3,500-pound-thrust ascent engine"


def _aps_isp_from_sp4029():
    """Effective APS Isp (s) implied by SP-4029: dv / (g0 ln(m0/mf)) for the Apollo 11 ascent."""
    dv = ref.maneuver("lm_ascent")["dv_mps"]
    m0, mf = ref.lb("lm_as_liftoff"), ref.lb("lm_as_orbit_insertion")
    return dv / (G0 * np.log(m0 / mf))


APS_ISP_S = _aps_isp_from_sp4029()   # ~315.7 s, derived (not a quoted engine value)

# --- Guidance targets and settings (NASA TN D-6846, Bennett 1972, pp. 13-14) --------
INSERTION_ALT_M = 60000.0 * FT       # "an altitude of 60 000 feet"
INSERTION_VR_MPS = 32.2 * FT         # onboard display at insertion, h-dot ~ 32.2 ft/s
INSERTION_SPEED_MPS = 5535.6 * FT    # inertial velocity at insertion (TN D-6846 fig. 14)
VERTICAL_RISE_VR_MPS = 40.0 * FT     # "switches to the orbit-insertion phase when the radial rate becomes 40 fps"

GUIDANCE_PERIOD_S = 2.0   # guidance cycle [UNVERIFIED: from model knowledge, the AGC's 2 s guidance cycle]
RK4_STEP_S = 0.2          # integration step (divides the guidance period)
FREEZE_TGO_S = 4.0        # hold the last thrust direction when time-to-go < this (avoids the 1/tgo singularity)


def insertion_targets():
    """(radius m, radial velocity m/s, horizontal velocity m/s) at insertion.

    Altitude is taken above the R_MOON sphere (the project's surface model).
    """
    vr = INSERTION_VR_MPS
    return R_MOON + INSERTION_ALT_M, vr, float(np.sqrt(INSERTION_SPEED_MPS**2 - vr**2))


def linear_accel_command(dv, dr, tgo):
    """Present value A of the thrust acceleration a(s) = A + B s (s = time from now)
    that, in tgo seconds, adds velocity dv and adds position dr beyond the
    coasting term (dr = r_target - r - v tgo - g tgo^2 / 2):

        A tgo + B tgo^2/2 = dv,   A tgo^2/2 + B tgo^3/6 = dr
        =>  A = 6 dr / tgo^2 - 2 dv / tgo,   B = 6 dv / tgo^2 - 12 dr / tgo^3
    """
    return 6.0 * dr / tgo**2 - 2.0 * dv / tgo


class AscentGuidance:
    """LM ascent guidance (vertical rise, then linear-acceleration insertion guidance).

    Inputs:
        plane_normal: (3,) unit normal of the target orbit plane (CSM angular momentum), MCI.
        thrust_N, isp_s: APS thrust (N) and Isp (s).
    Called as controller(t, x) with x = [r (m), v (m/s), m (kg)] in MCI;
    returns (thrust vector N in MCI, isp_s). Records its internal values in
    `log` (one entry per call) for the trajectory segment.
    """

    def __init__(self, plane_normal, thrust_N=APS_THRUST_N, isp_s=APS_ISP_S, mu=MU_MOON):
        self.n = np.asarray(plane_normal, dtype=float) / np.linalg.norm(plane_normal)
        self.thrust = float(thrust_N)
        self.isp = float(isp_s)
        self.mu = float(mu)
        self.r_t, self.vr_t, self.vh_t = insertion_targets()
        self.mode = "vertical_rise"
        self.tgo = 420.0          # initial time-to-go guess, s
        self.last_dir = None
        self.log = []

    def local_axes(self, r):
        """Up, downrange (in the target plane), and plane-normal unit vectors at r."""
        up = r / np.linalg.norm(r)
        down = np.cross(self.n, up)
        down /= np.linalg.norm(down)
        return up, down, self.n

    def velocities(self, r, v):
        """(radial, horizontal-downrange, out-of-plane) velocity components, m/s."""
        up, down, n = self.local_axes(r)
        return v @ up, v @ down, v @ n

    def __call__(self, t, x):
        r, v, m = x[0:3], x[3:6], x[6]
        up, down, n = self.local_axes(r)
        rn = np.linalg.norm(r)
        vr, vh, vy = v @ up, v @ down, v @ n
        y = r @ n
        if self.mode == "vertical_rise":
            if vr < VERTICAL_RISE_VR_MPS:
                self.last_dir = up
                self._record(t, vr, vh, y, vy, np.nan)
                return self.thrust * up, self.isp
            self.mode = "insertion"
        ve = self.isp * G0
        mdot = self.thrust / ve
        # Effective radial gravity (gravity minus centrifugal) and out-of-plane restoring term.
        g_r = -self.mu / rn**2 + vh**2 / rn
        g_y = -self.mu * y / rn**3
        tgo = self.tgo
        for _ in range(3):   # fixed-point refinement of time-to-go
            dvr = self.vr_t - vr - g_r * tgo
            dvy = -vy - g_y * tgo
            dvh = self.vh_t - vh
            vgo = np.sqrt(dvr**2 + dvy**2 + dvh**2)
            tgo = (m / mdot) * (1.0 - np.exp(-vgo / ve))
        self.tgo = tgo
        if tgo < FREEZE_TGO_S and self.last_dir is not None:
            self._record(t, vr, vh, y, vy, tgo)
            return self.thrust * self.last_dir, self.isp
        a_r = linear_accel_command(self.vr_t - vr - g_r * tgo,
                                   self.r_t - rn - vr * tgo - 0.5 * g_r * tgo**2, tgo)
        a_y = linear_accel_command(-vy - g_y * tgo, -y - vy * tgo - 0.5 * g_y * tgo**2, tgo)
        a_t = self.thrust / m
        a_rest = a_t**2 - a_r**2 - a_y**2
        if a_rest < 0.0:   # radial/out-of-plane demands exceed thrust: scale them, no horizontal
            s = a_t / np.hypot(a_r, a_y)
            a_r, a_y, a_h = a_r * s, a_y * s, 0.0
        else:
            a_h = np.sqrt(a_rest)
        d = a_r * up + a_y * n + a_h * down
        self.last_dir = d / np.linalg.norm(d)
        self._record(t, vr, vh, y, vy, tgo)
        return self.thrust * self.last_dir, self.isp

    def _record(self, t, vr, vh, y, vy, tgo):
        self.log.append((t, self.mode, vr, vh, y, vy, tgo))

    def cutoff_event(self, t, x):
        """Event function: > 0 until the horizontal velocity reaches its target."""
        return self.vh_t - self.velocities(x[0:3], x[3:6])[1]


def simulate_ascent(t0, lm_as, csm, max_duration_s=600.0):
    """Fly the ascent stage from the surface to insertion.

    Inputs:
        t0: liftoff GET, s.
        lm_as: VehicleState of the ascent stage at liftoff (ECI, at rest on the surface).
        csm: VehicleState of the CSM at t0 (ECI); its orbit plane is the target plane.
    Output: (Propagation in MCI, AscentGuidance). Raises RuntimeError if the
    cutoff condition is not reached within max_duration_s.
    """
    model = moon_centred_nbody()
    r_l, v_l = eci_to_model(t0, model, lm_as.r_m, lm_as.v_mps)
    r_c, v_c = eci_to_model(t0, model, csm.r_m, csm.v_mps)
    h_c = np.cross(r_c, v_c)
    guid = AscentGuidance(h_c / np.linalg.norm(h_c))
    prop = propagate(model, t0, np.r_[r_l, v_l, lm_as.mass_kg], t0 + max_duration_s, RK4_STEP_S,
                     controller=guid, guidance_period_s=GUIDANCE_PERIOD_S, event=guid.cutoff_event,
                     event_tol_s=1e-4)
    if prop.stop != "event":
        raise RuntimeError("LM ascent did not reach insertion velocity")
    return prop, guid


def insertion_errors(prop, guid):
    """Targeting errors at cutoff: dict of altitude (m), radial rate (m/s), horizontal
    velocity (m/s), out-of-plane position (m) and velocity (m/s) relative to the targets."""
    r, v = prop.states[-1, 0:3], prop.states[-1, 3:6]
    vr, vh, vy = guid.velocities(r, v)
    return {"target_error_altitude_m": float(np.linalg.norm(r) - guid.r_t),
            "target_error_radial_rate_mps": float(vr - guid.vr_t),
            "target_error_horizontal_velocity_mps": float(vh - guid.vh_t),
            "target_error_out_of_plane_position_m": float(r @ guid.n),
            "target_error_out_of_plane_velocity_mps": float(vy)}


class LMAscentPhase:
    """Phase `lm_ascent`: start vehicles CSM and LM (on the surface) at liftoff GET;
    end vehicles CSM and LM_AS at insertion (engine cutoff).

    Options (ctx.options("lm_ascent")): none; constants above document every setting.
    """

    phase_id = "lm_ascent"

    def run(self, start, ctx):
        t0 = start.get_s
        lm, csm = start.vehicles["LM"], start.vehicles["CSM"]
        lm_as = VehicleState("LM_AS", t0, lm.r_m, lm.v_mps, (lm.module("LM_AS"),))
        prop, guid = simulate_ascent(t0, lm_as, csm)
        t1 = float(prop.t[-1])
        model = moon_centred_nbody()
        r1, v1 = model_to_eci(t1, model, prop.states[-1, 0:3], prop.states[-1, 3:6])
        used = lm_as.mass_kg - prop.states[-1, 6]
        mod = lm_as.module("LM_AS")
        lm_as_end = VehicleState("LM_AS", t1, r1, v1, (Module("LM_AS", mod.dry_kg, mod.propellant_kg - used),))
        csm_end, csm_segs = coast_handoff(HandoffState(t0, {"CSM": csm}, "CSM"), t1, step_s=2.0, record_every=5)
        end = HandoffState(t1, {"CSM": csm_end.vehicles["CSM"], "LM_AS": lm_as_end}, "LM_AS")

        seg = propagation_to_segment(prop, "LM_AS", every=5)
        seg.guidance = _ascent_channels(prop, seg.t_s, guid)
        burn = burn_from_propagation(prop, "LM ascent (APS)", "LM_AS", "APS",
                                     "vertical rise + linear-acceleration insertion guidance", "lm_ascent")
        orbit = orbit_summary(t1, r1, v1, "moon")
        metrics = {"rk4_step_s": RK4_STEP_S, "guidance_period_s": GUIDANCE_PERIOD_S,
                   "aps_thrust_N": APS_THRUST_N, "aps_isp_s": APS_ISP_S,
                   "insertion_periapsis_alt_m": orbit["periapsis_alt_m"],
                   "insertion_apoapsis_alt_m": orbit["apoapsis_alt_m"],
                   "insertion_inclination_deg": orbit["inclination_deg"],
                   "burn_duration_s": burn.duration_s, "propellant_kg": burn.propellant_kg,
                   "dv_ideal_mps": burn.dv_ideal_mps, "dv_achieved_mps": burn.dv_achieved_mps,
                   "vertical_rise_s": _vertical_rise_duration(guid)}
        metrics.update(insertion_errors(prop, guid))
        metrics.update(_historical_comparison(burn, orbit))
        events = [
            Event(t0, "LM lunar liftoff", self.phase_id, "simulated",
                  "Ascent stage separates from the descent stage, APS ignition", "this project's simulation",
                  "LM_AS", {"mass_kg": lm_as.mass_kg}),
            Event(t0, "Descent stage left on the surface", self.phase_id, "simulated",
                  "The descent stage is no longer tracked (it stays at Tranquility Base)",
                  "this project's simulation", "LM"),
            Event(t0 + metrics["vertical_rise_s"], "Pitchover (end of vertical rise)", self.phase_id, "simulated",
                  "Radial rate reached 40 ft/s; guidance switches to orbit insertion", "this project's simulation",
                  "LM_AS"),
            Event(t1, "LM orbit insertion", self.phase_id, "simulated", "APS cutoff",
                  "this project's simulation", "LM_AS",
                  {"periapsis_alt_m": orbit["periapsis_alt_m"], "apoapsis_alt_m": orbit["apoapsis_alt_m"]}),
        ]
        return PhaseResult(self.phase_id, start, end, [seg] + csm_segs, [burn], events, metrics,
                           [{"name": "lm_ascent_cutoff", "status": "converged",
                             "note": "cutoff event reached (horizontal velocity target)"}],
                           "LM ascent: vertical rise, linear-acceleration insertion guidance (reconstructed "
                           "from TN D-6846 description, not the flight code)")


def _vertical_rise_duration(guid):
    for t, mode, *_ in guid.log:
        if mode == "insertion":
            return float(t - guid.log[0][0])
    return float("nan")


def _ascent_channels(prop, t_seg, guid):
    """Guidance channels sampled at the segment times: altitude, radial and horizontal velocity,
    pitch of the thrust from the local horizontal (deg), and time-to-go (s)."""
    idx = np.searchsorted(prop.t, t_seg)
    alt, vr, vh, pitch = [], [], [], []
    for k, i in enumerate(idx):
        r, v = prop.states[i, 0:3], prop.states[i, 3:6]
        up = r / np.linalg.norm(r)
        a, b, _ = guid.velocities(r, v)
        alt.append(np.linalg.norm(r) - R_MOON)
        vr.append(a)
        vh.append(b)
        j = min(i, len(prop.thrust) - 1)
        th = prop.thrust[j]
        pitch.append(np.degrees(np.arcsin(np.clip(th @ up / np.linalg.norm(th), -1, 1))))
    log_t = np.array([e[0] for e in guid.log])
    log_tgo = np.array([e[6] for e in guid.log], dtype=float)
    tgo = log_tgo[np.clip(np.searchsorted(log_t, t_seg, side="right") - 1, 0, len(log_t) - 1)]
    return {"altitude_m": {"unit": "m", "values": np.array(alt)},
            "radial_velocity_mps": {"unit": "m/s", "values": np.array(vr)},
            "horizontal_velocity_mps": {"unit": "m/s", "values": np.array(vh)},
            "thrust_pitch_above_horizontal_deg": {"unit": "deg", "values": np.array(pitch)},
            "time_to_go_s": {"unit": "s", "values": tgo}}


def _historical_comparison(burn, orbit):
    """Simulated minus SP-4029 values for the ascent burn and the insertion orbit."""
    from mission.constants import NMI
    h = ref.maneuver("lm_ascent")
    st = ref.raw()["states"]["lm_orbit_insertion"]
    hist_prop = ref.lb("lm_as_liftoff") - ref.lb("lm_as_orbit_insertion")
    return {"hist_duration_s": h["duration_s"], "hist_dv_mps": h["dv_mps"], "hist_propellant_kg": hist_prop,
            "hist_periapsis_alt_m": st["perilune_nmi"] * NMI, "hist_apoapsis_alt_m": st["apolune_nmi"] * NMI,
            "diff_duration_s": burn.duration_s - h["duration_s"],
            "diff_dv_ideal_mps": burn.dv_ideal_mps - h["dv_mps"],
            "diff_propellant_kg": burn.propellant_kg - hist_prop}
