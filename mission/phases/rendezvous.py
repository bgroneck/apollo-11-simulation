"""Phase `rendezvous` (mission Phase 2B): LM ascent stage from orbit insertion to docking
with the CSM, by the coelliptic ("concentric") sequence CSI, CDH, TPI, two midcourse
corrections, and terminal braking.

Derivation, sources and options: docs/derivation_2B_lm_ascent_rendezvous_tei.md, section 3.

Planning rules (sourced unless marked):
- CSI at insertion + 51 min, a horizontal (posigrade) burn
  (Mission F/G Lunar Orbit Techniques, MSC 1969, sec. 2 p. 2-6, sec. 4.10).
- CDH half an LM orbit (180 deg of travel) after CSI; makes the LM orbit
  coelliptic with the CSM, 15 n mi below (same reference, sec. 2; Apollo 11
  press kit).
- TPI when the elevation angle of the line of sight to the CSM above the
  LM's local horizontal reaches 26.6 deg; intercept after 130 deg of CSM
  travel (same reference, sec. 2 p. 2-6).
- Midcourse corrections at TPI + 15 min and TPI + 30 min (same reference).
- CSI size: chosen so that TPI falls at a planned time, insertion + 2 h
  34 min 36.1 s (the Apollo 11 interval, SP-4029). The liftoff time is
  chosen together with it so that the coelliptic height is 15 n mi
  (plan_liftoff).
- Terminal braking: a closed-loop range-rate schedule starting at 1 n mi,
  this project's design (the historical braking gates were not found in
  the sources read).

Burns other than the ascent use the LM RCS, modelled as a constant
thrust derived from the SP-4029 CSI Δv and duration, held in a fixed
inertial direction and centred on the impulsive time (simplified).

Frames: planning and integration in MCI (Moon-centred inertial, ECI axes);
hand-off states in ECI; the trajectory segment also carries the LM state
relative to the CSM in LVLH (docs/CONVENTIONS.md). Units SI.
"""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq

from mission.constants import FT, G0, MU_MOON, NMI
from mission.contract import Burn, Event, HandoffState, Module, PhaseResult, VehicleState
from mission.forces import moon_centred_nbody
from mission.frames import to_lvlh
from mission.kepler import eccentricity_vector, kepler_propagate, lambert
from mission.phasekit import (burn_from_propagation, coast_handoff, eci_to_model, model_to_eci,
                              propagation_to_segment)
from mission.propagate import coast, propagate
from mission.targeting import shoot
from mission.timescales import parse_get
from mission import reference as ref

# --- Engine for the rendezvous burns (LM RCS) ----------------------------------------


def _rcs_thrust_from_sp4029():
    """LM RCS translation thrust (N) implied by the SP-4029 CSI burn: m dv / duration."""
    m = ref.maneuver("csi")
    return ref.lb("lm_as_csi") * m["dv_mps"] / m["duration_s"]


LM_RCS_THRUST_N = _rcs_thrust_from_sp4029()   # ~890 N, i.e. about two 100-lbf jets (derived)
LM_RCS_ISP_S = 290.0                           # [UNVERIFIED: from model knowledge]

# --- Planning constants --------------------------------------------------------------
CSI_AFTER_INSERTION_S = 51.0 * 60.0            # F/G techniques sec. 2 p. 2-6
DELTA_H_M = 15.0 * NMI                         # F/G techniques sec. 2; Apollo 11 press kit
TPI_ELEVATION_RAD = np.radians(26.6)           # F/G techniques sec. 2 and 4.10; press kit
TPI_TRANSFER_RAD = np.radians(130.0)           # F/G techniques sec. 2 p. 2-6
MCC_AFTER_TPI_S = (15.0 * 60.0, 30.0 * 60.0)   # F/G techniques sec. 2 p. 2-6
TPI_AFTER_INSERTION_S = parse_get("127:03:51.8") - parse_get("124:29:15.67")   # SP-4029 (Apollo 11)

# Terminal braking law (this project's design; see the derivation doc).
BRAKE_START_RANGE_M = 1.0 * NMI
BRAKE_TIME_CONSTANT_S = 200.0     # commanded closing speed = range / this, ...
BRAKE_MAX_CLOSING_MPS = 9.3       # ... limited to [min, max]
BRAKE_MIN_CLOSING_MPS = 0.15
BRAKE_DEADBAND_MPS = 0.02
DOCK_RANGE_M = 1.0                # point masses: "contact" when the centres are 1 m apart

COAST_STEP_S = 10.0               # RK4 step for coasts
BURN_STEP_S = 0.5                 # RK4 step for burns and terminal phase
TERMINAL_GUIDANCE_PERIOD_S = 1.0


# ---------------------------------------------------------------- CSM ephemeris

class HermiteEphemeris:
    """Cubic Hermite interpolation of a sampled trajectory (positions and velocities).

    t (N,) s; r (N,3) m; v (N,3) m/s, all in one inertial frame. Position error
    for a 10 s lunar-orbit sample spacing is of order 1e-7 m (h^4 |r''''| / 384).
    """

    def __init__(self, t, r, v):
        self.t, self.r, self.v = np.asarray(t), np.asarray(r), np.asarray(v)

    def __call__(self, s):
        if s < self.t[0] - 1e-9 or s > self.t[-1] + 1e-9:
            raise ValueError(f"time {s} outside ephemeris span [{self.t[0]}, {self.t[-1]}]")
        i = int(np.clip(np.searchsorted(self.t, s) - 1, 0, len(self.t) - 2))
        h = self.t[i + 1] - self.t[i]
        u = (s - self.t[i]) / h
        r0, r1, v0, v1 = self.r[i], self.r[i + 1], self.v[i], self.v[i + 1]
        h00, h10, h01, h11 = 2 * u**3 - 3 * u**2 + 1, u**3 - 2 * u**2 + u, -2 * u**3 + 3 * u**2, u**3 - u**2
        d00, d10, d01, d11 = 6 * u**2 - 6 * u, 3 * u**2 - 4 * u + 1, -6 * u**2 + 6 * u, 3 * u**2 - 2 * u
        r = h00 * r0 + h10 * h * v0 + h01 * r1 + h11 * h * v1
        v = (d00 * r0 + d01 * r1) / h + d10 * v0 + d11 * v1
        return r, v


def csm_ephemeris(vs, t_end, step_s=COAST_STEP_S):
    """HermiteEphemeris (MCI) of a coasting vehicle from vs.get_s to t_end (n-body, Moon-centred)."""
    model = moon_centred_nbody()
    r, v = eci_to_model(vs.get_s, model, vs.r_m, vs.v_mps)
    prop = coast(model, vs.get_s, np.r_[r, v, vs.mass_kg], t_end, step_s)
    return HermiteEphemeris(prop.t, prop.states[:, 0:3], prop.states[:, 3:6])


# ---------------------------------------------------------------- two-body planning tools

def time_to_travel(r, v, dtheta, mu=MU_MOON):
    """Two-body time (s) for an elliptic orbit to advance its true anomaly by dtheta (rad, > 0)."""
    h = np.cross(r, v)
    ev = eccentricity_vector(r, v, mu)
    e = float(np.linalg.norm(ev))
    a = 1.0 / (2.0 / np.linalg.norm(r) - v @ v / mu)
    n = np.sqrt(mu / a**3)
    if e < 1e-10:
        return dtheta / n
    nu0 = np.arctan2(np.cross(ev, r) @ h / np.linalg.norm(h), ev @ r)

    def mean_anomaly(nu):
        E = 2.0 * np.arctan(np.sqrt((1 - e) / (1 + e)) * np.tan(nu / 2.0))
        return E - e * np.sin(E)

    k, nu1 = divmod(nu0 + dtheta + np.pi, 2 * np.pi)   # whole turns and the remainder
    dM = mean_anomaly(nu1 - np.pi) - mean_anomaly(nu0) + 2 * np.pi * k
    return dM / n


def elevation_angle(r_l, v_l, r_c):
    """Elevation (rad) of the line of sight from the LM to the CSM above the LM's local
    horizontal, and whether the CSM is ahead of the LM (along-track component > 0)."""
    los = r_c - r_l
    up = r_l / np.linalg.norm(r_l)
    n = np.cross(r_l, v_l)
    ahead = los @ np.cross(n / np.linalg.norm(n), up) > 0.0
    return float(np.arcsin(np.clip(los @ up / np.linalg.norm(los), -1.0, 1.0))), bool(ahead)


def coelliptic_velocity(r_l, v_l, r_c, v_c, mu=MU_MOON):
    """CDH: LM velocity at r_l that makes its orbit coelliptic with the CSM's.

    Coelliptic: same line of apsides, both apsis radii smaller by the same
    Δh. Δh is the CSM orbit's radius in the direction of r_l minus |r_l|;
    the LM orbit then has a_L = a_C − Δh and e_L = e_C a_C / a_L, and keeps
    its own orbit plane. Output: (velocity m/s, Δh m).
    """
    h_c = np.cross(r_c, v_c)
    ev_c = eccentricity_vector(r_c, v_c, mu)
    e_c = float(np.linalg.norm(ev_c))
    p_c = (h_c @ h_c) / mu
    a_c = p_c / (1.0 - e_c**2)
    n_l = np.cross(r_l, v_l)
    n_l /= np.linalg.norm(n_l)
    rn = np.linalg.norm(r_l)
    up = r_l / rn
    if e_c > 1e-10:
        # Apse direction projected into the LM plane; true anomaly of r_l from it.
        apse = ev_c - (ev_c @ n_l) * n_l
        apse /= np.linalg.norm(apse)
        theta = np.arctan2(np.cross(apse, up) @ n_l, apse @ up)
    else:
        theta = 0.0
    dh = p_c / (1.0 + e_c * np.cos(theta)) - rn
    a_l = a_c - dh
    e_l = e_c * a_c / a_l
    p_l = a_l * (1.0 - e_l**2)
    hl = np.sqrt(mu * p_l)
    v_r = mu / hl * e_l * np.sin(theta)
    v_t = hl / rn
    return v_r * up + v_t * np.cross(n_l, up), float(dh)


def predict_tpi(t0, r_l, v_l, ephem, elevation=TPI_ELEVATION_RAD, horizon_s=3 * 3600.0, step_s=60.0,
                shift_s=0.0):
    """Two-body prediction of the TPI time: first time after t0 at which the elevation
    angle rises through `elevation` with the CSM ahead. The CSM comes from
    ephem(t + shift_s) (a shift emulates a different CSM phase). Returns GET (s) or None.
    """
    def f(dt):
        rl, vl = kepler_propagate(r_l, v_l, dt, MU_MOON)
        rc, _ = ephem(t0 + dt + shift_s)
        e, ahead = elevation_angle(rl, vl, rc)
        return e - elevation, ahead

    prev = f(0.0)
    for k in range(1, int(horizon_s / step_s) + 1):
        dt = k * step_s
        cur = f(dt)
        if prev[0] < 0.0 <= cur[0] and cur[1] and prev[1]:
            return t0 + brentq(lambda s: f(s)[0], dt - step_s, dt, xtol=1e-3)
        prev = cur
    return None


@dataclass
class SequencePlan:
    """Impulsive two-body plan from insertion: GETs (s), Δv vectors (m/s, MCI), Δh (m)."""

    t_csi: float
    dv_csi: np.ndarray
    t_cdh: float
    dv_cdh: np.ndarray
    delta_h_m: float
    t_tpi: float      # None if no TPI crossing within the horizon


def horizontal_dir(r, v):
    """Unit vector in the orbit plane, perpendicular to r, along the motion."""
    n = np.cross(r, v)
    t = np.cross(n, r)
    return t / np.linalg.norm(t)


def plan_sequence(t_csi, r_l, v_l, dv_csi_mag, ephem, shift_s=0.0):
    """Plan CSI (horizontal, magnitude dv_csi_mag m/s) at t_csi from the LM state (r_l, v_l)
    at t_csi (MCI, two-body), then CDH after 180 deg of travel, then predict TPI.
    The CSM state comes from ephem(t + shift_s)."""
    dv1 = dv_csi_mag * horizontal_dir(r_l, v_l)
    v1 = v_l + dv1
    t_cdh = t_csi + time_to_travel(r_l, v1, np.pi)
    r2, v2 = kepler_propagate(r_l, v1, t_cdh - t_csi, MU_MOON)
    rc, vc = ephem(t_cdh + shift_s)
    v_req, dh = coelliptic_velocity(r2, v2, rc, vc)
    t_tpi = predict_tpi(t_cdh, r2, v_req, ephem, shift_s=shift_s)
    return SequencePlan(t_csi, dv1, t_cdh, v_req - v2, dh, t_tpi)


def solve_csi_for_tpi_time(t_csi, r_l, v_l, ephem, t_tpi_target, guess_mps=15.0):
    """CSI magnitude (m/s) that puts the predicted TPI at t_tpi_target (1-D shooting).
    Output: (ShootResult, SequencePlan)."""
    def g(p):
        plan = plan_sequence(t_csi, r_l, v_l, p[0], ephem)
        if plan.t_tpi is None:
            return np.array([1e5])
        return np.array([plan.t_tpi - t_tpi_target])

    res = shoot(g, [guess_mps], [0.01], [0.5], max_iter=30)
    return res, plan_sequence(t_csi, r_l, v_l, res.p[0], ephem)


# ---------------------------------------------------------------- liftoff planning

def plan_liftoff(t_guess, lm_as_at, csm_state_at, ephem, simulate_ascent):
    """Choose the liftoff GET and CSI size so that the coelliptic height is 15 n mi and
    TPI occurs TPI_AFTER_INSERTION_S after insertion (docs, sec. 3.2).

    Inputs:
        t_guess: first guess of the liftoff GET (s), e.g. the historical one.
        lm_as_at(t): ascent-stage VehicleState on the surface at GET t (ECI).
        csm_state_at(t): CSM VehicleState at GET t (ECI).
        ephem: HermiteEphemeris of the CSM (MCI) covering the search window.
        simulate_ascent(t, lm_as, csm) -> (Propagation in MCI, guidance).
    Steps: (1) one ascent at t_guess, CSI size for Δh = 15 n mi; (2) scan the
    CSM phase over one period (two-body, no new ascents) for a TPI-time zero;
    (3) Newton shooting on (liftoff GET, CSI size) with full ascents.
    Output: dict with liftoff_get_s, csi_mps, the final plan and solver_log entries.
    """
    log = []

    def insertion(t_lo):
        prop, _ = simulate_ascent(t_lo, lm_as_at(t_lo), csm_state_at(t_lo))
        t_ins = float(prop.t[-1])
        r, v = kepler_propagate(prop.states[-1, 0:3], prop.states[-1, 3:6], CSI_AFTER_INSERTION_S, MU_MOON)
        return t_ins, r, v

    t_ins, r_csi, v_csi = insertion(t_guess)
    t_csi = t_ins + CSI_AFTER_INSERTION_S
    try:
        x0 = brentq(lambda x: plan_sequence(t_csi, r_csi, v_csi, x, ephem).delta_h_m - DELTA_H_M,
                    0.0, 60.0, xtol=1e-4)
        log.append({"name": "liftoff_plan_csi_for_delta_h", "status": "converged", "csi_mps": x0})
    except ValueError:
        log.append({"name": "liftoff_plan_csi_for_delta_h", "status": "failed"})
        raise RuntimeError("no CSI size gives the 15 n mi coelliptic height")

    # (2) phase scan: using the CSM state s seconds later puts the CSM further ahead,
    # which is (to first order) the same as lifting off s seconds later.
    period = 2 * np.pi * np.sqrt(np.linalg.norm(ephem(t_guess)[0]) ** 3 / MU_MOON)
    target = t_ins + TPI_AFTER_INSERTION_S

    def phase_residual(s):
        plan = plan_sequence(t_csi, r_csi, v_csi, x0, ephem, shift_s=s)
        return None if plan.t_tpi is None else plan.t_tpi - target

    # A 1 s shift moves TPI by roughly omega_CSM / (catch-up rate) ~ 40 s, and TPI is only
    # predicted within a 3 h horizon, so the scan step must be short (15 s).
    grid = np.arange(-0.5 * period, 0.5 * period, 15.0)
    vals = [phase_residual(s) for s in grid]
    roots = []
    for a, b, fa, fb in zip(grid[:-1], grid[1:], vals[:-1], vals[1:]):
        if fa is not None and fb is not None and fa * fb <= 0.0:
            roots.append(brentq(phase_residual, a, b, xtol=0.1))
    if not roots:
        log.append({"name": "liftoff_plan_phase_scan", "status": "failed"})
        raise RuntimeError("phase scan found no liftoff time")
    s_star = min(roots, key=abs)
    log.append({"name": "liftoff_plan_phase_scan", "status": "converged", "shift_s": s_star})

    # (3) full shooting on (liftoff GET, CSI size).
    def g(p):
        t_lo, x = p
        ti, r, v = insertion(t_lo)
        plan = plan_sequence(ti + CSI_AFTER_INSERTION_S, r, v, x, ephem)
        tpi_err = 1e5 if plan.t_tpi is None else plan.t_tpi - (ti + TPI_AFTER_INSERTION_S)
        return np.array([plan.delta_h_m - DELTA_H_M, tpi_err])

    res = shoot(g, [t_guess + s_star, x0], [0.5, 0.01], [20.0, 0.5], max_iter=15)
    log.append({"name": "liftoff_plan_shoot", "status": res.status, "iterations": res.iterations,
                "residual": res.residual.tolist(), "units": ["m", "s"]})
    return {"liftoff_get_s": float(res.p[0]), "csi_mps": float(res.p[1]), "shoot": res, "solver_log": log}


# ---------------------------------------------------------------- burn execution

def burn_duration(m0, dv, thrust_N, isp_s):
    """Constant-thrust duration (s) for an ideal Δv (m/s) from mass m0 (kg)."""
    ve = isp_s * G0
    return m0 * ve / thrust_N * (1.0 - np.exp(-dv / ve))


def fixed_direction_burn(model, t_ign, x0, dv_vec, thrust_N, isp_s, step_s=BURN_STEP_S):
    """Finite burn of ideal magnitude |dv_vec| at constant thrust in the fixed inertial
    direction of dv_vec, from GET t_ign and state x0 (7,) in the model's frame.
    Output: Propagation (None if |dv_vec| is zero)."""
    dv = float(np.linalg.norm(dv_vec))
    if dv == 0.0:
        return None
    dur = burn_duration(x0[6], dv, thrust_N, isp_s)
    u = np.asarray(dv_vec) / dv
    return propagate(model, t_ign, x0, t_ign + dur, step_s, controller=lambda t, x: (thrust_N * u, isp_s))


class BrakingLaw:
    """Terminal braking: track a commanded relative velocity along the line of sight.

    v_cmd = −clip(R / τ, v_min, v_max) · (r_rel / R), error e = v_cmd − v_rel;
    thrust along e with duty cycle min(1, |e| / (a_max Δt)), nothing inside a
    deadband. Pulse-mode RCS firing is approximated by a continuous duty cycle.
    """

    def __init__(self, ephem, thrust_N=LM_RCS_THRUST_N, isp_s=LM_RCS_ISP_S,
                 period_s=TERMINAL_GUIDANCE_PERIOD_S):
        self.ephem, self.thrust, self.isp, self.period = ephem, thrust_N, isp_s, period_s

    def relative(self, t, x):
        rc, vc = self.ephem(t)
        return x[0:3] - rc, x[3:6] - vc

    def __call__(self, t, x):
        rel, vrel = self.relative(t, x)
        rng = np.linalg.norm(rel)
        vc = np.clip(rng / BRAKE_TIME_CONSTANT_S, BRAKE_MIN_CLOSING_MPS, BRAKE_MAX_CLOSING_MPS)
        err = -vc * rel / rng - vrel
        e = np.linalg.norm(err)
        if e < BRAKE_DEADBAND_MPS:
            return None
        duty = min(1.0, e / (self.thrust / x[6] * self.period))
        return duty * self.thrust * err / e, self.isp


# ---------------------------------------------------------------- the phase

class _LMTrack:
    """Accumulates the LM's propagations (MCI) and burn records over the phase."""

    def __init__(self, t0, x0):
        self.t, self.x = t0, np.array(x0, dtype=float)
        self.props, self.burns, self.events = [], [], []

    def add(self, prop):
        self.props.append(prop)
        self.t, self.x = float(prop.t[-1]), prop.states[-1].copy()

    def coast_to(self, model, t_end, event=None):
        if t_end - self.t > 1e-9:
            prop = coast(model, self.t, self.x, t_end, COAST_STEP_S, event=event, event_tol_s=1e-3)
            self.add(prop)
            return prop
        return None


class RendezvousPhase:
    """Phase `rendezvous`: start vehicles CSM and LM_AS at LM orbit insertion; end vehicle
    CSM_LM_AS at docking.

    Options (ctx.options("rendezvous")): none; planning constants above.
    """

    phase_id = "rendezvous"

    def run(self, start, ctx):
        t0 = start.get_s
        csm0, lm0 = start.vehicles["CSM"], start.vehicles["LM_AS"]
        model = moon_centred_nbody()
        ephem = csm_ephemeris(csm0, t0 + 6 * 3600.0)
        r, v = eci_to_model(t0, model, lm0.r_m, lm0.v_mps)
        lm = _LMTrack(t0, np.r_[r, v, lm0.mass_kg])
        solver_log, ev = [], []
        T, isp = LM_RCS_THRUST_N, LM_RCS_ISP_S

        def execute(name, key, t_imp, dv_func):
            """Plan an impulse at t_imp from a two-body prediction, then fly it as a
            finite burn centred on t_imp. dv_func(r, v) -> Δv (MCI) at t_imp."""
            r_p, v_p = kepler_propagate(lm.x[0:3], lm.x[3:6], t_imp - lm.t, MU_MOON)
            dv = dv_func(r_p, v_p)
            dur = burn_duration(lm.x[6], np.linalg.norm(dv), T, isp)
            lm.coast_to(model, t_imp - 0.5 * dur)
            prop = fixed_direction_burn(model, lm.t, lm.x, dv, T, isp)
            lm.add(prop)
            b = burn_from_propagation(prop, name, "LM_AS", "LM RCS", "impulsive plan, fixed-attitude finite burn", key)
            lm.burns.append(b)
            return b, dv

        # CSI: size it so that TPI comes at the planned time.
        t_csi = t0 + CSI_AFTER_INSERTION_S
        t_tpi_plan = t0 + TPI_AFTER_INSERTION_S
        r_c, v_c = kepler_propagate(lm.x[0:3], lm.x[3:6], t_csi - t0, MU_MOON)
        res, plan = solve_csi_for_tpi_time(t_csi, r_c, v_c, ephem, t_tpi_plan)
        solver_log.append({"name": "csi_targeting", "status": res.status, "iterations": res.iterations,
                           "residual_s": float(res.residual[0])})
        b_csi, dv_csi = execute("CSI", "csi", t_csi, lambda r_, v_: plan.dv_csi)
        ev.append(Event(b_csi.get_ignition_s, "CSI ignition", self.phase_id, "simulated",
                        "Concentric sequence initiation (horizontal, posigrade)", "this project's simulation",
                        "LM_AS", {"dv_mps": b_csi.dv_ideal_mps}))

        # CDH after 180 deg of travel from the CSI point.
        r_ci, v_ci = kepler_propagate(lm.x[0:3], lm.x[3:6], t_csi - lm.t, MU_MOON)
        t_cdh = t_csi + time_to_travel(r_ci, v_ci, np.pi)
        cdh_dh = {}

        def cdh_dv(r_, v_):
            rc, vc = ephem(t_cdh)
            v_req, dh = coelliptic_velocity(r_, v_, rc, vc)
            cdh_dh["dh"] = dh
            return v_req - v_

        b_cdh, _ = execute("CDH", "cdh", t_cdh, cdh_dv)
        ev.append(Event(b_cdh.get_ignition_s, "CDH ignition", self.phase_id, "simulated",
                        "Constant delta height: LM orbit made coelliptic with the CSM's",
                        "this project's simulation", "LM_AS",
                        {"dv_mps": b_cdh.dv_ideal_mps, "delta_h_m": cdh_dh["dh"]}))

        # TPI when the elevation angle reaches 26.6 deg (n-body coast with an event).
        def elev_event(t, x):
            e, ahead = elevation_angle(x[0:3], x[3:6], ephem(t)[0])
            return TPI_ELEVATION_RAD - e if ahead else 1.0

        p = lm.coast_to(model, lm.t + 3 * 3600.0, event=elev_event)
        if p is None or p.stop != "event":
            solver_log.append({"name": "tpi_elevation_search", "status": "failed"})
            raise RuntimeError("TPI elevation angle not reached")
        solver_log.append({"name": "tpi_elevation_search", "status": "converged"})
        t_tig = lm.t
        rc_t, vc_t = ephem(t_tig)
        t_arr = t_tig + time_to_travel(rc_t, vc_t, TPI_TRANSFER_RAD)
        r_arr = ephem(t_arr)[0]

        def lambert_dv(t_imp):
            def f(r_, v_):
                v1, _ = lambert(r_, r_arr, t_arr - t_imp, MU_MOON, normal=np.cross(r_, v_))
                return v1 - v_
            return f

        # TPI impulse centred half a burn after TIG (duration from a first Lambert solve).
        dv_guess = lambert_dv(t_tig)(lm.x[0:3], lm.x[3:6])
        t_imp = t_tig + 0.5 * burn_duration(lm.x[6], np.linalg.norm(dv_guess), T, isp)
        b_tpi, _ = execute("TPI", "tpi", t_imp, lambert_dv(t_imp))
        solver_log.append({"name": "tpi_lambert", "status": "converged"})
        ev.append(Event(b_tpi.get_ignition_s, "TPI ignition", self.phase_id, "simulated",
                        "Terminal phase initiation: elevation angle 26.6 deg, intercept after 130 deg of CSM travel",
                        "this project's simulation", "LM_AS", {"dv_mps": b_tpi.dv_ideal_mps}))

        for k, off in enumerate(MCC_AFTER_TPI_S, start=1):
            t_m = t_tig + off
            b_m, _ = execute(f"LM MCC{k}", f"lm_mcc{k}", t_m, lambert_dv(t_m))
            solver_log.append({"name": f"mcc{k}_lambert", "status": "converged"})
            ev.append(Event(b_m.get_ignition_s, f"LM midcourse correction {k}", self.phase_id, "simulated",
                            "Lambert re-targeting to the same intercept point and time",
                            "this project's simulation", "LM_AS", {"dv_mps": b_m.dv_ideal_mps}))

        # Coast to braking range, then closed-loop braking to contact.
        law = BrakingLaw(ephem)
        lm.coast_to(model, t_arr + 600.0,
                    event=lambda t, x: np.linalg.norm(law.relative(t, x)[0]) - BRAKE_START_RANGE_M)
        t_brake = lm.t
        ev.append(Event(t_brake, "LM begins braking", self.phase_id, "simulated",
                        "Range 1 n mi: closed-loop range-rate braking", "this project's simulation", "LM_AS",
                        {"range_m": float(np.linalg.norm(law.relative(lm.t, lm.x)[0]))}))
        prop = propagate(model, lm.t, lm.x, lm.t + 2 * 3600.0, BURN_STEP_S, controller=law,
                         guidance_period_s=TERMINAL_GUIDANCE_PERIOD_S,
                         event=lambda t, x: np.linalg.norm(law.relative(t, x)[0]) - DOCK_RANGE_M,
                         event_tol_s=1e-3)
        lm.add(prop)
        docked = prop.stop == "event"
        solver_log.append({"name": "terminal_braking_to_contact", "status": "converged" if docked else "failed"})
        if not docked:
            raise RuntimeError("terminal braking did not reach contact")
        b_brk = burn_from_propagation(prop, "TPF braking", "LM_AS", "LM RCS", "range-rate schedule", "tpf")
        lm.burns.append(b_brk)
        t_dock = lm.t
        rel, vrel = law.relative(t_dock, lm.x)

        # Docking: momentum-conserving join of the two point masses.
        csm_end_state, csm_segs = coast_handoff(HandoffState(t0, {"CSM": csm0}, "CSM"), t_dock,
                                                step_s=COAST_STEP_S, record_every=3)
        csm_end = csm_end_state.vehicles["CSM"]
        r_lm, v_lm = model_to_eci(t_dock, model, lm.x[0:3], lm.x[3:6])
        m_l, m_c = lm.x[6], csm_end.mass_kg
        r_j = (m_l * r_lm + m_c * csm_end.r_m) / (m_l + m_c)
        v_j = (m_l * v_lm + m_c * csm_end.v_mps) / (m_l + m_c)
        mod = lm0.module("LM_AS")
        lm_mod = Module("LM_AS", mod.dry_kg, mod.propellant_kg - (lm0.mass_kg - m_l))
        joined = VehicleState("CSM_LM_AS", t_dock, r_j, v_j, csm_end.modules + (lm_mod,))
        end = HandoffState(t_dock, {"CSM_LM_AS": joined}, "CSM_LM_AS")
        ev.append(Event(t_dock, "CSM/LM docked", self.phase_id, "simulated",
                        "Contact; the two vehicles are joined (momentum conserved)", "this project's simulation",
                        "CSM_LM_AS", {"closing_speed_mps": float(np.linalg.norm(vrel))}))

        seg = _lm_segment(lm.props, ephem)
        metrics = _metrics(lm.burns, cdh_dh["dh"], t_tig, t_tpi_plan, t_arr, t_dock, vrel, lm0, m_l, t0)
        return PhaseResult(self.phase_id, start, end, [seg] + csm_segs, lm.burns, ev, metrics, solver_log,
                           "Coelliptic rendezvous CSI/CDH/TPI/MCC1/MCC2 + braking; planning rules from "
                           "the Mission F/G lunar orbit techniques document; burns simplified as fixed-attitude "
                           "RCS burns; braking law is this project's design")


def _lm_segment(props, ephem):
    """One ECI TrajectorySegment of the LM_AS from the list of MCI propagations, with
    range, range rate, elevation angle and thrust channels and the LVLH relative state."""
    keep = []
    for p in props:
        every = 6 if (p.t[-1] - p.t[0]) > 1200.0 else 2
        idx = np.unique(np.r_[np.arange(0, len(p.t), every), len(p.t) - 1])
        thr = np.vstack([p.thrust, p.thrust[-1:]]) if len(p.thrust) else np.zeros((len(p.t), 3))
        keep.append((p.t[idx], p.states[idx], np.linalg.norm(thr[np.minimum(idx, len(thr) - 1)], axis=1)))
    t = np.concatenate([k[0] for k in keep])
    x = np.concatenate([k[1] for k in keep])
    thrust = np.concatenate([k[2] for k in keep])
    from mission.propagate import Propagation
    seg = propagation_to_segment(Propagation(t, x, np.zeros((max(len(t) - 1, 0), 3)), np.zeros(max(len(t) - 1, 0)),
                                             np.array([]), np.array([]), "t_end", "MCI"), "LM_AS")
    rng, rr, elev, lr, lv = [], [], [], [], []
    for ti, xi in zip(t, x):
        rc, vc = ephem(ti)
        rel, vrel = xi[0:3] - rc, xi[3:6] - vc
        rng.append(np.linalg.norm(rel))
        rr.append(rel @ vrel / np.linalg.norm(rel))
        elev.append(np.degrees(elevation_angle(xi[0:3], xi[3:6], rc)[0]))
        a, b = to_lvlh(rc, vc, xi[0:3], xi[3:6])
        lr.append(a)
        lv.append(b)
    seg.guidance = {"range_m": {"unit": "m", "values": np.array(rng)},
                    "range_rate_mps": {"unit": "m/s", "values": np.array(rr)},
                    "elevation_angle_deg": {"unit": "deg", "values": np.array(elev)},
                    "thrust_N": {"unit": "N", "values": thrust}}
    seg.local = {"LVLH": {"r_m": np.array(lr), "v_mps": np.array(lv)}}
    return seg


def _metrics(burns, dh, t_tig, t_tpi_plan, t_arr, t_dock, vrel, lm0, m_l, t0):
    m = {"rk4_step_coast_s": COAST_STEP_S, "rk4_step_burn_s": BURN_STEP_S,
         "terminal_guidance_period_s": TERMINAL_GUIDANCE_PERIOD_S,
         "lm_rcs_thrust_N": LM_RCS_THRUST_N, "lm_rcs_isp_s": LM_RCS_ISP_S,
         "delta_h_at_cdh_m": dh, "target_error_delta_h_m": dh - DELTA_H_M,
         "target_error_tpi_time_s": t_tig - t_tpi_plan,
         "intercept_time_planned_s": t_arr, "docking_get_s": t_dock,
         "closing_speed_at_contact_mps": float(np.linalg.norm(vrel)),
         "propellant_kg": float(lm0.mass_kg - m_l),
         "lm_as_propellant_remaining_kg": float(lm0.module("LM_AS").propellant_kg - (lm0.mass_kg - m_l)),
         "total_dv_ideal_mps": float(sum(b.dv_ideal_mps for b in burns))}
    hist_total = 0.0
    for b in burns:
        key = b.reference_key
        h = ref.maneuver(key)
        m[f"{key}_dv_mps"] = b.dv_ideal_mps
        m[f"{key}_duration_s"] = b.duration_s
        m[f"{key}_hist_dv_mps"] = h.get("dv_mps", float("nan"))
        m[f"{key}_get_ignition_minus_insertion_s"] = b.get_ignition_s - t0
        m[f"{key}_hist_get_ignition_minus_insertion_s"] = h["get_ignition_s"] - ref.get_of("lm_ascent", "cutoff")
        hist_total += h.get("dv_mps", 0.0)
    m["hist_total_dv_mps"] = hist_total
    m["docking_minus_insertion_s"] = t_dock - t0
    m["hist_docking_minus_insertion_s"] = ref.get_of("csm_lm_docked") - ref.get_of("lm_ascent", "cutoff")
    return m
