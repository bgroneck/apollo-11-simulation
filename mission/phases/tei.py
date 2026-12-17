"""Phase `tei` (mission Phase 2B): transearth injection, the SPS burn that sends the CSM
from lunar orbit to the Earth's entry interface.

Derivation, sources and options: docs/derivation_2B_lm_ascent_rendezvous_tei.md, section 5.

- SPS: 20,500 lbf (Apollo 11 press kit); effective Isp derived from the
  SP-4029 TEI Δv and the CSM weights before and after TEI.
- The burn is flown at a fixed inertial attitude for the rocket-equation
  duration of its ideal Δv (simplified; the CMC's P40 steered toward a
  required velocity, which is not modelled).
- Targeting: Newton shooting on the finite burn followed by an n-body
  coast to the entry interface (EI, 400,000 ft above the WGS-84 ellipsoid).
  The burn is in the CSM's orbit plane (no plane change). Targets are the
  70-FM-30 best-estimate EI inertial flight-path angle −6.48° and longitude
  171.9603° E. The ignition GET is fixed by geometry (the CSM at the
  historical departure point, `initial_guess`); the EI GET and latitude
  follow and are reported against 195:03:05.66 and −3.1933°, not targeted.
  No transearth midcourse corrections here: those belong to the
  `transearth_coast` phase; the miss reported here is what an uncorrected
  coast would give with this project's models.

Frames: MCI for the burn, ECI for the coast to EI and the hand-off. Units SI.
"""

import numpy as np

from mission.constants import F_EARTH, FT, G0, MU_EARTH, MU_MOON, R_EARTH_EQ
from mission.contract import Event, HandoffState, Module, PhaseResult, VehicleState
from mission.forces import earth_centred_nbody, moon_centred_nbody
from mission.kepler import eccentricity_vector, kepler_propagate
from mission.frames import earth_pole_eci, ecef_to_geodetic, eci_to_ecef, flight_angles
from mission.phasekit import (burn_from_propagation, eci_to_model, model_to_eci, orbit_summary,
                              propagation_to_segment)
from mission.propagate import coast
from mission.targeting import shoot
from mission.timescales import parse_get
from mission import reference as ref
from mission.phases.lm_ascent import LBF
from mission.phases.rendezvous import BURN_STEP_S, burn_duration, fixed_direction_burn

SPS_THRUST_N = 20500.0 * LBF   # Apollo 11 press kit, "20,500-pound-thrust service propulsion system"


def _sps_isp_from_sp4029():
    """Effective SPS Isp (s) implied by SP-4029 TEI: dv / (g0 ln(m0/mf))."""
    return ref.maneuver("tei")["dv_mps"] / (G0 * np.log(ref.lb("csm_tei_ignition") / ref.lb("csm_tei_cutoff")))


SPS_ISP_S = _sps_isp_from_sp4029()   # ~316.6 s (derived)

EI_ALT_M = ref.raw()["states"]["entry_interface"]["alt_ft"] * FT   # 400,000.72 ft (70-FM-30)
MOON_LEG_EXIT_M = 66.0e6       # switch from the Moon-centred to the Earth-centred model (phasekit)
NEAR_EARTH_M = 60.0e6          # switch to the short step near the Earth
STEP_MOON_S, STEP_CRUISE_S, STEP_NEAR_EARTH_S = 20.0, 60.0, 5.0


def ei_targets():
    """Historical EI targets (70-FM-30 BET): GET s, flight-path angle, latitude, longitude (deg)."""
    e = ref.raw()["states"]["entry_interface"]
    return {"get_s": parse_get(e["get"]), "fpa_deg": e["fpa_inertial_deg"], "lat_deg": e["lat_deg"],
            "lon_deg": e["lon_deg"]}


def ellipsoid_radius(r_eci, get_s):
    """Radius (m) of the WGS-84 ellipsoid in the direction of r_eci (geocentric latitude from
    the Earth's true pole of date)."""
    a, b = R_EARTH_EQ, R_EARTH_EQ * (1.0 - F_EARTH)
    s = r_eci @ earth_pole_eci(get_s) / np.linalg.norm(r_eci)
    c2 = 1.0 - s * s
    return a * b / np.sqrt(b * b * c2 + a * a * s * s)


def coast_to_entry_interface(get_s, r_eci, v_eci, max_days=4.0, record_every=20, conic_only=False):
    """Coast from a post-TEI state (ECI) to the entry interface with the n-body models.

    Legs: Moon-centred (20 s steps) until 66,000 km from the Moon; Earth-centred
    with J2 (60 s) until 60,000 km from the Earth (or closest approach, if the
    trajectory passes farther out); Earth-centred (5 s) to EI (event: height
    above the ellipsoid in the radial direction = 400,000.72 ft, within 1e-3 s).
    conic_only: stop after the second leg and return conic_perigee() of its
    end state instead (smooth everywhere; used to get near the corridor).
    Output: (dict of EI or perigee quantities, list of Propagations), or
    (None, props) if the trajectory does not get there.
    """
    props = []
    t_max = get_s + max_days * 86400.0
    m_moon = moon_centred_nbody()
    r, v = eci_to_model(get_s, m_moon, r_eci, v_eci)
    p = coast(m_moon, get_s, np.r_[r, v, 1.0], t_max, STEP_MOON_S, record_every=record_every,
              event=lambda t, x: MOON_LEG_EXIT_M - np.linalg.norm(x[0:3]))
    props.append(p)
    if p.stop != "event":
        return None, props
    t = p.t[-1]
    r, v = model_to_eci(t, m_moon, p.states[-1, 0:3], p.states[-1, 3:6])
    m_earth = earth_centred_nbody()

    def near_earth(t, x):
        approaching = x[0:3] @ x[3:6] < 0.0
        return np.linalg.norm(x[0:3]) - NEAR_EARTH_M if approaching else -1.0

    p = coast(m_earth, t, np.r_[r, v, 1.0], t_max, STEP_CRUISE_S, record_every=record_every, event=near_earth)
    props.append(p)
    if p.stop != "event":
        return None, props
    if conic_only or np.linalg.norm(p.states[-1, 0:3]) > NEAR_EARTH_M + 1.0:
        return conic_perigee(p.t[-1], p.states[-1, 0:3], p.states[-1, 3:6]), props
    p = coast(m_earth, p.t[-1], p.states[-1], t_max, STEP_NEAR_EARTH_S, record_every=record_every,
              event=lambda t, x: np.linalg.norm(x[0:3]) - ellipsoid_radius(x[0:3], t) - EI_ALT_M,
              event_tol_s=1e-3)
    props.append(p)
    if p.stop != "event":
        return None, props
    t, r, v = p.t[-1], p.states[-1, 0:3], p.states[-1, 3:6]
    lat, lon, h = ecef_to_geodetic(eci_to_ecef(t, r, v)[0])
    speed, fpa, az = flight_angles(r, v, earth_pole_eci(t))
    return {"get_s": float(t), "lat_deg": float(np.degrees(lat)), "lon_deg": float(np.degrees(lon)),
            "alt_m": float(h), "fpa_deg": float(np.degrees(fpa)), "azimuth_deg": float(np.degrees(az)),
            "speed_mps": float(speed), "r_m": r, "v_mps": v}, props


def conic_perigee(get_s, r, v):
    """Two-body (Earth point mass) perigee of the conic through (r, v) (ECI): GET (s), radius (m),
    geodetic latitude and longitude (deg) of the perigee point. If the state is
    past perigee, the next perigee is not wanted: the current point is used (dt = 0)."""
    h = np.cross(r, v)
    ev = eccentricity_vector(r, v, MU_EARTH)
    e = float(np.linalg.norm(ev))
    p = (h @ h) / MU_EARTH
    rp = p / (1.0 + e)
    a = p / (1.0 - e**2)
    nu = np.arctan2(np.cross(ev, r) @ h / np.linalg.norm(h), ev @ r)   # in (-pi, pi]
    if nu >= 0.0:
        dt = 0.0
    elif e > 1.0:
        F = 2.0 * np.arctanh(np.sqrt((e - 1.0) / (e + 1.0)) * np.tan(nu / 2.0))
        dt = -(e * np.sinh(F) - F) / np.sqrt(MU_EARTH / (-a) ** 3)
    else:
        E = 2.0 * np.arctan(np.sqrt((1.0 - e) / (1.0 + e)) * np.tan(nu / 2.0))
        dt = -(E - e * np.sin(E)) / np.sqrt(MU_EARTH / a**3)
    rp_vec, vp_vec = kepler_propagate(r, v, dt, MU_EARTH)
    lat, lon, _ = ecef_to_geodetic(eci_to_ecef(get_s + dt, rp_vec, vp_vec)[0])
    return {"get_s": float(get_s + dt), "rp_m": float(rp), "lat_deg": float(np.degrees(lat)),
            "lon_deg": float(np.degrees(lon))}


def perigee_targets():
    """Vacuum-conic perigee of the historical EI state (70-FM-30): the coarse-stage target."""
    e = ref.entry_interface_state()
    c = e.vehicles["CM"]
    return conic_perigee(e.get_s, c.r_m, c.v_mps)


def lvlh_basis(r, v):
    """Columns: radial, transverse (along-track), orbit normal unit vectors."""
    u = r / np.linalg.norm(r)
    n = np.cross(r, v)
    n /= np.linalg.norm(n)
    return np.column_stack([u, np.cross(n, u), n])


def fly_tei(t_ign, x_mci, dv_lvlh, conic_only=False):
    """Fly a TEI burn of ideal Δv dv_lvlh (radial, transverse, normal at ignition; m/s) from
    the MCI state x_mci (7,) at t_ign, then coast to EI.
    Output: (burn Propagation (MCI), EI dict or None, coast Propagations)."""
    model = moon_centred_nbody()
    dv = lvlh_basis(x_mci[0:3], x_mci[3:6]) @ np.asarray(dv_lvlh, dtype=float)
    burn = fixed_direction_burn(model, t_ign, x_mci, dv, SPS_THRUST_N, SPS_ISP_S, BURN_STEP_S)
    r, v = model_to_eci(burn.t[-1], model, burn.states[-1, 0:3], burn.states[-1, 3:6])
    ei, props = coast_to_entry_interface(burn.t[-1], r, v, conic_only=conic_only)
    return burn, ei, props


def ei_residual(ei, targets, keys):
    """Achieved minus target EI quantities for keys from ("get_s", "fpa_deg", "lat_deg", "lon_deg");
    longitude wrapped to ±180 deg. A missed EI gives a large residual."""
    if ei is None:
        return np.full(len(keys), 1e3)
    out = []
    for k in keys:
        if k not in ei:     # a perigee estimate where EI values were asked for (missed corridor)
            return np.full(len(keys), 1e3)
        d = ei[k] - targets[k]
        out.append((d + 180.0) % 360.0 - 180.0 if k == "lon_deg" else d)
    return np.array(out)


# Convergence tolerances per target and finite-difference steps.
TOL = {"get_s": 1.0, "fpa_deg": 0.005, "lat_deg": 0.01, "lon_deg": 0.01, "rp_m": 1000.0}
COARSE_TOL = {"get_s": 20.0, "rp_m": 5000.0, "lon_deg": 0.1}
STEP_T_S, STEP_DV_MPS = 1.0, 0.05


def historical_departure(get_mid_s):
    """Historical post-TEI trajectory (constructed: 70-FM-30 EI state coasted back,
    reference.tei_cutoff_state) coasted to get_mid_s; (r, v) in MCI."""
    from mission.phasekit import coast_handoff
    cut = ref.tei_cutoff_state()
    back, _ = coast_handoff(cut, get_mid_s, step_s=5.0)
    vs = back.vehicles["CSM"]
    return eci_to_model(get_mid_s, moon_centred_nbody(), vs.r_m, vs.v_mps)


def initial_guess(csm_at, t_lo, t_hi, mass_kg):
    """First guess of (ignition GET, in-plane Δv [radial, transverse]) from the historical
    departure geometry.

    Finds the GET in [t_lo, t_hi] where the CSM's position direction (in its orbit
    plane) is closest to the historical mid-burn position, and takes Δv as the
    historical post-burn velocity minus the CSM's, both resolved in their own
    (radial, transverse) directions. csm_at(t) -> (r, v) MCI.
    """
    t_mid_h = 0.5 * (ref.get_of("tei", "ignition") + ref.get_of("tei", "cutoff"))
    r_h, v_h = historical_departure(t_mid_h)
    ts = np.arange(t_lo, t_hi, 20.0)

    def mis(t):
        r, v = csm_at(t)
        n = np.cross(r, v) / np.linalg.norm(np.cross(r, v))
        rp = r_h - (r_h @ n) * n
        return np.arccos(np.clip(r @ rp / np.linalg.norm(r) / np.linalg.norm(rp), -1, 1))

    t_star = ts[int(np.argmin([mis(t) for t in ts]))]
    r_c, v_c = csm_at(t_star)
    u_h = r_h / np.linalg.norm(r_h)
    t_h = v_h - (v_h @ u_h) * u_h
    t_h /= np.linalg.norm(t_h)
    B = lvlh_basis(r_c, v_c)
    dv = np.array([v_h @ u_h, v_h @ t_h]) - B[:, 0:2].T @ v_c
    dur = burn_duration(mass_kg, np.linalg.norm(dv), SPS_THRUST_N, SPS_ISP_S)
    return float(t_star - 0.5 * dur), dv


def plan_tei(csm_at, mass_kg, t_lo, t_hi):
    """Choose the TEI ignition GET and in-plane Δv (radial, transverse; no plane change).

    An in-plane burn has effectively two free quantities (the departure
    asymptote's direction within the orbit plane and its speed): the ignition
    time and the radial Δv both rotate the asymptote. So the ignition GET is
    fixed by geometry (initial_guess: the CSM at the historical departure
    point), and solve_tei_dv finds the in-plane Δv for the EI flight-path angle
    and longitude. The EI GET and latitude are then results, reported against
    the historical values.
    csm_at(t) -> (r, v) MCI of the coasting CSM; ignition searched in [t_lo, t_hi].
    Output: (ShootResult with p = [t_ign, dv_r, dv_t], solver_log entry)."""
    t0, _ = initial_guess(csm_at, t_lo, t_hi, mass_kg)
    r0, v0 = csm_at(t0)
    res, entry = solve_tei_dv(t0, np.r_[r0, v0, mass_kg])
    res.p = np.r_[t0, res.p]
    entry["name"] = "tei_plan_dv_at_geometric_ignition"
    entry["ignition_get_s"] = t0
    return res, entry


def solve_tei_dv(t_ign, x_mci):
    """In-plane Δv (radial, transverse; m/s) at a fixed ignition GET.

    Stage 1 (coarse, smooth everywhere): vacuum-conic perigee radius and
    longitude equal to those of the historical EI state's conic. Stage 2
    (fine): EI inertial flight-path angle and longitude (70-FM-30).
    Output: (ShootResult, solver_log entry)."""
    r, v = x_mci[0:3], x_mci[3:6]

    def csm_at(t):   # two-body is enough for the first guess
        return kepler_propagate(r, v, t - t_ign, MU_MOON)

    _, dv0 = initial_guess(csm_at, t_ign - 60.0, t_ign + 60.0, x_mci[6])

    def g_factory(conic, keys, targets):
        def g(p):
            _, ei, _ = fly_tei(t_ign, x_mci, [p[0], p[1], 0.0], conic_only=conic)
            return ei_residual(ei, targets, keys)
        return g

    steps = [STEP_DV_MPS, STEP_DV_MPS]
    coarse_keys, fine_keys = ("rp_m", "lon_deg"), ("fpa_deg", "lon_deg")
    coarse = shoot(g_factory(True, coarse_keys, perigee_targets()), dv0, steps,
                   [COARSE_TOL[k] for k in coarse_keys], max_iter=20)
    fine = shoot(g_factory(False, fine_keys, ei_targets()), coarse.p, steps, [TOL[k] for k in fine_keys],
                 max_iter=20)
    return fine, {"name": "tei_dv_at_fixed_ignition", "status": fine.status, "iterations": fine.iterations,
                  "residual": fine.residual.tolist(), "units": ["deg", "deg"],
                  "coarse_status": coarse.status, "coarse_iterations": coarse.iterations}


def _plane_angle_to_historical(r_mci, v_mci):
    """Angle (deg) between the CSM orbit plane at ignition and the plane of the
    reconstructed historical departure (tei_cutoff_state at the historical mid-burn GET).
    Explains most of the EI latitude and time differences of an in-plane TEI."""
    t_mid_h = 0.5 * (ref.get_of("tei", "ignition") + ref.get_of("tei", "cutoff"))
    r_h, v_h = historical_departure(t_mid_h)
    a, b = np.cross(r_mci, v_mci), np.cross(r_h, v_h)
    return float(np.degrees(np.arccos(np.clip(a @ b / np.linalg.norm(a) / np.linalg.norm(b), -1.0, 1.0))))


class TEIPhase:
    """Phase `tei`: start vehicle CSM at TEI ignition; end vehicle CSM at TEI cutoff.

    The ignition GET is the phase start (chosen by `lunar_orbit_postdocking`
    with plan_tei); this phase re-solves the in-plane Δv for the EI
    flight-path angle and longitude, flies the burn, and reports the EI the
    uncorrected coast would reach. Options: none.
    """

    phase_id = "tei"

    def run(self, start, ctx):
        t0 = start.get_s
        csm = start.vehicles["CSM"]
        model = moon_centred_nbody()
        r, v = eci_to_model(t0, model, csm.r_m, csm.v_mps)
        x0 = np.r_[r, v, csm.mass_kg]
        res, log = solve_tei_dv(t0, x0)
        dv_lvlh = np.array([res.p[0], res.p[1], 0.0])
        burn_prop, ei, coast_props = fly_tei(t0, x0, dv_lvlh)
        t1 = float(burn_prop.t[-1])
        r1, v1 = model_to_eci(t1, model, burn_prop.states[-1, 0:3], burn_prop.states[-1, 3:6])
        used = csm.mass_kg - burn_prop.states[-1, 6]
        sm = csm.module("SM")
        mods = tuple(Module("SM", sm.dry_kg, sm.propellant_kg - used) if m.name == "SM" else m for m in csm.modules)
        end = HandoffState(t1, {"CSM": VehicleState("CSM", t1, r1, v1, mods)}, "CSM")
        burn = burn_from_propagation(burn_prop, "TEI", "CSM", "SPS", "fixed attitude; Δv from EI shooting", "tei")
        seg = propagation_to_segment(burn_prop, "CSM", every=4)
        targets = ei_targets()
        hist = ref.maneuver("tei")
        orbit = orbit_summary(t1, r1, v1, "moon")
        metrics = {"rk4_step_burn_s": BURN_STEP_S, "rk4_steps_coast_to_ei_s": [STEP_MOON_S, STEP_CRUISE_S,
                                                                              STEP_NEAR_EARTH_S],
                   "sps_thrust_N": SPS_THRUST_N, "sps_isp_s": SPS_ISP_S,
                   "dv_lvlh_radial_mps": float(dv_lvlh[0]), "dv_lvlh_transverse_mps": float(dv_lvlh[1]),
                   "dv_lvlh_normal_mps": 0.0,
                   "dv_ideal_mps": burn.dv_ideal_mps, "dv_achieved_mps": burn.dv_achieved_mps,
                   "duration_s": burn.duration_s, "propellant_kg": burn.propellant_kg,
                   "sm_propellant_remaining_kg": float(sm.propellant_kg - used),
                   "hist_dv_mps": hist["dv_mps"], "hist_duration_s": hist["duration_s"],
                   "hist_propellant_kg": ref.lb("csm_tei_ignition") - ref.lb("csm_tei_cutoff"),
                   "diff_dv_ideal_mps": burn.dv_ideal_mps - hist["dv_mps"],
                   "diff_duration_s": burn.duration_s - hist["duration_s"],
                   "diff_ignition_get_s": t0 - hist["get_ignition_s"],
                   "plane_angle_to_historical_departure_deg": _plane_angle_to_historical(r, v),
                   "post_burn_eccentricity_moon": orbit["eccentricity"],
                   "post_burn_speed_mci_mps": orbit["speed_mps"]}
        if ei is not None:
            metrics.update({"predicted_ei_get_s": ei["get_s"], "predicted_ei_fpa_deg": ei["fpa_deg"],
                            "predicted_ei_lat_deg": ei["lat_deg"], "predicted_ei_lon_deg": ei["lon_deg"],
                            "predicted_ei_speed_mps": ei["speed_mps"],
                            "target_error_ei_get_s": ei["get_s"] - targets["get_s"],
                            "target_error_ei_fpa_deg": ei["fpa_deg"] - targets["fpa_deg"],
                            "target_error_ei_lat_deg": ei["lat_deg"] - targets["lat_deg"],
                            "target_error_ei_lon_deg": (ei["lon_deg"] - targets["lon_deg"] + 180) % 360 - 180})
        ev = [Event(t0, "TEI ignition", self.phase_id, "simulated", "SPS ignition for transearth injection",
                    "this project's simulation", "CSM", {"dv_mps": burn.dv_ideal_mps}),
              Event(t1, "TEI cutoff", self.phase_id, "simulated", "SPS cutoff; CSM on its way to Earth",
                    "this project's simulation", "CSM",
                    {} if ei is None else {"predicted_ei_get_s": ei["get_s"], "predicted_ei_fpa_deg": ei["fpa_deg"]})]
        return PhaseResult(self.phase_id, start, end, [seg], [burn], ev, metrics, [log],
                           "TEI: fixed-attitude SPS burn; Δv by Newton shooting on the n-body coast to EI "
                           "(no transearth midcourse corrections in this prediction)")
