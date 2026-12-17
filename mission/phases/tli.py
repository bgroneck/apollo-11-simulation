"""Phase tli: S-IVB second burn (translunar injection).

Two steps (docs/derivation_2A_translunar.md, "TLI"):
1. Design (ground targeting, simplified): an impulsive LVLH Δv at the
   historical mid-burn time is solved by Newton shooting so that the n-body
   coast (with the evasive maneuver applied impulsively at its flight-plan
   time) reaches the lunar-arrival targets of spacecraft.lunar_arrival_targets().
   The post-impulse osculating Earth conic (energy, eccentricity vector,
   orbit normal) becomes the TLI target, like the targeting parameters the
   Saturn IU received for each launch day.
2. Flight: the S-IVB burn from the historical ignition time with IGM-style
   linear-tangent steering (launch.IGMSteering) to that conic; cutoff when
   the specific energy reaches the target (the IGM's velocity-to-be-gained
   cutoff is equivalent for a fixed conic).
The residual targeting error left by the finite burn is corrected in the
translunar coast by the midcourse corrections, as on the real mission.

Options: design_guess_dv_lvlh_mps (default from an exploratory scan, see the
derivation doc), step_s (0.5), guidance_period_s (2.0).
"""

import numpy as np

from mission.constants import FT, MU_EARTH, NMI
from mission.contract import Event, HandoffState, PhaseResult
from mission.forces import earth_centred_nbody
from mission.frames import earth_pole_eci, flight_angles, lvlh_matrix
from mission.kepler import eccentricity_vector
from mission.phasekit import coast_handoff, orbit_summary
from mission.phases import cislunar, saturn_v as sv
from mission.phases.coast import EVASIVE_DV_LVLH, EVASIVE_GET, arrival_residual
from mission.phases.launch import IGMSteering, _ascent_segment, _burn_from_props
from mission.phases.spacecraft import lunar_arrival_targets
from mission.reference import maneuver, raw
from mission.targeting import shoot

PHASE_ID = "tli"
DEFAULT_DESIGN_GUESS = (-150.0, 3160.0, 0.0)   # m/s LVLH; from the scan in docs/derivation_2A_translunar.md


def energy(r, v):
    return 0.5 * v @ v - MU_EARTH / np.linalg.norm(r)


def design_tli(sat, t_mid, guess):
    """Impulsive TLI design. Input: SATURN VehicleState (ECI), mid-burn GET (s), guess (3,) m/s LVLH.
    Output: (ShootResult, (r, v) ECI at t_mid before the impulse)."""
    pre = cislunar.coast(sat.get_s, sat.r_m, sat.v_mps, sat.mass_kg, get_end=t_mid, record_every_s=1e9)
    r0, v0 = pre.r_m, pre.v_mps
    targets = lunar_arrival_targets()

    def fly(dv):
        v1 = v0 + lvlh_matrix(r0, v0).T @ dv
        c1 = cislunar.coast(t_mid, r0, v1, 1.0, get_end=EVASIVE_GET, record_every_s=1e9)
        v2 = c1.v_mps + lvlh_matrix(c1.r_m, c1.v_mps).T @ EVASIVE_DV_LVLH
        return cislunar.coast(EVASIVE_GET, c1.r_m, v2, 1.0, stop_perilune=True, record_every_s=1e9)

    sol = shoot(lambda dv: arrival_residual(fly(dv), targets), np.asarray(guess, float), [0.01, 0.01, 0.01],
                [100.0, 1.0, 100.0], max_iter=25)
    return sol, (r0, v0)


class TranslunarInjection:
    phase_id = PHASE_ID

    def run(self, start, ctx):
        opts = ctx.options(PHASE_ID)
        step = float(opts.get("step_s", 0.5))
        gp = float(opts.get("guidance_period_s", 2.0))
        sat = start.vehicles["SATURN"]
        ref = maneuver("tli")
        t_mid = start.get_s + 0.5 * ref["duration_s"]
        design, (r0, v0) = design_tli(sat, t_mid, opts.get("design_guess_dv_lvlh_mps", DEFAULT_DESIGN_GUESS))
        log = [{"name": "TLI impulsive design (n-body, lunar-arrival targets)", "status": design.status,
                "iterations": design.iterations, "dv_lvlh_mps": design.p.tolist(),
                "residual": design.residual.tolist()}]
        v1 = v0 + lvlh_matrix(r0, v0).T @ design.p
        e_t = energy(r0, v1)
        ecc_t = eccentricity_vector(r0, v1, MU_EARTH)
        h_t = np.cross(r0, v1)
        h_t /= np.linalg.norm(h_t)
        e_hat = ecc_t / np.linalg.norm(ecc_t)
        q_hat = np.cross(h_t, e_hat)
        p1 = np.cross(h_t, r0)
        p1 /= np.linalg.norm(p1)
        p2 = np.cross(h_t, p1)

        def residual(x):
            r, v = x[0:3], x[3:6]
            e = eccentricity_vector(r, v, MU_EARTH)
            h = np.cross(r, v)
            h /= np.linalg.norm(h)
            return np.array([np.linalg.norm(e) - np.linalg.norm(ecc_t), h @ p1, h @ p2, e @ q_hat / np.linalg.norm(e)])

        def cutoff(t, x):
            return e_t - energy(x[0:3], x[3:6])

        engines = sv.calibrated_engines()
        legs = [sv.Leg("S-IVB second burn", start.get_s, None, engines["S-IVB"])]
        ivb = sat.module("S-IVB")
        min_mass = sat.mass_kg - ivb.propellant_kg
        # Aim point: the impulse point advanced by half the burn's arc (only orients the steering frame).
        ang = np.linalg.norm(v0) * 0.5 * ref["duration_s"] / np.linalg.norm(r0)
        aim = np.cos(ang) * r0 + np.sin(ang) * np.cross(h_t, r0)
        law = sv.LinearTangent(sv.basis_from(aim, h_t), start.get_s, np.zeros(4))
        vb = law.basis @ sat.v_mps
        T = ref["duration_s"]
        law = law.with_p([vb[1] / vb[0], -vb[1] / vb[0] / T, 0.0, 0.0])
        igm = IGMSteering(law, legs, {}, residual, cutoff, tol=[5e-5, 2e-6, 2e-6, 2e-5],
                          steps=[1e-4, 1e-6, 1e-4, 1e-6], min_mass_kg=min_mass, name="TLI IGM")
        legs_out, reason = sv.fly_powered_legs(earth_centred_nbody(), legs, start.get_s, sat.state7(), igm, step,
                                               gp, cutoff, mass_drops={}, min_mass_kg=min_mass)
        log += igm.solver_log
        if reason != "cutoff":
            log.append({"name": "TLI cutoff", "status": "failed", "reason": reason})
        prop = legs_out[-1][1]
        t_cut, x_cut = float(prop.t[-1]), prop.states[-1]
        used = sat.mass_kg - x_cut[6]
        new = sat.with_motion(t_cut, x_cut[0:3], x_cut[3:6]).with_propellant("S-IVB", ivb.propellant_kg - used)
        end = HandoffState(t_cut, {"SATURN": new}, "SATURN")
        pole = earth_pole_eci(t_cut)
        seg = _ascent_segment([prop], pole)
        burn = _burn_from_props([prop], "TLI (S-IVB second burn)", engines["S-IVB"].name,
                                "IGM-style linear tangent", "tli")
        burn.vehicle = "SATURN"

        orb = orbit_summary(t_cut, x_cut[0:3], x_cut[3:6], "earth")
        c3 = 2.0 * energy(x_cut[0:3], x_cut[3:6])
        # SP-4029 'translunar injection' row is 10 s after cutoff.
        plus10, _ = coast_handoff(end, t_cut + 10.0, step_s=1.0)
        s10 = plus10.vehicles["SATURN"]
        sp, fpa, hd = flight_angles(s10.r_m, s10.v_mps, earth_pole_eci(s10.get_s))
        tl = raw()["states"]["translunar_injection"]
        res = residual(x_cut)
        metrics = {
            "design_dv_lvlh_x_mps": float(design.p[0]), "design_dv_lvlh_y_mps": float(design.p[1]),
            "design_dv_lvlh_z_mps": float(design.p[2]), "design_dv_mps": float(np.linalg.norm(design.p)),
            "tli_cutoff_get_s": t_cut, "tli_cutoff_hist_get_s": ref["get_cutoff_s"],
            "tli_duration_s": burn.duration_s, "tli_duration_hist_s": ref["duration_s"],
            "tli_dv_achieved_mps": burn.dv_achieved_mps, "tli_dv_hist_mps": ref["dv_mps"],
            "tli_propellant_kg": burn.propellant_kg, "s_ivb_propellant_left_kg": new.module("S-IVB").propellant_kg,
            "c3_km2ps2": c3 / 1e6, "c3_hist_km2ps2": -1.487528,
            "eccentricity": orb["eccentricity"], "eccentricity_hist": 0.975371,
            "inclination_deg": orb["inclination_deg"], "inclination_hist_deg": tl["inclination_deg_at_cutoff"],
            "plus10s_alt_m": float(sv.height_m(s10.r_m)), "plus10s_alt_hist_m": tl["alt_nmi"] * NMI,
            "plus10s_speed_mps": sp, "plus10s_speed_hist_mps": tl["v_space_fps"] * FT,
            "plus10s_fpa_deg": float(np.degrees(fpa)), "plus10s_fpa_hist_deg": tl["fpa_deg"],
            "target_error_eccentricity": float(res[0]), "target_error_plane_rad": float(np.hypot(res[1], res[2])),
            "target_error_perigee_arg_rad": float(res[3]),
            "target_error_energy_J_per_kg": float(energy(x_cut[0:3], x_cut[3:6]) - e_t),
            "rk4_step_s": step, "guidance_period_s": gp,
        }
        ev = [Event(start.get_s, "S-IVB second ignition (TLI)", PHASE_ID, "simulated", "", "this project's simulation",
                    "SATURN"),
              Event(t_cut, "TLI cutoff (target energy reached)", PHASE_ID, "simulated",
                    f"C3 {c3 / 1e6:.3f} km^2/s^2", "this project's simulation", "SATURN", {"c3_km2ps2": c3 / 1e6})]
        return PhaseResult(PHASE_ID, start, end, [seg], [burn], ev, metrics, log,
                           "Impulsive n-body design, then IGM-style linear-tangent S-IVB burn to the design conic.")
