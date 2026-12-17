"""Saturn V vehicle model for phase 2A: stages, engines, atmosphere and drag, and the
linear-tangent (IGM-style) steering used for the S-II/S-IVB ascent and TLI.

Derivation and sources: docs/derivation_2A_ascent.md. Every number names its
source; [UNVERIFIED: from model knowledge] marks values not checked against
a document (also listed in docs/SOURCES.md, "Mission 2A").

Propulsion model (simplified):
- Each stage burns at a constant mass flow per engine. For the S-IC and
  S-II the mass flow is calibrated so that the stage's usable propellant
  (SP-4029 loaded propellant minus the AS-506 flight-evaluation residuals
  and S-IC hold-down consumption) is used up exactly at the historical
  engine cutoff times. This reproduces the historical mass history; it is a
  calibration, not a prediction.
- Thrust = mdot g0 Isp_vac - p_atm A_e per engine (S-IC only; the J-2s run
  above 60 km where the pressure term is negligible and is ignored). A_e is
  derived from the sea-level and vacuum Isp so that thrust equals
  mdot g0 Isp_sl at sea-level pressure.
"""

from dataclasses import dataclass

import numpy as np

from mission.constants import G0
from mission.phases.cislunar import ellipsoid_height
from mission.frames import EARTH_OMEGA_ECEF, earth_pole_eci, eci_to_ecef_matrix
from mission.propagate import propagate
from mission.reference import module_masses

# ---------------------------------------------------------------- source values

# AS-506 Saturn V Launch Vehicle Flight Evaluation Report (MPR-SAT-FE-69-9), sections 5.1-5.5, 6.1.
S_IC_CECO_S = 135.20            # s, section 5.1
S_IC_OECO_S = 161.63            # s, section 5.1
S_IC_HOLDDOWN_PROP_KG = 39374.0  # propellant consumed from ignition to hold-down arm release, section 5.2
S_IC_RESIDUAL_KG = 18041.0 + 13954.0   # LOX + fuel residuals at OECO, section 5.5
S_IC_ISP_SL_S = 264.9           # predicted F-1 Isp at sea level, Table 5-1 (engine 1, standard conditions)
S_II_ESC_S = 163.04             # S-II engine start command, section 6.1
S_II_CECO_S = 460.62            # section 6.1
S_II_OECO_S = 548.22            # section 6.1
S_II_RESIDUAL_KG = 3388.0       # residual at OECO signal, section 6.1
S_IVB_BURN1_S = 147.1           # first-burn duration, section 1 summary
EOI_VEHICLE_MASS_KG = 135669.0  # vehicle mass at orbit insertion, "Mission Plan"

# SP-4029 Apollo 11 timeline / ascent table (also in mission/data/apollo11_events.json).
S_IC_S_II_SEPARATION_S = 162.30
S_II_S_IVB_SEPARATION_S = 549.00
S_IVB_IGNITION_S = 552.20

# [UNVERIFIED: from model knowledge]
F1_ISP_VAC_S = 304.0            # F-1 vacuum Isp
J2_ISP_S = 421.0                # J-2 vacuum Isp (S-II and S-IVB)
S_II_INTERSTAGE_JETTISON_S = 192.3   # S-II aft interstage jettison GET
LES_JETTISON_S = 197.9               # launch escape tower jettison GET
SATURN_DIAMETER_M = 10.06            # 33 ft
VERTICAL_RISE_S = 12.0               # end of vertical rise (tower clear, start of pitch/roll program)
PITCH_KICK_DURATION_S = 10.0         # pitch-over duration in this model (modelling choice)
P0_PA = 101325.0                     # sea-level pressure (US Standard Atmosphere 1976)

# Drag coefficient vs Mach for the full stack [UNVERIFIED: from model knowledge; a
# generic slender launch-vehicle shape, not Saturn V wind-tunnel data].
CD_TABLE = np.array([[0.0, 0.25], [0.6, 0.25], [0.9, 0.35], [1.1, 0.50], [1.3, 0.50],
                     [2.0, 0.40], [3.0, 0.30], [5.0, 0.25], [10.0, 0.22]])


# ---------------------------------------------------------------- atmosphere (US 1976, to 86 km)

_US76 = [  # base geopotential height m, base temperature K, lapse K/m, base pressure Pa
    (0.0, 288.15, -0.0065, 101325.0),
    (11000.0, 216.65, 0.0, 22632.06),
    (20000.0, 216.65, 0.001, 5474.889),
    (32000.0, 228.65, 0.0028, 868.0187),
    (47000.0, 270.65, 0.0, 110.9063),
    (51000.0, 270.65, -0.0028, 66.93887),
    (71000.0, 214.65, -0.002, 3.956420),
]
_R_AIR, _GAMMA, _G_US76, _R0_US76 = 287.053, 1.4, 9.80665, 6356766.0


def atmosphere(h_m):
    """US Standard Atmosphere 1976 below 86 km; exponential decay above.

    Input: geometric height h (m). Output: (density kg/m^3, pressure Pa,
    speed of sound m/s). [Standard model; layer constants UNVERIFIED: from
    model knowledge.]
    """
    h = max(float(h_m), 0.0)
    z = _R0_US76 * h / (_R0_US76 + h)  # geopotential height
    if z > 84852.0:
        # Above the tabulated range: the 86 km values (6.958e-6 kg/m^3, 0.3734 Pa,
        # 186.87 K) decaying with a 6 km scale height (modelling choice; drag there
        # is negligible for the ascent).
        k = np.exp(-(h - 86000.0) / 6000.0)
        return 6.958e-6 * k, 0.3734 * k, float(np.sqrt(_GAMMA * _R_AIR * 186.87))
    for zb, tb, lapse, pb in reversed(_US76):
        if z >= zb:
            break
    t = tb + lapse * (z - zb)
    if lapse == 0.0:
        p = pb * np.exp(-_G_US76 * (z - zb) / (_R_AIR * tb))
    else:
        p = pb * (t / tb) ** (-_G_US76 / (_R_AIR * lapse))
    return p / (_R_AIR * t), p, float(np.sqrt(_GAMMA * _R_AIR * t))


_POLE = []


def height_m(r_eci):
    """Height above the WGS-84 ellipsoid (m), approximate (cislunar.ellipsoid_height, pole at GET 0)."""
    if not _POLE:
        _POLE.append(earth_pole_eci(0.0))
    return ellipsoid_height(r_eci, _POLE[0])


def drag_coefficient(mach):
    return float(np.interp(mach, CD_TABLE[:, 0], CD_TABLE[:, 1]))


def air_relative_velocity(get_s, r, v):
    """Velocity relative to the co-rotating atmosphere, ECI components (m/s)."""
    omega = eci_to_ecef_matrix(get_s).T @ EARTH_OMEGA_ECEF
    return v - np.cross(omega, r)


# ---------------------------------------------------------------- stages and legs

@dataclass(frozen=True)
class StageEngine:
    """n engines of one type: mass flow per engine (kg/s), vacuum and sea-level Isp (s)."""

    name: str
    module: str
    n: int
    mdot_each_kgps: float
    isp_vac_s: float
    isp_sl_s: float = None

    @property
    def exit_area_each_m2(self):
        if self.isp_sl_s is None:
            return 0.0
        return self.mdot_each_kgps * G0 * (self.isp_vac_s - self.isp_sl_s) / P0_PA

    def thrust_N(self, pressure_pa=0.0):
        return self.n * (self.mdot_each_kgps * G0 * self.isp_vac_s - pressure_pa * self.exit_area_each_m2)

    @property
    def mdot_kgps(self):
        return self.n * self.mdot_each_kgps


def calibrated_engines():
    """Engine sets with calibrated mass flows (see module docstring). Output: dict name -> StageEngine."""
    m = module_masses()
    ic_usable = m["S-IC"].propellant_kg - S_IC_HOLDDOWN_PROP_KG - S_IC_RESIDUAL_KG
    ic_engine_s = 5 * S_IC_CECO_S + 4 * (S_IC_OECO_S - S_IC_CECO_S)
    ii_usable = m["S-II"].propellant_kg - S_II_RESIDUAL_KG
    ii_engine_s = 5 * (S_II_CECO_S - S_II_ESC_S) + 4 * (S_II_OECO_S - S_II_CECO_S)
    ivb_eoi_prop = s_ivb_propellant_at_eoi()
    ivb_mdot = (m["S-IVB"].propellant_kg - ivb_eoi_prop) / S_IVB_BURN1_S
    ic = ic_usable / ic_engine_s
    ii = ii_usable / ii_engine_s
    return {
        "S-IC x5": StageEngine("S-IC 5 x F-1", "S-IC", 5, ic, F1_ISP_VAC_S, S_IC_ISP_SL_S),
        "S-IC x4": StageEngine("S-IC 4 x F-1", "S-IC", 4, ic, F1_ISP_VAC_S, S_IC_ISP_SL_S),
        "S-II x5": StageEngine("S-II 5 x J-2", "S-II", 5, ii, J2_ISP_S),
        "S-II x4": StageEngine("S-II 4 x J-2", "S-II", 4, ii, J2_ISP_S),
        "S-IVB": StageEngine("S-IVB J-2", "S-IVB", 1, ivb_mdot, J2_ISP_S),
    }


def s_ivb_propellant_at_eoi():
    """S-IVB propellant (kg) at orbit insertion implied by the AS-506 vehicle mass at insertion.

    = EOI vehicle mass - S-IVB dry - IU - SLA - CSM - LM (SP-4029 module split,
    reference.module_masses). Used only to calibrate the S-IVB mass flow;
    the simulated insertion mass is a result of the ascent guidance.
    """
    m = module_masses()
    others = sum(m[k].mass_kg for k in ("IU", "SLA", "CM", "SM", "LM_DS", "LM_AS"))
    return EOI_VEHICLE_MASS_KG - others - m["S-IVB"].dry_kg


@dataclass
class Leg:
    """One interval of the ascent with fixed engine set (or none).

    t0_s, t1_s: GET bounds (t1_s None = until the cutoff event).
    engine: StageEngine or None. drop_at_start: module names jettisoned at t0_s.
    """

    name: str
    t0_s: float
    t1_s: float
    engine: StageEngine = None
    drop_at_start: tuple = ()


def upper_stage_legs(engines):
    """Legs from S-IC OECO to S-IVB first cutoff (event-terminated last leg)."""
    return [
        Leg("S-IC tail-off coast", S_IC_OECO_S, S_IC_S_II_SEPARATION_S),
        Leg("S-IC/S-II staging coast", S_IC_S_II_SEPARATION_S, S_II_ESC_S, None, ("S-IC",)),
        Leg("S-II 5 engines", S_II_ESC_S, S_II_INTERSTAGE_JETTISON_S, engines["S-II x5"]),
        Leg("S-II 5 engines", S_II_INTERSTAGE_JETTISON_S, LES_JETTISON_S, engines["S-II x5"],
            ("S-IC/S-II_interstage",)),
        Leg("S-II 5 engines", LES_JETTISON_S, S_II_CECO_S, engines["S-II x5"], ("LES",)),
        Leg("S-II 4 engines", S_II_CECO_S, S_II_OECO_S, engines["S-II x4"]),
        Leg("S-II/S-IVB staging coast", S_II_OECO_S, S_II_S_IVB_SEPARATION_S),
        Leg("S-II/S-IVB staging coast", S_II_S_IVB_SEPARATION_S, S_IVB_IGNITION_S, None,
            ("S-II", "S-II/S-IVB_interstage")),
        Leg("S-IVB first burn", S_IVB_IGNITION_S, None, engines["S-IVB"]),
    ]


# ---------------------------------------------------------------- linear-tangent steering

@dataclass
class LinearTangent:
    """Thrust direction u ∝ x̂ + (A + B τ) ŷ + (C + D τ) ẑ with τ = t - t_ref (s).

    basis: (3,3) rows x̂ (downrange at the aim point), ŷ (radial at the aim
    point), ẑ (target orbit normal), all inertial and fixed for the burn
    (for prograde motion this triple is left-handed: x̂ × ŷ = -ẑ).
    This is the linear-tangent law of the Saturn Iterative Guidance Mode in
    pitch and yaw [form: UNVERIFIED: from model knowledge]; the coefficients
    are found here by numerical shooting, not by the IGM's closed-form
    equations (docs/derivation_2A_ascent.md).
    """

    basis: np.ndarray
    t_ref: float
    p: np.ndarray

    def direction(self, t):
        tau = t - self.t_ref
        a, b, c, d = self.p
        u = self.basis.T @ np.array([1.0, a + b * tau, c + d * tau])
        return u / np.linalg.norm(u)

    def with_p(self, p):
        return LinearTangent(self.basis, self.t_ref, np.asarray(p, dtype=float))


def basis_from(aim_r, normal):
    """Steering basis rows (x̂ downrange, ŷ radial, ẑ normal) from an aim position and plane normal."""
    z = normal / np.linalg.norm(normal)
    y = aim_r - (aim_r @ z) * z
    y /= np.linalg.norm(y)
    return np.vstack([np.cross(z, y), y, z])


def fly_powered_legs(model, legs, t0, x0, steering, step_s, guidance_period_s, cutoff_event,
                     extra_accel=None, record_every=1, mass_drops=None, min_mass_kg=None):
    """Fly a sequence of legs from (t0, x0), starting inside the leg containing t0.

    steering: callable (t, x) -> unit thrust direction (ECI). cutoff_event:
    g(t, x) for the last (event-terminated) leg. mass_drops: dict module ->
    mass (kg) removed at the start of legs that drop it. min_mass_kg: the
    event-terminated leg also stops when the mass reaches this value
    (propellant depleted).
    Output: (list of (Leg, Propagation)), stop reason "cutoff" or "propellant").
    """
    out = []
    t, x = t0, np.array(x0, dtype=float)
    for leg in legs:
        end = leg.t1_s
        if end is not None and end <= t + 1e-9:
            continue
        if leg.t0_s >= t - 1e-9 and leg.drop_at_start and mass_drops:
            x[6] -= sum(mass_drops[k] for k in leg.drop_at_start)
        eng = leg.engine

        def controller(tt, xx, eng=eng):
            if eng is None:
                return None
            pressure = 0.0
            if eng.isp_sl_s is not None:
                pressure = atmosphere(height_m(xx[0:3]))[1]
            thrust = eng.thrust_N(pressure)
            # Effective Isp so that the propagator's mdot = |T|/(Isp g0) equals the constant mass flow.
            return thrust * steering(tt, xx), thrust / (eng.mdot_kgps * G0)

        n_sub = max(1, int(round(guidance_period_s / step_s)))
        if end is None:
            t_end = t + 3000.0
            floor = -np.inf if min_mass_kg is None else min_mass_kg

            def event(tt, xx):
                return min(cutoff_event(tt, xx), xx[6] - floor)
            if event(t, x) <= 0.0:
                return out, "cutoff_before_ignition"
            prop = propagate(model, t, x, t_end, step_s, controller=controller,
                             guidance_period_s=n_sub * step_s, extra_accel=extra_accel,
                             event=event, event_tol_s=1e-4, record_every=record_every)
            out.append((leg, prop))
            done = prop.stop == "event" and cutoff_event(prop.t[-1], prop.states[-1]) <= 1e-9
            return out, "cutoff" if done else "propellant"
        prop = propagate(model, t, x, end, step_s, controller=controller, guidance_period_s=n_sub * step_s,
                         extra_accel=extra_accel, record_every=record_every)
        out.append((leg, prop))
        t, x = float(prop.t[-1]), prop.states[-1].copy()
    return out, "legs_exhausted"
