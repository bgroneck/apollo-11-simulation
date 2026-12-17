"""Apollo-style lunar descent guidance: braking (P63), approach (P64), terminal descent.

Reconstructed and simplified; see docs/apollo_guidance.md for the derivation
and the source status of every equation. Klumpp's target-referenced
polynomial guidance is the model [UNVERIFIED: from model knowledge; no source
document uploaded]:

* Time-to-go T (s, negative before the phase target time) solves the
  downrange (x) cubic
      J_x T^3 + 6 A_x T^2 + (18 V_x + 6 v_x) T + 24 (R_x - r_x) = 0      (eq. 4)
  i.e. T is chosen so the quartic through the current downrange state has the
  target jerk.
* Commanded acceleration (quadratic-in-time profile meeting R, V, A, evaluated
  a lead time L after now; L = 0 by default), with k = (T + L) / T:
      a_cmd = (3k^2 - 2k) 12 (R - r)/T^2 + (4k^2 - 3k) 6 V/T
            + (2k^2 - k) 6 v/T + (6k^2 - 6k + 1) A                          (eq. 7)
* Thrust acceleration a_T = a_cmd - g(r, v); thrust = m a_T, then throttle logic.

Phases: braking until T_brake >= T_switch(braking), approach until
T_app >= T_switch(approach), then a simplified terminal descent (P65/P66-like:
null horizontal velocity, hold a fixed descent rate) to touchdown.

Units SI, frame L (docs/CONVENTIONS.md).
"""

import numpy as np

from descent.guidance.apollo_targets import ApolloDesign, design_targets

BRAKING, APPROACH, TERMINAL = "braking", "approach", "terminal"

# The throttleable ceiling sits this fraction below the band's lower edge so that
# float round-off in |thrust| never puts the setting strictly inside the band.
_BAND_EDGE_RTOL = 1e-9

# Newton iteration on the time-to-go cubic.
_TTG_TOL_S = 1e-6
_TTG_MAX_ITER = 20


def non_thrust_accel_fn(gravity):
    """Return accel_fn(r, v) -> (3,) m/s^2 for a gravity given as a (3,) vector or a model.

    A model is any object with acceleration(r, v) (e.g. the core's spherical
    Moon model, which may include rotating-frame terms). A (3,) vector is a
    uniform field.
    """
    if hasattr(gravity, "acceleration"):
        return lambda r, v: np.asarray(gravity.acceleration(r, v), dtype=float)
    g = np.asarray(gravity, dtype=float).reshape(3)
    return lambda r, v: g


def ttg_cubic(T, targets, r_x, v_x):
    """Residual and derivative of the downrange time-to-go cubic (eq. 4). T in s."""
    J, A, V, R = targets.J_mps3[0], targets.A_mps2[0], targets.V_mps[0], targets.R_m[0]
    f = J * T**3 + 6 * A * T**2 + (18 * V + 6 * v_x) * T + 24 * (R - r_x)
    df = 3 * J * T**2 + 12 * A * T + (18 * V + 6 * v_x)
    return f, df


def solve_time_to_go(targets, r_x, v_x, T_guess):
    """Time-to-go (s, < 0) from the downrange cubic, starting Newton at T_guess.

    If Newton does not converge to a negative root, the real negative root of
    the cubic nearest T_guess is used. Raises ValueError if there is none.
    Returns (T, method) with method "newton" or "roots".
    """
    T = float(T_guess)
    for _ in range(_TTG_MAX_ITER):
        f, df = ttg_cubic(T, targets, r_x, v_x)
        if df == 0.0:
            break
        step = f / df
        T -= step
        if abs(step) < _TTG_TOL_S:
            if T < 0.0:
                return T, "newton"
            break
    J, A, V, R = targets.J_mps3[0], targets.A_mps2[0], targets.V_mps[0], targets.R_m[0]
    roots = np.roots([J, 6 * A, 18 * V + 6 * v_x, 24 * (R - r_x)])
    real = roots[np.abs(roots.imag) < 1e-9].real
    neg = real[real < 0.0]
    if neg.size == 0:
        raise ValueError("time-to-go cubic has no negative real root")
    return float(neg[np.argmin(np.abs(neg - T_guess))]), "roots"


def quadratic_guidance_accel(targets, r, v, T, lead_s=0.0):
    """Commanded acceleration (m/s^2, frame L) from eq. 7 at time-to-go T (s, < 0)."""
    k = (T + lead_s) / T
    return ((3 * k**2 - 2 * k) * 12 * (targets.R_m - r) / T**2
            + (4 * k**2 - 3 * k) * 6 * targets.V_mps / T
            + (2 * k**2 - k) * 6 * v / T
            + (6 * k**2 - 6 * k + 1) * targets.A_mps2)


class ThrottleLogic:
    """Throttle limiting with an optional two-mode scheme that avoids the forbidden band.

    Throttle f = |thrust| / max_thrust. With a band (low, high) and avoid_band:
      * "max" mode: f = 1 (the engine at full thrust; guidance steers only).
        Switch to "throttleable" when the demanded f < low.
      * "throttleable" mode: f = clip(demand, min_throttle, low) (the ceiling
        is set a relative 1e-9 below low to absorb float round-off).
        Switch back to "max" when the demanded f > high.
    The hysteresis between low and high keeps the throttle out of (low, high).
    Without a band (or avoid_band False): f = clip(demand, min_throttle, 1).
    Starts in "max" mode (the braking phase begins at full thrust).
    """

    def __init__(self, min_throttle, band=None, avoid_band=True):
        self.min_throttle = float(min_throttle)
        self.band = tuple(band) if (band is not None and avoid_band) else None
        self.reset()

    def reset(self):
        self.mode = "max" if self.band else "continuous"

    def throttle(self, demand):
        """Throttle setting (fraction of max thrust) for a demanded throttle."""
        if self.band is None:
            return float(np.clip(demand, self.min_throttle, 1.0))
        low, high = self.band
        if self.mode == "max" and demand < low:
            self.mode = "throttleable"
        elif self.mode == "throttleable" and demand > high:
            self.mode = "max"
        if self.mode == "max":
            return 1.0
        return float(np.clip(demand, self.min_throttle, low * (1.0 - _BAND_EDGE_RTOL)))


class ApolloGuidance:
    """Braking/approach quadratic guidance plus a terminal descent. command(t, state) -> thrust N.

    Inputs:
        targets: ApolloTargets (from design_targets / apollo_from_scenario).
        gravity: (3,) vector or model with acceleration(r, v); used as the
            guidance's model of the non-thrust acceleration (perfect knowledge).
        max_thrust_N, min_throttle: engine limits.
        forbidden_band: optional (low, high) throttle band; avoid_band selects
            the two-mode throttle logic.
        lead_s: lead time L in eq. 7, s (0 by default).
        terminal_descent_rate_mps: descent rate held in the terminal phase, m/s (> 0).
        terminal_tau_s: velocity-loop time constant in the terminal phase, s.
    The history of phase, time-to-go, and throttle mode at each update is kept
    in self.log (lists) for plots and tests.
    """

    def __init__(self, targets, gravity, max_thrust_N, min_throttle, forbidden_band=None,
                 avoid_band=True, lead_s=0.0, terminal_descent_rate_mps=1.0, terminal_tau_s=4.0):
        self.targets = targets
        self.accel_fn = non_thrust_accel_fn(gravity)
        self.max_thrust = float(max_thrust_N)
        self.throttle_logic = ThrottleLogic(min_throttle, forbidden_band, avoid_band)
        self.lead = float(lead_s)
        self.v_desc = float(terminal_descent_rate_mps)
        self.tau = float(terminal_tau_s)
        self.reset()

    def reset(self):
        self.phase = BRAKING
        self.T = self.targets.braking_T0_s
        self.t_prev = None
        self.throttle_logic.reset()
        self.log = {"t": [], "phase": [], "ttg_s": [], "ttg_method": [], "mode": [],
                    "demand_throttle": [], "throttle": []}

    def _phase_targets(self):
        return self.targets.braking if self.phase == BRAKING else self.targets.approach

    def _update_time_to_go(self, t, r, v):
        """Advance the phase's time-to-go and switch phases. Returns the method used."""
        dt = 0.0 if self.t_prev is None else t - self.t_prev
        method = ""
        while self.phase in (BRAKING, APPROACH):
            tg = self._phase_targets()
            self.T, method = solve_time_to_go(tg, r[0], v[0], self.T + dt)
            if self.T < tg.T_switch_s:
                break
            # Phase ends: the next phase starts from its own design time-to-go.
            if self.phase == BRAKING:
                self.phase = APPROACH
                self.T, dt = -self.targets.design.approach_duration_s, 0.0
            else:
                self.phase = TERMINAL
        return method

    def command(self, t, state):
        """Commanded thrust vector, N, frame L. t in s; state (7,) [r m, v m/s, m kg]."""
        r, v, m = state[0:3], state[3:6], state[6]
        method = self._update_time_to_go(t, r, v)
        self.t_prev = t
        if self.phase == TERMINAL:
            v_ref = np.array([0.0, 0.0, -self.v_desc])
            a_cmd = (v_ref - v) / self.tau
        else:
            a_cmd = quadratic_guidance_accel(self._phase_targets(), r, v, self.T, self.lead)
        a_thrust = a_cmd - self.accel_fn(r, v)
        mag = np.linalg.norm(a_thrust)
        direction = a_thrust / mag if mag > 0 else np.array([0.0, 0.0, 1.0])
        demand = m * mag / self.max_thrust
        throttle = self.throttle_logic.throttle(demand)
        self._log(t, method, demand, throttle)
        return throttle * self.max_thrust * direction

    def _log(self, t, method, demand, throttle):
        self.log["t"].append(t)
        self.log["phase"].append(self.phase)
        self.log["ttg_s"].append(self.T if self.phase != TERMINAL else np.nan)
        self.log["ttg_method"].append(method)
        self.log["mode"].append(self.throttle_logic.mode)
        self.log["demand_throttle"].append(demand)
        self.log["throttle"].append(throttle)


def _scenario_gravity(scenario):
    """The scenario's gravity model if it has one (spherical core), else its (3,) vector."""
    return getattr(scenario, "gravity_model", None) or scenario.gravity_mps2


def apollo_targets_for_scenario(scenario, design=None):
    """Design targets from a scenario's nominal initial state, vehicle, and gravity."""
    veh = scenario.vehicle
    return design_targets(design or ApolloDesign(), scenario.r_target_m, scenario.r0_m, scenario.v0_mps,
                          scenario.m0_kg, non_thrust_accel_fn(_scenario_gravity(scenario)),
                          veh.max_thrust_N, veh.isp_s)


def apollo_from_scenario(scenario, targets=None, avoid_band=True, **kwargs):
    """ApolloGuidance for a scenario. Pass targets designed on the nominal scenario
    when flying dispersed trials, so the targets stay fixed as they did in flight."""
    veh = scenario.vehicle
    return ApolloGuidance(targets or apollo_targets_for_scenario(scenario), _scenario_gravity(scenario),
                          veh.max_thrust_N, veh.min_throttle, veh.forbidden_throttle_band,
                          avoid_band=avoid_band, **kwargs)
