"""Target-referenced quartic reference trajectories for the Apollo-style guidance.

Reconstructed, not historical. The structure (targets R, V, A, J, S at the
phase's target time, a quartic reference in time-to-go, a downrange time-to-go
equation) follows the target-referenced polynomial guidance described by
Klumpp [UNVERIFIED: from model knowledge; no source document uploaded]. The
numbers that define the targets here are designed by `design_targets` from
boundary states listed in `ApolloDesign`; they are not the historical
Luminary targets. See docs/apollo_guidance.md.

Conventions (docs/CONVENTIONS.md): SI units, frame L (x downrange, y
crossrange, z up at the site, origin at the site). Time-to-go T follows
Klumpp's sign: T = t - t_target, so T < 0 before the target time.

Reference trajectory of a phase (vector form, each axis independent):
    r(T) = R + V T + A T^2/2 + J T^3/6 + S T^4/24
    v(T) = V + A T + J T^2/2 + S T^3/6
    a(T) = A + J T + S T^2/2
"""

from dataclasses import dataclass, field

import numpy as np

from descent.dynamics import G0_STANDARD


@dataclass(frozen=True)
class PhaseTargets:
    """Targets of one phase at its target time T = 0. Frame L.

    R_m (3,) m, V_mps (3,) m/s, A_mps2 (3,) m/s^2, J_mps3 (3,) m/s^3,
    S_mps4 (3,) m/s^4. T_switch_s: the phase ends when its time-to-go
    reaches this (negative) value, so T never approaches 0 in flight.
    """

    R_m: np.ndarray
    V_mps: np.ndarray
    A_mps2: np.ndarray
    J_mps3: np.ndarray
    S_mps4: np.ndarray
    T_switch_s: float

    def reference(self, T):
        """Reference position (m), velocity (m/s), acceleration (m/s^2) at time-to-go T (s).

        T may be a scalar or (N,) array; outputs are (3,) or (N, 3).
        """
        T = np.asarray(T, dtype=float)[..., None]
        r = self.R_m + self.V_mps * T + self.A_mps2 * T**2 / 2 + self.J_mps3 * T**3 / 6 + self.S_mps4 * T**4 / 24
        v = self.V_mps + self.A_mps2 * T + self.J_mps3 * T**2 / 2 + self.S_mps4 * T**3 / 6
        a = self.A_mps2 + self.J_mps3 * T + self.S_mps4 * T**2 / 2
        return r, v, a

    def to_dict(self):
        """JSON-friendly copy (lists), for logging and the report."""
        return {
            "R_m": self.R_m.tolist(), "V_mps": self.V_mps.tolist(), "A_mps2": self.A_mps2.tolist(),
            "J_mps3": self.J_mps3.tolist(), "S_mps4": self.S_mps4.tolist(), "T_switch_s": self.T_switch_s,
        }


@dataclass(frozen=True)
class ApolloDesign:
    """Design inputs from which both phases' targets are computed. Frame L, relative to the site.

    All values are reconstructed or chosen, not taken from a source document;
    see docs/apollo_guidance.md section 5 and docs/SOURCES.md.

    high_gate_position_m, high_gate_velocity_mps: braking -> approach hand-off
        state ("high gate").
    approach_duration_s: time from high gate to the approach-phase target.
    approach_target_position_m, approach_target_velocity_mps: approach-phase
        target (a point above the site, descending slowly).
    braking_switch_s: braking ends this long before its own target time; the
        braking target lies that far beyond high gate on the reference.
    approach_switch_s: approach ends this long before its target time.
    initial_throttle: throttle of the braking reference at the initial state,
        thrust directed against the initial velocity.
    high_gate_throttle: throttle of the braking reference at high gate. It
        sets the braking duration; a value below the throttleable limit means
        the reference throttles down before high gate.
    """

    high_gate_position_m: tuple = (-7700.0, 0.0, 2300.0)
    high_gate_velocity_mps: tuple = (140.0, 0.0, -40.0)
    approach_duration_s: float = 110.0
    approach_target_position_m: tuple = (0.0, 0.0, 30.0)
    approach_target_velocity_mps: tuple = (0.0, 0.0, -1.0)
    braking_switch_s: float = 60.0
    approach_switch_s: float = 6.0
    initial_throttle: float = 0.92
    high_gate_throttle: float = 0.5


@dataclass(frozen=True)
class ApolloTargets:
    """Both phases' targets plus the nominal braking time-to-go at the design initial state (s)."""

    braking: PhaseTargets
    approach: PhaseTargets
    braking_T0_s: float
    design: ApolloDesign = field(default_factory=ApolloDesign)


# ---------------------------------------------------------------------------
# Quartic boundary-value solve

def _row(kind, T):
    """Row of the linear map from [R, V, A, J, S] to position/velocity/acceleration at T."""
    if kind == "r":
        return [1.0, T, T**2 / 2, T**3 / 6, T**4 / 24]
    if kind == "v":
        return [0.0, 1.0, T, T**2 / 2, T**3 / 6]
    if kind == "a":
        return [0.0, 0.0, 1.0, T, T**2 / 2]
    raise ValueError(kind)


def solve_quartic(conditions, time_scale_s):
    """Quartic coefficients from five boundary conditions per axis.

    conditions: list of five (kind, T, value) with kind in {"r", "v", "a"},
        T in s (time-to-go), value (3,) in SI, frame L.
    time_scale_s: scale used to non-dimensionalise T so the 5x5 system is
        well conditioned (T^4/24 would otherwise span ~10 orders of magnitude).
    Returns [R, V, A, J, S], each (3,).
    """
    if len(conditions) != 5:
        raise ValueError("a quartic needs exactly five conditions per axis")
    ts = float(time_scale_s)
    # Unknowns scaled as c_k * ts^k; condition rows scaled by ts^(derivative order).
    order = {"r": 0, "v": 1, "a": 2}
    M = np.array([_row(kind, T / ts) for kind, T, _ in conditions])
    b = np.array([np.asarray(val, dtype=float) * ts ** order[kind] for kind, _, val in conditions])
    scaled = np.linalg.solve(M, b)  # (5, 3)
    return [scaled[k] / ts**k for k in range(5)]


def _phase(coeffs, T_switch_s):
    R, V, A, J, S = coeffs
    return PhaseTargets(R, V, A, J, S, float(T_switch_s))


def design_braking_for_T0(design, r_site_m, r0_m, v0_mps, m0_kg, accel_fn, max_thrust_N, T0_s):
    """Braking targets for a given braking time-to-go T0 (s) at the initial state.

    Conditions (per axis): r, v, a at T0, with the thrust at
    design.initial_throttle directed against the initial velocity; high-gate
    r, v at T_hg = -design.braking_switch_s.
    """
    site = np.asarray(r_site_m, dtype=float)
    r0, v0 = np.asarray(r0_m, dtype=float), np.asarray(v0_mps, dtype=float)
    a0 = accel_fn(r0, v0) - design.initial_throttle * max_thrust_N / m0_kg * v0 / np.linalg.norm(v0)
    T_hg = -design.braking_switch_s
    conds = [
        ("r", T0_s, r0),
        ("v", T0_s, v0),
        ("a", T0_s, a0),
        ("r", T_hg, site + np.asarray(design.high_gate_position_m)),
        ("v", T_hg, np.asarray(design.high_gate_velocity_mps, dtype=float)),
    ]
    return _phase(solve_quartic(conds, abs(T0_s)), T_hg)


def design_approach(design, r_site_m, a_high_gate_mps2):
    """Approach targets: high-gate r, v, a at T = -duration (a from the braking
    reference, so the commanded acceleration is continuous at the hand-off) and
    the target r, v at T = 0. The target acceleration follows from the solve."""
    site = np.asarray(r_site_m, dtype=float)
    D = design.approach_duration_s
    conds = [
        ("r", -D, site + np.asarray(design.high_gate_position_m)),
        ("v", -D, np.asarray(design.high_gate_velocity_mps, dtype=float)),
        ("a", -D, np.asarray(a_high_gate_mps2, dtype=float)),
        ("r", 0.0, site + np.asarray(design.approach_target_position_m)),
        ("v", 0.0, np.asarray(design.approach_target_velocity_mps, dtype=float)),
    ]
    return _phase(solve_quartic(conds, D), -design.approach_switch_s)


def reference_throttle(phase, T_start_s, T_end_s, m0_kg, accel_fn, max_thrust_N, isp_s, n=1001):
    """Throttle and mass along a phase's reference from T_start to T_end.

    Thrust acceleration a_T = a_ref - g(r_ref, v_ref); mass from
    d(ln m)/dt = -|a_T| / (Isp g0) integrated with the trapezoid rule on n points.
    Returns (T (n,), throttle (n,), mass (n,) kg).
    """
    T = np.linspace(T_start_s, T_end_s, n)
    r, v, a = phase.reference(T)
    g = np.array([accel_fn(ri, vi) for ri, vi in zip(r, v)])
    aT = np.linalg.norm(a - g, axis=1)
    rate = aT / (isp_s * G0_STANDARD)
    log_m = np.log(m0_kg) - np.concatenate([[0.0], np.cumsum(0.5 * (rate[1:] + rate[:-1]) * np.diff(T))])
    m = np.exp(log_m)
    return T, m * aT / max_thrust_N, m


def design_targets(design, r_site_m, r0_m, v0_mps, m0_kg, accel_fn, max_thrust_N, isp_s,
                   T0_grid_s=np.arange(-200.0, -3000.0, -10.0), tol_s=1e-3):
    """Compute both phases' targets from the design inputs and the nominal initial state.

    The braking duration is not a free input. T0 is the least negative value
    (shortest braking, least gravity loss) at which the braking reference's
    throttle at high gate has fallen to design.high_gate_throttle: the first
    crossing on T0_grid_s (ordered from short to long) is refined by bisection.
    The resulting reference must stay within [0, 1] throttle; otherwise a
    ValueError is raised rather than returning an infeasible design.

    accel_fn(r, v) -> (3,) non-thrust acceleration (gravity and, if modelled,
    frame terms), m/s^2, frame L. Returns ApolloTargets.
    """
    T_hg = -design.braking_switch_s

    def profile(T0):
        ph = design_braking_for_T0(design, r_site_m, r0_m, v0_mps, m0_kg, accel_fn, max_thrust_N, T0)
        _, thr, m = reference_throttle(ph, T0, T_hg, m0_kg, accel_fn, max_thrust_N, isp_s)
        return ph, thr, m

    def excess(T0):
        return profile(T0)[1][-1] - design.high_gate_throttle

    grid = np.asarray(T0_grid_s, dtype=float)
    prev = None
    for T0 in grid:
        if excess(T0) <= 0.0:
            break
        prev = T0
    else:
        raise ValueError("no braking duration on the grid brings the high-gate throttle down to the goal")
    if prev is None:
        raise ValueError("high-gate throttle goal already met at the shortest grid duration; extend the grid")
    hi, lo = prev, T0  # excess(hi) > 0 >= excess(lo), hi > lo
    while hi - lo > tol_s:
        mid = 0.5 * (lo + hi)
        if excess(mid) > 0.0:
            hi = mid
        else:
            lo = mid
    T0 = 0.5 * (lo + hi)
    braking, thr, m = profile(T0)
    if thr.max() > 1.0:
        raise ValueError(f"braking reference needs throttle {thr.max():.3f} > 1")
    _, _, a_hg = braking.reference(T_hg)
    approach = design_approach(design, r_site_m, a_hg)
    return ApolloTargets(braking=braking, approach=approach, braking_T0_s=float(T0), design=design)
