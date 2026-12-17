"""Minimum-fuel powered-descent subproblem with lossless convexification.

One call solves a fixed-final-time, fixed-node-count second-order cone
program (SOCP). The derivation, with every variable defined, is in
docs/convex_guidance.md; equation numbers (C1), (C2), ... refer to it.

Frame L, SI units (docs/CONVENTIONS.md). Internally the problem is scaled
(length unit LS, time unit TS) so the solver sees O(1)-O(100) numbers; every
input and output of this module is SI.

Decision variables (k = 0..N for nodes, k = 0..N-1 for intervals):
    r_k (3) position, v_k (3) velocity, z_k = ln(m_k / m0) log-mass ratio,
    u_k (3) thrust acceleration T/m, sigma_k slack bounding |u_k|.
Controls are piecewise constant (zero-order hold) over each interval.

The problem is built once per node count with cvxpy Parameters (DPP), so a
re-solve only updates parameter values and does not recompile.
"""

from dataclasses import dataclass
from typing import Optional

import cvxpy as cp
import numpy as np

from descent.dynamics import G0_STANDARD

LS = 1000.0  # length scale, m
TS = 10.0  # time scale, s
VS = LS / TS  # velocity scale, m/s
AS = LS / TS**2  # acceleration scale, m/s^2

# Solver and tolerances (Clarabel interior point). Stated in docs/convex_guidance.md.
SOLVER = cp.CLARABEL
SOLVER_OPTS = {"tol_gap_abs": 1e-8, "tol_gap_rel": 1e-8, "tol_feas": 1e-8, "max_iter": 200}


@dataclass(frozen=True)
class ProblemSpec:
    """Constant data of the subproblem.

    max_thrust_N, min_thrust_N: thrust magnitude bounds rho2, rho1 (N).
    isp_s: specific impulse (s). dry_mass_kg: lowest allowed mass (kg).
    r_target_m, v_target_mps: terminal position (m) and velocity (m/s), frame L.
    glide_slope_deg: cone half-angle measured from the horizontal at the target.
    glide_slope_range_m: cone is imposed only at nodes whose reference horizontal
        distance to the target is within this value (None = everywhere).
    pointing_max_deg: optional max angle between thrust and pointing_axis.
    pointing_axis: unit vector, frame L (default +z, local up at the site).
    """

    max_thrust_N: float
    min_thrust_N: float
    isp_s: float
    dry_mass_kg: float
    r_target_m: np.ndarray
    v_target_mps: np.ndarray
    glide_slope_deg: float
    glide_slope_range_m: Optional[float] = None
    pointing_max_deg: Optional[float] = None
    pointing_axis: tuple = (0.0, 0.0, 1.0)

    @property
    def alpha(self):
        """Mass-flow coefficient 1/(Isp g0), s/m: mdot = -alpha |T|."""
        return 1.0 / (self.isp_s * G0_STANDARD)


@dataclass
class Plan:
    """One solved trajectory, SI, frame L.

    t: (N+1,) node times, s, absolute (t[0] = time of the solve).
    r: (N+1, 3) m. v: (N+1, 3) m/s. m: (N+1,) kg (from z).
    u: (N, 3) thrust acceleration T/m on each interval, m/s^2.
    sigma: (N,) slack, m/s^2. fuel_kg: m[0] - m[N].
    status: solver status string; ok is True only for "optimal".
    solve_time_s: wall time of the cvxpy solve call.
    """

    t: np.ndarray
    r: np.ndarray
    v: np.ndarray
    m: np.ndarray
    u: np.ndarray
    sigma: np.ndarray
    fuel_kg: float
    status: str
    solve_time_s: float

    @property
    def ok(self):
        return self.status == cp.OPTIMAL

    @property
    def t_final(self):
        return self.t[-1]

    def interval_index(self, t):
        """Index of the hold interval that contains time t (clamped to the plan)."""
        k = np.searchsorted(self.t, t, side="right") - 1
        return int(np.clip(k, 0, len(self.u) - 1))

    def state_at(self, t):
        """Position (m) and velocity (m/s) at time t by linear interpolation (for references)."""
        tc = np.clip(t, self.t[0], self.t[-1])
        r = np.array([np.interp(tc, self.t, self.r[:, i]) for i in range(3)]).T
        v = np.array([np.interp(tc, self.t, self.v[:, i]) for i in range(3)]).T
        return r, v


class MinFuelProblem:
    """Parameterised SOCP for N intervals (docs/convex_guidance.md, (C10)).

    solve(...) inputs (SI, frame L):
        r0 (3) m, v0 (3) m/s, m0 kg, t0 s (absolute time of node 0),
        t_rel (N+1,) node times relative to t0, s (see node_times()),
        a_ext (N, 3) m/s^2 non-thrust acceleration held on each interval,
        surface_normal (N+1, 3) unit vectors and surface_offset (N+1,) m
            defining half-spaces n_k . r_k >= b_k (linearised ground),
        glide_mask (N+1,) bool, nodes where the glide-slope cone applies.
    """

    def __init__(self, spec: ProblemSpec, n_intervals: int):
        self.spec = spec
        self.N = N = int(n_intervals)
        self._build(N)

    def _build(self, N):
        sp = self.spec
        R = cp.Variable((N + 1, 3))
        V = cp.Variable((N + 1, 3))
        Z = cp.Variable(N + 1)
        U = cp.Variable((N, 3))
        S = cp.Variable(N)

        p = {
            "r0": cp.Parameter(3), "v0": cp.Parameter(3),
            "dtau": cp.Parameter(N, nonneg=True), "dtau2": cp.Parameter(N, nonneg=True),
            "g1": cp.Parameter((N, 3)), "g2": cp.Parameter((N, 3)),
            "zlo": cp.Parameter(N + 1), "zhi": cp.Parameter(N + 1), "zdry": cp.Parameter(),
            "qa": cp.Parameter(N, nonneg=True), "qb": cp.Parameter(N), "qc": cp.Parameter(N),
            "mu2": cp.Parameter(N, nonneg=True), "mu2z": cp.Parameter(N),
            "nrm": cp.Parameter((N + 1, 3)), "off": cp.Parameter(N + 1),
            "wtan": cp.Parameter(N + 1, nonneg=True), "w": cp.Parameter(N + 1, nonneg=True),
        }
        a_z = sp.alpha * AS * TS  # dz/dtau = -a_z * sigma_hat (scaled (C3))
        rt = np.asarray(sp.r_target_m) / LS
        vt = np.asarray(sp.v_target_mps) / VS

        # Interval lengths broadcast over the three axes.
        dcol = cp.reshape(p["dtau"], (N, 1), order="C") @ np.ones((1, 3))
        d2col = cp.reshape(p["dtau2"], (N, 1), order="C") @ np.ones((1, 3))
        c = [
            R[0] == p["r0"], V[0] == p["v0"], Z[0] == 0.0,
            # (C7) exact ZOH discretisation of the double integrator.
            R[1:] == R[:-1] + cp.multiply(dcol, V[:-1]) + 0.5 * cp.multiply(d2col, U) + p["g2"],
            V[1:] == V[:-1] + cp.multiply(dcol, U) + p["g1"],
            Z[1:] == Z[:-1] - a_z * cp.multiply(p["dtau"], S),
            # (C4) relaxed magnitude constraint |u| <= sigma.
            cp.norm(U, 2, axis=1) <= S,
            # (C8) second-order lower bound and (C9) first-order upper bound.
            cp.multiply(p["qa"], cp.square(Z[:-1])) - cp.multiply(p["qb"], Z[:-1]) + p["qc"] <= S,
            S <= p["mu2"] - cp.multiply(p["mu2z"], Z[:-1]),
            # (C6) mass physically reachable, and dry-mass floor.
            Z >= p["zlo"], Z <= p["zhi"], Z[N] >= p["zdry"],
            # (C11) linearised ground half-spaces.
            cp.sum(cp.multiply(p["nrm"], R), axis=1) >= p["off"],
            # (C12) glide-slope cone on masked nodes.
            cp.multiply(p["wtan"], cp.norm(R[:, 0:2] - rt[0:2], 2, axis=1))
            <= cp.multiply(p["w"], R[:, 2] - rt[2]),
            # (C14) terminal conditions.
            R[N] == rt, V[N] == vt,
        ]
        if sp.pointing_max_deg is not None:
            # (C13) pointing cone: n . u >= cos(theta) sigma.
            n_hat = np.asarray(sp.pointing_axis, dtype=float)
            c.append(U @ n_hat >= np.cos(np.radians(sp.pointing_max_deg)) * S)

        self.vars = {"R": R, "V": V, "Z": Z, "U": U, "S": S}
        self.params = p
        # (C10) fuel = m0 (1 - exp(z_N)) is minimised by minimising sum(sigma_k dtau_k).
        self.problem = cp.Problem(cp.Minimize(p["dtau"] @ S), c)

    def node_times(self, tgo, first_interval_s=None):
        """Node times relative to the solve, s: (N+1,).

        Uniform over tgo, unless first_interval_s is given: then the first
        interval has that length (the hold time of the command that will be
        flown) and the remaining tgo - first_interval_s is split uniformly.
        """
        N = self.N
        if first_interval_s is None or N == 1:
            return tgo * np.arange(N + 1) / N
        if not 0.0 < first_interval_s < tgo:
            raise ValueError("first_interval_s must lie in (0, tgo)")
        rest = first_interval_s + (tgo - first_interval_s) * np.arange(N) / (N - 1)
        return np.concatenate([[0.0], rest])

    def _set_params(self, r0, v0, m0, t_rel, a_ext, surface_normal, surface_offset, glide_mask):
        sp, N, p = self.spec, self.N, self.params
        dtau = np.diff(t_rel) / TS
        a_hat = np.asarray(a_ext, dtype=float) / AS

        p["r0"].value = np.asarray(r0, dtype=float) / LS
        p["v0"].value = np.asarray(v0, dtype=float) / VS
        p["dtau"].value = dtau
        p["dtau2"].value = dtau**2
        p["g1"].value = dtau[:, None] * a_hat
        p["g2"].value = 0.5 * dtau[:, None] ** 2 * a_hat

        # (C6) mass envelope: lowest reachable mass (always at max thrust) and highest
        # (always at min thrust), both floored at dry mass so ln() stays defined.
        m_lo = np.maximum(m0 - sp.alpha * sp.max_thrust_N * t_rel, sp.dry_mass_kg)
        m_hi = np.maximum(m0 - sp.alpha * sp.min_thrust_N * t_rel, sp.dry_mass_kg)
        z_ref = np.log(m_lo / m0)  # linearisation point z0(t) of (C8), (C9)
        p["zlo"].value = z_ref
        p["zhi"].value = np.log(m_hi / m0)
        p["zdry"].value = np.log(sp.dry_mass_kg / m0)

        # Bounds on sigma in scaled units: rho/m0 * exp(-z), linearised about z_ref.
        zk = z_ref[:-1]
        mu1 = sp.min_thrust_N / m0 * np.exp(-zk) / AS
        mu2 = sp.max_thrust_N / m0 * np.exp(-zk) / AS
        p["qa"].value = 0.5 * mu1
        p["qb"].value = mu1 * (1.0 + zk)
        p["qc"].value = mu1 * (1.0 + zk + 0.5 * zk**2)
        p["mu2"].value = mu2 * (1.0 + zk)
        p["mu2z"].value = mu2

        p["nrm"].value = np.asarray(surface_normal, dtype=float)
        p["off"].value = np.asarray(surface_offset, dtype=float) / LS
        w = np.asarray(glide_mask, dtype=float)
        p["w"].value = w
        p["wtan"].value = w * np.tan(np.radians(sp.glide_slope_deg))

    def solve(self, r0, v0, m0, t0, t_rel, a_ext, surface_normal, surface_offset, glide_mask):
        """Solve once. Returns a Plan (check plan.ok). Inputs documented on the class."""
        self._set_params(r0, v0, m0, t_rel, a_ext, surface_normal, surface_offset, glide_mask)
        try:
            # SCIPY canonicalisation backend: the default C++ backend does not support
            # this parameterised problem and would warn on every solve before falling back.
            self.problem.solve(solver=SOLVER, canon_backend=cp.SCIPY_CANON_BACKEND, **SOLVER_OPTS)
            status = self.problem.status
        except cp.SolverError as exc:  # counted as a failure by the caller
            status = f"solver_error: {exc}"
        solve_time = self.problem.solver_stats.solve_time if self.problem.solver_stats else np.nan
        solve_time = np.nan if solve_time is None else solve_time
        if status != cp.OPTIMAL:
            return _failed_plan(status, solve_time)

        x = self.vars
        m = m0 * np.exp(x["Z"].value)
        return Plan(
            t=t0 + t_rel,
            r=x["R"].value * LS,
            v=x["V"].value * VS,
            m=m,
            u=x["U"].value * AS,
            sigma=x["S"].value * AS,
            fuel_kg=float(m[0] - m[-1]),
            status=status,
            solve_time_s=float(solve_time),
        )


def _failed_plan(status, solve_time):
    empty = np.zeros((0, 3))
    return Plan(np.zeros(0), empty, empty, np.zeros(0), empty, np.zeros(0), np.inf, status,
                float(solve_time))
