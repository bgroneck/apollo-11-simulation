"""Finite-difference Newton shooting for burn and coast targeting.

Solve g(p) = 0 for a parameter vector p (e.g. burn components, ignition
time) given a residual function g (e.g. achieved minus desired perilune
altitude and inclination after an n-body coast). Each iteration forms the
Jacobian J by forward differences with per-parameter steps and takes the
Newton step from J dp = -g, solved by least squares (np.linalg.lstsq) so
that non-square or rank-deficient systems give the minimum-norm step; no
inverse is formed. A backtracking line search halves the step until the
residual norm decreases.

Convergence: every |g_i| <= tol_i (absolute, in the residual's own units).
The result records status ("converged", "max_iter", "stalled"), the
iteration count, and the residual history, so callers can count and report
non-converged solves (project rule: a non-optimal status is a failure).
"""

from dataclasses import dataclass, field

import numpy as np


@dataclass
class ShootResult:
    """p: solution (n,). residual: g(p) (m,). status: "converged" | "max_iter" | "stalled"."""

    p: np.ndarray
    residual: np.ndarray
    status: str
    iterations: int
    history: list = field(default_factory=list)

    @property
    def converged(self):
        return self.status == "converged"


def shoot(g, p0, steps, tol, max_iter=20, max_halvings=10):
    """Newton iteration on g(p) = 0 with forward-difference Jacobian.

    Inputs:
        g: callable p (n,) -> residual (m,).
        p0: initial guess (n,).
        steps: finite-difference step per parameter (n,), in parameter units.
        tol: convergence tolerance per residual (m,) or scalar.
        max_iter, max_halvings: iteration limits.
    Output: ShootResult.
    """
    p = np.array(p0, dtype=float)
    steps = np.broadcast_to(np.asarray(steps, dtype=float), p.shape)
    r = np.asarray(g(p), dtype=float)
    tol = np.broadcast_to(np.asarray(tol, dtype=float), r.shape)
    history = [float(np.linalg.norm(r / tol))]
    for it in range(1, max_iter + 1):
        if np.all(np.abs(r) <= tol):
            return ShootResult(p, r, "converged", it - 1, history)
        J = np.empty((r.size, p.size))
        for j in range(p.size):
            dp = np.zeros_like(p)
            dp[j] = steps[j]
            J[:, j] = (np.asarray(g(p + dp), dtype=float) - r) / steps[j]
        # Scale rows by the tolerances so residuals in different units weigh equally.
        delta = np.linalg.lstsq(J / tol[:, None], -r / tol, rcond=None)[0]
        lam = 1.0
        for _ in range(max_halvings + 1):
            p_try = p + lam * delta
            r_try = np.asarray(g(p_try), dtype=float)
            if np.linalg.norm(r_try / tol) < np.linalg.norm(r / tol):
                break
            lam *= 0.5
        else:
            return ShootResult(p, r, "stalled", it, history)
        p, r = p_try, r_try
        history.append(float(np.linalg.norm(r / tol)))
    status = "converged" if np.all(np.abs(r) <= tol) else "max_iter"
    return ShootResult(p, r, status, max_iter, history)
