"""Fixed-step RK4 propagation with zero-order-hold thrust and stop events.

State vector (7,): [r (m), v (m/s), m (kg)] in the force model's inertial
frame (ECI or MCI). Time is GET in s.

Equations of motion (docs/CONVENTIONS.md, "Mission equations of motion"):

    dr/dt = v
    dv/dt = a_grav(t, r, v) + a_extra(t, x) + T / m
    dm/dt = -|T| / (Isp g0)

T (N) and Isp (s) come from a controller called every `guidance_period_s`
and held constant until the next call (zero-order hold). `a_extra` is an
optional extra acceleration (e.g. aerodynamic forces in entry) evaluated
inside every RK4 stage.

Backward propagation (t_end < t0) is allowed for coasts only (no
controller); the step is then -step_s.

Stopping: an optional event function g(t, x) -> float stops the run at the
first step where g changes sign from positive to non-positive; the step is
shortened by bisection until the bracket is below `event_tol_s`, so the last
sample lies on the event to that tolerance. Otherwise the run stops at t_end.
"""

import time
from dataclasses import dataclass, field

import numpy as np

from mission.constants import G0

_NO_THRUST = (np.zeros(3), 1.0)


def rk4_step(f, t, x, h):
    """One classical RK4 step of dx/dt = f(t, x) from t to t + h."""
    k1 = f(t, x)
    k2 = f(t + 0.5 * h, x + 0.5 * h * k1)
    k3 = f(t + 0.5 * h, x + 0.5 * h * k2)
    k4 = f(t + h, x + h * k3)
    return x + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)


def make_rhs(force_model, thrust_N, isp_s, extra_accel=None):
    """Right-hand side f(t, x) for constant thrust (N, inertial frame) and Isp (s)."""
    thrust = np.asarray(thrust_N, dtype=float)
    tmag = float(np.linalg.norm(thrust))
    mdot = -tmag / (isp_s * G0) if tmag > 0.0 else 0.0

    def f(t, x):
        r, v, m = x[0:3], x[3:6], x[6]
        a = force_model.acceleration(t, r, v)
        if tmag > 0.0:
            a = a + thrust / m
        if extra_accel is not None:
            a = a + extra_accel(t, x)
        return np.concatenate([v, a, [mdot]])

    return f


@dataclass
class Propagation:
    """Result of propagate().

    t: (N,) GET s. states: (N, 7) [r m, v m/s, m kg] in `frame`.
    thrust: (N-1, 3) N applied over [t[i], t[i+1]]. isp: (N-1,) s.
    update_times: (K,) GET s of controller calls. compute_times: (K,) s wall clock.
    stop: "event" or "t_end". frame: "ECI" or "MCI".
    """

    t: np.ndarray
    states: np.ndarray
    thrust: np.ndarray
    isp: np.ndarray
    update_times: np.ndarray
    compute_times: np.ndarray
    stop: str
    frame: str
    info: dict = field(default_factory=dict)


def _bisect_event(f, t, x, h, event, tol):
    lo, hi = 0.0, h
    x_hi = rk4_step(f, t, x, hi)
    while abs(hi - lo) > tol:
        mid = 0.5 * (lo + hi)
        x_mid = rk4_step(f, t, x, mid)
        if event(t + mid, x_mid) <= 0.0:
            hi, x_hi = mid, x_mid
        else:
            lo = mid
    return hi, x_hi


def propagate(force_model, t0, x0, t_end, step_s, controller=None, guidance_period_s=None,
              extra_accel=None, event=None, event_tol_s=1e-6, record_every=1):
    """Integrate the mission equations of motion with fixed-step RK4.

    Inputs:
        force_model: object with acceleration(t, r, v) and attribute frame.
        t0, t_end: GET s (t_end < t0 propagates backwards; coasts only).
        x0: (7,) initial state [m, m/s, kg].
        step_s: RK4 step, s.
        controller: optional callable (t, x) -> (thrust (3,) N, isp_s) or None
            for no thrust. Called every guidance_period_s (an integer multiple
            of step_s; default = step_s).
        extra_accel: optional callable (t, x) -> (3,) m/s^2.
        event: optional callable (t, x) -> float; stop when it crosses to <= 0.
        record_every: keep every n-th step in the output (the last state is
            always kept). Use > 1 for long coasts.
    Output: Propagation.
    """
    if t_end == t0:
        raise ValueError("t_end must differ from t0")
    direction = 1.0 if t_end > t0 else -1.0
    if direction < 0 and controller is not None:
        raise ValueError("backward propagation is only supported for coasts")
    period = step_s if guidance_period_s is None else guidance_period_s
    n_sub = int(round(period / step_s))
    if n_sub < 1 or abs(n_sub * step_s - period) > 1e-9 * period:
        raise ValueError("guidance_period_s must be an integer multiple of step_s")
    x = np.array(x0, dtype=float)
    if event is not None and event(t0, x) <= 0.0:
        raise ValueError("event function is already non-positive at t0")

    ts, xs, thr, isps = [t0], [x.copy()], [], []
    upd_t, upd_c = [], []
    stop = "t_end"
    thrust, isp = _NO_THRUST
    f = make_rhs(force_model, thrust, isp, extra_accel)
    k = 0
    t = t0
    while direction * (t_end - t) > 1e-9:
        if controller is not None and k % n_sub == 0:
            start = time.perf_counter()
            cmd = controller(t, x.copy())
            upd_c.append(time.perf_counter() - start)
            upd_t.append(t)
            thrust, isp = _NO_THRUST if cmd is None else (np.asarray(cmd[0], dtype=float), float(cmd[1]))
            f = make_rhs(force_model, thrust, isp, extra_accel)
        h = direction * min(step_s, abs(t_end - t))
        x_new = rk4_step(f, t, x, h)
        if event is not None and event(t + h, x_new) <= 0.0:
            h, x_new = _bisect_event(f, t, x, h, event, event_tol_s)
            stop = "event"
        k += 1
        full = abs(h) == step_s and stop != "event"
        t = t0 + direction * k * step_s if full else t + h
        x = x_new
        if k % record_every == 0 or stop == "event" or direction * (t_end - t) <= 1e-9:
            ts.append(t)
            xs.append(x.copy())
            thr.append(thrust.copy())
            isps.append(isp)
        if stop == "event":
            break

    return Propagation(np.array(ts), np.array(xs), np.array(thr).reshape(-1, 3), np.array(isps),
                       np.array(upd_t), np.array(upd_c), stop, force_model.frame)


def coast(force_model, t0, x0, t_end, step_s, **kw):
    """Unpowered propagation (convenience wrapper of propagate without a controller)."""
    return propagate(force_model, t0, x0, t_end, step_s, controller=None, **kw)
