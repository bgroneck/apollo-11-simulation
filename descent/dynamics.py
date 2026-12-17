"""3-DOF translational point-mass dynamics and a fixed-step RK4 integrator.

Frame: landing-site-fixed frame L (see docs/CONVENTIONS.md): origin at the
landing site on the surface, x downrange, y crossrange, z up at the site.
Non-thrust accelerations come from a gravity model (descent/gravity.py); the
baseline is a spherical Moon with rotating-frame terms.

State vector (shape (7,)):
    [x, y, z, vx, vy, vz, m]
    position in m (frame L), velocity in m/s (frame L), mass in kg.
"""

import numpy as np

# Standard gravity used to convert Isp (s) to effective exhaust velocity (m/s).
# Defined constant (CGPM 1901). [UNVERIFIED: from model knowledge]
G0_STANDARD = 9.80665  # m/s^2

STATE_DIM = 7


def uniform_gravity(g_mps2):
    """Gravity vector for a uniform field pointing along -z.

    Input: g_mps2, gravity magnitude in m/s^2 (positive).
    Output: (3,) gravity acceleration in m/s^2, frame L.
    """
    return np.array([0.0, 0.0, -float(g_mps2)])


def mass_flow_rate(thrust_magnitude_N, isp_s):
    """Propellant mass flow rate in kg/s (positive) for a thrust magnitude in N and Isp in s."""
    return thrust_magnitude_N / (isp_s * G0_STANDARD)


def derivatives(state, thrust_N, gravity, isp_s, dry_mass_kg=0.0):
    """Time derivative of the state.

    Inputs:
        state: (7,) [r (m), v (m/s), m (kg)], frame L.
        thrust_N: (3,) applied thrust vector in N, frame L.
        gravity: a gravity model with acceleration(r, v) (descent/gravity.py),
            or a constant (3,) acceleration vector in m/s^2, frame L.
        isp_s: specific impulse in s.
        dry_mass_kg: mass at which usable propellant is exhausted; at or below
            it the engine produces no thrust and no mass flow.
    Output: (7,) [v (m/s), a (m/s^2), mdot (kg/s)].
    """
    r = state[0:3]
    v = state[3:6]
    m = state[6]
    g = gravity.acceleration(r, v) if hasattr(gravity, "acceleration") else gravity
    thrust = np.asarray(thrust_N, dtype=float)
    if m <= dry_mass_kg:
        thrust = np.zeros(3)
    accel = thrust / m + g
    mdot = -mass_flow_rate(np.linalg.norm(thrust), isp_s)
    return np.concatenate([v, accel, [mdot]])


def rk4_step(f, t, x, h):
    """One classical fourth-order Runge-Kutta step.

    Inputs: f(t, x) -> dx/dt; t in s; x state array; h step in s.
    Output: state at t + h.
    """
    k1 = f(t, x)
    k2 = f(t + 0.5 * h, x + 0.5 * h * k1)
    k3 = f(t + 0.5 * h, x + 0.5 * h * k2)
    k4 = f(t + h, x + h * k3)
    return x + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)


def propagate(f, t0, x0, h, n_steps):
    """Apply rk4_step n_steps times with fixed step h (s). Returns the final state."""
    x = np.array(x0, dtype=float)
    t = t0
    for _ in range(n_steps):
        x = rk4_step(f, t, x, h)
        t += h
    return x
