"""Analytic checks of the dynamics and the RK4 integrator."""

import numpy as np
import pytest

from descent.dynamics import G0_STANDARD, derivatives, propagate, uniform_gravity

G_MOON = 1.62  # m/s^2, any positive value works for these checks
ISP = 311.0    # s


def _f(thrust, gravity, isp=ISP, dry=0.0):
    return lambda t, x: derivatives(x, thrust, gravity, isp, dry)


def constant_thrust_closed_form(x0, thrust, gravity, isp, t):
    """Closed form for a constant thrust vector with linearly decreasing mass.

    m(t) = m0 - mdot t
    v(t) = v0 + ve ln(m0/m) u + g t
    r(t) = r0 + v0 t + g t^2/2 + ve u [t - (m/mdot) ln(m0/m)]
    with ve = Isp g0, mdot = |T|/ve, u = T/|T|.
    """
    r0, v0, m0 = x0[0:3], x0[3:6], x0[6]
    ve = isp * G0_STANDARD
    mdot = np.linalg.norm(thrust) / ve
    u = thrust / np.linalg.norm(thrust)
    m = m0 - mdot * t
    log_ratio = np.log(m0 / m)
    v = v0 + ve * log_ratio * u + gravity * t
    r = r0 + v0 * t + 0.5 * gravity * t**2 + ve * u * (t - (m / mdot) * log_ratio)
    return np.concatenate([r, v, [m]])


def test_free_fall_matches_closed_form():
    g = uniform_gravity(G_MOON)
    x0 = np.array([100.0, -50.0, 15000.0, 30.0, 5.0, -10.0, 15000.0])
    t, h = 100.0, 0.1
    x = propagate(_f(np.zeros(3), g), 0.0, x0, h, int(round(t / h)))
    r_exact = x0[0:3] + x0[3:6] * t + 0.5 * g * t**2
    v_exact = x0[3:6] + g * t
    # The solution is quadratic in t, which RK4 integrates exactly up to round-off.
    np.testing.assert_allclose(x[0:3], r_exact, rtol=0, atol=1e-8)
    np.testing.assert_allclose(x[3:6], v_exact, rtol=0, atol=1e-10)
    assert x[6] == x0[6]


def test_constant_thrust_matches_rocket_equation():
    g = uniform_gravity(G_MOON)
    thrust = np.array([-30000.0, 2000.0, 25000.0])
    x0 = np.array([0.0, 0.0, 10000.0, 1500.0, 0.0, 0.0, 15000.0])
    t, h = 200.0, 0.1
    x = propagate(_f(thrust, g), 0.0, x0, h, int(round(t / h)))
    exact = constant_thrust_closed_form(x0, thrust, g, ISP, t)
    # Mass: linear in t, so exact to round-off.
    assert x[6] == pytest.approx(exact[6], abs=1e-8)
    # Delta-v magnitude along the thrust direction (rocket equation), gravity removed.
    ve = ISP * G0_STANDARD
    dv_thrust = (x[3:6] - x0[3:6] - g * t) @ (thrust / np.linalg.norm(thrust))
    assert dv_thrust == pytest.approx(ve * np.log(x0[6] / x[6]), abs=1e-8)
    np.testing.assert_allclose(x[3:6], exact[3:6], rtol=0, atol=1e-8)
    np.testing.assert_allclose(x[0:3], exact[0:3], rtol=0, atol=1e-6)


def test_rk4_fourth_order_convergence():
    """Halving the step should cut the error by ~2^4 for this smooth, non-polynomial case."""
    g = uniform_gravity(G_MOON)
    thrust = np.array([0.0, 0.0, 45000.0])
    x0 = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 15000.0])
    t_end = 240.0  # burns about 3500 kg, so ln(m0/m) is far from linear
    exact = constant_thrust_closed_form(x0, thrust, g, ISP, t_end)
    errors = []
    for h in (24.0, 12.0, 6.0, 3.0):
        x = propagate(_f(thrust, g), 0.0, x0, h, int(round(t_end / h)))
        errors.append(np.linalg.norm(x[0:6] - exact[0:6]))
    orders = np.log2(np.array(errors[:-1]) / np.array(errors[1:]))
    assert errors[-1] > 1e-9, "errors must stay above round-off for the order estimate"
    np.testing.assert_allclose(orders, 4.0, atol=0.15)


def test_no_thrust_or_mass_flow_below_dry_mass():
    g = uniform_gravity(G_MOON)
    x = np.array([0.0, 0.0, 100.0, 0.0, 0.0, 0.0, 6900.0])
    d = derivatives(x, np.array([0.0, 0.0, 40000.0]), g, ISP, dry_mass_kg=6900.0)
    np.testing.assert_array_equal(d[3:6], g)
    assert d[6] == 0.0
