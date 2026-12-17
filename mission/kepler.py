"""Two-body (conic) tools: invariants, elements, Kepler propagation, Lambert, SOI patching.

Units: m, s, rad. Vectors are in any inertial frame centred on the attracting
body; mu in m^3/s^2.

References for the standard formulas (all [UNVERIFIED: from model
knowledge]): universal-variable Kepler propagation and the universal-variable
Lambert solver as in Curtis, "Orbital Mechanics for Engineering Students",
Algorithms 3.3/3.4 and 5.2; Stumpff functions; the Laplace sphere of
influence r_SOI = a (m/M)^(2/5). The tests check them against independent
numerical propagation instead of relying on the references.
"""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq

from mission.constants import MU_EARTH, MU_MOON
from mission.ephemeris import moon_state

# Laplace sphere of influence of the Moon, with the Moon's mean distance
# 384,400 km [UNVERIFIED: from model knowledge]: about 66,200 km.
MOON_MEAN_DISTANCE = 384.4e6
R_SOI_MOON = MOON_MEAN_DISTANCE * (MU_MOON / MU_EARTH) ** 0.4


# ---------------------------------------------------------------- invariants

def specific_energy(r, v, mu):
    """Two-body specific orbital energy v^2/2 - mu/r, J/kg."""
    return 0.5 * (v @ v) - mu / np.linalg.norm(r)


def angular_momentum(r, v):
    """Specific angular momentum vector r x v, m^2/s."""
    return np.cross(r, v)


def apsides(r, v, mu):
    """(periapsis radius, apoapsis radius) in m; apoapsis is inf for e >= 1."""
    h = np.linalg.norm(np.cross(r, v))
    e = np.linalg.norm(eccentricity_vector(r, v, mu))
    p = h * h / mu
    rp = p / (1.0 + e)
    ra = p / (1.0 - e) if e < 1.0 else np.inf
    return rp, ra


def eccentricity_vector(r, v, mu):
    """Eccentricity vector ((v x h) / mu - r / |r|)."""
    return np.cross(v, np.cross(r, v)) / mu - r / np.linalg.norm(r)


@dataclass(frozen=True)
class Elements:
    """Classical elements: a (m, negative for hyperbolas), e, i, raan, argp, nu (rad)."""

    a: float
    e: float
    i: float
    raan: float
    argp: float
    nu: float


def elements_from_state(r, v, mu):
    """Classical elements from (r, v). For circular or equatorial orbits the
    undefined angles are set to 0 and the position angle is carried by nu."""
    h = np.cross(r, v)
    hn = np.linalg.norm(h)
    evec = eccentricity_vector(r, v, mu)
    e = float(np.linalg.norm(evec))
    energy = specific_energy(r, v, mu)
    a = -mu / (2.0 * energy) if abs(energy) > 1e-12 else np.inf
    i = float(np.arccos(np.clip(h[2] / hn, -1.0, 1.0)))
    node = np.cross([0.0, 0.0, 1.0], h)
    nn = np.linalg.norm(node)
    eps = 1e-10
    raan = float(np.arctan2(node[1], node[0]) % (2 * np.pi)) if nn > eps * hn else 0.0
    nhat = node / nn if nn > eps * hn else np.array([1.0, 0.0, 0.0])
    if e > eps:
        argp = float(np.arctan2(np.cross(nhat, evec) @ (h / hn), nhat @ evec) % (2 * np.pi))
        nu = float(np.arctan2(np.cross(evec, r) @ (h / hn), evec @ r) % (2 * np.pi))
    else:
        argp = 0.0
        nu = float(np.arctan2(np.cross(nhat, r) @ (h / hn), nhat @ r) % (2 * np.pi))
    return Elements(float(a), e, i, raan, argp, nu)


def state_from_elements(el, mu):
    """(r, v) from classical elements (inverse of elements_from_state)."""
    p = el.a * (1.0 - el.e**2)
    r_pf = p / (1.0 + el.e * np.cos(el.nu)) * np.array([np.cos(el.nu), np.sin(el.nu), 0.0])
    v_pf = np.sqrt(mu / p) * np.array([-np.sin(el.nu), el.e + np.cos(el.nu), 0.0])
    cO, sO = np.cos(el.raan), np.sin(el.raan)
    ci, si = np.cos(el.i), np.sin(el.i)
    cw, sw = np.cos(el.argp), np.sin(el.argp)
    Q = np.array([
        [cO * cw - sO * sw * ci, -cO * sw - sO * cw * ci, sO * si],
        [sO * cw + cO * sw * ci, -sO * sw + cO * cw * ci, -cO * si],
        [sw * si, cw * si, ci]])
    return Q @ r_pf, Q @ v_pf


# ---------------------------------------------------------------- Kepler propagation

def stumpff_c(z):
    if z > 1e-6:
        return (1.0 - np.cos(np.sqrt(z))) / z
    if z < -1e-6:
        return (np.cosh(np.sqrt(-z)) - 1.0) / (-z)
    return 0.5 - z / 24.0 + z * z / 720.0


def stumpff_s(z):
    if z > 1e-6:
        sz = np.sqrt(z)
        return (sz - np.sin(sz)) / sz**3
    if z < -1e-6:
        sz = np.sqrt(-z)
        return (np.sinh(sz) - sz) / sz**3
    return 1.0 / 6.0 - z / 120.0 + z * z / 5040.0


def kepler_propagate(r0, v0, dt, mu, tol=1e-12, max_iter=100):
    """Two-body state after dt (s, may be negative) by the universal-variable method."""
    r0 = np.asarray(r0, dtype=float)
    v0 = np.asarray(v0, dtype=float)
    if dt == 0.0:
        return r0.copy(), v0.copy()
    rn = np.linalg.norm(r0)
    vr = r0 @ v0 / rn
    alpha = 2.0 / rn - (v0 @ v0) / mu
    smu = np.sqrt(mu)
    chi = smu * abs(alpha) * dt if alpha > 1e-12 else smu * dt / rn
    for _ in range(max_iter):
        z = alpha * chi * chi
        C, S = stumpff_c(z), stumpff_s(z)
        F = rn * vr / smu * chi * chi * C + (1.0 - alpha * rn) * chi**3 * S + rn * chi - smu * dt
        dF = rn * vr / smu * chi * (1.0 - z * S) + (1.0 - alpha * rn) * chi * chi * C + rn
        step = F / dF
        chi -= step
        if abs(step) < tol * max(1.0, abs(chi)):
            break
    else:
        raise RuntimeError("kepler_propagate did not converge")
    z = alpha * chi * chi
    C, S = stumpff_c(z), stumpff_s(z)
    f = 1.0 - chi * chi / rn * C
    g = dt - chi**3 * S / smu
    r = f * r0 + g * v0
    r1 = np.linalg.norm(r)
    fdot = smu / (r1 * rn) * (alpha * chi**3 * S - chi)
    gdot = 1.0 - chi * chi / r1 * C
    return r, fdot * r0 + gdot * v0


# ---------------------------------------------------------------- Lambert

def lambert(r1, r2, tof, mu, normal=None):
    """Single-revolution Lambert problem (universal variables).

    Inputs: r1, r2 (m), time of flight tof (s), mu; normal: reference
    direction for the transfer's angular momentum (default +z): the transfer
    angle is taken < 180 deg if (r1 x r2) . normal >= 0, else > 180 deg.
    Output: (v1, v2) in m/s. Raises ValueError if no solution is bracketed.
    """
    r1 = np.asarray(r1, dtype=float)
    r2 = np.asarray(r2, dtype=float)
    n = np.array([0.0, 0.0, 1.0]) if normal is None else np.asarray(normal, dtype=float)
    m1, m2 = np.linalg.norm(r1), np.linalg.norm(r2)
    cos_d = np.clip(r1 @ r2 / (m1 * m2), -1.0, 1.0)
    dtheta = np.arccos(cos_d)
    if np.cross(r1, r2) @ n < 0.0:
        dtheta = 2.0 * np.pi - dtheta
    A = np.sin(dtheta) * np.sqrt(m1 * m2 / (1.0 - np.cos(dtheta)))
    if abs(A) < 1e-12:
        raise ValueError("Lambert transfer angle of 0 or 180 deg is degenerate")

    def y(z):
        return m1 + m2 + A * (z * stumpff_s(z) - 1.0) / np.sqrt(stumpff_c(z))

    def F(z):
        yz = y(z)
        return (yz / stumpff_c(z)) ** 1.5 * stumpff_s(z) + A * np.sqrt(yz) - np.sqrt(mu) * tof

    z_hi = (2.0 * np.pi) ** 2 * (1.0 - 1e-6)   # single revolution (C(z) > 0)
    if A > 0.0:
        # y(z) increases with z and is negative for very negative z: start
        # just above its root, where F < 0 because y = 0 there.
        z_a = -1.0
        while y(z_a) > 0.0:
            z_a *= 2.0
        z_root = brentq(y, z_a, z_hi, xtol=1e-14)
        z_lo = z_root + 1e-9 * max(1.0, abs(z_root))
        while y(z_lo) <= 0.0:
            z_lo += 1e-9 * max(1.0, abs(z_root))
    else:
        z_lo = -4.0 * np.pi**2
        for _ in range(60):
            if F(z_lo) < 0.0:
                break
            z_lo *= 2.0
        else:
            raise ValueError("Lambert: no solution bracketed")
    if F(z_hi) < 0.0:
        raise ValueError("Lambert: time of flight too long for a single revolution")
    z = brentq(F, z_lo, z_hi, xtol=1e-14, rtol=1e-14, maxiter=500)
    yz = y(z)
    f = 1.0 - yz / m1
    g = A * np.sqrt(yz / mu)
    gdot = 1.0 - yz / m2
    return (r2 - f * r1) / g, (gdot * r2 - r1) / g


# ---------------------------------------------------------------- patched conics

@dataclass
class ConicLeg:
    """One leg of a patched-conic trajectory: central body, GET span, state at the start."""

    body: str            # "earth" or "moon"
    get_start: float     # s
    get_end: float       # s
    r_start: np.ndarray  # m, body-centred, ECI axes
    v_start: np.ndarray  # m/s


def patched_conic(get0, r_eci, v_eci, get_end, check_step_s=600.0, r_soi=R_SOI_MOON, tol_s=1e-3):
    """Propagate with patched conics: geocentric outside the Moon's SOI, selenocentric inside.

    The SOI boundary is |r - r_moon(t)| = r_soi with the ephemeris Moon; a
    crossing is located by bisection between check points `check_step_s`
    apart (to tol_s). At a crossing the state is translated with the Moon's
    ephemeris state (no other change). Used as a cross-check of the n-body
    coast (docs/ASSUMPTIONS.md M3).
    Output: (list of ConicLeg, final r_eci, final v_eci).
    """
    def inside(t, r, v, body):
        rel = r if body == "moon" else r - moon_state(t)[0]
        return np.linalg.norm(rel) < r_soi

    body = "moon" if np.linalg.norm(r_eci - moon_state(get0)[0]) < r_soi else "earth"
    mu = {"earth": MU_EARTH, "moon": MU_MOON}
    if body == "moon":
        rm, vm = moon_state(get0)
        r, v = r_eci - rm, v_eci - vm
    else:
        r, v = np.array(r_eci, dtype=float), np.array(v_eci, dtype=float)
    legs = []
    t_leg, r_leg, v_leg = get0, r.copy(), v.copy()
    t = get0
    while t < get_end:
        t_next = min(t + check_step_s, get_end)
        r_n, v_n = kepler_propagate(r_leg, v_leg, t_next - t_leg, mu[body])
        now_in = inside(t_next, r_n, v_n, body)
        was_in = body == "moon"
        if now_in != was_in:
            lo, hi = t, t_next
            while hi - lo > tol_s:
                mid = 0.5 * (lo + hi)
                rm_, vm_ = kepler_propagate(r_leg, v_leg, mid - t_leg, mu[body])
                if inside(mid, rm_, vm_, body) == was_in:
                    lo = mid
                else:
                    hi = mid
            r_c, v_c = kepler_propagate(r_leg, v_leg, hi - t_leg, mu[body])
            legs.append(ConicLeg(body, t_leg, hi, r_leg, v_leg))
            mr, mv = moon_state(hi)
            if body == "earth":
                body, r_leg, v_leg = "moon", r_c - mr, v_c - mv
            else:
                body, r_leg, v_leg = "earth", r_c + mr, v_c + mv
            t_leg = t = hi
            continue
        t = t_next
    legs.append(ConicLeg(body, t_leg, get_end, r_leg, v_leg))
    r_f, v_f = kepler_propagate(r_leg, v_leg, get_end - t_leg, mu[body])
    if body == "moon":
        mr, mv = moon_state(get_end)
        r_f, v_f = r_f + mr, v_f + mv
    return legs, r_f, v_f
