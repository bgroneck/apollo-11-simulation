"""Trivial baseline guidance: constant-deceleration velocity field plus a velocity loop.

This is not an Apollo or optimal law. It exists so the pipeline runs end to end
and to give a simple reference point. Design:

1. Reference velocity points at the target with the speed that would bring
   the vehicle to rest there under a constant deceleration a_ref:
       d = r_target - r,  R = |d|,  u = d / R
       v_ref = sqrt(2 a_ref R) u                      (from v^2 = 2 a R)
2. A minimum descent rate keeps the vehicle moving down so touchdown happens
   in finite time:  v_ref_z = min(v_ref_z, -v_floor).
3. Desired acceleration: feedforward of the reference deceleration plus a
   first-order velocity loop with time constant tau_v:
       a_des = -a_ref u + (v_ref - v) / tau_v
4. Thrust = m (a_des - g). If that exceeds max thrust, the vertical
   component is kept (clipped to max thrust) and the horizontal component is
   scaled into the remaining magnitude. Without this vertical priority a
   saturated command trades altitude for braking and the vehicle hits the
   ground far uprange.

The target velocity is assumed zero (rest at the target); a nonzero target
velocity is not used by this law.
"""

import numpy as np

# Tuning used for the reported baseline runs. Chosen by a coarse grid on
# lm_pdi_nominal: tau_v in {3, 5, 10} s x v_floor in {0.5, 1, 2} m/s with
# a_ref fixed; the pair with the smallest touchdown speeds that did not run
# out of propellant was kept. See docs/ASSUMPTIONS.md.
BASELINE_TUNING = {
    "a_ref_mps2": 2.0,   # reference deceleration, below the initial max thrust/mass (~2.98 m/s^2)
    "tau_v_s": 5.0,      # velocity-loop time constant
    "v_floor_mps": 0.5,  # minimum descent rate near the target
}


class VelocityFieldGuidance:
    """Baseline law. Parameters (SI): r_target_m (3,), gravity_mps2 (3,),
    a_ref_mps2 reference deceleration, tau_v_s velocity-loop time constant,
    v_floor_mps minimum descent rate, max_thrust_N for the vertical-priority
    limit. Frame L."""

    def __init__(self, r_target_m, gravity_mps2, a_ref_mps2, tau_v_s, v_floor_mps, max_thrust_N):
        self.max_thrust = float(max_thrust_N)
        self.r_target = np.asarray(r_target_m, dtype=float)
        self.g = np.asarray(gravity_mps2, dtype=float)
        self.a_ref = float(a_ref_mps2)
        self.tau_v = float(tau_v_s)
        self.v_floor = float(v_floor_mps)

    def reference_velocity(self, r):
        """Reference velocity (m/s) and feedforward acceleration (m/s^2) at position r (m)."""
        d = self.r_target - r
        dist = np.linalg.norm(d)
        if dist < 1e-6:
            v_ref, a_ff = np.zeros(3), np.zeros(3)
        else:
            u = d / dist
            v_ref = np.sqrt(2.0 * self.a_ref * dist) * u
            a_ff = -self.a_ref * u
        v_ref[2] = min(v_ref[2], -self.v_floor)
        return v_ref, a_ff

    def command(self, t, state):
        """Commanded thrust vector, N, frame L. t (s) is unused; state is (7,)."""
        r, v, m = state[0:3], state[3:6], state[6]
        v_ref, a_ff = self.reference_velocity(r)
        a_des = a_ff + (v_ref - v) / self.tau_v
        return vertical_priority_limit(m * (a_des - self.g), self.max_thrust)


def vertical_priority_limit(thrust_N, max_thrust_N):
    """Limit |thrust| to max_thrust_N, keeping the z component first. N, frame L."""
    thrust = np.array(thrust_N, dtype=float)
    if np.linalg.norm(thrust) <= max_thrust_N:
        return thrust
    thrust[2] = np.clip(thrust[2], -max_thrust_N, max_thrust_N)
    horizontal = np.hypot(thrust[0], thrust[1])
    room = np.sqrt(max(max_thrust_N**2 - thrust[2] ** 2, 0.0))
    if horizontal > room:
        thrust[0:2] *= room / horizontal
    return thrust


def baseline_from_scenario(scenario, tuning=None):
    """VelocityFieldGuidance configured for a Scenario (BASELINE_TUNING by default)."""
    return VelocityFieldGuidance(
        scenario.r_target_m, scenario.gravity_mps2,
        max_thrust_N=scenario.vehicle.max_thrust_N, **(tuning or BASELINE_TUNING),
    )
