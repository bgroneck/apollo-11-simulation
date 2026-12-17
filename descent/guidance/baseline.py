"""Trivial baseline guidance: constant-deceleration velocity field plus a velocity loop.

This is not an Apollo or optimal law. It exists so the pipeline runs end to end
and to give a simple reference point. Design, in local curvilinear terms
(surface distance s to the target along the ground, height h above the
target's altitude, local vertical u at the vehicle, local-horizontal unit
vector e toward the target):

1. Reference velocity points "straight at" the target in the (s, h) plane,
   with the speed that would bring the vehicle to rest there under a
   constant deceleration a_ref:
       D = sqrt(s^2 + h^2),  w = (s e - h u) / D
       v_ref = sqrt(2 a_ref D) w                      (from v^2 = 2 a D)
   Using (s, h) instead of the Cartesian line of sight keeps the reference
   above the surface: on a sphere the straight chord from PDI to the site
   passes below ground.
2. A minimum descent rate keeps the vehicle moving down so touchdown happens
   in finite time: the component of v_ref along u is at most -v_floor.
3. Desired acceleration: feedforward of the reference deceleration plus a
   first-order velocity loop with time constant tau_v:
       a_des = -a_ref k w + (v_ref - v) / tau_v,   k = clip((v . w) / |v_ref|, 0, 1)
   The feedforward is the deceleration the vehicle would have if it were
   moving along the reference; k scales it by how far that is true. Without
   k, a vehicle at rest near the target settles where the feedforward
   (pushing up) balances the loop (pushing down), and hovers until the
   propellant runs out: with a_ref = 2 m/s^2 and tau_v = 5 s that hover is
   at about 6 m.
4. Thrust = m (a_des - a_grav(r, v)), with a_grav from the same gravity model
   the simulator uses. If that exceeds max thrust, the component along u is
   kept (clipped to max thrust) and the horizontal part is scaled into the
   remaining magnitude. Without this vertical priority a saturated command
   trades altitude for braking and the vehicle hits the ground far uprange.

The target velocity is assumed zero (rest at the target).
"""

import numpy as np

from descent.gravity import UniformGravity

# Tuning used for the reported baseline runs. Chosen by a coarse grid on
# lm_pdi_nominal (spherical Moon): tau_v in {3, 5, 10} s x v_floor in
# {0.5, 1, 2} m/s with a_ref fixed; the pair with the smallest touchdown
# speeds that did not run out of propellant was kept (tau_v = 10 s with
# v_floor 0.5 and 1.0 m/s tied; the smaller floor was taken). See
# docs/ASSUMPTIONS.md.
BASELINE_TUNING = {
    "a_ref_mps2": 2.0,   # reference deceleration, below the initial max thrust/mass (~2.98 m/s^2)
    "tau_v_s": 10.0,     # velocity-loop time constant
    "v_floor_mps": 0.5,  # minimum descent rate near the target
}


class VelocityFieldGuidance:
    """Baseline law. Parameters (SI, frame L): r_target_m (3,); gravity, a
    model from descent/gravity.py or a (3,) constant vector; a_ref_mps2
    reference deceleration; tau_v_s velocity-loop time constant; v_floor_mps
    minimum descent rate; max_thrust_N for the vertical-priority limit."""

    def __init__(self, r_target_m, gravity, a_ref_mps2, tau_v_s, v_floor_mps, max_thrust_N):
        self.r_target = np.asarray(r_target_m, dtype=float)
        self.gravity = gravity if hasattr(gravity, "acceleration") else UniformGravity(gravity)
        self.a_ref = float(a_ref_mps2)
        self.tau_v = float(tau_v_s)
        self.v_floor = float(v_floor_mps)
        self.max_thrust = float(max_thrust_N)

    def reference_velocity(self, r):
        """Reference velocity (m/s), unscaled feedforward acceleration (m/s^2), and local up at r (m)."""
        grav = self.gravity
        up = grav.local_up(r)
        d = self.r_target - r
        horizontal = d - (d @ up) * up
        norm_h = np.linalg.norm(horizontal)
        e = horizontal / norm_h if norm_h > 1e-9 else np.zeros(3)
        s = grav.surface_distance(r, self.r_target)
        h = grav.altitude(r) - grav.altitude(self.r_target)
        dist = np.hypot(s, h)
        if dist < 1e-6:
            v_ref, a_ff = np.zeros(3), np.zeros(3)
        else:
            w = (s * e - h * up) / dist
            v_ref = np.sqrt(2.0 * self.a_ref * dist) * w
            a_ff = -self.a_ref * w
        v_up = v_ref @ up
        if v_up > -self.v_floor:
            v_ref = v_ref + (-self.v_floor - v_up) * up
        return v_ref, a_ff, up

    def command(self, t, state):
        """Commanded thrust vector, N, frame L. t (s) is unused; state is (7,)."""
        r, v, m = state[0:3], state[3:6], state[6]
        v_ref, a_ff, up = self.reference_velocity(r)
        speed_ref = np.linalg.norm(v_ref)
        if speed_ref > 0.0:
            along = (v @ v_ref) / speed_ref**2  # (v . w) / |v_ref| when v_ref is along w
            a_ff = a_ff * np.clip(along, 0.0, 1.0)
        a_des = a_ff + (v_ref - v) / self.tau_v
        thrust = m * (a_des - self.gravity.acceleration(r, v))
        return vertical_priority_limit(thrust, self.max_thrust, up)


def vertical_priority_limit(thrust_N, max_thrust_N, up=(0.0, 0.0, 1.0)):
    """Limit |thrust| to max_thrust_N, keeping the component along unit vector up first. N, frame L."""
    thrust = np.asarray(thrust_N, dtype=float)
    if np.linalg.norm(thrust) <= max_thrust_N:
        return thrust.copy()
    up = np.asarray(up, dtype=float)
    vertical = np.clip(thrust @ up, -max_thrust_N, max_thrust_N)
    horizontal = thrust - (thrust @ up) * up
    room = np.sqrt(max(max_thrust_N**2 - vertical**2, 0.0))
    norm_h = np.linalg.norm(horizontal)
    if norm_h > room:
        horizontal *= room / norm_h
    return vertical * up + horizontal


def baseline_from_scenario(scenario, tuning=None):
    """VelocityFieldGuidance configured for a Scenario (BASELINE_TUNING by default)."""
    return VelocityFieldGuidance(
        scenario.r_target_m, scenario.gravity_model,
        max_thrust_N=scenario.vehicle.max_thrust_N, **(tuning or BASELINE_TUNING),
    )
