# Conventions

These conventions apply to every module, test, and document in this repository.
Later phases (Apollo guidance, convex guidance, report) must follow them or state
the transformation they use.

## Units

SI everywhere internally: m, s, kg, N, m/s, m/s^2. Angles are stored in degrees
only in scenario files and metric names that say `_deg`; computations use
radians. Isp is in seconds and converted with standard gravity
`G0_STANDARD = 9.80665 m/s^2` (`descent/dynamics.py`).

## Frame L (landing-site-fixed)

- Origin: the landing target on the surface.
- `x`: downrange, horizontal, in the direction of the vehicle's initial
  horizontal velocity (the vehicle starts at negative `x` and flies toward +x).
- `y`: crossrange, horizontal, completing a right-handed set (`y = z × x`).
- `z`: up, along the local vertical at the landing site.
- The surface is the plane `z = ground_z_m` (0 in the nominal scenario).
- Gravity (baseline model): constant vector `g = (0, 0, -g_moon)`.
- The frame is treated as inertial (flat, non-rotating Moon; see ASSUMPTIONS.md).

## State and control

- State `x = [x, y, z, vx, vy, vz, m]` (shape (7,)): position m, velocity m/s,
  mass kg, all in frame L.
- Control: thrust vector `T` in N, frame L. The thrust acts on the vehicle in
  the direction of `T` (it is the force, not the exhaust direction).
- Throttle = `|T| / max_thrust_N`, dimensionless.

## Equations of motion

```
dr/dt = v
dv/dt = T/m + g
dm/dt = -|T| / (Isp * g0)
```

When `m <= dry_mass_kg` (usable propellant exhausted) the engine produces no
thrust and no mass flow.

## Integration and guidance timing

- Integrator: classical fixed-step RK4 (`descent/dynamics.py:rk4_step`).
  Step size `integration_step_s` is set per scenario (0.1 s nominal).
- Guidance: called every `guidance_period_s` (2.0 s nominal), which must be
  an integer multiple of the RK4 step. The command is held constant between
  updates (zero-order hold), so the RK4 right-hand side is smooth within each
  step.
- Vehicle limits: the simulator passes each command through
  `Vehicle.applied_thrust`: magnitude clipped to `[min_throttle, 1] * max_thrust_N`
  (direction kept; a zero command becomes minimum thrust along +z), then
  multiplied by `thrust_scale`. The forbidden throttle band is not enforced by
  the simulator; metrics report time spent in it.
- Touchdown: when a step would take `z` below the ground plane, the step is
  shortened by bisection (bracket below 1e-9 s) so the final state lies on the
  ground. Otherwise the run stops at `t_max_s`.

## Guidance interface

```python
class Guidance:
    def command(self, t, state) -> thrust_vector: ...   # t in s, state (7,), returns (3,) N, frame L
    def reset(self): ...                                  # optional, called once before a run
```

## Metric definitions (`descent/metrics.py`)

| Metric | Definition | Unit |
|---|---|---|
| `propellant_used_kg` | initial mass minus final mass | kg |
| `propellant_remaining_kg` | final mass minus dry mass | kg |
| `terminal_position_error_m` | `‖r_f − r_target‖` | m |
| `terminal_velocity_error_mps` | `‖v_f − v_target‖` | m/s |
| `touchdown_vertical_speed_mps` | `−vz_f` (positive = descending) | m/s |
| `touchdown_horizontal_speed_mps` | `‖(vx_f, vy_f)‖` | m/s |
| `min_glide_slope_margin_m` | min over the trajectory of `(z − z_t) − tan(γ)·ρ`, with `ρ` the horizontal distance to the target and `γ` the scenario glide-slope angle; negative means outside the cone. It tends to `−tan(γ)·(horizontal miss)` at touchdown. | m |
| `thrust_above_max_count`, `thrust_below_min_count` | guidance updates whose commanded `|T|` is outside the bounds by more than a relative 1e-6 | count |
| `thrust_worst_violation_N` | largest distance of a violating command outside the bounds | N |
| `forbidden_band_time_s` | time with the throttle setting (limited command) strictly inside the forbidden band | s |
| `time_of_flight_s` | final time minus initial time | s |
| `guidance_compute_mean_s`, `_max_s` | wall-clock time per `command()` call (`time.perf_counter`) | s |

"Final" means the last simulated state: touchdown if `landed` is true,
otherwise the state at `t_max_s`.

## Randomness

All randomness must go through an explicit `numpy.random.Generator`. Monte
Carlo trial seeds are derived from a base seed and the trial index and are
logged. (Phase 1 has no random components.)
