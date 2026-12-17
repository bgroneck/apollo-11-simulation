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
- `z`: up, along the local vertical at the landing site.
- `x`: downrange, horizontal at the site, along the approach direction
  (azimuth `approach_azimuth_deg`, clockwise from north). The vehicle starts
  uprange (negative `x`) and flies toward +x.
- `y`: crossrange, completing a right-handed set (`y = z × x`).
- The Moon is a sphere of radius `R` centred at `c = (0, 0, -R)`. Far from the
  site the surface curves below the plane `z = 0`: at the nominal PDI point
  (480 km uprange, 15.24 km altitude) `z` is about −51 km. Use the gravity
  model's `altitude(r)` and `local_up(r)` for height and vertical, not `z`.
- L is fixed to the surface, so it rotates with the Moon at the constant
  angular velocity `ω` (expressed in L by `descent.gravity.moon_rotation_in_L`).
  Velocities are relative to L (i.e. to the surface).

## Gravity models (`descent/gravity.py`)

Baseline: `SphericalMoonGravity`, central inverse-square gravity plus the
rotating-frame terms:

```
a_grav(r, v) = -mu p / |p|^3 - 2 ω × v - ω × (ω × p),   p = r - c
```

Each model also provides `altitude(r)`, `local_up(r)` (unit radial vector),
and `surface_distance(r1, r2)` (great-circle arc). `UniformGravity` (constant
vector over the plane `z = surface_z`) is kept for analytic tests.
`Scenario.gravity_mps2` is the model's acceleration at the site at rest, for
guidance laws that use a constant-gravity internal model;
`Scenario.gravity_model` is the model the simulator integrates.

## State and control

- State `x = [x, y, z, vx, vy, vz, m]` (shape (7,)): position m, velocity m/s,
  mass kg, all in frame L.
- Control: thrust vector `T` in N, frame L. The thrust acts on the vehicle in
  the direction of `T` (it is the force, not the exhaust direction).
- Throttle = `|T| / max_thrust_N`, dimensionless.

## Equations of motion

```
dr/dt = v
dv/dt = T/m + a_grav(r, v)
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
- Touchdown: when a step would take `altitude(r)` below zero, the step is
  shortened by bisection (bracket below 1e-9 s) so the final state lies on the
  surface. Otherwise the run stops at `t_max_s`.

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
| `touchdown_vertical_speed_mps` | `−v_f · u_f`, `u_f` = local up at the final position (positive = descending) | m/s |
| `touchdown_horizontal_speed_mps` | `‖v_f − (v_f · u_f) u_f‖` | m/s |
| `min_glide_slope_margin_m` | min over samples with `ρ ≤ glide_slope_range_m` of `(z − z_t) − tan(γ)·ρ`, where `ρ = ‖(x − x_t, y − y_t)‖` in frame L and `γ` is the glide-slope angle; a straight cone about the site's vertical. Negative means outside the cone; NaN if no sample is in range. It tends to `−tan(γ)·(horizontal miss)` at touchdown. | m |
| `thrust_above_max_count`, `thrust_below_min_count` | guidance updates whose commanded `|T|` is outside the bounds by more than a relative 1e-6 | count |
| `thrust_worst_violation_N` | largest distance of a violating command outside the bounds | N |
| `forbidden_band_time_s` | time with the throttle setting (limited command) strictly inside the forbidden band | s |
| `time_of_flight_s` | final time minus initial time | s |
| `guidance_compute_mean_s`, `_max_s` | wall-clock time per `command()` call (`time.perf_counter`) | s |

### Phase 3 margin metrics (`descent/comparison.py:margin_metrics`)

| Metric | Definition | Unit |
|---|---|---|
| `horizontal_speed_at_{100,30}m_mps` | surface-relative horizontal speed at the first downward crossing of 100 m / 30 m altitude (linear interpolation between RK4 samples; NaN if never crossed) | m/s |
| `descent_speed_at_{100,30}m_mps` | `−v·u` at the same crossing (positive = descending) | m/s |
| `full_throttle_frac_last60` | fraction of the last 60 s before the final state with throttle setting ≥ 0.98 | – |
| `throttle_margin_last60_mean` | time average of `1 − throttle setting` over the last 60 s | – |

Throttle setting here, as for `forbidden_band_time_s`, is `|limited command| / max_thrust_N`.
Downrange and crossrange in plots and the interactive page are surface arcs on
the sphere: `R·atan2(p_x, p_z)` and `R·asin(p_y/|p|)`, `p = r − c`.

"Final" means the last simulated state: touchdown if `landed` is true,
otherwise the state at `t_max_s`.

## Randomness

All randomness must go through an explicit `numpy.random.Generator`. Monte
Carlo trial seeds are derived from a base seed and the trial index and are
logged. Phase 3: trial `i` uses `numpy.random.default_rng([base_seed, i])`
(`descent/dispersions.py`); the pair `[base_seed, i]` is written with every
run in `results/monte_carlo.json`. The bootstrap in `scripts/make_report.py`
uses its own fixed seed.
