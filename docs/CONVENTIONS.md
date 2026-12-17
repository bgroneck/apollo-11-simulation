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

# Mission conventions (launch to splashdown)

These apply to `mission/` and to every mission phase (2A, 2B, 2C, 3).
Descent work inside frame L keeps the conventions above.

## Mission time

- **GET** (ground elapsed time) in seconds from range zero,
  1969-07-16 13:32:00 UTC (NASA SP-4029). GET is the only time argument of
  mission functions.
- GET is treated as uniform SI seconds: `JD_TT = JD_TT(range zero) + GET/86400`.
  TT − UTC at range zero is 39.746 s (TAI − UTC = 7.562 s from `erfa.dat`, plus
  32.184 s). The 1969 UTC rate offset (about 0.02 s over the mission) is ignored.
- TDB is taken equal to TT (difference below 2 ms).
- UT1 is taken equal to UTC for Earth rotation (`mission/timescales.py`).
- Displayed times: `hhh:mm:ss` GET (`format_get`) or UTC ISO strings.

## Mission frames (`mission/frames.py`)

| Frame | Origin | Axes | Notes |
|---|---|---|---|
| ECI | Earth centre | GCRS / mean equator and equinox of J2000 | Hand-off frame for every vehicle. Frame bias (~23 mas) ignored. |
| ECEF | Earth centre | ECI rotated by IAU 1976/1980 precession-nutation (`erfa.pnm80`) and Greenwich apparent sidereal time (`erfa.gst94`) | Polar motion ignored (~10 m). Velocities relative to the rotating Earth. |
| Geodetic | | WGS-84 latitude, east longitude, height | Launch site, splashdown, entry interface. |
| MCI | Moon centre (analytic ephemeris) | ECI axes | Lunar-orbit propagation. |
| MCMF | Moon centre | IAU WGCCRE 2009 lunar orientation (pole α0, δ0 and prime meridian W with the E1–E13 terms) | ≈ mean-Earth/polar-axis frame (agrees with JPL's MOON_ME sub-Earth points to 0.003°). Velocities relative to the rotating Moon. |
| Selenographic | | latitude, east longitude, height above a sphere of radius `R_MOON` = 1,737,400 m | Landing site. |
| L | landing site on the `R_MOON` sphere | x along the approach azimuth, y = z × x, z up | Same as the descent frame above; `frames.eci_to_landing` / `landing_to_eci`. |
| LVLH | target vehicle | x radial out, z along the target's orbital angular momentum, y = z × x (along-track for a circular orbit) | Rendezvous; rotates at `h/r²` about z. |

Rotation-matrix convention: a matrix `C` named `a_to_b_matrix` takes
components in frame a to components in frame b (`r_b = C r_a`). For a frame
rotating with angular velocity `ω` (components in the rotating frame),
`v_rot = C v_in − ω × r_rot`. Angles are radians inside functions; names
ending in `_deg` are degrees.

Flight angles (`velocity_from_flight_angles`, `flight_angles`): flight-path
angle above the local horizontal plane normal to the radius vector (not the
geodetic normal); heading/azimuth clockwise from north, north being the
projection of the body's spin axis. This matches how the reference states
from NASA tables are built (docs/ASSUMPTIONS.md M9).

## Ephemeris (`mission/ephemeris.py`)

Moon: `erfa.moon98` (Meeus 1998 truncation of ELP-2000/82). Sun: minus the
heliocentric Earth from `erfa.epv00`. Both geocentric in ECI, m and m/s.
Checked against JPL Horizons DE441 (Moon within 12 km, Sun within
~1,000 km; `tests/test_mission_time_ephemeris.py`).

## Mission equations of motion (`mission/propagate.py`)

State `[r (m), v (m/s), m (kg)]` in the force model's inertial frame (ECI or MCI):

```
dr/dt = v
dv/dt = a_grav(t, r, v) + a_extra(t, x) + T/m
dm/dt = −|T| / (Isp g0)
```

`a_grav` (`mission/forces.py`):

```
Earth-centred:  −μE r/|r|³ + a_J2(r) + Σ_B μB [ (s_B − r)/|s_B − r|³ − s_B/|s_B|³ ],  B ∈ {Moon, Sun}
Moon-centred:   −μM r/|r|³           + Σ_B μB [ ... ],                               B ∈ {Earth, Sun}
a_J2 = −(3/2) J2 μE R² / r⁵ [ (1 − 5 (r·k)²/r²) r + 2 (r·k) k ],  k = Earth's true pole of date
```

`a_extra` is phase-specific (e.g. aerodynamic forces in entry). Thrust `T`
and `Isp` come from a controller called every guidance period and held
(zero-order hold).

## Integration and guidance timing (mission phases)

- Fixed-step RK4 (`mission/propagate.py`). Each phase states its step in
  its derivation doc and in `PhaseResult.metrics` (`rk4_step_s`). Defaults
  used by the framework: 10 s for coasts in Earth orbit, lunar orbit and
  cislunar space (`phasekit.coast_handoff`), which gives 0.1 m position
  error per LEO revolution against Kepler (test). Powered phases choose a
  step that divides their guidance period.
- Coasts use the Moon-centred model within 66,000 km of the Moon and the
  Earth-centred model elsewhere (`phasekit.default_model`); the physics is
  the same, only the origin changes.
- Guidance runs at a documented period with zero-order hold between
  updates, as in the descent. The period must be an integer multiple of the
  RK4 step.
- Events (cutoff conditions, entry interface, touchdown) stop a propagation
  by bisection on the step to a stated tolerance (`event_tol_s`).
- Backward propagation is allowed for coasts only (reference-state
  construction, targeting).

## Mission metric definitions

| Quantity | Definition | Unit |
|---|---|---|
| `dv_ideal_mps` | `Isp g0 ln(m0/mf)` for one burn | m/s |
| `dv_achieved_mps` | `∫ |T|/m dt` over the burn (trapezoid on samples) | m/s |
| `propellant_kg` | burn start mass − end mass | kg |
| periapsis / apoapsis altitude | osculating two-body apsides about the body minus `R_EARTH_EQ` (6,378,137 m) or `R_MOON` | m |
| inclination | angle between the orbit's angular momentum and the body's spin axis of date (Earth true pole, Moon IAU pole) | deg |
| continuity error | `|r_next − r_prev|`, `|v_next − v_prev|`, `|m_next − m_prev|`, `|t_next − t_prev|` per vehicle at a hand-off | m, m/s, kg, s |
| targeting error | achieved quantity at a boundary minus the historical or design target, with the target's source | quantity's unit |
