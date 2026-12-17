# Assumptions and simplifications

Each entry says what is assumed, why, and what it is expected to affect.
Values themselves are listed with their sources in `docs/SOURCES.md`.

## Model scope

1. **3-DOF point mass.** Thrust vector is the control; no attitude dynamics,
   no thrust-direction rate limits. A thrust-direction response model may be
   added later; if so it must be used identically for every guidance law.
2. **Uniform gravity in a flat, non-rotating landing-site frame.** Gravity is
   the constant vector `(0, 0, -1.62) m/s^2`. This ignores Moon curvature and
   the centrifugal term. At the placeholder PDI speed of 1690 m/s the
   centripetal acceleration `v^2/R_moon` is about `1690^2 / 1.737e6 ≈ 1.64 m/s^2`,
   comparable to gravity itself, so the flat model overstates the thrust needed
   to hold altitude early in the braking phase. Absolute propellant numbers
   from this model will therefore be higher than historical ones. Both
   guidance laws see the same model, so paired comparisons remain meaningful
   within it. A spherical-Moon check case is planned (optional) to bound this.
   [Moon radius: UNVERIFIED, from model knowledge]
3. **No terrain, no landing-site redesignation, no navigation errors** in the
   baseline. Guidance sees the true state.
4. **Engine.** Single engine, thrust magnitude limited to
   `[min_throttle, 1] × max_thrust`. The engine is never shut down during the
   descent (a zero command produces minimum thrust upward). Thrust and mass
   flow respond instantly. Mass flow follows the actual thrust at constant Isp.
5. **Forbidden throttle band.** Recorded in the vehicle but not enforced by
   the simulator; it is reported as `forbidden_band_time_s`. Whether and how
   each guidance law respects it is decided in Phase 2 and must be the same
   rule for both laws.
6. **Propellant exhaustion.** When mass reaches the dry mass, thrust and mass
   flow drop to zero. The cutoff is applied inside the RK4 right-hand side, so
   the step in which it happens has a small integration error; this only
   affects runs that run out of propellant.
7. **Touchdown** is the first crossing of the plane `z = 0`; there is no
   landing-gear or contact model.

## Scenario

8. **Nominal scenario `lm_pdi_nominal`** starts at a placeholder
   powered-descent-initiation state (15,240 m altitude, 1690 m/s horizontal,
   480 km uprange) and ends at rest on the target. All of these numbers are
   UNVERIFIED placeholders until source documents are uploaded. The uprange
   distance was not tuned for any guidance law.
9. **Glide-slope angle 1°** is a placeholder so the metric is defined. The
   straight line from the initial state to the target is about 1.8° above
   horizontal. The value should be revisited when the convex guidance
   constraint set is fixed in Phase 2B, and the same value used for both laws.
10. **Guidance period 2 s and RK4 step 0.1 s.** The 2 s period is chosen to
    match the Apollo guidance cycle as recalled from model knowledge
    [UNVERIFIED]. The RK4 step gives 20 steps per guidance cycle; the
    convergence test shows RK4 errors far below the metric resolutions at
    this step.

## Baseline guidance (`descent/guidance/baseline.py`)

11. The baseline is a simple constant-deceleration velocity field with a
    first-order velocity loop and vertical-priority thrust limiting. It is not
    an Apollo law or an optimal law; it is there to exercise the pipeline and
    as a reference point.
12. **Tuning.** `a_ref = 2.0 m/s^2` was set below the initial thrust-to-mass
    ratio (about 2.98 m/s^2) so the reference is achievable after gravity
    compensation. `tau_v` and `v_floor` were chosen by a 3 × 3 grid on the
    nominal scenario (`tau_v ∈ {3, 5, 10} s`, `v_floor ∈ {0.5, 1, 2} m/s`),
    keeping the pair with the smallest touchdown speeds that did not exhaust
    propellant (`tau_v = 5 s`, `v_floor = 0.5 m/s`). With `tau_v = 10 s,
    v_floor = 0.5 m/s` the vehicle exhausted its propellant while descending
    slowly; larger `v_floor` gives earlier touchdown with larger horizontal
    speed.
13. **Vertical priority.** An earlier version without it, which let the
    vehicle model clip the total thrust, hit the ground 150 to 240 km uprange
    for `a_ref` from 2.0 to 2.7 m/s^2: the clipped thrust traded vertical
    support for braking. Keeping the vertical component first fixed this.
