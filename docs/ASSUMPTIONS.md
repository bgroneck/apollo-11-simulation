# Assumptions and simplifications

Each entry says what is assumed, why, and what it is expected to affect.
Values themselves are listed with their sources in `docs/SOURCES.md`.

## Model scope

1. **3-DOF point mass.** Thrust vector is the control; no attitude dynamics,
   no thrust-direction rate limits. A thrust-direction response model may be
   added later; if so it must be used identically for every guidance law.
2. **Spherical, rotating Moon.** Gravity is central inverse-square
   (point-mass Moon; no mascons or higher harmonics). The simulation frame L
   is fixed to the surface at the landing site, so the Coriolis and
   centrifugal terms are included (`docs/CONVENTIONS.md`). At PDI speed the
   centripetal acceleration `v^2/r ≈ 1690^2 / 1.753e6 ≈ 1.63 m/s^2` is about
   equal to lunar gravity, so a flat uniform-gravity model would greatly
   overstate the thrust needed to hold altitude early in braking; this is why
   the flat model was dropped. The rotation terms are small (Coriolis
   `2 ω v ≈ 0.009 m/s^2` at PDI speed; centrifugal `ω^2 R ≈ 1.2e-5 m/s^2`)
   but cost nothing to include.
3. **No terrain, no landing-site redesignation, no navigation errors** in the
   baseline. Guidance sees the true state.
4. **Engine.** Single engine, thrust magnitude limited to
   `[min_throttle, 1] × max_thrust`. The engine is never shut down during the
   descent (a zero command produces minimum thrust upward along +z). Thrust
   and mass flow respond instantly. Mass flow follows the actual thrust at
   constant Isp.
5. **Forbidden throttle band (decision).** The simulator does not enforce it
   and neither guidance law is required to avoid it; the time spent in it is
   reported (`forbidden_band_time_s`) for every run. Reason: the band was an
   operational restriction, not a physical limit, and it is non-convex, so
   imposing it on the convex law would change the problem class. A law may
   still model it as part of its own design (e.g. a reconstructed Apollo
   throttle logic) if this is documented with the law.
6. **Propellant exhaustion.** When mass reaches the dry mass, thrust and mass
   flow drop to zero. The cutoff is applied inside the RK4 right-hand side, so
   the step in which it happens has a small integration error (about 0.1 kg
   of overshoot was seen in one run); this only affects runs that run out of
   propellant.
7. **Touchdown** is the first time the altitude above the sphere reaches
   zero; there is no landing-gear or contact model.

## Scenario

8. **Nominal scenario `lm_pdi_nominal`** starts at a placeholder
   powered-descent-initiation state: 480 km uprange along the surface,
   15,240 m altitude, 1690 m/s horizontal and 0 m/s vertical speed relative
   to the surface, and ends at rest on the target. The site is on the
   equator and the approach heads west (azimuth 270°). All of these numbers
   are UNVERIFIED placeholders until source documents are available. None of
   them was tuned for any guidance law.
9. **Glide slope (decision).** A 5° straight cone about the site's vertical
   in frame L, applied only within 10 km horizontal distance of the site
   (`glide_slope_range_m`). It cannot apply over the whole descent: far
   uprange the vehicle is below the site's tangent plane because of the
   Moon's curvature. 10 km is roughly where an LM-style approach phase
   begins [UNVERIFIED: from model knowledge], and 5° keeps the constraint
   meaningful without being tight for a normal approach. Both guidance laws
   must use the same angle and region.
10. **Guidance period 2 s and RK4 step 0.1 s.** The 2 s period is chosen to
    match the Apollo guidance cycle as recalled from model knowledge
    [UNVERIFIED]. The RK4 step gives 20 steps per guidance cycle; the
    convergence test shows RK4 errors far below the metric resolutions at
    this step.

## Baseline guidance (`descent/guidance/baseline.py`)

11. The baseline is a simple constant-deceleration velocity field (in
    surface-distance / height coordinates) with a first-order velocity loop
    and vertical-priority thrust limiting. It uses the same gravity model as
    the simulator. It is not an Apollo law or an optimal law; it is there to
    exercise the pipeline and as a reference point. It does not try to meet
    the glide-slope cone and violates it on the nominal scenario.
12. **Tuning.** `a_ref = 2.0 m/s^2` was set below the initial thrust-to-mass
    ratio (about 2.98 m/s^2). `tau_v` and `v_floor` were chosen by a 3 × 3
    grid on the nominal spherical-Moon scenario (`tau_v ∈ {3, 5, 10} s`,
    `v_floor ∈ {0.5, 1, 2} m/s`), keeping the pair with the smallest
    touchdown speeds that did not exhaust propellant: `tau_v = 10 s`,
    `v_floor = 0.5 m/s` (tied with 1.0 m/s; the smaller was taken).
13. **Design fixes found while testing**, kept because they remove failure
    modes rather than improve a metric:
    - Vertical priority: without it, the clipped thrust traded vertical
      support for braking and the vehicle hit the ground 150 to 240 km
      uprange (flat-Moon runs, `a_ref` 2.0 to 2.7 m/s^2).
    - Curvilinear reference: on the sphere the straight chord from PDI to the
      site passes below the surface, so the reference uses surface distance
      and height instead of the Cartesian line of sight.
    - Scaled feedforward: with an unscaled feedforward the vehicle hovered at
      about 6 m, where the feedforward and the velocity loop cancel, until
      its propellant ran out.

## Apollo-style guidance (`descent/guidance/apollo.py`, Phase 2A)

Items are labelled A1, A2, ... so they do not collide with other phases'
numbering. Details and derivations: `docs/apollo_guidance.md`.

A1. **Reconstruction, not the flight code.** The law follows the structure of
    Klumpp's target-referenced polynomial guidance as recalled from model
    knowledge [UNVERIFIED]; the equations are derived independently. The
    braking and approach targets are designed here from chosen boundary
    states (apollo_guidance.md section 8), not the historical targets.
A2. **Perfect knowledge.** The guidance sees the true state and uses the
    simulator's gravity model (including rotating-frame terms). No
    navigation, frame, or landing-site updates.
A3. **Throttle.** Two-mode logic (full thrust, or throttled at or below the
    lower edge of the forbidden band, with hysteresis) by default; a plain
    clip to `[min_throttle, 1]` is available with `avoid_band=False`.
    Saturated commands keep their direction.
A4. **Terminal phase** is a simplified automatic vertical descent (1 m/s,
    horizontal velocity nulled, 4 s time constant) standing in for P65/P66;
    it does not control horizontal position.
A5. **Targets are designed once on the nominal scenario** and held fixed for
    dispersed runs. The engine starts at full thrust at PDI (no
    low-throttle ignition period). Lead time `L = 0`.

## Convex guidance (`descent/guidance/convex.py`, Phase 2B)

Items are labelled B1, B2, ... Details: `docs/convex_guidance.md`.

B1. **Formulation from model knowledge.** Lossless-convexification minimum-fuel
    SOCP after Açıkmeşe and Ploen (2007), Blackmore et al. (2010), Açıkmeşe
    et al. (2013) [UNVERIFIED: from model knowledge; papers not uploaded].
    Relaxation tightness is checked numerically, not assumed.
B2. **Perfect knowledge.** The guidance sees the true state and uses the
    simulator's gravity model (including rotating-frame terms), as the Apollo
    law does (A2).
B3. **Gravity and ground by successive approximation.** Inside the SOCP the
    non-thrust acceleration is held constant on each interval at its value on
    a reference trajectory, and the spherical ground is replaced by tangent
    half-spaces below the reference nodes (convex_guidance.md section 4).
B4. **Glide slope** (5°) is imposed at nodes whose reference lies within the
    shared 10 km region; no glide-slope constraint outside it. **Pointing**
    constraint is implemented but off by default.
B5. **Same rate as Apollo**: re-solved every 2 s guidance period; the first
    plan interval equals that hold. Final time is searched once, then tracked
    with one pattern-search step per update.
B6. **Terminal mode** for the last 2.5 s: deadbeat 1 m/s descent with zero
    horizontal velocity (same rate as A4), because the minimum-fuel plan meets
    the ground tangentially.
B7. **Throttle band not enforced** (non-convex); reported by the shared metric.
    Apollo avoids it by default (A3); Phase 3 must state which setting is
    compared.
B8. **Failures**: any non-`optimal` solver status is a failed solve and is
    counted; the law falls back to the last feasible plan.

## Comparison and Monte Carlo (Phase 3)

Items are labelled C1, C2, ... Code: `descent/dispersions.py`,
`descent/comparison.py`; results: `report/index.md`.

C1. **Dispersions** are independent Gaussians on the initial position and
    velocity (local downrange / crossrange / up axes at the nominal PDI
    point), the initial mass (propellant load; dry mass fixed), Isp, and the
    thrust-magnitude scale. One-sigma values in `docs/SOURCES.md`. They are
    modelling choices, not Apollo dispersion data. Position offsets are
    straight offsets along the local axes (0.3 m height error for 1 km, ignored).
C2. **What the guidance knows.** Both laws are built from the nominal
    scenario. They see the true state (including mass) at each update, but use
    nominal Isp and nominal thrust; the dispersed Isp and thrust scale are
    unknown to them. Apollo-style targets are designed on the nominal scenario
    and held fixed (A5).
C3. **Apollo-style law is compared both ways**: band avoided (historical
    procedure) and band not avoided (like-for-like with the convex law, which
    does not avoid it).
C4. **Convex thrust-reserve variant** (sensitivity, not a headline method):
    the convex law plans with a 95 % thrust ceiling; engine and simulator
    unchanged. 5 % = 2.5 sigma of the thrust dispersion, fixed before it was
    run. It was added after the first Monte Carlo pass showed the convex law's
    propellant tail and touchdown exceedances were tied to thrust shortfalls
    (correlation −0.84); the plain convex law was not changed.
C5. **No exclusions.** Every trial of every method enters every statistic.
    Touchdown limits of 3 m/s vertical and 1.5 m/s horizontal classify
    landings in the report; they exclude nothing.
C6. **Statistics**: mean, median, 95th percentile (numpy linear
    interpolation); paired differences use the percentile bootstrap over
    trials (10,000 resamples, fixed seed).
