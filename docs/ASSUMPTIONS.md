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

## Full mission framework (`mission/`, mission Phase 1)

Items are labelled M1, M2, ... . Later mission phases add their own prefixes
(2A: MA, 2B: MB, 2C: MC, 3: MI) so the threads do not collide.

M1. **Translational 3-DOF point mass in every phase.** Attitude is not
    simulated; thrust direction is a guidance output. Staging, separation,
    docking and jettison change the vehicle set and module masses
    instantaneously.
M2. **Coast model: restricted n-body** (Earth with J2, Moon, Sun as point
    masses; positions from analytic theories). Chosen over patched conics
    because the translunar and transearth trajectories (free-return-like,
    ~3 days) are sensitive to the Earth's pull near the Moon and the Moon's
    pull near the Earth; a patched conic misplaces perilune by tens to
    hundreds of km, which would hide the midcourse-correction logic that
    the walkthrough explains [size of the patched-conic error UNVERIFIED:
    from model knowledge; Phase 2A measures it]. "Restricted": the spacecraft does not affect
    the bodies, whose motion comes from the ephemeris rather than being
    integrated.
M3. **Patched conics are a cross-check only** (`kepler.patched_conic`,
    Laplace SOI 66,200 km). Phase 2A reports the difference between the two
    models on its translunar coast.
M4. **Ephemeris accuracy.** Moon within 12 km and Sun within ~1,000 km of
    JPL DE441 at three July 1969 epochs. The mission is self-consistent with
    this Moon; targeting is done against it, so a few km of ephemeris error
    does not appear as a miss.
M5. **Time scales.** GET is uniform seconds; TT − UTC fixed at its range-zero
    value (39.746 s); TDB = TT; UT1 = UTC. Largest effect: UT1 − UTC up to
    ~0.1 s in 1969 [UNVERIFIED: from model knowledge], i.e. ≤ 47 m of Earth
    rotation at the equator.
M6. **Earth model.** WGS-84 ellipsoid and constants (the Apollo-era Fischer
    ellipsoid is not used); gravity = point mass + J2 (no higher harmonics,
    no atmosphere drag outside the entry phase). Earth orientation: IAU
    1976/1980 precession-nutation, GAST, no polar motion.
M7. **Moon model.** Point-mass gravity on a sphere of radius 1,737,400 m,
    the same as `descent/`. No mascons: the historical lunar orbits decayed
    and drifted under mascons (which is why LOI-2 targeted a non-circular
    orbit), and this model will not reproduce that drift. Orientation: IAU
    WGCCRE 2009 (constants from model knowledge, verified to 0.003° against
    Horizons sub-Earth points).
M8. **Hand-off frame is ECI** for every vehicle; phases convert internally
    (MCI for lunar orbit, L for descent, LVLH for rendezvous). The descent
    simulator models the Moon's rotation as a constant rate about the body
    pole, while MCMF here uses the IAU model; at mission epochs the IAU
    rate differs from 2.6617e-6 rad/s by less than 1e-4 (relative) and its
    axis is tilted 0.032° from the body pole (measured). Phase 3 reports the
    effect as part of the descent hand-off error.
M9. **Reference states built from NASA tables** (`mission/reference.py`).
    SP-4029 does not define its altitude reference or whether flight angles
    are measured from the geocentric radius or the geodetic normal. The
    project takes altitude above WGS-84 along the geodetic normal and angles
    from the geocentric radius; the parking-orbit insertion row then
    reproduces the printed orbit to 0.07 n mi, 0.0001° inclination and
    0.005 min period. The entry-interface latitude in 70-FM-30 is taken as
    geodetic (not stated).
M10. **Module masses** are derived from SP-4029 weights by the rules in
    `reference.module_masses()` (dry = everything except main-propulsion
    propellant; CM mass constant; RCS and consumables lumped into dry). The
    split reproduces the printed LM and CSM launch weights and the LM
    landing / CSM separation weights exactly by construction, but the
    dry/propellant split of each stage is an approximation.
M11. **Constructed reference states.** `touchdown_state()` places the CSM
    on a circular orbit directly over the landing site at touchdown (not
    historical); `tei_cutoff_state()` is the historical entry state coasted
    backwards without the 4.8 ft/s midcourse correction. Both exist only so
    phases 2A/2B/2C can be developed in parallel; Phase 3 replaces them
    with the chained mission.
M12. **No Monte Carlo or dispersion runs** for the full mission (project owner,
    2026-12-17). The descent Monte Carlo from the earlier study stays as it
    is.

## Mission 2C: entry and splashdown (`mission/phases/entry.py`)

E1. **3-DOF trimmed CM.** Point mass with drag and lift; the only control is
    the bank angle. No attitude dynamics, trim-angle variation or RCS
    propellant use.
E2. **Constant aerodynamic coefficients.** C_D 1.29 [UNVERIFIED] and L/D 0.282
    (Apollo 11 hypersonic, 70-FM-30) at all Mach numbers. This is the main
    simplification affecting the subsonic part of the trajectory.
E3. **Atmosphere.** U.S. Standard Atmosphere 1976, no winds, rotating with
    the Earth. The 1970 reconstruction used a 30° N January atmosphere.
E4. **Perfect navigation.** The guidance receives the true state and the
    true sensed acceleration every 2 s; no IMU errors, no AVERAGE G, no D
    smoothing.
E5. **Parachutes.** Instant full inflation at the deploy altitudes, no
    reefing, drag only; drogues released at main deploy. Opening loads in the
    results are artifacts and are not reported as results.
E6. **Roll loop.** Rate (20 deg/s) and acceleration (9.1 deg/s²) limited
    tracking of the bank command every 0.1 s, shortest path unless the
    guidance asks to roll over the top. No deadbands or jet logic.
E7. **Mass.** Constant during the guided stage; at drogue deploy, main deploy
    and splashdown the CM mass steps down by the SP-4029 weight differences.
    Bookkeeping, not modelled physics.
E8. **Guidance pad loads.** LAD 0.30 and LOD 0.18 are the flight program's
    nominal values; Apollo 11's loaded values were not found.
E9. **Other vehicles at EI.** Any vehicle other than the CM in the start
    state (e.g. the SM) is dropped at EI with an event; its own entry and
    breakup are not simulated.
E10. **Target.** 13.32° N, 169.17° W on the WGS-84 ellipsoid (70-FM-30),
    rotated with the Earth by the guidance's own time-to-go estimate, as in
    the flight program.

## Mission 2B (lunar surface, LM ascent, rendezvous, post-docking, TEI)

Derivation and equations: `docs/derivation_2B_lm_ascent_rendezvous_tei.md`.

MB1. **LM fixed on the surface** at its touchdown point in MCMF (no surface
    dynamics). The descent stage is left there at liftoff and no longer tracked.
MB2. **Perfect navigation** for every guidance and targeting computation:
    the true state and the simulation's own gravity models are used (no
    rendezvous radar, sextant or ground-tracking errors).
MB3. **Ascent guidance is a reconstruction** from the TN D-6846 description
    (vertical rise to 40 ft/s, then linear-acceleration guidance with
    t_go from velocity to be gained), not the LUMINARY code. Steering is
    frozen for the last 4 s. Guidance cycle 2 s, RK4 step 0.2 s.
MB4. **Liftoff time** is chosen so that Δh at CDH is 15 n mi and TPI falls
    9,276.1 s after insertion (the Apollo 11 interval). The historical
    choice also involved lighting at TPI, which is not modelled.
MB5. **Engine values** (APS and SPS effective Isp, LM RCS and SM RCS
    thrust) are derived from SP-4029 Δv, weights and durations, so they
    include attitude-control propellant and any inconsistency in the
    printed numbers. RCS Isp 290 s is unverified.
MB6. **Rendezvous burns** are planned impulsively with two-body conics and
    flown as constant-thrust, fixed-attitude RCS burns centred on the
    impulsive time; every maneuver is re-planned from the simulated state.
MB7. **Terminal braking** uses this project's range-rate schedule from
    1 n mi and a continuous duty cycle in place of RCS pulses.
MB8. **Docking** is a momentum-conserving join of two point masses when
    their centres are 1 m apart; the LM is the active vehicle to the end
    (historically the CSM performed the final docking).
MB9. **The CSM is passive** in every 2B phase except its own separation burn
    and TEI; no CSM rendezvous backup or plane-change burns.
MB10. **Crew and sample transfer** is not modelled as a mass move: the
    ascent stage keeps ≈ 250 lb that historically moved to the CSM, and the
    CSM mass at TEI is correspondingly low. `module_masses()` counts that
    mass as ascent-stage "propellant", so the ascent stage's remaining
    propellant after docking (187 kg in the reference run) includes it.
MB11. **Separation burn direction** (radially upward) is a design choice;
    SP-4029 gives only its size.
MB12. **TEI** is a fixed-attitude, in-plane SPS burn; the ignition GET is
    chosen by geometry against the reconstructed historical departure
    (`reference.tei_cutoff_state`), and Δv meets the EI flight-path angle
    and longitude. The EI latitude and time follow from the CSM orbit
    plane. With the constructed reference CSM orbit the plane is 5.1° from
    the historical departure plane, so EI is 7.3° farther south and 45 min
    later than history. SPS thrust 20,500 lbf with the derived Isp gives a
    burn 4 % longer than SP-4029 prints.
MB13. **Coast to EI for TEI targeting** uses three legs (20 s Moon-centred,
    60 s and 5 s Earth-centred); EI is the radial height above WGS-84 equal
    to 400,000.72 ft (differs from the geodetic height by metres).
MB14. **The reference CSM orbit is constructed** (`touchdown_state`, M11);
    the absolute GETs of the 2B results and the TEI geometry change when
    Phase 3 chains the 2A orbit.

## Mission 2A (`mission/phases/`: launch through PDI, transearth coast)

Details and equations: `docs/derivation_2A_ascent.md`, `docs/derivation_2A_translunar.md`.

T1. **Saturn V propulsion is calibrated, not predicted.** S-IC and S-II mass
    flows are set so the SP-4029 loaded propellant minus the AS-506
    hold-down and residual masses is used up at the historical cutoff
    times; the S-IVB mass flow from the AS-506 insertion mass and first-burn
    duration. F-1 thrust varies with ambient pressure; J-2 thrust is constant.
T2. **Simplified ascent guidance.** S-IC: vertical rise, one pitch kick
    (angle solved to match the SP-4029 OECO flight-path angle), then a
    zero-angle-of-attack gravity turn. S-II/S-IVB: the IGM's linear-tangent
    steering form, coefficients re-solved numerically every 10 s on a
    J2-only predictor; not the IGM's closed-form equations.
T3. **Drag** uses a generic Cd(Mach) table and US 1976 atmosphere; no wind.
T4. **Spacecraft burns** hold an LVLH attitude and cut off on sensed Δv
    (External ΔV style), instead of Apollo's cross-product steering.
T5. **Targeting through the truth model.** Every maneuver is solved by
    Newton shooting through the same n-body and finite-burn models the
    simulation flies: perfect navigation, no state-vector errors.
T6. **Lunar-arrival design targets** (perilune altitude and GET, landing
    site in the orbit plane at touchdown) are this project's design built
    from SP-4029 values; the arrival perilune is raised by a calibrated
    11.1 km so LOI-1 can reach the SP-4029 60 n mi perilune.
T7. **MCC execution follows the flight as flown** by default (translunar
    MCC-2, transearth MCC-5); the other slots are computed and reported as
    cancelled. `mode="threshold"` is available.
T8. **PDI is placed at the descent scenario's start conditions**
    (15,240 m altitude, 480 km uprange) so the existing descent simulation
    can be used unchanged by phase 3; PDI time is a result.
T9. **Not modelled:** S-IVB slingshot and LOX dump, transposition and
    extraction relative motion, separation velocities, RCS attitude
    control, consumables and RCS propellant use (lumped with SPS propellant),
    lunar gravity anomalies (mascons).
T10. **Lunar altitudes** are above R_MOON = 1,737.4 km; NASA tables use the
    landing-site radius, which differs by about 2 km.

## Mission 3 (full chain, powered-descent adapter; `mission/full_run.py`, `mission/phases/descent_adapter.py`)

P1. **One nominal chain, no dispersions** (project owner's instruction; M12). All phase options at their defaults;
    nothing was tuned in Phase 3.
P2. **Descent dynamics** are the `descent/` package's: spherical Moon in the rotating site frame L with
    the IAU spin vector at PDI held constant for the ~11.5 min descent; no Earth or Sun perturbation.
    Measured difference from the mission's lunar n-body model: 3.4 cm after a 60 s coast.
P3. **Descent targets** are designed on the scenario file's nominal PDI block re-based to the actual site
    geometry and LM mass, then held fixed (flight practice of precomputed targets).
P4. **Descent propellant** is the LM_DS module's propellant; the ascent stage is carried as part of the
    descent problem's dry mass. Engine limits and Isp are the descent scenario's (UNVERIFIED there).
P5. **No crew or executive modelling**: no 1201/1202 alarms, no manual P66 or landing-point
    redesignation, no landing radar. Historical events are shown alongside, labelled historical.
P6. **Historical propellant per burn** = difference of SP-4029 printed weights before and after the
    maneuver, which includes any RCS and consumables used in between.

## Mission walkthrough (`interactive/mission.html`, mission Phase 4)

Display choices only; none of them changes simulation output.

- W1. Tracks entirely within 70,000 km of the Moon are stored Moon-centred, the rest Earth-centred, in km rounded to 0.1 km.
- W2. Between stored samples, coast paths are drawn with cubic Hermite interpolation from the stored positions and velocities, densified until each chord sweeps at most 3° about the Earth or the Moon. The current position is linear between those points.
- W3. Moon, Sun, Earth rotation angle and Moon orientation are tabulated every 1,200 s with the simulation's own ephemeris and frame functions; the page interpolates the Moon with 4-point Lagrange (error below 0.5 km, `tests/test_mission_html.py`), the rest linearly.
- W4. Spacecraft are drawn enlarged at a constant apparent size. Attitude follows the simulated thrust direction in Saturn ascent (thrust elevation channel), powered descent (thrust angle from vertical) and LM ascent (thrust angle above horizontal); in other burns the vehicle points along or against its velocity according to the sign of the burn's velocity change, and during coasts along the velocity. These attitudes are illustrative.
- W5. In the descent close-up, historical events are shifted by (simulated PDI − historical PDI) so they line up by time since ignition. Everywhere else historical events are at their historical GET.
- W6. The lunar-orbit close-up exaggerates altitude 4 times; the coast close-up uses the Earth-Moon rotating frame (x toward the Moon, z along the Moon's orbital angular momentum).
