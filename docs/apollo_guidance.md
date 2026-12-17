# Apollo-style descent guidance (braking P63, approach P64, terminal descent)

Code: `descent/guidance/apollo.py` (law, throttle logic, phases) and
`descent/guidance/apollo_targets.py` (reference quartics and target design).
Tests: `tests/test_apollo.py`. Run: `python3 scripts/run_apollo.py`.

## 1. Source status

No primary source document was available in the project files when this was
written. The structure of the law below (targets R, V, A, J, S at a phase
target time; a quartic reference in time-to-go; time-to-go from the
downrange jerk condition; a quadratic-in-time acceleration command with a
lead time) is the target-referenced polynomial guidance described by Klumpp
for the Apollo LM descent, as recalled from model knowledge:
**[UNVERIFIED: from model knowledge]** (A. R. Klumpp, "Apollo Lunar Descent
Guidance", Automatica, 1974). No equation, value, or table number from that
paper has been checked. The equations here are therefore derived from first
principles (sections 3 to 5) and only their *form* is attributed to Klumpp.
When the paper is uploaded, each equation should be checked against it and
`docs/SOURCES.md` updated.

What is reconstructed, what is simplified, and what is invented:

| Part | Status |
|---|---|
| Quartic reference, eq. 1 to 3 | Reconstructed form; derived here |
| Time-to-go cubic, eq. 4 | Reconstructed form; derived here |
| Guidance law with lead time, eq. 7 | Reconstructed form; derived here and checked symbolically and in `test_quadratic_law_matches_direct_boundary_value_solve` |
| Phase switching on time-to-go | Reconstructed (the braking and approach targets lie beyond the hand-off points) |
| Target values | **Designed here** (section 8), not the historical Luminary targets |
| Throttle logic, section 6 | Simplified two-mode version of the historical scheme |
| Terminal phase | **Simplified stand-in** for P65/P66 (automatic vertical descent); no landing-site redesignation, no manual mode |
| Guidance frame | Frame L of `docs/CONVENTIONS.md`, rotating with the Moon; no frame updates, no navigation (perfect state knowledge) |

## 2. Variables and conventions

All quantities SI, frame L (origin at the landing site, x downrange,
y crossrange, z up at the site; `docs/CONVENTIONS.md`).

| Symbol | Meaning | Unit |
|---|---|---|
| `t` | simulation time | s |
| `T` | time-to-go of the active phase, Klumpp's sign: `T = t − t_target`, so `T < 0` before the phase target time | s |
| `r`, `v`, `m` | current position, velocity (relative to L), mass | m, m/s, kg |
| `R, V, A, J, S` | phase targets at `T = 0`: position, velocity, acceleration, jerk, snap | m, m/s, m/s², m/s³, m/s⁴ |
| `g(r, v)` | non-thrust acceleration: Moon gravity plus Coriolis and centrifugal terms of frame L (`descent/gravity.py`) | m/s² |
| `a_cmd` | commanded total acceleration | m/s² |
| `a_T` | commanded thrust acceleration, `a_cmd − g` | m/s² |
| `L` | lead time (section 5) | s |
| `T_sw` | phase-end time-to-go (`T_switch_s`, negative) | s |
| `f` | throttle, `|thrust| / max_thrust` | – |

Subscript `x` denotes the downrange component.

## 3. Reference trajectory

Each phase has a reference trajectory that is a quartic polynomial in `T`,
written about the phase target time so that its coefficients are the
targets:

```
r_ref(T) = R + V T + A T²/2 + J T³/6 + S T⁴/24                        (1)
v_ref(T) = V + A T + J T²/2 + S T³/6                                   (2)
a_ref(T) = A + J T + S T²/2                                            (3)
```

(2) and (3) are the first and second derivatives of (1) with respect to `t`
(`dT/dt = 1`). The three axes are independent. The reference acceleration is
quadratic in time; this is what makes the law of section 5 reproduce the
reference exactly when the vehicle is on it.

## 4. Time-to-go

Given the current downrange position and velocity `(r_x, v_x)`, choose `T` so
that a quartic through the current state with the phase's targets
`R_x, V_x, A_x, J_x` exists, with the snap `S_x` left free. From (1) and (2):

```
S_x T⁴/24 = r_x − R_x − V_x T − A_x T²/2 − J_x T³/6
S_x T³/6  = v_x − V_x − A_x T − J_x T²/2
```

Multiplying the second line by `T/4` and equating it with the first
eliminates `S_x`; multiplying by 24 and collecting terms gives the cubic

```
J_x T³ + 6 A_x T² + (18 V_x + 6 v_x) T + 24 (R_x − r_x) = 0            (4)
```

(Checked symbolically during development; checked numerically in
`test_time_to_go_recovers_reference_time`: a state placed on the braking
quartic at `T ∈ {−600, −300, −60, −6, −1, −0.05} s` returns that `T` to
1e-8 s from a starting guess 20 % off.)

Solution (`solve_time_to_go`): Newton's method on (4), started from the
previous update's `T` plus the elapsed time (on the reference, `T` advances
one-for-one with `t`), to `|ΔT| < 1e-6 s`, at most 20 iterations. If Newton
does not converge to a negative root, the negative real root of (4) nearest
the guess is taken from `numpy.roots`; if there is none, a `ValueError` is
raised (never observed in the runs below). At the first update of the braking
phase the guess is the design value `T0` (section 8); at the start of the
approach phase it is `−approach_duration_s`.

Only the downrange axis sets `T`. Errors in the other axes are removed by the
law of section 5 within the same `T`.

## 5. Guidance law

Plan, from now (`s = 0`) to the target time (`s = τ = −T`), a total
acceleration that is quadratic in elapsed time `s`:

```
a(s) = c0 + c1 s + c2 s²
```

and require that it reaches the targets' position, velocity, and
acceleration. Integrating twice from `(r, v)`:

```
r + v τ + c0 τ²/2 + c1 τ³/6 + c2 τ⁴/12 = R
v + c0 τ + c1 τ²/2 + c2 τ³/3           = V                               (5)
c0 + c1 τ + c2 τ²                       = A
```

Solving (5) for `c0`, `c1`, `c2` and evaluating the plan at `s = L` (a lead
time that accounts for the command being applied after it is computed) gives,
with `k = (T + L)/T`:

```
a(L) = (3k² − 2k)·12 (R − r)/T² + (4k² − 3k)·6 V/T
       + (2k² − k)·6 v/T + (6k² − 6k + 1)·A                               (6)
```

and the commanded acceleration is

```
a_cmd = a(L),   with L = 0 by default:   a_cmd = 12 (R − r)/T² + 6 (V + v)/T + A        (7)
```

Eq. 6/7 was checked two ways: symbolically (sympy, during development: the
difference between `c0 + c1 L + c2 L²` from (5) and (6) simplifies to 0) and
in `test_quadratic_law_matches_direct_boundary_value_solve`, which solves (5)
numerically with `numpy.linalg.solve` for 20 random cases and compares.

**On-reference property.** If the vehicle is on the quartic (1)-(2) at `T`,
the quadratic (3) is a plan that meets (5), and (5) has a unique solution, so
`a_cmd = a_ref(T)`: the law flies the reference exactly in continuous time.

**Off-reference behaviour.** For a deviation `e = r − r_ref` with `L = 0`,
subtracting the reference from (7) gives, in `τ = −T`,
`e'' = −12 e/τ² + 6 e'/τ` (primes are `d/dτ`). Trying `e = τ^p` gives
`p² − 7p + 12 = 0`, so `p = 3` or `4`: deviations shrink like `τ³` to `τ⁴`
as the target time approaches. This is why the law converges strongly but
needs the phase to end before `T = 0`, where the gains `12/T²` and `6/T`
grow without bound (section 7).

**Lead time.** The simulator holds each command for the 2 s guidance period
(zero-order hold). With `L = 0` this causes a first-order error: in
`test_ideal_braking_follows_reference_to_hand_off` the unconstrained braking
phase ends 8.6 m / 0.43 m/s from the reference at a 2 s period and about half
that at 1 s. A development run (not a test) with `L = 1 s` (half the period)
reduced the hand-off error to 1.5 m / 0.09 m/s but changed the nominal
closed-loop propellant by only +1.6 kg (7198.7 → 7200.2 kg). `L = 0` is used
for all reported runs so the law is not tuned; `lead_s` is a constructor
argument.

## 6. Thrust command and throttle logic

```
a_T = a_cmd − g(r, v),   demanded throttle f_d = m |a_T| / max_thrust      (8)
thrust = f · max_thrust · a_T/|a_T|                                       (9)
```

The guidance uses the simulator's own gravity model (perfect knowledge,
including the rotating-frame terms).

`f` comes from `ThrottleLogic`, a simplified form of the LM scheme in which
the descent engine either ran at its fixed maximum setting or was throttled
below the region the engine avoided [UNVERIFIED: from model knowledge]:

* **max mode** (start of braking): `f = 1`; guidance controls direction only.
  Leave when `f_d < band_low` (0.65).
* **throttleable mode**: `f = clip(f_d, min_throttle, band_low)`. Return to
  max mode when `f_d > band_high` (0.925).

The hysteresis keeps `f` out of the open band (0.65, 0.925) (the ceiling is a
relative 1e-9 below 0.65 so float round-off in `|thrust|` cannot put the
metric's throttle strictly inside the band). Neither law is required to avoid
the band (`docs/ASSUMPTIONS.md` item 5); for Apollo it is part of the
historical design, so it is the default (`avoid_band=True`).
`avoid_band=False` gives a plain clip to `[min_throttle, 1]` for a
like-for-like comparison with a law that ignores the band. When the command
saturates, the direction of `a_T` is kept and the magnitude deficit is
absorbed by later updates (time-to-go stretches); there is no vertical
priority logic, unlike the baseline.

## 7. Phases and switching

| Phase | Targets | Ends when | Next |
|---|---|---|---|
| braking (P63) | `targets.braking` | `T ≥ −60 s` (`braking_switch_s`) | approach, `T` restarted at `−110 s` |
| approach (P64) | `targets.approach` | `T ≥ −6 s` (`approach_switch_s`) | terminal |
| terminal (P65/P66 stand-in) | – | touchdown | – |

The braking target lies 60 s of reference flight beyond high gate, so the
braking law never sees small `|T|`. The approach target is 30 m above the
site descending at 1 m/s; the phase ends 6 s (three guidance periods) before
it, keeping `12/T² ≤ 0.33 s⁻²`. Switching is checked at each update, so a
hand-off happens up to one period (2 s) after the design point.

Terminal phase (simplified, not historical): hold a 1 m/s descent rate and
null horizontal velocity with a first-order loop,

```
a_cmd = (v_ref − v)/τ_v,   v_ref = (0, 0, −1 m/s),   τ_v = 4 s             (10)
```

then (8)-(9). `τ_v = 4 s` is two guidance periods, so the discrete loop gain
per update is 0.5 (stable and not oscillatory under the 2 s hold). Horizontal
position is not controlled; the small horizontal speed left at the end of
the approach phase sets the touchdown position error.

## 8. Target design (reconstructed procedure, designed values)

The historical targets are not available, so the targets are computed from
boundary states by `design_targets` (`apollo_targets.py`) once, on the
nominal scenario, and then held fixed (also for dispersed trials, as in
flight). Each quartic has five coefficients per axis, so each phase needs
five boundary conditions per axis.

Design inputs (`ApolloDesign`, all **chosen here**; the high-gate and
approach values are only loosely based on recalled Apollo figures,
[UNVERIFIED: from model knowledge]):

| Input | Value | Reason |
|---|---|---|
| High-gate position (L) | (−7700, 0, 2300) m | ~7,500 ft altitude, ~16.6° line of sight to the site |
| High-gate velocity (L) | (140, 0, −40) m/s | Constant deceleration from it reaches the approach target in ~110 s on both axes (7700 = 140·110/2; 2300 ≈ 41·110/2) |
| Approach duration | 110 s | As above |
| Approach target | 30 m above the site, velocity (0, 0, −1) m/s | Low point from which the terminal phase descends at 1 m/s |
| Braking switch | 60 s before braking target | Keeps braking gains bounded at hand-off |
| Approach switch | 6 s before approach target | Three guidance periods |
| Initial throttle of braking reference | 0.92 | Just below the band's upper edge, so max mode is used at the start, as historically |
| High-gate throttle of braking reference | 0.50 | Below the band, so the reference throttles down before high gate, which leaves thrust margin for dispersions |

Braking conditions (per axis): `r, v` at `T0` equal the nominal initial state;
`a_ref(T0) = g(r0, v0) − 0.92 · max_thrust/m0 · v0/|v0|` (thrust opposite the
initial velocity); `r, v` at `T = −60 s` equal the high-gate state. For a given
`T0` this is a 5×5 linear solve per axis (`solve_quartic`, time scaled by
`|T0|` for conditioning). `T0` itself is found by scanning `T0` from −200 s in
−10 s steps and bisecting (to 1e-3 s) the first crossing at which the
reference throttle at high gate falls to 0.50; the shortest such braking is
taken because it has the least gravity loss. Reference throttle and mass are
integrated along the reference with the trapezoid rule on 1001 points. The
design raises an error if the reference needs throttle above 1.

Approach conditions: `r, v, a` at `T = −110 s` equal the braking reference at
its hand-off (`a` continuous across the hand-off); `r, v` at `T = 0` equal the
approach target. The approach target acceleration `A` is an output.

Result on `lm_pdi_nominal` (`python3 scripts/run_apollo.py`):
`T0 = −602.84 s` (braking reference 542.8 s from PDI to high gate). Braking
reference throttle 0.92 at PDI, peak about 0.94, 0.50 at high gate. Targets
(frame L, rounded):

| | R (m) | V (m/s) | A (m/s²) | J (m/s³) | S (m/s⁴) |
|---|---|---|---|---|---|
| braking x | −2284.2 | 46.21 | −1.2704 | 1.035e-2 | 2.92e-5 |
| braking z | 333.6 | −23.79 | 0.3562 | 2.761e-3 | −5.42e-6 |
| approach x | 0 | 0 | −1.8385 | −3.086e-2 | −5.61e-4 |
| approach z | 30.0 | −1.00 | 0.1957 | −8.936e-3 | −1.65e-4 |

(y components are zero to round-off.)

## 9. Nominal closed-loop result

Conditions: `lm_pdi_nominal` (spherical rotating Moon, scenario file SHA-256
`be73ac2b…`), RK4 0.1 s, guidance 2 s, `L = 0`, no dispersions, vehicle
limits applied by the simulator. One deterministic run per row.

| Metric | Band avoided (default) | Band not avoided |
|---|---|---|
| Propellant used | 7198.7 kg | 7208.3 kg |
| Propellant remaining | 1001.3 kg | 991.7 kg |
| Time of flight | 684.7 s | 683.0 s |
| Touchdown vertical / horizontal speed | 0.997 / 6e-5 m/s | 0.997 / 6e-5 m/s |
| Terminal position error | 3.45 m | 2.70 m |
| Min glide-slope margin (5° within 10 km) | −0.30 m (at touchdown, from the 3.45 m miss) | −0.24 m |
| Commanded thrust outside bounds | 0 | 0 |
| Time in forbidden band | 0 s | 284 s |

Events (band avoided): throttle-down to throttleable mode at 222 s (altitude
15.1 km); approach phase at 546 s (altitude 2174 m, 7736 m uprange,
velocity (144.5, −35.3) m/s); terminal phase at 650 s (altitude 38 m).

The throttle-down at 222 s is much earlier than the roughly six minutes after
ignition recalled for the missions [UNVERIFIED: from model knowledge]. The
cause is this design: the reference asks for 0.92 to 0.94 throttle but max
mode delivers 1.0, so the vehicle brakes harder than the reference, the
re-planned demand falls, and it crosses 0.65 early. It is reported as found,
not tuned away; a reference designed to need slightly more than full thrust
at the start (as the historical design is recalled to have done) would delay
it.

A dozen dispersed development runs (initial position σ ≈ 1 km/200 m/300 m,
velocity σ ≈ 3/1/3 m/s, mass σ 100 kg, thrust scale σ 2 %, Isp σ 3 s; seed 1)
all landed with 7034 to 7327 kg used and touchdown speeds 0.84 to 1.25 m/s.
These were a robustness check only, not the Phase 3 Monte Carlo, and are not
results.

## 10. Tuning parameters

| Parameter | Value | How chosen |
|---|---|---|
| `ApolloDesign` fields | section 8 | Chosen before any closed-loop run from the reasons listed; not adjusted on closed-loop metrics |
| `lead_s` | 0 s | Pure law; see section 5 |
| `terminal_descent_rate_mps` | 1.0 m/s | Common soft-touchdown rate; same as the approach target |
| `terminal_tau_s` | 4 s | Two guidance periods (section 7) |
| Band thresholds | 0.65 / 0.925 | The scenario's forbidden band |

One design change was made after the first runs, and it was made for
feasibility, not for a metric: the first version imposed high-gate
acceleration on the braking reference and fixed the braking duration from
the peak throttle. On the flat-Moon placeholder that reference needed more
than full thrust for every duration tried (minimum peak about 1.15 on a coarse grid of durations), and on the
sphere the minimum peak was about 0.99 with a shape unlike the recalled
thrust history. The current conditions (thrust opposite velocity at the
start, high-gate throttle as the duration condition) give a reference within
the engine limits with the throttle-down shape described above.

## 11. Known differences from the flight algorithm

* No navigation, no state-vector or landing-site updates, no landing-point
  redesignation, no rate-of-descent manual mode; P65/P66 is replaced by (10).
* No attitude dynamics or thrust-direction limits; in flight, thrust
  direction was also constrained for crew visibility in P64.
* The engine starts at max mode immediately; the low-throttle ignition and
  trim period before full thrust is omitted.
* The time-to-go update and switching logic follow the structure recalled
  for Klumpp's description, not the Luminary code.
* Targets are designed here (section 8).
