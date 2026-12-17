# Mission 2C: entry guidance and splashdown (derivation)

Phase `entry` (docs/MISSION_CONTRACT.md, row 14) takes the command module
(CM) from entry interface (EI, 400,000 ft) to splashdown. Code:
`mission/phases/entry.py` (phase, roll loop, stages, metrics),
`mission/entry_guidance.py` (guidance), `mission/aero.py` (CM and
parachutes), `mission/atmosphere.py` (air density). Tests:
`tests/test_mission_2c_entry.py`. Assumptions E1–E10 are in
docs/ASSUMPTIONS.md ("Mission 2C"); sources in docs/SOURCES.md ("Mission 2C").

Run the nominal case and print the comparison with Apollo 11:

```bash
python3 -m mission.phases.entry        # about 7 s
```

What is historical and what is not:

| Part | Status |
|---|---|
| Entry guidance logic and constants | **Historical algorithm, reconstructed** from the Apollo 11 CM flight program listing (Colossus 2A / Comanche 055, `REENTRY_CONTROL.agc`), converted to SI and floating point; differences listed in section 5.9 |
| Guidance pad loads LAD = 0.30, LOD = 0.18 | Nominal values from the program's own variable list (`ENTRY_LEXICON.agc`); the values actually loaded for Apollo 11 were not found |
| Roll autopilot | **Simplified**: rate and acceleration limits from the entry DAP's comments; no attitude dynamics |
| Entry state, target, CM L/D, reference area, masses | Historical (70-FM-30, SP-4029, Hillje 1969) |
| Atmosphere, CM drag coefficient, parachutes | **Not from mission sources**: U.S. Standard Atmosphere 1976 and parachute data from model knowledge, all `[UNVERIFIED]` |

## 1. State, frames and equations of motion

State `x = [r, v, m]` in ECI (m, m/s, kg), GET in s (docs/CONVENTIONS.md,
"Mission conventions"). The Earth's atmosphere rotates rigidly with the
Earth, angular velocity `ω_E = OMEGA_EARTH k`, `k` the true-of-date spin
axis at EI (held fixed over the ~16 min entry; its motion is ~0.006″ per
hour).

```
dr/dt = v
dv/dt = a_grav(t, r) + a_aero(r, v, m, σ)
dm/dt = 0                       (mass steps only at parachute events, section 6)
```

`a_grav` is the mission's Earth-centred model (`forces.earth_centred_nbody`:
point-mass Earth, J2, Moon and Sun third-body terms). `a_aero` (`aero.py`):

```
v_rel  = v − ω_E × r                          air-relative velocity
q      = ½ ρ(h) |v_rel|²
D      = q C_D S / m                          drag acceleration magnitude
a_aero = −D v̂_rel + (L/D) D [cos σ û + sin σ (v̂_rel × û)]
û      = unit(r̂ − (r̂·v̂_rel) v̂_rel)           lift-up direction, ⟂ v_rel, in the (r, v_rel) plane
```

`σ` is the bank angle: 0 = full lift up, positive = lift rolled to the right
of the velocity. `h` is the WGS-84 geodetic height, computed from the
components of `r` along and across `k` (`_EntrySim.altitude`). Standard
point-mass entry equations [UNVERIFIED: from model knowledge]; the geometry
is checked in `test_lift_geometry_and_lift_to_drag`.

The guidance's measured drag "D" is the magnitude of the sensed
(non-gravitational) acceleration, `|a_aero|`, as the AGC used the PIPA
(accelerometer) magnitude (listing p. 848, "ACCELERATION USED TO APPROX DRAG").

## 2. Atmosphere (`atmosphere.py`)

U.S. Standard Atmosphere 1976 [UNVERIFIED: from model knowledge]. Below
86 km: seven layers of constant lapse rate `L_b` in geopotential altitude
`H = r₀h/(r₀+h)`, `r₀ = 6,356,766 m`, hydrostatic with constant molecular
weight:

```
T = T_b + L_b (H − H_b)
p = p_b (T_b/T)^(g₀M₀/(R*L_b))        (L_b ≠ 0)
p = p_b exp(−g₀M₀(H − H_b)/(R* T_b))  (L_b = 0)
ρ = p M₀ / (R* T)
```

86–150 km: log-linear interpolation in the standard's tabulated densities;
zero above 150 km. The Apollo 11 reconstruction used the 30° N January
atmosphere (70-FM-30 section 4), which was not available (E3).

## 3. Command module and parachutes (`aero.py`)

| Quantity | Value | Source |
|---|---|---|
| Reference area S | 129.35 ft² = 12.017 m² | HILLJE69, symbols |
| Trim L/D | 0.282 | 70-FM-30 section 4 (Apollo 11, Mach 29.5) |
| Trim C_D | 1.29, all Mach numbers | [UNVERIFIED: from model knowledge] |
| Drogues | 2 × 16.5 ft, C_D0 0.55, deploy at 24,000 ft | [UNVERIFIED: from model knowledge] |
| Mains | 3 × 83.5 ft, C_D0 0.60, deploy at 10,000 ft | [UNVERIFIED: from model knowledge] |

Drag area of a cluster: `n C_D0 π D₀²/4`. Parachutes add drag only (no lift),
inflate instantly and are not reefed (E5). The main C_D0 was chosen as a
typical ringsail value; with it the sea-level descent rate at the CM landing
weight is 9.4 m/s (31 ft/s), close to the commonly quoted ~31 ft/s
[UNVERIFIED]; this is disclosed because it means the splashdown descent rate
is not an independent result.

## 4. Roll control (`entry.py`, `RollLoop`)

The entry DAP comments (Comanche 055, `CM_ENTRY_DIGITAL_AUTOPILOT.agc`
p. 1092) give its roll limits: acceleration A = 9.1 deg/s², maximum rate
VM = 20 deg/s, roll period 2 s, DAP cycle 0.1 s. Model, every 0.1 s:

```
e      = bank error, shortest way round, or through 0 (lift up) if the guidance asked to roll over the top
ω_want = sign(e) min(VM, sqrt(2 A |e|))
ω     ← ω + clip(ω_want − ω, ±A Δt),   σ ← σ + ω Δt
```

The bank is held constant over each RK4 step (zero-order hold). Deadbands,
jet logic and pitch/yaw are not modelled (E6).

## 5. Entry guidance (`entry_guidance.py`)

The guidance is the Colossus 2A entry program for Apollo 11 (listing pages
844–882). It runs every 2 s (the AGC's entry cycle). Each subsection names
the listing labels. Constants are converted to SI in the module's header
table, which keeps the listing's value next to each.

### 5.1 Units and scaling

The AGC stored fixed-point numbers with scale factors in the variable list
(`ENTRY_LEXICON.agc`): speeds per 2 VSAT, VSAT = 25,766.1973 ft/s;
accelerations per 805 ft/s² (25 g); ranges per 2π (21,600 n mi, one n mi = one
arc-minute); `RE` = 21,202,900 ft. A constant written `2DEC x Bn` is
`x · 2ⁿ`. Each formula below was obtained by multiplying the stored
operands' scale factors through the instruction sequence; where the
listing's own comment states the formula, the comment was used as a check.
One example, the up-control gain FACTOR: the sequence `DLOAD A1, DSU Q7,
PDDL D, DSU Q7, DDV` divides the accumulator `D − Q7` by the value popped
from the push-down list, so `FACTOR = (D − Q7)/(A1 − Q7)`, consistent with
the lexicon's "maximum value 1". (A first version had the ratio inverted;
the up-control loop then oscillated with gains up to 10× too high, which is
how the error was found.)

`g = 32.2 ft/s²` is the AGC's g; `HS = 28,500 ft` its scale height;
`C1 = 1.25`.

### 5.2 Targeting (TARGETNG, UPDATERT, GETETA; p. 848–851)

```
V      = |v| (inertial; Earth-relative once RELVELSW is set, section 5.7)
VSQ    = V²/VSAT²,   LEQ = (VSQ − 1) g        excess of centrifugal over gravity
ṙ      = v · r̂
UNI    = unit(V × R)                            points to the right of the track
R_T    = target unit vector rotated with the Earth to t + t_go
t_go   = 1000 s × THETAH   before the final phase   (KTETA)
       = THETAH · RE / V    in the final phase       (KT1)
       = 0                  once RELVELSW is set
THETAH = arccos(R_T · r̂)                        range to target (rad)
LATANG = R_T · UNI                              crossrange (rad, small-angle)
GONEBY = ((R_T × r̂) · UNI < 0)                  past the target
```

The target is 13.32° N, 169.17° W (70-FM-30 section 6.1) on the ellipsoid.

### 5.3 Initial roll (INITROLL, KATEST; p. 853–854), program P63/P64

Before 0.05 g: hold lift up (`HEADSUP`, Apollo 11 entered lift up, 70-FM-30
section 5.1.1). On the first cycle with `D ≥ 0.05 g` (P64):

```
KA  = min(1.3 (LEQ/g)³ g + 0.2 g, 1.5 g)       drag level that starts constant drag
D0  = (360/128.8) LEQ + 40 ft/s²               constant-drag level (= 90 (VSQ−1) + 40 ft/s²)
L/D = +LAD, or −LAD if V − 26,600 ft/s + 19,749,550 ft/s · (ṙ/V)³ ≥ 0 (shallow entry)
if V < 27,000 ft/s: go to the Kepler phase logic instead
```

Later cycles: while `ṙ < −700 ft/s`, keep L/D if `D ≤ KA`, otherwise use
constant drag; once `ṙ ≥ −700 ft/s`, go to HUNTEST.

### 5.4 Constant drag (CONSTD, p. 867)

```
ṙ_ref = −2 HS D0 / V
L/D   = −LEQ/D0 + C16 (D − D0) − C17 (ṙ − ṙ_ref),   C16 = 0.01 per ft/s², C17 = 0.001 per ft/s
```

`−LEQ/D0` is the lift that holds a level path at drag D0; the other terms
are proportional feedback. NEGTESTS (p. 866): if `D > 175 ft/s²` (5.4 g),
negative L/D is set to 0 and the next roll goes over the top. Checked in
`test_constant_drag_law_on_reference_is_equilibrium_glide`.

### 5.5 HUNTEST and range prediction (HUNTEST, RANGER, NEGAMA; p. 855–863)

HUNTEST builds an analytic "up-control" trajectory from the present state
to an exit (or near-exit) point and predicts the total range to splashdown.
With `T = LAD` if `ṙ < 0`, else `LEWD` (the up-control reference L/D, first
0.15):

```
V1   = V + ṙ/T                                   speed at the end of the pull-up
A0   = (V1/V)² (D + ṙ²/(2 C1 HS T))              drag there;  A1 = D (or A0 if ṙ ≥ 0)
V1  −= 1000 ft/s  if L/D < 0
ALP  = 2 C1 HS A0 / (LEWD V1²)
FACT1 = V1/(1 − ALP),   FACT2 = ALP(ALP − 1)/A0
VL   = FACT1 (1 − sqrt(Q7 FACT2 + ALP))          exit speed at drag Q7 (Q7 = 6 ft/s²)
γL1  = LEWD (V1 − VL)/VL                         simple exit flight-path angle
```

If `VL < 18,000 ft/s`: go to the final phase. If `VL > VSAT`: constant drag
this cycle. Otherwise the "hook" correction (DVL = min(VSAT, V1) − VL):

```
DHOOK = ((1 − VS1/FACT1)² − ALP)/FACT2,   AHOOK·DVL = 0.25 (DHOOK/Q7 − 1)
γL    = γL1 − (g/DHOOK)(DVL/VL)² (1 + AHOOK·DVL)
```

If `γL < 0` (no skip needed), NEGAMA moves VL to where γL = 0 and resets
Q7 to the drag there (`Q7 = ((1 − VL/FACT1)² − ALP)/FACT2`). This is what
happens on the Apollo 11 range: Q7 becomes ~35 ft/s² (1.1 g), matching the
1.057 g "termination acceleration" in 70-FM-30 Table I. Then `γL1 ← γL1 +
0.5 (γL − γL1)`.

Predicted range (RANGER), all central angles:

```
E      = sqrt(1 + (VL²/VSAT² − 2)(VL²/VSAT²) cos²γL)
ASKEP  = 2 arcsin(VL²/VSAT² cosγL sinγL / E)           Kepler arc above the atmosphere
ASP1   = (−1152 + 500 LAD) n mi + 0.07 n mi/(ft/s) · VL  final-phase range
ASPUP  = (HS/RE) ln(VL² A0/(V1² Q7)) / γL1             up-control range
ASPDWN = −ṙ V/(RE A0 LAD)                              range during the pull-out
ASP3   = 7050 n mi/rad · (0.0349 − γL)                 flight-path-angle correction
ASP    = ASKEP + ASP1 + ASPUP + ASP3 + ASPDWN
```

(`cos γL` uses the listing's truncated series `1 − γL²/2`, and `sin γL` is
`γL`.) If `|ASP − THETAH| < 25 n mi` go to up-control (P65). Otherwise, on
the first pass with ASP too long, continue constant drag; else a secant step
on LEWD:

```
ΔLEWD ← ΔLEWD · DIFF/(DIFF_old − DIFF),  DIFF = ASP − THETAH,  ΔLEWD₀ = −0.05
```

and repeat (the AGC did this in a background job within the cycle; here up to
20 iterations per cycle; if none converges, the previous roll command is
kept and the cycle is counted in `solver_log`).

### 5.6 Up-control (UPCONTRL, DOWNCNTL; p. 864–868), P65

```
if D > 140 ft/s²: suppress lateral switching this cycle
if V > V1 (still pulling out), DOWNCNTL:
    ṙ_ref = LAD (V1 − V),   D_ref = (V/V1)² A0 − LAD (V − V1)²/(2 C1 HS)
    L/D   = LAD + C16 (D − D_ref) − C17 (ṙ − ṙ_ref)
if D < Q7: Kepler phase (P66)
if ṙ < 0 and V < VL + 500 ft/s: final phase (P67)
if D > A0: L/D = LAD
else:
    V_ref = FACT1 (1 − sqrt(FACT2 D + ALP)),  ṙ_ref = LEWD (V1 − V_ref) − hook term
    FACTOR = (D − Q7)/(A1 − Q7)   (updated only while D ≥ 40 ft/s²)
    Δ(L/D) = −0.0034 s/ft · FACTOR [ 3.4 s · FACTOR (ṙ − ṙ_ref) + V − V_ref ]
    |Δ| > 0.1 is compressed to 0.1 + 0.1(|Δ| − 0.1)
    L/D = LEWD + Δ(L/D), then NEGTESTS
```

The hook term is `(g/DHOOK)(1 + AHOOK·DV)DV²/V_ref` with `DV = VS1 − V_ref`
when `VS1 > V_ref`.

### 5.7 Kepler and final phases (KEP2, PREDICT3, GLIMITER; p. 869–872), P66/P67

Kepler (P66): hold the last roll command (0 below 0.05 g) until
`D > 6.5 ft/s²`, then final phase. Not entered on the Apollo 11 range, in
agreement with 70-FM-30, which lists no P66.

Final phase (P67) sets the final-phase flag; once `V < VSAT/2` it switches
to Earth-relative velocity (RELVELSW). Each cycle, with the 13-point reference
table interpolated linearly in V (table decoded in the module, checked in
`test_final_phase_table_decoding`):

```
R_p = R_togo(V) + (∂R/∂D)(V) · (D − D_ref(V)) + (∂R/∂ṙ)(V) · (ṙ − ṙ_ref(V))
L/D = LOD + 4 (THETAH − R_p) / (∂R/∂(L/D))(V)
L/D = −LAD if past the target;   steering stops when V < 1000 ft/s
```

The factor 4 is the listing's "SL 5" over-control gain. G-limiter (p. 872):
if `D > 4 g`, command L/D = LAD when `D > 8 g` or when
`ṙ + sqrt(2HS(8g − D)(LEQ/8g + LAD) + (2HS·8g/V)²) < 0`.

### 5.8 Lateral logic and roll command (LIMITL/D, p. 873)

```
Y = (LAD/24) VSQ + 0.00012 rad                  crossrange corridor half-width
if |L/D| ≥ LAD cos 15°:
    if banked toward the target: L/D₁ = LAD cos15° sign(L/D)  (keep ≥ 15° of bank), no switch test
    else Y ← Y/2
switch the bank side if banked away from the target and |LATANG| > Y (unless suppressed)
σ_cmd = side · arccos(clip(L/D₁/LAD, −1, 1))
```

No lateral logic once past the target. Checked in
`test_lateral_switch_reverses_bank_outside_corridor`.

### 5.9 Differences from the flight program

- Floating point instead of fixed point; no overflow branches except where
  they carry logic (LEWD overflow).
- Navigation is perfect: the guidance gets the true state and the true
  sensed acceleration. The AGC integrated IMU data (AVERAGE G) and smoothed
  D with an exponential-atmosphere prediction (GETETA), which is omitted.
- HUNTEST iterates within the cycle instead of in a lower-priority job.
- Restart protection, displays (P61, P62, DSKY nouns), EMS and the entry
  initialization programs are not modelled.
- Bank sign convention: positive = lift right here; the AGC's ROLLC has the
  opposite sign.
- LAD and LOD are the lexicon nominals 0.30 and 0.18. The simulated vehicle
  has L/D 0.282 (70-FM-30), so, as on the real flight, the guidance's LAD is
  not the vehicle's L/D.

## 6. Stages, events and masses (`entry.py`)

| Stage | Forces | Ends |
|---|---|---|
| Guided | gravity + CM drag and lift, bank from the guidance | geodetic altitude 24,000 ft (drogues) |
| Drogues | gravity + CM drag + drogue drag | 10,000 ft (mains) |
| Mains | gravity + CM drag + main drag | altitude 0 (splashdown) |

RK4 step 0.1 s (also the roll-loop period), guidance every 2.0 s (20 steps),
both fixed. Stage ends are found by bisection on the step to 1 µs. Samples
are recorded every 1 s and at each event.

Mass: constant during the guided stage (as in 70-FM-30's reconstruction,
section 4). At drogue deploy, main deploy and splashdown the CM mass is
reduced by the differences between the SP-4029 weights "CM at entry",
"drogue deployment", "main parachute deployment" and "landing" (491.8,
284.8 and 445.9 lb). These are bookkeeping steps that reproduce the recorded
weights, not modelled ablation, propellant dumping or jettisons (E7).

Simulated events: entry interface, each guidance program change (P64, P65,
P66, P67), each lateral switch, maximum load factor (guided stage), steering
off, drogue deploy, main deploy, splashdown. Any vehicle other than the CM
in the start state (for example a tracked SM) is dropped at EI with an event.

Metrics (`PhaseResult.metrics`, units in the names) include the splashdown
latitude/longitude and miss from the target (`target_error_splashdown_miss_m`,
haversine on a 6,371,008.8 m sphere), the comparison values with `hist_`
prefixes and their differences, and the step sizes.

## 7. Results: nominal entry from the historical EI state

Start: `reference.entry_interface_state()` (70-FM-30 BET: 36,194.368 ft/s,
γ = −6.48°, 3.1933° S 171.9603° E, GET 195:03:05.66, 12,095.5 lb). Command
`python3 -m mission.phases.entry` (run 2026-12-17, 6.7 s wall clock):

| Quantity | Simulated | Apollo 11 | Source of the historical value |
|---|---|---|---|
| EI to 0.05 g | 28 s | 30 s | 70-FM-30 §5.1.1 |
| Maximum load factor | 6.48 g | 6.73 g | 70-FM-30 §4.1 |
| EI to maximum load | 82.3 s | 82 s | 70-FM-30 §5.1.2 |
| First minimum altitude | 55.95 km | 55.51 km (182,109 ft) | 70-FM-30 §5.1.2 |
| EI to first minimum altitude | 87 s | 88 s | 70-FM-30 §5.1.2 |
| EI to up-control (P65) | 110 s | 118 s | 70-FM-30 §5.1.3 |
| EI to final phase (P67) | 194 s | 200 s | 70-FM-30 §5.1.3–5.1.4 |
| Inertial speed at P67 | 6,504 m/s | 6,496 m/s (21,311.4 ft/s) | 70-FM-30 §5.1.4 |
| Second altitude maximum | 67.08 km | ≈ 67.06 km (≈ 220,000 ft, partly illegible) | 70-FM-30 §5.1.4 |
| EI to second maximum | 250 s | 256 s | 70-FM-30 §5.1.4 |
| Lateral switches | 4 (148, 382, 436, 472 s) | 3 (376, 436, 468 s) | 70-FM-30 §5.1.4 |
| EI to drogue deploy | 571.3 s | 553 s (541.2 s from SP-4029 GETs) | 70-FM-30 §6.2; SP-4029 Timeline |
| EI to splashdown | 938.4 s | 929.3 s | SP-4029 Timeline |
| Relative entry range | 1,499.0 n mi | 1,497 n mi | 70-FM-30 §5.1.1 |
| Splashdown miss from target | 0.81 n mi | 1.7 n mi | 70-FM-30 §1 |
| Splashdown position | 13.328° N, 169.181° W | 13.30° N, 169.15° W | SP-4029; 70-FM-30 §6.1 |
| Guided-stage HUNTEST cycles / failures | 17 / 0 | – | – |

Reading of the comparison:

- The hypersonic part (to P67) is close to the record: the timing of 0.05 g,
  the peak load time, the first dip, the switch to the final phase and the
  speed there agree within a few seconds and 0.1–1 %. The peak load is
  0.25 g low; a likely cause is the atmosphere and constant-C_D model, but
  this was not isolated.
- The HUNTEST solution looks like the flight's: exit speed VL 21,932 ft/s and
  exit drag Q7 35.3 ft/s² (1.10 g) against 22,090 ft/s and 1.057 g in
  70-FM-30 Table I (values read from an OCR'd table, so approximate).
- Three of the four simulated roll reversals fall within 6 s of the three
  recorded ones; the extra one at 148 s is in up-control, where the flight
  had none.
- The subsonic and parachute part is slower than the record (drogues 18 to
  30 s later, splashdown 9 s later; drogue-to-main 67 s against about 50 s).
  This is where the model is weakest (constant C_D, unverified parachute
  data, no reefing), and no attempt was made to fit it.
- The miss (0.8 n mi) is smaller than the flight's (1.7 n mi), but the
  simulation has perfect navigation, while the flight's miss includes
  navigation error; the two numbers are not a like-for-like comparison.

Deterministic off-nominal checks (not a dispersion study), same code, EI
flight-path angle changed with speed and heading kept:

| EI γ (deg) | Miss (n mi) | Max load (g) | Relative range (n mi) |
|---|---|---|---|
| −6.08 | 0.31 | 4.59 | 1,499.2 |
| −6.28 | 0.25 | 6.35 | 1,499.2 |
| −6.48 (nominal) | 0.81 | 6.48 | 1,499.0 |
| −6.68 | 0.66 | 7.46 | 1,499.1 |
| −6.88 | 0.41 | 8.44 | 1,499.1 |

Moving the target along the track (target latitude/longitude shifted by
k·(0.64°, 0.77°), k = −3, 2, 4, 8, ranges 1,321 to 1,969 n mi) gave misses of
0.41, 0.87, 1.43 and 0.62 n mi with HUNTEST converging in every case
(script not kept in the repository; the code path is the same as the nominal
run's). The Kepler phase was not entered for any of these ranges.

## 8. Limitations and open questions

- Perfect navigation (no IMU errors, no AVERAGE G); the miss is therefore
  guidance plus model error only.
- Constant C_D at all Mach numbers, no trim-angle variation, constant L/D
  0.282; the real CM's L/D varied with Mach and trim (Apollo 4 averaged
  0.368, Hillje 1969).
- Atmosphere differs from the one used in the 1970 reconstruction.
- Parachute model unverified, no reefing or inflation transient: the
  load at parachute opening (`max_load_parachute_stages_g`, about 12.7 g at
  main deploy) is an artifact of instant inflation and must not be quoted.
- Apollo 11's actual pad-loaded LAD and LOD were not found; the lexicon's
  nominal values are used.
- Open question for Phase 3: the entry state handed over by the transearth
  coast (2A) will differ from the BET state; the guidance tolerated
  ±0.4° in γ above, but a larger difference (or a different EI GET, which
  moves the target relative to the CM) should be checked when the chain runs.
