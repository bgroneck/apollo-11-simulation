# Mission 2A, part 1: Saturn V ascent, parking orbit and TLI burn

Code: `mission/phases/launch.py`, `mission/phases/saturn_v.py`,
`mission/phases/parking_orbit.py`, `mission/phases/tli.py`.
Translunar design, coasts and lunar-orbit phases: `docs/derivation_2A_translunar.md`.
Frames, time and the equations of motion: `docs/CONVENTIONS.md` ("Mission conventions").

Source ids: SP4029 (NASA SP-2000-4029 tables), AS506EVAL (*Saturn V Launch
Vehicle Flight Evaluation Report AS-506 Apollo 11 Mission*, MPR-SAT-FE-69-9,
[pdf](https://ibiblio.org/apollo/Documents/lvfea-AS506-Apollo11.pdf), read
through a web-fetch text extraction on 2026-12-17; some tables were garbled
and were not used). Values without a source are marked
[UNVERIFIED: from model knowledge] here, in the code and in `docs/SOURCES.md`.

**What is historical and what is not.** The stage masses, cutoff times,
residuals, the S-IC sea-level Isp, the insertion state and the TLI orbit
values are historical (SP4029, AS506EVAL). The S-IC pitch program and the
upper-stage steering are *reconstructions in simplified form*: the
real S-IC flew a tabulated time polynomial and the real S-II/S-IVB flew the
Iterative Guidance Mode (IGM) with closed-form equations. Here the S-IC uses
a pitch kick plus gravity turn, and the upper stages use the IGM's
linear-tangent steering form with coefficients found numerically.

## 1. Dynamics

State `x = [r, v, m]` in ECI (m, m/s, kg), integrated with fixed-step RK4
(`mission/propagate.py`):

```
dr/dt = v
dv/dt = a_grav(t, r) + a_drag(t, x) + T(t) u / m
dm/dt = -mdot                                  (constant per engine set)
```

- `a_grav`: Earth point mass + J2 + Moon + Sun (`forces.earth_centred_nbody`).
- `a_drag = -(1/2) ρ(h) |v_rel| C_D(M) A / m · v_rel`, with
  `v_rel = v - ω_E × r` (atmosphere co-rotating with the Earth, ω_E from
  `frames.eci_to_ecef_matrix`), `A = π (10.06 m / 2)²`
  [Saturn V diameter 33 ft, UNVERIFIED], `M = |v_rel| / a(h)`.
- `ρ, p, a`: US Standard Atmosphere 1976 below 86 km (seven layers, standard
  constants [UNVERIFIED: from model knowledge]); above 86 km an exponential
  decay with a 6 km scale height (modelling choice; negligible effect).
- `C_D(M)`: a generic slender-vehicle table (0.25 subsonic, 0.50 at
  Mach 1.1-1.3, 0.22 at Mach 10) [UNVERIFIED; not Saturn V wind-tunnel data].
- Height `h`: geocentric radius minus the WGS-84 ellipsoid radius at the
  geocentric latitude (`cislunar.ellipsoid_height`, within 20 m of the
  geodetic height at 122 km, test).

Steps: 0.2 s during the S-IC (thrust and drag change fast), 0.5 s for the
S-II and S-IVB; IGM predictor 2 s. Guidance: S-IC program evaluated every
0.2 s; IGM steering every 2 s with zero-order hold (the guidance cycle
restarts at each staging event, where a new propagation leg begins).

## 2. Propulsion model and calibration

Each engine set burns at a constant mass flow `mdot`. Thrust per engine:

```
T = mdot g0 Isp_vac - p(h) A_e,    A_e = mdot g0 (Isp_vac - Isp_sl) / p0
```

so `T = mdot g0 Isp_sl` at sea-level pressure `p0 = 101,325 Pa` and
`T = mdot g0 Isp_vac` in vacuum. The pressure term is applied to the F-1s
only; the J-2s start above 60 km.

Mass flows are **calibrated** to history (this is a calibration, not a prediction):

| Stage | Equation | Inputs (source) | Result |
|---|---|---|---|
| S-IC | `mdot_e = (P_load - P_holddown - P_resid) / (5 t_CECO + 4 (t_OECO - t_CECO))` | P_load = SP4029 ground-ignition LOX + RP-1 (2,145,798 kg); P_holddown = 39,374 kg (AS506EVAL §5.2); P_resid = 18,041 + 13,954 kg (AS506EVAL §5.5); t_CECO = 135.20 s, t_OECO = 161.63 s (AS506EVAL §5.1) | 2,653.7 kg/s per F-1 |
| S-II | `mdot_e = (P_load - P_resid) / (5 (t_CECO - t_ESC) + 4 (t_OECO - t_CECO))` | P_load (SP4029, 443,235 kg); P_resid = 3,388 kg; t_ESC = 163.04, t_CECO = 460.62, t_OECO = 548.22 s (AS506EVAL §6.1) | 239.3 kg/s per J-2 |
| S-IVB | `mdot = (P_load - P_EOI) / t_burn1`, `P_EOI = m_EOI - (S-IVB dry + IU + SLA + CSM + LM)` | m_EOI = 135,669 kg vehicle mass at insertion (AS506EVAL "Mission Plan"); t_burn1 = 147.1 s (AS506EVAL §1); module masses from SP4029 (`reference.module_masses`) | 211.3 kg/s |

Isp: F-1 sea level 264.9 s (AS506EVAL Table 5-1, predicted, engine 1);
F-1 vacuum 304 s and J-2 421 s [UNVERIFIED: from model knowledge].
Check: the calibrated F-1 sea-level thrust is 6.89 MN per engine against the
AS506EVAL predicted 6.727 MN (2.5 % higher; the calibration folds the
hold-down ramp and engine-to-engine differences into one number). Test:
`tests/test_mission_2a_models.py::test_engine_calibration_uses_usable_propellant_at_historical_cutoffs`.

Hold-down: the 39,374 kg burned on the pad is removed at GET 0 and recorded
as a Burn with zero Δv (so propellant budgets add up); the vehicle is
released at GET 0 (SP4029 lists first motion at 0.63 s).

Staging timeline (GET s): S-IC/S-II separation 162.30 (SP4029); S-II
aft-interstage jettison 192.3 and launch-escape tower jettison 197.9
[UNVERIFIED: from model knowledge]; S-II/S-IVB separation 549.00 and S-IVB
ignition 552.20 (SP4029). Jettisoned modules are removed from the mass at
those times. Thrust build-up and tail-off transients are not modelled.

## 3. S-IC program (reconstructed, simplified)

Directions use the local geodetic frame (east, north, up = WGS-84 ellipsoid
normal). Using the geocentric radial direction as "up" instead made the
vertical rise drift south by several metres per second (the inertial pad
velocity is not along the geocentric horizontal), so the plumb-line normal
is used, as a real vehicle's vertical reference would be.

1. `t < 12 s`: thrust along local up (vertical rise; tower clearance and the
   start of the roll/pitch program at about 12 s are UNVERIFIED).
2. `12 s ≤ t < 22 s`: thrust tilted linearly in time from vertical by up to
   `δ` toward the flight azimuth 72.058° (SP4029 Summary).
3. `t ≥ 22 s`: hold the kick attitude until the air-relative velocity has
   tilted by as much, then thrust along `v_rel` (zero angle of attack, a
   gravity turn) until OECO.

`δ` is the single free parameter. It is solved by Newton shooting
(`targeting.shoot`, tolerance 0.01°) so that the space-fixed flight-path
angle at OECO equals SP4029's 19.114°: **δ = 1.339°**. Altitude, speed and
heading at OECO are then results (table below).

## 4. Upper-stage steering (IGM form, numerical coefficients)

Thrust direction from S-II ignition to S-IVB cutoff:

```
u(t) ∝ x̂ + (A + B τ) ŷ + (C + D τ) ẑ,     τ = t - t_ESC
```

with a fixed inertial basis: `ẑ` = target orbit normal, `ŷ` = radial unit
vector at the aim point, `x̂ = ẑ × ŷ` (downrange). This is the
linear-tangent law, optimal for a flat-Earth, uniform-gravity, vacuum
problem, which is the form the Saturn IGM used in pitch and yaw
[form: UNVERIFIED: from model knowledge].

Targets (from `reference.eoi_state()`, the SP4029 insertion row): radius
`r_T`, inertial speed `v_T`, flight-path angle `γ_T`, orbit plane
(normal `ĥ_T`). Cutoff when `|v| = v_T`. With the cutoff fixing the
speed, the four coefficients `p = (A, B, C, D)` are solved from four
residuals at the predicted cutoff:

```
g(p) = [ |r| - r_T,  γ - γ_T,  ĥ·e1,  ĥ·e2 ]      (e1, e2 ⟂ ĥ_T)
```

The predictor flies the remaining stage sequence (S-II five then four
engines, staging coast, S-IVB) with Earth J2 gravity and no drag, RK4 at
2 s. Newton shooting with forward-difference Jacobians
(`targeting.shoot`; steps 1e-4 / 1e-6 s⁻¹; tolerances 50 m, 2e-5 rad,
2e-6, 2e-6). The coefficients are re-solved every 10 s and frozen once the
predicted time to cutoff is under 40 s (like the IGM's terminal freeze;
both values are modelling choices). Starting guess: the current velocity's
pitch and yaw tangents in the basis, decreasing linearly to zero at the
historical cutoff time. Every solve is logged with its status; in the
nominal run all 51 IGM solves (and the S-IC kick solve) converged.

**TLI** uses the same law and predictor (S-IVB only) with different
targets, explained in `docs/derivation_2A_translunar.md` section 4: the
target conic's eccentricity, plane and perigee direction, with cutoff on
specific energy.

## 5. Parking orbit

Coast from insertion (S-IVB cutoff + 10 s, the SP4029 definition) to the
historical TLI ignition (002:44:16.2) with the Earth-centred n-body model at
10 s. S-IVB venting and attitude-control thrust are not modelled.

## 6. Results against history (nominal run, `scripts/run_mission_2a.py`)

| Quantity | Simulation | History | Source |
|---|---|---|---|
| S-IC OECO altitude | 66.9 km | 66.1 km | SP4029 ascent |
| S-IC OECO space-fixed speed | 2,770.5 m/s | 2,764.1 m/s | SP4029 ascent |
| S-IC OECO flight-path angle | 19.114° (solved) | 19.114° | SP4029 ascent |
| S-II OECO altitude | 184.3 km | 187.3 km | SP4029 ascent |
| S-II OECO speed | 6,905.6 m/s | 6,916.2 m/s | SP4029 ascent |
| S-II OECO flight-path angle | 0.88° | 0.62° | SP4029 ascent |
| S-IVB first cutoff | 706.9 s | 699.3 s | SP4029 |
| S-IVB first-burn duration | 154.7 s | 147.1 s | SP4029 / AS506EVAL |
| Vehicle mass at insertion | 134,056 kg | 135,669 kg | AS506EVAL |
| Parking orbit perigee / apogee | 183.3 / 185.9 km | 183.2 / 185.9 km | SP4029 (98.9 / 100.4 n mi) |
| Inclination | 32.521° | 32.521° | SP4029 |
| Period | 88.18 min | 88.18 min | SP4029 |
| Mach 1 | 64.2 s | 66.3 s | SP4029 timeline |
| Maximum dynamic pressure | 75.4 s, 32.8 kPa | 83.0 s | SP4029 timeline (time only) |

Hand-off error at insertion against the SP4029 state: radius -12 m, speed
-0.02 m/s, plane 0.0009°, position 30 km (along track, because cutoff came
7.6 s later than history). The S-IVB needs 7.6 s and 1.6 t more than
history for the first burn; plausible causes are the generic drag table and
the J-2 Isp of 421 s (UNVERIFIED), neither of which was tuned.

TLI (details in the translunar derivation): cutoff GET 002:49:58 vs
002:50:03 (SP4029), duration 341.8 s vs 346.8 s, achieved Δv 3,195 m/s vs
3,050 m/s, C3 -1.474 vs -1.4875 km²/s² (AS506EVAL Table 4-2), eccentricity
0.9757 vs 0.9754, S-IVB propellant left 2.2 t.

## 7. Limitations

- Point mass: no attitude dynamics, no engine-out, no thrust misalignment,
  no POGO or structural limits, no wind.
- Generic drag table; the S-IC kick angle absorbs its error through the
  OECO flight-path-angle condition.
- Calibrated constant mass flows; the S-II engine mixture-ratio shift and
  thrust transients are not modelled.
- The IGM is represented by its steering form only; the real closed-form
  time-to-go and coefficient equations, the chi-tilde guidance and the
  pre-IGM S-II steering are not implemented.
