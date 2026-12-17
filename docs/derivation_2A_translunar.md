# Mission 2A, part 2: TLI design, translunar coast, LOI, DOI to PDI, and transearth coast

Code: `mission/phases/tli.py`, `coast.py`, `loi.py`, `predescent.py`,
`cislunar.py`, `maneuver.py`, `spacecraft.py`. Ascent and the S-IVB steering
law: `docs/derivation_2A_ascent.md`. Frames and equations of motion:
`docs/CONVENTIONS.md`. Source ids as in `docs/SOURCES.md` (SP4029 =
NASA SP-2000-4029 Apollo 11 tables; AS506EVAL = Saturn V flight evaluation
report; 70FM30 = Apollo 11 entry postflight analysis).

**Historical vs. simulated.** Maneuver times, Δv magnitudes, durations,
masses and target orbits named below are historical. The targeting
(what each burn aims for and how it is solved) is this project's
**simplified reconstruction**: Apollo's ground (RTCC) and onboard (CMC
P30/P40, LGC P40) targeting used conic and precision-integrated
predictors and cross-product steering; here every burn is targeted by
Newton shooting through the same n-body model and finite-burn model the
simulation then flies.

## 1. Coast propagation (`cislunar.coast`)

Restricted n-body gravity (Earth point mass + J2, Moon, Sun; `docs/CONVENTIONS.md`),
RK4 with a step that depends on the region:

| Region | Condition | Origin | Step |
|---|---|---|---|
| near-Earth | `|r| < 48,000 km` (leave at 50,000 km) | Earth (ECI) | 10 s |
| far | otherwise | Earth (ECI) | 60 s |
| near-Moon | `|r - r_Moon| < 66,000 km` (leave at 68,000 km) | Moon (MCI) | 10 s |

The 2,000 km hysteresis stops a leg from ending as soon as it starts. Only
the origin and the step change between legs; the physics is the same.
Test: a far-to-near-Earth multi-leg coast agrees with a single 10 s
Earth-centred integration to under 5 m after 12 h
(`tests/test_mission_2a_models.py`).

Stops: fixed GET; perilune (first zero of `r·v` relative to the Moon inside
the near-Moon region, located by bisection to 1 ms); entry interface
(height 400,000 ft = 121,920 m above WGS-84, with the height computed as
`|r| - R_ellipsoid(geocentric latitude)`, within 20 m of the geodetic
height, test).

## 2. Engines (`spacecraft.py`)

| Engine | Thrust | Isp | Source |
|---|---|---|---|
| SPS | 94.2 kN | 315.1 s | **Derived** from SP4029 LOI-1: `Isp = Δv / (g0 ln(m0/mf))` with Δv 2,917.5 ft/s, m0 96,061.6 lb, mf 72,037.6 lb; `T = Isp g0 (m0 - mf) / 357.53 s` |
| SM RCS (4 thrusters) | 1,780 N | 290 s | [UNVERIFIED: from model knowledge] |
| LM DPS | 45,040 N max | 311 s | `descent/scenarios/lm_pdi_nominal.json` (UNVERIFIED there) so DOI and the powered descent share one engine model |
| J-2 (S-IVB) | 872 kN | 421 s | ascent derivation, section 2 |

Corrections under 3 m/s use the RCS instead of the SPS (modelling choice).
RCS propellant is taken from the SM module (RCS and SPS propellant are not
separated, docs/ASSUMPTIONS.md M10).

## 3. Finite burns (`maneuver.py`)

A spacecraft burn is specified as an LVLH Δv vector at ignition,
`Δv = (Δv_x radial out, Δv_y along-track, Δv_z orbit normal)` relative to the
central body of the force model (like an Apollo External ΔV PAD). During the
burn:

```
u(t) = C_LVLH(r, v)ᵀ Δv / |Δv|     (re-evaluated every 2 s, held in between)
cutoff when  Isp g0 ln(m0 / m) = |Δv|
```

The thrust direction is held in the rotating LVLH frame (an orbital-rate
attitude hold), and cutoff is on the accelerometer-sensed Δv, located by
bisection to 1e-4 s. RK4 step 0.2 s. This is a simplification of Apollo's
P40 cross-product steering (which steered the thrust onto a
velocity-to-be-gained vector updated from Lambert solutions). Because every
burn is targeted through this same model, finite-burn and steering losses
are absorbed by the targeting. Tests: requested Δv reached to the cutoff
tolerance, LVLH components constant, propellant-limited cutoff detected.

## 4. TLI (`tli.py`)

### 4.1 Lunar-arrival targets (`spacecraft.lunar_arrival_targets`)

| Target | Value | Built from |
|---|---|---|
| Perilune altitude (above R_MOON) | 60.0 n mi + 11.1 km = 122.2 km | SP4029 LOI-1 perilune plus the drop caused by the finite LOI-1 burn (section 6) |
| Perilune GET | LOI-1 ignition + 357.53 s / 2 = 075:52:49.1 | SP4029 LOI-1 ignition and duration |
| Landing site in the orbit plane at touchdown | crossrange 0 at GET 102:45:39.9 | SP4029 site and landing time |

The crossrange is `R_MOON asin(ĥ · ŝ(t_td))`, with `ĥ` the unit orbit normal
at perilune (MCI) and `ŝ` the site's unit vector in MCI at the touchdown GET.

### 4.2 Impulsive design

At the historical mid-burn time `t_mid` = TLI ignition + 346.83 s / 2 the
parking-orbit state gets an impulsive LVLH Δv `p` (3 unknowns). The coast
then applies the evasive maneuver impulsively at its flight-plan time
(section 5) and stops at perilune. Newton shooting on
`g(p) = [h_p - h_T, t_p - t_T, crossrange]` (tolerances 100 m, 1 s, 100 m;
finite-difference step 0.01 m/s).

The starting guess matters because two families of solutions exist: passing
on one side of the Moon gives a prograde lunar orbit, on the other a
retrograde one (Apollo's orbits were retrograde, moving east to west over
the site). An exploratory scan of along-track Δv 3,120-3,170 m/s and radial
Δv -300..300 m/s (scripts in the PR description) showed retrograde arrivals
near `(-150, 3160, 0)` m/s, which is the default guess. The solution is
checked for a retrograde orbit (inclination to the lunar equator 175.5°).

### 4.3 Flight

The design's post-impulse osculating Earth conic gives the S-IVB targets:
specific energy `E_T`, eccentricity `e_T`, orbit normal `ĥ_T` and
perigee direction `ê_T`. The S-IVB second burn starts at the historical
ignition GET and flies the linear-tangent law (ascent derivation section 4)
with cutoff when `E = E_T` and residuals
`[|e| - e_T, ĥ·p1, ĥ·p2, ê·(ĥ_T × ê_T)]` (tolerances 5e-5, 2e-6, 2e-6,
2e-5 rad). The resulting conic matches the design to 1e-5 in eccentricity
and 1e-7 rad in plane, but the finite burn reaches it at a slightly
different time and place than the impulse, so a small arrival error remains
for the midcourse corrections, as on the real flight.

### 4.4 Finding: TLI out-of-plane component

The design needs an out-of-plane Δv of **-441 m/s** (total design Δv
3,179 m/s, flown 3,195 m/s vs 3,050 m/s in SP4029). The post-TLI
inclination is 30.26° against 31.386° for AS-506 (AS506EVAL Table 4-2); the
real TLI also rotated the plane (32.52° to 31.39°, and the descending node
moved by 1.24°), but by about half as much. The C3 (-1.474 vs -1.4875
km²/s²) and eccentricity (0.9757 vs 0.9754) agree well, so the in-plane
part is right and the difference is the orbit plane. Candidate causes, not
yet separated: (a) the arrival targets (the real lunar orbit's orientation
was set by more than "site in plane at touchdown"; the simulated lunar
orbit's inclination to the lunar equator is 4.5° while Apollo 11's is
usually quoted near 1.25° [UNVERIFIED]); (b) the assumed direction of the
evasive maneuver; (c) the parking-orbit node after 1.7 revolutions with
our J2 model. The extra out-of-plane Δv costs the S-IVB about 4 t of
propellant (it still ends TLI with 2.2 t). Not tuned away; reported.

## 5. Translunar coast (`coast.TranslunarCoast`)

| GET | Event | Model |
|---|---|---|
| 003:15:23.0 | CSM separates from the S-IVB, SLA panels jettisoned (SP4029) | SLA module dropped; relative motion not modelled |
| 003:24:03.7 | CSM docked with LM (SP4029) | no change |
| 004:17:03.0 | CSM/LM extracted [UNVERIFIED time] | vehicle split: CSM_LM (CM, SM, LM_DS, LM_AS) and S-IVB (S-IVB, IU) |
| 004:40:01.72 | Evasive maneuver, SPS 19.7 ft/s (SP4029) | finite SPS burn, radially outward [direction UNVERIFIED] |
| 005:37:47.6 | S-IVB slingshot ignition (SP4029) | not modelled: S-IVB tracking ends |
| MCC slots | see below | targeted (section 5.1) |
| LOI-1 ignition 075:49:50.37 | end of phase | |

### 5.1 Midcourse corrections

Slots: MCC-1 = TLI cutoff + 9 h, MCC-3 = LOI - 22 h, MCC-4 = LOI - 5 h
[UNVERIFIED: flight-plan rule of thumb from model knowledge], MCC-2 =
026:44:58.64 (SP4029; SP-4029 lists it as the first, and only, translunar
correction, `reference_key` "mcc1"). At every slot the LVLH Δv of a finite
burn is solved by Newton shooting for the arrival targets of section 4.1
(through the full n-body coast to perilune). By default the correction is
executed only where Apollo 11 executed one (MCC-2); the others are
computed and reported as cancelled. Option `mode="threshold"` executes any
correction larger than `threshold_mps` (default 3 ft/s) instead.

### 5.2 Results

| Quantity | Simulation | History (SP4029) |
|---|---|---|
| Evasive maneuver duration | 2.80 s | 2.93 s |
| MCC-1 (computed, cancelled) | 2.68 m/s | cancelled |
| MCC-2 | 3.94 m/s, 1.83 s | 6.37 m/s (20.9 ft/s), 3.13 s |
| MCC-3, MCC-4 (computed, cancelled) | < 0.001 m/s | cancelled |
| Arrival errors after MCC-2 | -0.9 m altitude, 0.005 s, 0.03 m crossrange | |

## 6. Lunar orbit insertion (`loi.py`)

Both burns are finite SPS burns at the SP4029 ignition GETs, Moon-centred
model, attitude held in LVLH.

- **LOI-1**: 3 unknowns (LVLH Δv), 3 targets: osculating perilune and
  apolune at cutoff equal to SP4029's 60.0 × 169.7 n mi, and site crossrange
  zero (tolerances 100 m).
- **LOI-2**: 2 unknowns (in-plane Δv), targets SP4029's 54.5 × 66.1 n mi.

**Arrival perilune.** With the arrival perilune aimed at exactly
60.0 n mi, LOI-1 could not reach a 60.0 n mi perilune (the shooting
stalled at a perilune of 100.7 km, 54.4 n mi): braking during a 6-minute burn that starts before
perilune lowers the path, and the post-burn perilune cannot be above the
lowest point of the powered arc without a costly radial component. The
ground faced the same problem and chose the arrival pericynthion that gives
the desired post-LOI orbit. Here the drop was measured once in this
project's chain (11.1 km) and added to the arrival target
(`spacecraft.LOI1_PERILUNE_DROP_M`); the resulting LOI-1 perilune error is
0.3 m. This is a design calibration and is listed as such in
`docs/ASSUMPTIONS.md`.

Altitudes are above R_MOON = 1,737.4 km. NASA's lunar altitudes are
referred to the landing-site radius (about 2 km lower), so the comparison
carries that definition difference [UNVERIFIED: size of the offset].

| Quantity | Simulation | History (SP4029) |
|---|---|---|
| LOI-1 Δv / duration | 876.4 m/s / 354.6 s | 889.3 m/s / 357.5 s |
| LOI-1 propellant | 10,807 kg | 10,897 kg |
| Orbit after LOI-1 | 111.1 × 314.3 km | 111.1 × 314.3 km (60.0 × 169.7 n mi) |
| LOI-2 Δv / duration | 41.9 m/s / 14.6 s | 48.4 m/s / 16.9 s |
| Orbit after LOI-2 | 100.9 × 122.4 km, period 118.9 min | 100.9 × 122.4 km (54.5 × 66.1 n mi) |
| Inclination to the lunar equator | 175.5° (retrograde) | |

LOI-2 needs 6.5 m/s less than history; Apollo's LOI-2 also had to
compensate for the lunar gravity field (mascons) the point-mass Moon here
does not have.

## 7. Undocking, DOI and PDI (`predescent.py`)

- Undocking at 100:12:00 (SP4029 timeline): CSM_LM splits into CSM (CM, SM)
  and LM (LM_DS, LM_AS); masses 17,415 kg and 15,095 kg vs SP4029
  16,818 kg and 15,279 kg (the CSM is heavier because less SPS propellant
  was used, and RCS/consumables are not modelled).
- CSM separation maneuver at 100:39:52.9 (SP4029): SM RCS, 2.7 ft/s,
  radially downward [direction UNVERIFIED]; 8.1 s vs 9.0 s.
- **DOI** (LM DPS, 10 % throttle for 15 s then 40 % [UNVERIFIED]): unknowns
  ignition time, along-track and out-of-plane Δv; targets at the next
  perilune: altitude 15,240 m and 480 km arc uprange of the site (the
  descent scenario's PDI conditions, `lm_pdi_nominal.json`), and site
  crossrange zero at perilune + 756.39 s (SP4029 powered-descent
  duration). Tolerances 10 m, 100 m, 10 m.
- PDI = that perilune; the phase ends there with CSM and LM.

| Quantity | Simulation | History |
|---|---|---|
| DOI ignition | 101:40:03 | 101:36:14 (SP4029) |
| DOI Δv / duration / propellant | 19.9 m/s / 28.6 s / 98 kg | 23.3 m/s / 30.0 s / 122 kg |
| Descent orbit | 15.2 × 120.9 km | about 60 × 8.2 n mi targeted (MSC00171 §5.1) |
| PDI GET | 102:35:40 | 102:33:05 (SP4029) |
| PDI altitude / inertial speed | 15.24 km / 1,696.8 m/s | 6.4 n mi (11.9 km) / 1,696.2 m/s (SP4029) |
| LM mass / DPS propellant at PDI | 14,997 kg / 8,019 kg | |
| Approach azimuth at the site | 265.6° | |
| LM in frame L at PDI | x = -478.1 km, y = 0.26 km, z = -51.2 km (the tangent-plane frame drops below the curved surface), vx = 1,637, vz = 464 m/s | |

The 15.24 km PDI altitude is the descent scenario's (UNVERIFIED there),
chosen so phase 3 can hand the LM to the existing descent simulation
unchanged; SP4029's 6.4 n mi is probably above the landing-site radius.

## 8. Transearth coast (`coast.TransearthCoast`)

From TEI cutoff to entry interface. MCC slots: MCC-5 = 150:29:57.4
(SP4029, executed by default), MCC-6 = EI - 15 h and MCC-7 = EI - 3 h
[UNVERIFIED], computed and reported as cancelled. Targets at entry
interface (70FM30 best-estimate trajectory): inertial flight-path angle
-6.48°, geodetic latitude -3.1933°, longitude 171.9603° E (tolerance
0.005° each). CM/SM separation at 194:49:12.7 (SP4029): the SM is dropped
from tracking. The phase ends at 400,000 ft with the CM.

Until phases 2B and 3 provide the real TEI cutoff, the start is
`reference.tei_cutoff_state()`, which is the 70FM30 entry state coasted
backwards, so MCC-5 comes out tiny (0.02 m/s vs 1.46 m/s historical) and
the entry state is reproduced to 0.002°. This only checks the machinery;
the meaningful result comes with the chained run.

## 9. Limitations

- Point-mass Moon: no mascons, so lunar orbits do not decay or precess as
  the real ones did; LOI-2 and DOI need less Δv than history.
- Targets are hit by shooting through the true model (perfect navigation);
  no tracking or IMU errors, no state-vector uplinks, no P52 alignments.
- The S-IVB slingshot, transposition dynamics, LM extraction velocity and
  RCS translations other than those listed are not modelled.
- Several times and directions are UNVERIFIED (listed in docs/SOURCES.md).
- Runtime: about 100 s for pad to PDI and 14 s for the transearth coast on
  the development container (2 cores).
