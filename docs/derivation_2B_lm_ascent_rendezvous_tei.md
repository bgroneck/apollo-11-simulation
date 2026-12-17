# Mission Phase 2B: lunar surface stay, LM ascent, rendezvous, post-docking, TEI

Code: `mission/phases/surface.py`, `lm_ascent.py`, `rendezvous.py`,
`postdocking.py`, `tei.py`. Tests: `tests/test_mission_2b_tools.py`
(unit), `tests/test_mission_2b_chain.py` (the five phases chained from
`reference.touchdown_state()`). Frames and time: `docs/CONVENTIONS.md`
("Mission conventions"). Assumptions MB1–MB14: `docs/ASSUMPTIONS.md`
("Mission 2B"). Sources table: `docs/SOURCES.md` ("Mission 2B").

What is historical, what is reconstructed, and what is this project's own
design is stated for every item. Nothing here is the Apollo flight
software: the guidance laws are reconstructions from published
descriptions, and the numbers come from NASA summaries (SP-4029 and the
documents in section 0).

## 0. Sources used in this phase

| Id | Document | Used for |
|---|---|---|
| TND6846 | F. V. Bennett, *Apollo Experience Report: Mission Planning for Lunar Module Descent and Ascent*, NASA TN D-6846, June 1972 ([pdf](https://www.nasa.gov/wp-content/uploads/static/history/alsj/nasa-tnd-6846pt.1.pdf)), pp. 13–14 and fig. 14 | ascent insertion targets, vertical-rise switch, guidance type, constant-thrust APS |
| FG | MSC, *Mission F and G Lunar Orbit, vol. 1: Techniques*, 7 May 1969 ([pdf](https://www.nasa.gov/wp-content/uploads/static/history/afj/ap10fj/pdf/19750065857_mission-f+g-lunar-orbit-vol1-techniques-19690507.pdf)), sec. 2 p. 2-6, sec. 4.10, 4.13, 4.15 | CSI at insertion + 51 min, CDH half an LM orbit later, Δh = 15 n mi, TPI at 26.6° elevation, 130° transfer, MCCs at TPI + 15 and + 30 min, braking by range/range-rate gates |
| PK | NASA, *Apollo 11 Press Kit*, 1969 ([pdf](https://www.nasa.gov/wp-content/uploads/static/history/alsj/a11/A11_PressKit.pdf)) | APS 3,500 lbf, SPS 20,500 lbf; planned 9 × 45 n mi insertion; CSI, CDH (15 n mi below the CSM), TPI at 26.6° |
| SP4029 | `mission/data/apollo11_reference.json` (Phase 1) | historical GETs, Δv, durations, weights, orbits used for comparison and for the derived engine values |
| 70FM30 | Phase 1 reference (entry analysis) | entry-interface targets for TEI |

The documents were read through a web-fetch tool (text extraction); page
numbers are those reported by the extraction. Values from model knowledge
are marked [UNVERIFIED] here and in `docs/SOURCES.md`.

## 1. Lunar surface stay (`lunar_surface`)

**Model.** The LM is held at its touchdown point in the Moon-fixed frame:
`r_MCMF = const`, `v_MCMF = 0`, and its ECI state at GET t is

    r_MCI(t) = C(t)^T r_MCMF,   v_MCI(t) = C(t)^T (ω(t) × r_MCMF)
    r_ECI = r_MCI + r_Moon(t),  v_ECI = v_MCI + v_Moon(t)

with `C(t)` = `frames.mci_to_mcmf_matrix` (IAU 2009 orientation) and `ω` its
angular velocity (`frames.moon_angular_velocity_mcmf`). The CSM coasts with
the Moon-centred n-body model (10 s RK4).

**Liftoff time (launch window), `rendezvous.plan_liftoff`.** Historically
the liftoff time was chosen so that the LM, after insertion, reaches the
CSM through the planned rendezvous sequence. Here the unknowns are the
liftoff GET τ and the CSI size x (m/s); the equations are

    Δh_CDH(τ, x) = 15 n mi                      (FG sec. 2; PK)
    t_TPI(τ, x)  = t_insertion(τ) + 9,276.1 s   (Apollo 11 interval insertion→TPI, SP-4029)

Steps: (1) one ascent at the guess (default the Apollo 11 liftoff GET
124:22:00.79) and the CSI size for Δh = 15 n mi (Brent); (2) a scan over one
CSM period of a CSM phase shift s (the CSM state at t + s is, to first
order, a liftoff s seconds later) with two-body predictions only, for the
zero of the TPI-time error nearest s = 0 (15 s grid: one second of shift
moves TPI by roughly ω_CSM / (catch-up rate) ≈ 40 s); (3) Newton shooting
(`mission.targeting.shoot`) on (τ, x) with a full ascent simulation in each
evaluation. Tolerances 20 m and 0.5 s.

The 9,276.1 s interval is a historical outcome used as a planning input
(the real TPI time was set by lighting, which is not modelled; MB4).

## 2. LM powered ascent (`lm_ascent`)

**Vehicle.** At liftoff the vehicle `LM` splits: the ascent stage
(`LM_AS`, module LM_AS) flies; the descent stage stays on the surface and
is no longer tracked. Mass bookkeeping: `module_masses()` lumps everything
above the ascent stage's post-jettison weight into its "propellant",
including crew and samples (≈ 250 lb that move to the CSM later; MB10).

**Engine (APS).** Constant thrust, not throttleable (TND6846 p. 13):

    T = 3,500 lbf = 15,568.8 N                                (PK)
    Isp_eff = Δv_SP4029 / (g0 ln(m_liftoff / m_insertion))
            = 1,850.17 / (9.80665 ln(10,776.6 / 5,928.6)) = 315.7 s   (derived from SP4029)

Check of the derivation: the SP-4029 mean mass flow (4,848 lb in 434.88 s)
times `Isp_eff g0` gives 15,657 N, 0.6 % above the press-kit thrust.
`Isp_eff` absorbs the RCS propellant used for attitude control during the
burn, so it is an effective value, not an engine specification.

**Equations of motion** (MCI, `mission/propagate.py`): `r' = v`,
`v' = a_grav + T u / m`, `m' = −T / (Isp g0)`, Moon point mass plus Earth
and Sun third-body terms; RK4 step 0.2 s; guidance every 2 s with zero-order
hold ([UNVERIFIED] 2 s cycle).

**Guidance (reconstructed from the TND6846 description).**

Frame at the current position r: up `ẑ = r/|r|`, target-plane normal `n̂`
(CSM orbital angular momentum at liftoff, fixed), downrange `x̂ = n̂ × ẑ`.
Components: radial `v_r = v·ẑ`, horizontal `v_h = v·x̂`, out-of-plane
position `y = r·n̂` and velocity `v_y = v·n̂`.

1. *Vertical rise*: thrust along `ẑ` until `v_r ≥ 40 ft/s` (TND6846:
   "switches to the orbit-insertion phase when the radial rate becomes
   40 fps"). With a 2 s cycle the switch happens at 8 s (TND6846: about
   10 s).
2. *Insertion phase*, targets (TND6846 p. 13, fig. 14):
   `r_T = R_MOON + 60,000 ft`, `v_rT = 32.2 ft/s`,
   `v_hT = sqrt(5,535.6² − 32.2²) ft/s`, `y_T = 0`, `v_yT = 0`
   (insertion in the CSM plane; "in the nominal case, no yaw steering is
   required").

   Time-to-go from the velocity to be gained and the rocket equation
   (TND6846: "time-to-go is computed as a function of velocity to be
   gained"):

       g_r = −μ/|r|² + v_h²/|r|          (effective radial gravity)
       g_y = −μ y/|r|³
       v_go = |(v_rT − v_r − g_r t_go,  −v_y − g_y t_go,  v_hT − v_h)|
       t_go = (m/ṁ) (1 − exp(−v_go / (Isp g0)))       (3 fixed-point passes, warm-started)

   "Linear guidance" (TND6846: the acceleration command is a linear function
   of time). In the radial and out-of-plane channels, find
   `a(s) = A + B s` (s = time from now) such that after t_go the velocity
   change is Δv and the position change beyond coasting is Δr:

       A t_go + B t_go²/2 = Δv
       A t_go²/2 + B t_go³/6 = Δr
       ⇒ A = 6 Δr / t_go² − 2 Δv / t_go,   B = 6 Δv / t_go² − 12 Δr / t_go³

   with, for the radial channel, `Δv = v_rT − v_r − g_r t_go`,
   `Δr = r_T − |r| − v_r t_go − g_r t_go²/2`, and the same form for the
   out-of-plane channel with targets 0 and `g_y`. This is the E-guidance
   form (Cherry 1964, [UNVERIFIED: from model knowledge]); the unit tests
   check A and B against exact integration of the linear profile.
   The horizontal channel gets the remaining thrust:
   `a_h = sqrt((T/m)² − A_r² − A_y²)`, and the thrust direction is
   `A_r ẑ + A_y n̂ + a_h x̂`, normalised.
3. When `t_go < 4 s` the last direction is held (avoids the 1/t_go
   singularity; design choice). Cutoff when `v_h` reaches `v_hT`
   (event, bisection to 1e-4 s).

**Targeting errors** at cutoff are in `metrics` (`target_error_*`).

## 3. Rendezvous (`rendezvous`)

All planning is impulsive and two-body about the Moon (`kepler_propagate`,
`lambert`); execution is finite-thrust in the n-body model, and every
maneuver is re-planned from the current simulated state (as the onboard
and ground solutions were re-computed before each burn). The CSM is
passive: its n-body coast is computed once and interpolated (cubic
Hermite on 10 s samples, error ~1e-7 m, unit test).

**Engine (LM RCS, translation).** Thrust derived from the SP-4029 CSI:
`T = m Δv / Δt = 5,881.5 lb × 51.5 ft/s / 47.0 s = 891 N` (≈ two 100-lbf
jets [UNVERIFIED]); CDH and TPI durations in SP-4029 imply the same
acceleration within 3 %. Isp 290 s [UNVERIFIED]. Each burn: fixed inertial
direction along the planned Δv, duration from the rocket equation
`Δt = (m0 ve / T)(1 − exp(−|Δv|/ve))`, centred on the impulsive time
(simplified; MB6).

**3.1 CSI** at insertion + 51 min (FG sec. 2), horizontal posigrade
(`Δv = x · t̂`, `t̂ ⟂ r` in the orbit plane). x is solved (1-D Newton) so
that the predicted TPI time equals insertion + 9,276.1 s (section 1).

**3.2 CDH** after 180° of travel from the CSI point (FG: "half an LM
orbit"). Time of travel: true → eccentric → mean anomaly,
`Δt = (M(ν0 + π) − M(ν0)) / n`. Velocity for a coelliptic orbit
(`rendezvous.coelliptic_velocity`): with the CSM's semi-latus rectum
`p_C`, eccentricity `e_C`, apse direction projected into the LM plane and
θ the angle of the LM's position from it,

    Δh  = p_C / (1 + e_C cos θ) − |r_L|          (CSM radius at the LM's direction minus the LM's)
    a_L = a_C − Δh,   e_L = e_C a_C / a_L        (both apsis radii lower by Δh, same apse line)
    p_L = a_L (1 − e_L²),   h_L = sqrt(μ p_L)
    v   = (μ/h_L) e_L sin θ · ẑ + (h_L/|r_L|) · (n̂_L × ẑ)

The LM keeps its own orbit plane. Unit test: the resulting apsides are
both Δh below the CSM's and the apse lines are parallel.

**3.3 TPI** when the elevation angle of the line of sight to the CSM above
the LM's local horizontal, `E = asin(ρ̂ · ẑ_L)`, rises through 26.6° with
the CSM ahead (FG sec. 2, 4.10; PK). The condition is an event on the
n-body coast (bisection to 1 ms). The intercept point is the CSM's
position after 130° of its own travel from TIG (FG sec. 2). The TPI
impulse is centred half a burn after TIG and solved by Lambert's problem
(universal variables, single revolution, prograde):
`v1 = Lambert(r_L(t_imp), r_C(t_arr), t_arr − t_imp)`, `Δv = v1 − v_L`.

**3.4 MCC1, MCC2** at TIG + 15 min and + 30 min (FG sec. 2): Lambert to the
same intercept point and time.

**3.5 Braking and docking** (this project's design; the historical gates
were not in the sources read: FG sec. 4.15 says only that braking follows
range/range-rate gates). From 1 n mi range, a velocity-tracking law on the
relative state `ρ = r_L − r_C`, `ρ̇ = v_L − v_C`:

    v_cmd = −clip(|ρ| / 200 s, 0.15, 9.3 m/s) · ρ̂
    e = v_cmd − ρ̇;  thrust along e with duty cycle min(1, |e| / (T/m · 1 s)), zero if |e| < 0.02 m/s

(guidance every 1 s, RK4 0.5 s; pulse-mode firing approximated by a
continuous duty cycle). It nulls the line-of-sight rate and brings the
range rate down with range. Contact when `|ρ| ≤ 1 m` (point masses).
Docking joins the vehicles into `CSM_LM_AS` with momentum conserved:
`r = (m_L r_L + m_C r_C)/(m_L + m_C)`, same for v. In reality the CSM was the
active vehicle for the final docking; here the LM keeps closing (MB8).

## 4. Post-docking (`lunar_orbit_postdocking`)

Docked coast; jettison of the ascent stage at docking + 2 h 06 min 31.2 s
and the CSM separation burn at docking + 2 h 27 min 1.0 s (Apollo 11
intervals, SP-4029 timeline). Separation: 2.2 ft/s (SP-4029) by the SM RCS,
radially upward (direction is this project's choice, MB11); thrust derived
from SP-4029 (`37,100.5 lb × 2.2 ft/s / 7.2 s = 1,567 N`), Isp 290 s
[UNVERIFIED]. The TEI ignition GET is chosen here (section 5) and the
CSM coasts to it; the ascent stage is coasted along and dropped at the end.

## 5. Transearth injection (`tei`)

**Engine (SPS).** `T = 20,500 lbf = 91,188 N` (PK);
`Isp_eff = Δv / (g0 ln(m0/mf)) = 999.44 / (9.80665 ln(36,965.7/26,792.7)) = 316.6 s`
(derived from SP4029). At this thrust the SP-4029 mass change takes 157 s,
4 % longer than the 151.4 s printed: the two SP-4029 numbers and the press-kit
thrust are not fully consistent (MB12). Fixed inertial attitude during the
burn (simplified: the CMC's P40 steered toward a required velocity
[UNVERIFIED: from model knowledge]).

**Coast to entry interface** (`tei.coast_to_entry_interface`): Moon-centred
n-body (20 s steps) to 66,000 km from the Moon, Earth-centred n-body with J2
(60 s) to 60,000 km from the Earth, then 5 s steps to EI, an event at
400,000.72 ft above the WGS-84 ellipsoid (radial direction), bisection to
1 ms. Halving all three steps changes the EI time by 1e-4 s and the angles
by < 1e-5° (checked during development).

**Targeting.** The burn is in the CSM orbit plane. An in-plane burn has
effectively two free quantities (the departure asymptote's direction in the
plane and its speed): the ignition time and the radial Δv both rotate the
asymptote, so solving for both at once is singular (seen in development:
the 3-unknown Newton iteration stalled). Therefore:

1. Ignition GET by geometry (`tei.initial_guess`): the GET, within half a
   CSM period of the historical TEI, at which the CSM's position is closest
   (in its plane) to the historical mid-burn position. The historical
   post-TEI trajectory is `reference.tei_cutoff_state()`, the 70-FM-30 EI
   state coasted back (constructed, Phase 1). The first-guess Δv is the
   historical post-burn velocity minus the CSM's, in each one's own
   (radial, transverse) directions.
2. Coarse Newton shooting on (Δv_r, Δv_t) to the vacuum-conic perigee
   radius and longitude of the historical EI state's conic (smooth even
   when the trajectory misses the atmosphere).
3. Fine Newton shooting on (Δv_r, Δv_t) to the EI inertial flight-path
   angle −6.48° and longitude 171.9603° E (70FM30). Tolerances 0.005° and
   0.01°.

The EI GET and latitude are results, not targets. Transearth midcourse
corrections belong to `transearth_coast` (2A).

## 6. Results from the reference touchdown state

Run: `run_mission([LunarSurfacePhase(), LMAscentPhase(), RendezvousPhase(),
PostDockingPhase(), TEIPhase()], reference.touchdown_state(), ctx)`.
Deterministic (no randomness). Runtime about 60 s on the 2-core
development container; `pytest tests/test_mission_2b_chain.py` takes about
60 s. The CSM orbit in `touchdown_state()` is **constructed**
(circular, 59.85 n mi, over the site at touchdown), so absolute GETs and
the TEI geometry differ from history; Phase 3 replaces it with the chained
orbit from 2A.

Table 1. Simulated vs. historical (SP-4029 unless noted). Δv is ideal
(`Isp g0 ln(m0/mf)`).

| Quantity | Simulated | Historical | Note |
|---|---|---|---|
| Liftoff GET | 124:30:01.5 | 124:22:00.79 | planned (section 1) |
| Ascent duration | 435.7 s | 434.88 s | |
| Ascent Δv | 1,841.1 m/s | 1,850.2 m/s (6,070.1 ft/s) | |
| Ascent propellant | 2,191 kg | 2,199 kg (weights) | |
| Insertion orbit | 9.06 × 48.28 n mi | 9.4 × 48.0 n mi | altitudes above R_MOON |
| Insertion targeting error | 0.06 m, −0.036 m/s radial, 0.0006 m/s horizontal | | vs TND6846 targets |
| CSI Δv / time after insertion | 15.27 m/s / 50 min 37 s | 15.70 m/s / 50 min 19 s | |
| Δh at CDH | 14.998 n mi (27,777 m) | 15 n mi planned (PK) | |
| CDH Δv | 1.69 m/s | 6.07 m/s (19.9 ft/s); PK plan 4.5 ft/s | real orbit perturbed by mascons, not modelled |
| TPI Δv / time after insertion | 7.53 m/s / 2:34:32 | 7.71 m/s / 2:34:36 | TPI time is a planning input |
| MCC1, MCC2 Δv | 0.002, 0.058 m/s | 0.30, 0.46 m/s | perfect navigation here |
| Braking Δv | 9.44 m/s | 9.57 m/s (TPF 31.4 ft/s) | |
| Rendezvous total Δv | 34.0 m/s | 39.8 m/s | |
| Docking, time after insertion | 3:30:42 | 3:33:44 | |
| TEI ignition GET | 135:32:38.8 | 135:23:42.28 | geometric choice (section 5) |
| TEI Δv / duration | 1,003.7 m/s / 158.1 s | 999.4 m/s / 151.4 s | |
| CSM mass at TEI | 16,814 kg | 16,767 kg | |
| EI flight-path angle, longitude | −6.4804°, 171.9601° E | −6.48°, 171.9603° E (70FM30) | targeted |
| EI latitude, GET | −10.53°, 195:47:54 | −3.19°, 195:03:06 (70FM30) | not targeted |

The EI latitude and time differences come from the CSM orbit plane: the
constructed plane is 5.1° from the plane of the reconstructed historical
departure (metric `plane_angle_to_historical_departure_deg`). Reaching the
historical latitude from this plane would need a plane change of about
2 v sin(5.1°/2) = 2 × 2,626 × 0.0445 ≈ 234 m/s at the post-burn speed (a
development solve that also targeted latitude found 234 m/s out of plane),
which TEI did not spend historically, so the in-plane solution is kept and the
remaining correction is left to the transearth midcourse corrections and
to Phase 3's chained orbit.

## 7. Limitations

- Point-mass 3-DOF; no attitude dynamics, RCS attitude-control propellant
  is not separated (absorbed in the derived effective Isp values).
- Perfect navigation: no rendezvous-radar, sextant or MSFN errors, so the
  midcourse corrections are nearly zero (historical 1.0 and 1.5 ft/s).
- No lunar mascons (M7): the coelliptic orbits stay coelliptic, so CDH is
  smaller than flown.
- The CSM is passive throughout; no CSM backup burns.
- Terminal braking law and gate schedule are this project's design.
- Crew and sample transfer between vehicles is not modelled (MB10).
- TEI is fixed-attitude and in-plane; its ignition time is chosen by
  geometry against the reconstructed historical departure.
