# Sources

Primary sources uploaded to the project are authoritative. As of Phase 1 no
source documents were available in the project files, so every physical and
historical value below is marked `[UNVERIFIED: from model knowledge]` until it
can be checked against an uploaded document (cite by document and
section/equation number when it is).

| Item | Value or equation | Source | Where used |
|---|---|---|---|
| Standard gravity for Isp | 9.80665 m/s^2 | Defined constant (CGPM 1901) [UNVERIFIED: from model knowledge] | `descent/dynamics.py` `G0_STANDARD` |
| Moon gravitational parameter | 4.9028e12 m^3/s^2 | [UNVERIFIED: from model knowledge] | `lm_pdi_nominal.json` `gravity.mu_m3ps2` |
| Moon mean radius (spherical surface) | 1,737,400 m | [UNVERIFIED: from model knowledge] | `lm_pdi_nominal.json` `gravity.radius_m` |
| Moon sidereal rotation rate | 2.6617e-6 rad/s (27.32 d period) | [UNVERIFIED: from model knowledge] | `lm_pdi_nominal.json` `gravity.rotation_radps` |
| Landing-site latitude | 0° (equator) | Modelling choice; an Apollo-11-like near-equatorial site [UNVERIFIED: from model knowledge] | `lm_pdi_nominal.json` `gravity.site_latitude_deg` |
| Approach azimuth | 270° (westward) | Apollo approaches heading roughly west [UNVERIFIED: from model knowledge] | `lm_pdi_nominal.json` `gravity.approach_azimuth_deg` |
| Central inverse-square gravity and rotating-frame accelerations | `a = -mu p/|p|^3 - 2 ω×v - ω×(ω×p)` | Standard mechanics result [UNVERIFIED: from model knowledge]; checked in `tests/test_gravity.py` against an inertial propagation | `descent/gravity.py` |
| LM descent engine max thrust | 45,040 N (about 10,125 lbf) | [UNVERIFIED: from model knowledge] | `lm_pdi_nominal.json` `max_thrust_N` |
| Descent engine minimum throttle | 0.10 of max thrust | [UNVERIFIED: from model knowledge] | `lm_pdi_nominal.json` `min_throttle` |
| Descent engine avoided throttle band | 0.65 to 0.925 of max thrust | [UNVERIFIED: from model knowledge]; reference thrust for the fractions also unverified | `lm_pdi_nominal.json` `forbidden_throttle_band` |
| Descent engine Isp | 311 s | [UNVERIFIED: from model knowledge] | `lm_pdi_nominal.json` `isp_s` |
| LM mass at PDI | 15,100 kg | [UNVERIFIED: from model knowledge] | `lm_pdi_nominal.json` `initial.mass_kg` |
| Usable descent propellant at PDI | 8,200 kg | [UNVERIFIED: from model knowledge] | `lm_pdi_nominal.json` `usable_propellant_kg` |
| PDI altitude | 15,240 m (50,000 ft) | [UNVERIFIED: from model knowledge] | `lm_pdi_nominal.json` `initial.altitude_m` |
| PDI horizontal speed (relative to surface) | 1690 m/s | [UNVERIFIED: from model knowledge]; whether the recalled value is inertial or surface-relative is also unverified (difference ≤ 4.6 m/s) | `lm_pdi_nominal.json` `initial.horizontal_speed_mps` |
| PDI surface range to landing site | 480 km | [UNVERIFIED: from model knowledge] | `lm_pdi_nominal.json` `initial.downrange_arc_m` |
| Apollo guidance cycle | 2 s | [UNVERIFIED: from model knowledge] | `lm_pdi_nominal.json` `guidance_period_s` |
| Glide-slope angle and region | 5° within 10 km of the site | Modelling decision (docs/ASSUMPTIONS.md item 9); 10 km approach-phase scale [UNVERIFIED: from model knowledge] | `lm_pdi_nominal.json` `constraints` |
| Rocket equation, constant-thrust closed form | `v = v0 + ve ln(m0/m) u + g t`; `r = r0 + v0 t + g t²/2 + ve u [t − (m/ṁ) ln(m0/m)]` | Derived in `tests/test_dynamics.py` docstring (standard result) | `tests/test_dynamics.py` |

### Apollo-style guidance (Phase 2A)

| Item | Value or equation | Source | Where used |
|---|---|---|---|
| Target-referenced quartic guidance structure (targets R, V, A, J, S; time-to-go from downrange jerk; quadratic acceleration command with lead time) | eq. 1 to 7 of `docs/apollo_guidance.md` | Klumpp, "Apollo Lunar Descent Guidance", Automatica 1974 [UNVERIFIED: from model knowledge; paper not uploaded, no equation numbers checked]. Equations derived independently in apollo_guidance.md sections 3 to 5 | `descent/guidance/apollo.py`, `apollo_targets.py` |
| Phase structure P63 (braking), P64 (approach), P65/P66 (terminal) and switching on time-to-go | apollo_guidance.md section 7 | [UNVERIFIED: from model knowledge]; terminal phase simplified | `descent/guidance/apollo.py` |
| Throttle scheme: fixed full thrust, or throttled below the avoided band | apollo_guidance.md section 6 | [UNVERIFIED: from model knowledge]; simplified | `ThrottleLogic` |
| High gate state | (−7700, 0, 2300) m, (140, 0, −40) m/s in frame L | Design choice loosely based on recalled Apollo high-gate figures (~7,500 ft altitude, ~16° line of sight) [UNVERIFIED: from model knowledge] | `ApolloDesign` |
| Approach duration | 110 s | Design choice consistent with the high-gate state; recalled P64 duration of about 2 min [UNVERIFIED: from model knowledge] | `ApolloDesign` |
| Approach target | 30 m above site, (0, 0, −1) m/s | Design choice | `ApolloDesign` |
| Braking / approach phase-end lead | 60 s / 6 s before target time | Design choice | `ApolloDesign` |
| Braking reference throttle at PDI / at high gate | 0.92 / 0.50 | Design choice (section 8) | `ApolloDesign` |
| Terminal descent rate, time constant | 1.0 m/s, 4 s | Design choice | `ApolloGuidance` |

### Convex guidance (Phase 2B)

| Item | Value or equation | Source | Where used |
|---|---|---|---|
| Change of variables `u = T/m`, `sigma = Gamma/m`, `z = ln m`; relaxation `|u| <= sigma` | (C3), (C4) of `docs/convex_guidance.md` | Açıkmeşe and Ploen, JGCD 30(5), 2007 [UNVERIFIED: from model knowledge] | `convex_problem.py` |
| Taylor approximations of thrust bounds about `z0(t) = ln(m0 - alpha rho2 t)` | (C8), (C9) | Açıkmeşe and Ploen 2007 [UNVERIFIED: from model knowledge]; conservativeness derived in convex_guidance.md section 3 | `convex_problem.py` |
| Glide-slope cone; line search over final time | (C12); section 6 | Blackmore, Açıkmeşe, Scharf, JGCD 33(4), 2010 [UNVERIFIED: from model knowledge] | `convex_problem.py`, `convex.py` |
| Losslessness of thrust-bound and pointing relaxations, (C13) | (C4), (C13) | Açıkmeşe, Carson, Blackmore, IEEE TCST 21(6), 2013 [UNVERIFIED: from model knowledge]; checked numerically in `tests/test_convex.py` | `convex_problem.py` |
| 1-D minimum-fuel landing is min-then-max thrust | Pontryagin argument, convex_guidance.md section 7 | Standard result [UNVERIFIED: from model knowledge] | `tests/test_convex.py` |
| Successive approximation of gravity and ground, hold-aware first interval, terminal mode | convex_guidance.md sections 4 to 6 | Design choices of this project (not from the papers) | `convex.py` |
| Solver | Clarabel via cvxpy, tolerances 1e-8 | Design choice | `convex_problem.py` |
| Terminal descent rate | 1.0 m/s | Design choice, equal to the Apollo law's terminal rate | `ConvexTuning` |

### Comparison and Monte Carlo (Phase 3)

| Item | Value or equation | Source | Where used |
|---|---|---|---|
| Dispersion one-sigma values | position 1000 / 200 / 300 m (down / cross / up); velocity 3 / 1 / 3 m/s; mass 100 kg; Isp 3 s; thrust scale 2 % | Modelling choice (same order as the Phase 2A robustness check); not from Apollo dispersion data | `descent/dispersions.py` `DispersionSigmas` |
| Touchdown limits used to classify landings | 3 m/s vertical, 1.5 m/s horizontal | Order of the LM landing-gear design limits [UNVERIFIED: from model knowledge]; classification only | `descent/reporting.py` `outcome_counts` |
| Altitude gates and margin window | 100 m and 30 m; last 60 s; full throttle ≥ 0.98 | Modelling choice | `descent/comparison.py` |
| Convex thrust reserve | plan with 95 % of max thrust | Design choice (2.5 sigma of the thrust dispersion) | `descent/comparison.py` `CONVEX_RESERVE_FRACTION` |
| Equivalent delta-v | `Isp g0 ln(m0/mf)` | Rocket equation (standard result) | `scripts/make_report.py` |
| Percentile bootstrap for paired differences | 10,000 resamples | Standard method (Efron) [UNVERIFIED: from model knowledge] | `descent/stats.py` |

## Full mission (mission Phase 1 framework)

No documents were uploaded to the project. The sources below were found
online on 2026-12-17 and read through a web-fetch tool (the container's
network does not allow direct downloads from nasa.gov); numbers taken from
them were copied into `mission/data/apollo11_reference.json` and
`mission/data/apollo11_events.json` with the source id. Text extraction of
the scanned Apollo 11 Mission Report was too garbled to use its tables, so
SP-4029 (which compiles them) is the main numeric source.

### Sources used (ids as in `apollo11_reference.json`)

| Id | Document | Used for |
|---|---|---|
| SP4029 | R. W. Orloff, *Apollo by the Numbers*, NASA SP-2000-4029, Apollo 11 tables: [Summary](https://www.nasa.gov/wp-content/uploads/static/history/SP-4029/Apollo_11a_Summary.htm), [Ascent](https://www.nasa.gov/wp-content/uploads/static/history/SP-4029/Apollo_11d_Ascent_Phase.htm), [Earth orbit](https://www.nasa.gov/wp-content/uploads/static/history/SP-4029/Apollo_11e_Earth_Orbit_Phase.htm), [Translunar](https://www.nasa.gov/wp-content/uploads/static/history/SP-4029/Apollo_11f_Translunar_Phase.htm), [Lunar orbit](https://www.nasa.gov/wp-content/uploads/static/history/SP-4029/Apollo_11g_Lunar_Orbit_Phase.htm), [Transearth](https://www.nasa.gov/wp-content/uploads/static/history/SP-4029/Apollo_11h_Transearth_Phase.htm), [Timeline](https://www.nasa.gov/wp-content/uploads/static/history/SP-4029/Apollo_11i_Timeline.htm), [Mission weights](https://www.nasa.gov/wp-content/uploads/static/history/SP-4029/Apollo_18-37_Selected_Mission_Weights.htm), [Ground ignition weights](https://www.nasa.gov/wp-content/uploads/static/history/SP-4029/Apollo_18-19_Ground_Ignition_Weights.htm) | range zero, sites, trajectory rows, maneuver Δv and durations, masses, event GETs |
| 70FM30 | R. Manders, *Apollo 11 Entry Postflight Analysis*, MSC Internal Note 70-FM-30, 1970 ([pdf](https://www.nasa.gov/wp-content/uploads/static/history/afj/ap11fj/pdf/19740072963_as11-entry-analysis-19700220.pdf)), sections 3, 4.1, 5.1, 6.1 | entry-interface state, target and actual splashdown, max g, entry range |
| ALSJ_LANDING | E. M. Jones (ed.), *Apollo 11 Lunar Surface Journal*, ["The First Lunar Landing"](https://www.nasa.gov/wp-content/uploads/static/history/alsj/a11/a11.landing.html) | GETs of alarm calls, P64, P66, fuel calls, contact light; alarm and manual-approach commentary; post-flight fuel remaining |
| MSC00171 | *Apollo 11 Mission Report*, MSC-00171, 1969 ([pdf](https://www.nasa.gov/wp-content/uploads/static/history/alsj/a11/a11mr_NoMissingPages_19700008096.pdf)) | landing-site map coordinates, DOI target orbit (text only; tables unreadable in extraction) |
| HORIZONS | JPL Horizons API, DE441 (queried 2026-12-17): geocentric Moon and Sun vectors (ICRF, TDB) and Moon sub-Earth points (MOON_ME) for 16-24 July 1969 | tests of the ephemeris and lunar orientation |

### Values and models

| Item | Value or equation | Source | Where used |
|---|---|---|---|
| Range zero | 1969-07-16 13:32:00 UTC | SP4029 Summary | `mission/timescales.py` |
| TAI − UTC, July 1969 | 4.2131700 s + (MJD − 39126) × 0.002592 s = 7.562 s | ERFA `eraDat` table (pyerfa 2.0.1.5) [UNVERIFIED against a primary time-service document] | `timescales.tt_minus_utc` |
| Moon ephemeris | Meeus (1998) ELP-2000/82 truncation via `erfa.moon98` | ERFA library; accuracy measured against HORIZONS (≤ 12 km) | `mission/ephemeris.py` |
| Sun ephemeris | `erfa.epv00` | ERFA library; measured against HORIZONS (≤ ~1,000 km) | `mission/ephemeris.py` |
| Earth precession-nutation, sidereal time | IAU 1976/1980 (`erfa.pnm80`), GAST (`erfa.gst94`) | ERFA library [model choice] | `frames.eci_to_ecef_matrix` |
| Lunar orientation | IAU WGCCRE 2009 α0, δ0, W with E1–E13 | Archinal et al., Celest. Mech. Dyn. Astron. 109 (2011) [UNVERIFIED: from model knowledge; agrees with HORIZONS sub-Earth points to 0.003°] | `frames._moon_orientation_angles` |
| μ Earth | 3.986004418e14 m³/s² | [UNVERIFIED: from model knowledge] | `mission/constants.py` |
| μ Moon | 4.9028e12 m³/s² | [UNVERIFIED: from model knowledge] (same as descent) | `mission/constants.py` |
| μ Sun | 1.32712440018e20 m³/s² | [UNVERIFIED: from model knowledge] | `mission/constants.py` |
| WGS-84 a, f | 6,378,137 m, 1/298.257223563 | [UNVERIFIED: from model knowledge] | `mission/constants.py`, `frames.py` |
| Earth J2 | 1.08262668e-3 | [UNVERIFIED: from model knowledge] | `mission/forces.py` |
| Earth rotation rate | 1.00273790935 × 2π / 86400 rad/s | IAU 1982 GMST rate [UNVERIFIED: from model knowledge] | velocity transforms |
| Moon radius | 1,737,400 m | [UNVERIFIED: from model knowledge] (same as descent) | `frames.py`, `reference.py` |
| Third-body (direct − indirect) and J2 accelerations | `docs/CONVENTIONS.md` "Mission equations of motion" | Standard results [UNVERIFIED: from model knowledge]; J2 checked against the gradient of its potential, model origins checked against each other (tests) | `mission/forces.py` |
| Universal-variable Kepler and Lambert, Stumpff functions | Curtis, *Orbital Mechanics for Engineering Students*, Alg. 3.3/3.4, 5.2 | [UNVERIFIED: from model knowledge]; checked against RK4 and each other (tests) | `mission/kepler.py` |
| Moon SOI | r = a (μM/μE)^(2/5), a = 384,400 km → 66,183 km | Laplace SOI [UNVERIFIED: from model knowledge] | `kepler.R_SOI_MOON` |
| Launch pad | geocentric 28.4470° N, 80.6041° W, 0.032 n mi (= geodetic 28.6085° N on WGS-84) | SP4029 Ascent | `reference.pad_state` |
| Landing site | 0.67408° N, 23.47297° E | SP4029 Summary | `reference.touchdown_state` |
| Splashdown target / actual | 13.32° N 169.17° W / 13.30° N 169.15° W, 1.7 n mi miss | 70FM30 §6.1; SP4029 Summary | reference only |
| Entry interface | 195:03:05.66, 400,000.72 ft, 36,194.368 ft/s, γ −6.48°, azimuth 50.1761°, 3.1933° S, 171.9603° E | 70FM30 §3 (BET) | `reference.entry_interface_state` |
| Maneuver Δv and durations | `apollo11_reference.json` "maneuvers" | SP4029 phase tables | budgets (later phases) |
| Module masses | derivation in `reference.module_masses` | SP4029 weights; split is this project's approximation (ASSUMPTIONS M10) | `reference.py` |
| Meaning of the 1202 / 1201 codes ("no core sets" / "no VAC areas") | text in `apollo11_events.json` | [UNVERIFIED: from model knowledge] | timeline |

### Sources found but not yet read (for phases 2A, 2B, 2C, 4)

Found by web search on 2026-12-17. Listed so later phases can fetch them;
nothing from them is used yet.

| Topic | Document |
|---|---|
| Descent guidance | A. R. Klumpp, *Apollo Lunar Descent Guidance*, Automatica (1974) ([NASA copy](https://www.nasa.gov/wp-content/uploads/static/history/alsj/ApolloDescentGuidnce.pdf), [ibiblio copy](https://www.ibiblio.org/apollo/Documents/Apollo%20Lunar%20Descent%20Guidance.pdf), [NTRS 19740044219](https://ntrs.nasa.gov/citations/19740044219)) |
| Saturn V ascent and TLI | *Saturn V Launch Vehicle Flight Evaluation Report AS-506* ([ibiblio](https://ibiblio.org/apollo/Documents/lvfea-AS506-Apollo11.pdf)); *Apollo/Saturn V Postflight Trajectory AS-506* ([archive.org](https://archive.org/details/apollo-saturn-v-postflight-trajectory-as-506)) |
| Trajectory reconstruction | *AS-11 Trajectory Reconstruction*, vol. 1 ([pdf](https://www.nasa.gov/wp-content/uploads/static/history/afj/ap11fj/pdf/19700014995_as11-trajectory-reconstruction-vol1.pdf)) |
| Flight plan | *Apollo 11 Final Flight Plan* ([html index](https://www.nasa.gov/history/alsj/a11/a11-fltplan.htm), [part 1 pdf](https://www.nasa.gov/wp-content/uploads/static/history/alsj/a11/a11-fltplan1.pdf)) |
| Vehicle data | *Apollo 11 Press Kit* ([pdf](https://www.nasa.gov/wp-content/uploads/static/history/alsj/a11/A11_PressKit.pdf)); LM main propulsion handbook pages ([pdf](https://www.nasa.gov/wp-content/uploads/static/history/alsj/lm09_main_propulsion_ppmp1-22.pdf)) |
| Lunar-orbit rendezvous | *Mission F and G Lunar Orbit, vol. 1: Techniques* ([pdf](https://www.nasa.gov/wp-content/uploads/static/history/afj/ap10fj/pdf/19750065857_mission-f+g-lunar-orbit-vol1-techniques-19690507.pdf)); rendezvous technical notes on NTRS ([19700026435](https://ntrs.nasa.gov/api/citations/19700026435/downloads/19700026435.pdf), [19670024127](https://ntrs.nasa.gov/api/citations/19670024127/downloads/19670024127.pdf)) |
| Entry guidance | *Mission F Entry Summary* ([pdf](https://www.nasa.gov/wp-content/uploads/static/history/afj/ap10fj/pdf/19700024868_mission-f-entry-summary-19690317.pdf)); entry guidance reports on NTRS ([19680010516](https://ntrs.nasa.gov/api/citations/19680010516/downloads/19680010516.pdf), [19700025343](https://ntrs.nasa.gov/api/citations/19700025343/downloads/19700025343.pdf)); CMC GSOP Colossus 2 section 5.4 ([R-577](https://www.ibiblio.org/apollo/Documents/R-577-Colossus2-Martin-5.4.pdf)) |
| Flight journals | *Apollo 11 Flight Journal* ([index](https://www.nasa.gov/history/afj/ap11fj/index.html)), *Apollo 11 Lunar Surface Journal* |

## Mission 2C (entry and splashdown)

Sources found online on 2026-12-17. The flight-software listing was read
from the Virtual AGC transcription on GitHub; the NASA documents through a
web-fetch tool (text extraction of scans, so table values are approximate).
Derivation and per-equation citations: `docs/derivation_2C_entry.md`.

## Mission 2B (lunar surface, LM ascent, rendezvous, post-docking, TEI)

Derivation: `docs/derivation_2B_lm_ascent_rendezvous_tei.md`. Documents read
on 2026-12-17 through a web-fetch tool (text extraction; page numbers as
extracted).

### Sources used

| Id | Document | Used for |
|---|---|---|
| COMANCHE055 | Apollo 11 CM flight program Colossus 2A (Comanche 055, assembled 1 April 1969), Virtual AGC transcription: [`REENTRY_CONTROL.agc`](https://github.com/chrislgarry/Apollo-11/blob/master/Comanche055/REENTRY_CONTROL.agc) (listing pp. 844–882), [`ENTRY_LEXICON.agc`](https://github.com/chrislgarry/Apollo-11/blob/master/Comanche055/ENTRY_LEXICON.agc) (pp. 837–843), [`CM_ENTRY_DIGITAL_AUTOPILOT.agc`](https://github.com/chrislgarry/Apollo-11/blob/master/Comanche055/CM_ENTRY_DIGITAL_AUTOPILOT.agc) (p. 1092) | entry guidance logic, every guidance constant, final-phase reference table, nominal LAD 0.3 and LOD 0.18, roll DAP limits |
| 70FM30 | (already listed above) sections 1, 3, 4, 4.1, 5.1.1–5.1.4, 6.1, 6.2, Table I | Apollo 11 L/D 0.282, event times, max g, altitudes, ranges, target and splashdown, comparison values |
| HILLJE69 | E. R. Hillje, *Entry Aerodynamics at Lunar Return Conditions Obtained from the Flight of Apollo 4 (AS-501)*, NASA, Oct 1969 ([NTRS 19690029435](https://ntrs.nasa.gov/api/citations/19690029435/downloads/19690029435.pdf)), symbols list | CM reference area 129.35 ft² |
| SP4029 | (already listed above) Selected Mission Weights, Timeline | CM weights at entry, drogue, main deploy, landing; drogue and splashdown GETs |

| TND6846 | F. V. Bennett, *Apollo Experience Report: Mission Planning for Lunar Module Descent and Ascent*, NASA TN D-6846, 1972 ([pdf](https://www.nasa.gov/wp-content/uploads/static/history/alsj/nasa-tnd-6846pt.1.pdf)), pp. 13–14, fig. 14 | ascent targets and guidance description |
| FG | MSC, *Mission F and G Lunar Orbit, vol. 1: Techniques*, 1969 ([pdf](https://www.nasa.gov/wp-content/uploads/static/history/afj/ap10fj/pdf/19750065857_mission-f+g-lunar-orbit-vol1-techniques-19690507.pdf)), sec. 2 p. 2-6, sec. 4.10, 4.13, 4.15 | rendezvous planning rules |
| PK | NASA, *Apollo 11 Press Kit*, 1969 ([pdf](https://www.nasa.gov/wp-content/uploads/static/history/alsj/a11/A11_PressKit.pdf)) | APS and SPS thrust; planned rendezvous (15 n mi, 26.6°) |

### Values and models

| Item | Value or equation | Source | Where used |
|---|---|---|---|
| Entry guidance (all phases) and constants | `docs/derivation_2C_entry.md` §5 | COMANCHE055 (reconstruction: fixed-point scalings removed by hand, see §5.9 for differences) | `mission/entry_guidance.py` |
| LAD, LOD | 0.30, 0.18 | COMANCHE055 lexicon nominal values (Apollo 11 pad loads not found) | `entry_guidance.py`, `phases/entry.py` |
| Roll DAP limits | 9.1 deg/s², 20 deg/s, 2 s roll period, 0.1 s DAP cycle | COMANCHE055 DAP comments | `phases/entry.py` `RollLoop` |
| CM trim L/D | 0.282 | 70FM30 §4 | `mission/aero.py` |
| CM reference area | 129.35 ft² (12.017 m²) | HILLJE69 | `mission/aero.py` |
| CM trim drag coefficient | 1.29, constant | [UNVERIFIED: from model knowledge] | `mission/aero.py` |
| Point-mass lift/drag equations, bank-angle geometry | `docs/derivation_2C_entry.md` §1 | [UNVERIFIED: from model knowledge] standard result | `mission/aero.py` |
| Atmosphere | U.S. Standard Atmosphere 1976 (layers to 86 km, tabulated densities 86–150 km) | [UNVERIFIED: from model knowledge] | `mission/atmosphere.py` |
| Drogue parachutes | 2 × 16.5 ft, C_D0 0.55, deploy 24,000 ft | [UNVERIFIED: from model knowledge] | `mission/aero.py` |
| Main parachutes | 3 × 83.5 ft, C_D0 0.60, deploy 10,000 ft | [UNVERIFIED: from model knowledge]; C_D0 chosen so the sea-level descent rate is about 31 ft/s, itself [UNVERIFIED] | `mission/aero.py` |
| Mean Earth radius for distances | 6,371,008.8 m | [UNVERIFIED: from model knowledge] | `phases/entry.py` miss and range metrics |
| Splashdown target | 13.32° N, 169.17° W | 70FM30 §6.1 | `phases/entry.py` |
| Historical comparison values | `ENTRY_HISTORY` in `phases/entry.py` | 70FM30 and SP4029, section per value | metrics, derivation §7 |

| APS thrust | 3,500 lbf = 15,568.8 N, constant, not throttleable | PK; TND6846 p. 13 | `lm_ascent.APS_THRUST_N` |
| APS effective Isp | Δv / (g0 ln(m0/mf)) with SP-4029 ascent Δv 6,070.1 ft/s, 10,776.6 → 5,928.6 lb: 315.7 s | derived from SP4029 | `lm_ascent.APS_ISP_S` |
| Insertion targets | 60,000 ft altitude, 32.2 ft/s radial rate, 5,535.6 ft/s inertial speed, CSM plane | TND6846 pp. 13–14, fig. 14 | `lm_ascent.insertion_targets` |
| Vertical rise | until radial rate 40 ft/s | TND6846 p. 13 | `lm_ascent.VERTICAL_RISE_VR_MPS` |
| Insertion guidance | linear acceleration command (E-guidance form `A = 6Δr/t² − 2Δv/t`), t_go from velocity to be gained | structure: TND6846 p. 13–14; equations: Cherry 1964 [UNVERIFIED: from model knowledge], checked by exact integration (test) | `lm_ascent.AscentGuidance` |
| Ascent guidance cycle | 2 s | [UNVERIFIED: from model knowledge] | `lm_ascent.GUIDANCE_PERIOD_S` |
| LM RCS translation thrust | m Δv / Δt of the SP-4029 CSI: 891 N | derived from SP4029 | `rendezvous.LM_RCS_THRUST_N` |
| LM RCS Isp | 290 s | [UNVERIFIED: from model knowledge] | `rendezvous.LM_RCS_ISP_S` |
| CSI time | insertion + 51 min | FG sec. 2 p. 2-6 | `rendezvous.CSI_AFTER_INSERTION_S` |
| CDH time | 180° of LM travel after CSI | FG sec. 2 ("half an LM orbit") | `rendezvous.RendezvousPhase` |
| Coelliptic Δh | 15 n mi | FG sec. 2; PK | `rendezvous.DELTA_H_M` |
| TPI elevation angle | 26.6° | FG sec. 2, 4.10; PK | `rendezvous.TPI_ELEVATION_RAD` |
| TPI transfer | 130° of CSM travel | FG sec. 2 p. 2-6 | `rendezvous.TPI_TRANSFER_RAD` |
| MCC times | TPI + 15 min, TPI + 30 min | FG sec. 2 p. 2-6 | `rendezvous.MCC_AFTER_TPI_S` |
| Planned TPI time | insertion + 9,276.1 s (Apollo 11 actual interval) | SP4029 (outcome used as a planning input) | `rendezvous.TPI_AFTER_INSERTION_S` |
| Coelliptic velocity, time of travel, elevation angle | equations in the derivation doc sec. 3 | standard two-body results [UNVERIFIED: from model knowledge]; unit-tested against Kepler propagation | `rendezvous.py` |
| Braking law and gates | v_cmd = −clip(R/200 s, 0.15, 9.3 m/s) along the line of sight, from 1 n mi | this project's design (FG sec. 4.15 gives no gate values) | `rendezvous.BrakingLaw` |
| Jettison and separation times | docking + 2:06:31.2, docking + 2:27:01.0 | SP4029 timeline intervals | `postdocking.py` |
| Separation burn | 2.2 ft/s, 7.2 s; radial direction | size SP4029; direction this project's choice | `postdocking.py` |
| SM RCS thrust | m Δv / Δt of the separation burn: 1,567 N | derived from SP4029 | `postdocking.SM_RCS_THRUST_N` |
| SM RCS Isp | 290 s | [UNVERIFIED: from model knowledge] | `postdocking.SM_RCS_ISP_S` |
| SPS thrust | 20,500 lbf = 91,188 N | PK | `tei.SPS_THRUST_N` |
| SPS effective Isp | SP-4029 TEI Δv 3,279 ft/s, 36,965.7 → 26,792.7 lb: 316.6 s | derived from SP4029 | `tei.SPS_ISP_S` |
| TEI steering | fixed inertial attitude (P40 cross-product steering not modelled) | simplification; P40 description [UNVERIFIED: from model knowledge] | `tei.fly_tei` |
| TEI targets | EI inertial flight-path angle −6.48°, longitude 171.9603° E | 70FM30 sec. 3 (BET) | `tei.ei_targets` |

## Mission 2A (launch through LOI and PDI, transearth coast)

Derivations: `docs/derivation_2A_ascent.md`, `docs/derivation_2A_translunar.md`.

### Sources read

| Id | Document | Used for |
|---|---|---|
| AS506EVAL | *Saturn V Launch Vehicle Flight Evaluation Report AS-506 Apollo 11 Mission*, MPR-SAT-FE-69-9 ([pdf](https://ibiblio.org/apollo/Documents/lvfea-AS506-Apollo11.pdf)), read through web-fetch text extraction on 2026-12-17; Table 2-2 and the S-IVB section were not readable in the extraction | S-IC CECO/OECO times, hold-down propellant, residuals, predicted F-1 thrust and sea-level Isp (Table 5-1), S-II ESC/CECO/OECO and residual, S-IVB first-burn duration, vehicle mass at insertion, TLI C3 / eccentricity / inclination (Table 4-2) |
| SP4029 | as in the framework table above | stage weights, cutoff and event GETs, maneuver Δv and durations, insertion, LOI, DOI, PDI rows |

### Values and models

| Item | Value or equation | Source | Where used |
|---|---|---|---|
| S-IC CECO / OECO | 135.20 s / 161.63 s | AS506EVAL §5.1 | `saturn_v.py` |
| S-IC hold-down propellant | 39,374 kg | AS506EVAL §5.2 | `saturn_v.py`, `launch.py` |
| S-IC residuals at OECO | 18,041 kg LOX + 13,954 kg fuel | AS506EVAL §5.5 | `saturn_v.py` |
| F-1 sea-level Isp | 264.9 s (predicted, engine 1) | AS506EVAL Table 5-1 | `saturn_v.py` |
| F-1 predicted sea-level thrust | 6,727 kN (check only) | AS506EVAL Table 5-1 | test |
| S-II ESC / CECO / OECO | 163.04 / 460.62 / 548.22 s | AS506EVAL §6.1 | `saturn_v.py` |
| S-II residual at OECO | 3,388 kg | AS506EVAL §6.1 | `saturn_v.py` |
| S-IVB first-burn duration | 147.1 s | AS506EVAL §1 | S-IVB mass-flow calibration |
| Vehicle mass at orbit insertion | 135,669 kg | AS506EVAL "Mission Plan" | S-IVB mass-flow calibration, comparison |
| TLI C3, eccentricity, inclination | -1,487,528 m²/s², 0.975371, 31.386° | AS506EVAL Table 4-2 (the extraction labelled the C3/eccentricity row oddly; values are consistent with a lunar transfer) | comparison only |
| Stage mass-flow calibration | `mdot = usable propellant / engine-seconds to the historical cutoffs` | this project (derivation_2A_ascent §2) | `saturn_v.calibrated_engines` |
| F-1 vacuum Isp | 304 s | [UNVERIFIED: from model knowledge] | `saturn_v.py` |
| J-2 vacuum Isp | 421 s | [UNVERIFIED: from model knowledge] | `saturn_v.py` |
| S-II interstage / LES jettison GET | 192.3 s / 197.9 s | [UNVERIFIED: from model knowledge] | `saturn_v.py` |
| Saturn V diameter (drag area) | 10.06 m | [UNVERIFIED: from model knowledge] | `saturn_v.py` |
| Drag coefficient vs Mach | generic table, 0.22-0.50 | [UNVERIFIED: from model knowledge; not Saturn V data] | `saturn_v.py` |
| US Standard Atmosphere 1976 layers | base heights, temperatures, lapse rates, pressures | [UNVERIFIED: from model knowledge]; checked at sea level and 11 km (test) | `saturn_v.atmosphere` |
| Vertical rise end / pitch-over duration | 12 s / 10 s | [UNVERIFIED] / modelling choice | `launch.py` |
| Linear-tangent steering as the IGM's form | `u ∝ x̂ + (A + Bτ) ŷ + (C + Dτ) ẑ` | [UNVERIFIED: from model knowledge]; coefficients solved numerically (simplified) | `saturn_v.LinearTangent`, `launch.IGMSteering` |
| IGM re-solve period / terminal freeze | 10 s / 40 s | modelling choices | `launch.py` |
| SPS Isp and thrust | 315.1 s, 94.2 kN, derived from SP4029 LOI-1 Δv, masses, duration | SP4029 (derivation) | `spacecraft.sps_engine` |
| SM RCS thrust and Isp | 4 × 445 N, 290 s | [UNVERIFIED: from model knowledge] | `spacecraft.rcs_engine` |
| LM DPS thrust and Isp | 45,040 N, 311 s | descent scenario (UNVERIFIED there) | `spacecraft.dps_engine` |
| DOI throttle profile | 10 % for 15 s, then 40 % | [UNVERIFIED: from model knowledge] | `predescent.py` |
| LM extraction GET | 004:17:03 | [UNVERIFIED: from model knowledge] | `coast.py` |
| Evasive maneuver direction | radially outward (Earth LVLH) | [UNVERIFIED: modelling choice; magnitude from SP4029] | `coast.py`, `tli.py` |
| CSM separation direction | radially downward | [UNVERIFIED: from model knowledge] | `predescent.py` |
| Translunar MCC slots 1, 3, 4 | TLI + 9 h, LOI − 22 h, LOI − 5 h | [UNVERIFIED: from model knowledge] | `coast.tlc_slots` |
| Transearth MCC slots 6, 7 | EI − 15 h, EI − 3 h | [UNVERIFIED: from model knowledge] | `coast.tec_slots` |
| Corrections below 3 m/s flown on RCS | rule | modelling choice | `coast.py` |
| Spacecraft attitude update during burns | 2 s | [UNVERIFIED: Apollo servicer cycle from model knowledge] | `coast.py` |
| LOI-1 perilune drop | 11.1 km added to the arrival perilune target | measured in this project's chain (calibration) | `spacecraft.LOI1_PERILUNE_DROP_M` |
| Entry-interface targets | γ −6.48°, 3.1933° S, 171.9603° E | 70FM30 §3 (BET) | `coast.entry_targets` |
| PDI conditions | 15,240 m, 480 km uprange | descent scenario (UNVERIFIED there) | `predescent.py` |

## Mission 3 (full chain and report)

### Sources read

| Id | Document | Used for |
|---|---|---|
| AS506EVAL | Saturn V flight evaluation report AS-506 (see "Mission 2A"), re-read 2026-12-17 through web-fetch text extraction | Table 4-5 parking-orbit insertion: inclination 32.521°, descending node 123.088°; Table 4-2 S-IVB second-burn cutoff: inclination 31.386°, descending node 121.850°. Used only by `scripts/investigate_tli_plane.py` and report finding F1. The node convention (measured eastward from the launch-site meridian at GET 0) is this project's reading; the simulated insertion plane reproduces 123.06° under it |

### Values and models

| Item | Value or equation | Source | Where used |
|---|---|---|---|
| Moon spin vector in frame L during descent | IAU rotation at PDI, held constant | `frames.moon_angular_velocity_mcmf` (IAU WGCCRE 2009, UNVERIFIED there) | `descent_adapter.build_scenarios` |
| Descent engine, throttle band, guidance rate, RK4 step | 45,040 N, 311 s, 10 %, 65-92.5 %, 2 s, 0.1 s | `descent/scenarios/lm_pdi_nominal.json` (UNVERIFIED there) | `descent_adapter.py` |
| Nominal PDI block for target design | 480 km uprange, 15,240 m, 1,690 m/s | same scenario file (UNVERIFIED there) | `descent_adapter.py` |
| Apollo 11 lunar orbit inclination to the lunar equator | about 1.25° (retrograde) | [UNVERIFIED: from model knowledge] | report finding F1 (comparison only) |
| Historical propellant per burn | SP-4029 weight before minus after | SP4029 | `full_run.HIST_MASS_KEYS`, report Table 4 |
| Touchdown fuel remaining | 770 lb | ALSJ_LANDING (already in the reference file) | report finding F3 |

## Lander minigame (`interactive/lander_game.html`)

Physics and guidance values are those of `lm_pdi_nominal.json` and the
Apollo-style design (rows above), exported by `scripts/export_lander_game_data.py`.
Values used only by the game:

| Item | Value | Source | Where used |
|---|---|---|---|
| Landing gear limits | 3.0 m/s vertical, 1.2 m/s horizontal (about 10 and 4 ft/s) | [UNVERIFIED: from model knowledge] | game `RULES.safe` |
| Slope limit | 12° | [UNVERIFIED: from model knowledge] | game `RULES.safe.slope` |
| Descent-stage ground clearance | 0.9 m | [UNVERIFIED: from model knowledge] | game `RULES.rockClearance` |
| Footpad half-span | 4.2 m | [UNVERIFIED: from model knowledge] | game `RULES.footHalfSpan` |
| Sun elevation at landing | about 10° from the east | [UNVERIFIED: from model knowledge]; art only | shadows |
| 1201/1202 alarms during the approach; cause (executive overload), guidance kept running | display events at 34 s and 62 s (times are game choices) | [UNVERIFIED: from model knowledge] | game `RULES.alarmTimes` |
| "60 / 30 seconds" call-outs | at 60 / 30 s of hover propellant (game definition, not the historical bingo rule) | [UNVERIFIED: from model knowledge] | game `events()` |
| Hard-landing limits, tilt limits, scoring, attitude rates, difficulty settings | see the game's tables | game design | game `RULES`, `DIFFICULTY` |

## Mission walkthrough (`interactive/mission.html`, mission Phase 4)

The page draws only simulation output from `results/mission.json.gz` and the
historical events already in the data file. Its history and GNC panels
(`interactive/src/mission_panels.html`) cite the sources below by id. Read on
2026-12-17 through a web-fetch text extraction (page numbers as the
extraction reported them).

### Sources read for the panels

| Id | Document | Used for |
|---|---|---|
| ALSJ_LANDING | Apollo 11 Lunar Surface Journal, "The First Lunar Landing" (as in the reference file) | 1202 at 102:38:26/30, "We're Go on that alarm" 102:38:53, 1201 at 102:42:19, P64 102:41:35, manual control / P66 about 102:43:22, quantity light 102:44:31 (5.6 %), "60 seconds" 102:45:02, "30 seconds" 102:45:31, "Contact Light" 102:45:40, landing about 6.6 km long, radar lock-on 102:38:04 |
| ALSJ_ALARMS | P. Adler, "Apollo 11 Program Alarms", ALSJ ([html](https://www.nasa.gov/wp-content/uploads/static/history/alsj/a11/a11.1201-pa.html)) | meaning of 1202 (no core sets) and 1201 (no VAC areas), restart behaviour, rendezvous-radar cause. This confirms the meanings the data file's event descriptions still mark UNVERIFIED |
| MIT_EYLES | MIT News, "Apollo 11: Don Eyles", 17 Jul 2009 ([html](https://news.mit.edu/2009/apollo-eyles-0717)) | radar interface could take up to 15 % of computer time; switch found in auto-track; Klumpp designed / Eyles programmed the descent guidance |
| KLUMPP | A. R. Klumpp, *Apollo Lunar Descent Guidance* ([NASA copy](https://www.nasa.gov/wp-content/uploads/static/history/alsj/ApolloDescentGuidnce.pdf)), read to about p. 53 | eq. 7 p. 16 (`a = 12 (R_T − R)/T² + 6 (V_T + V)/T + A_T`, the same form as docs/apollo_guidance.md eq. 7), eq. 11 (LEADTIME, typically 2.2 s), eq. 12 (cubic for T, Newton), frame origin at the site rotating with the Moon (p. 9), P63/P64 (~146 s)/P66 (1 ft/s per click), 2 s cycle, P66 vertical 1 s, DAP 10 Hz (p. 4), throttle: max (~92.7 %) or 11-65 %, 65-93 % forbidden (pp. 6-7, 45), landing radar altitude below ~10 km and velocity below ~610 m/s (p. 4) |
| AFJ_NAV | Apollo 11 Flight Journal, "Day 1, part 4: Navigation and Housekeeping" ([html](https://www.nasa.gov/history/afj/ap11fj/04nav-housekeep.html)) | ground tracking primary, onboard sightings backup; P23 star-horizon sightings; P52 alignments; state-vector uplinks; MCC-1 scrubbed |
| TND6741 | R. T. Savely, B. F. Cockrell, S. Pines, *Apollo Experience Report: Onboard Navigational and Alignment Software*, NASA TN D-6741 ([NTRS](https://ntrs.nasa.gov/citations/19720013193)) | Encke integration, 3rd-order Runge-Kutta-Nystrom, weighting-vector measurement update and error-transition matrix (pp. 2-5); rendezvous radar / VHF / sextant measurements (pp. 1, 5-6); two-star alignment, AOT accuracy (p. 7) |
| SP4029 Summary | as in "Full mission" | crew and roles, CSM-107 *Columbia*, LM-5 *Eagle*, SA-506, EVA 2 h 31 min 40 s, 21.55 kg samples, 21 h 36 min on the surface, USS *Hornet*, mission duration 195:18:35 |

### Values and statements used only by the page

| Item | Value or statement | Source | Where used |
|---|---|---|---|
| Lunar maria on the 3D Moon | approximate centres and radii of 15 maria | [UNVERIFIED: from model knowledge]; drawing only | template `MARIA` |
| Earth coastlines | Natural Earth 1:110m land, rounded to 0.1° | Natural Earth (public domain), `interactive/vendor/ne_110m_land.json` | 3D Earth, ground-track maps |
| Saturn V guidance computer and platform | LVDC in the Instrument Unit, ST-124-M platform, ~2 s guidance cycle | [UNVERIFIED: from model knowledge] | launch GNC panel |
| IGM linear-tangent form | `tan(pitch) = A + B t` | [UNVERIFIED: from model knowledge] (already in Mission 2A) | launch GNC panel |
| SPS steering program | P40, cross-product (velocity-to-be-gained) steering | [UNVERIFIED: from model knowledge] | LOI, TEI panels |
| Rendezvous targeting programs | P32 CSI, P33 CDH, P34 TPI, P35 midcourse; CSM mirror solutions | [UNVERIFIED: from model knowledge] | rendezvous GNC panel |
| Lunar-surface alignment | P57, gravity vector plus stars | [UNVERIFIED: from model knowledge] | surface GNC panel |
| AGS as LM ascent backup | abort guidance system ran in parallel | [UNVERIFIED: from model knowledge] | LM ascent GNC panel |
| "Houston, Tranquility Base here. The Eagle has landed." | quotation | [UNVERIFIED]: not in the ALSJ excerpt read | descent history panel |
| Ascent stage fate after jettison | not stated | not in sources read | post-docking panel |
