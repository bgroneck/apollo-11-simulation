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
