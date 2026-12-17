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
