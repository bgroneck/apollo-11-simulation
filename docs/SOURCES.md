# Sources

Primary sources uploaded to the project are authoritative. As of Phase 1 no
source documents were available in the project files, so every physical and
historical value below is marked `[UNVERIFIED: from model knowledge]` until it
can be checked against an uploaded document (cite by document and
section/equation number when it is).

| Item | Value or equation | Source | Where used |
|---|---|---|---|
| Standard gravity for Isp | 9.80665 m/s^2 | Defined constant (CGPM 1901) [UNVERIFIED: from model knowledge] | `descent/dynamics.py` `G0_STANDARD` |
| Lunar surface gravity | 1.62 m/s^2 | [UNVERIFIED: from model knowledge] | `lm_pdi_nominal.json` `gravity_mps2` |
| Moon mean radius | 1.737e6 m | [UNVERIFIED: from model knowledge] | `docs/ASSUMPTIONS.md` item 2 (estimate only, not in code) |
| LM descent engine max thrust | 45,040 N (about 10,125 lbf) | [UNVERIFIED: from model knowledge] | `lm_pdi_nominal.json` `max_thrust_N` |
| Descent engine minimum throttle | 0.10 of max thrust | [UNVERIFIED: from model knowledge] | `lm_pdi_nominal.json` `min_throttle` |
| Descent engine avoided throttle band | 0.65 to 0.925 of max thrust | [UNVERIFIED: from model knowledge]; reference thrust for the fractions also unverified | `lm_pdi_nominal.json` `forbidden_throttle_band` |
| Descent engine Isp | 311 s | [UNVERIFIED: from model knowledge] | `lm_pdi_nominal.json` `isp_s` |
| LM mass at PDI | 15,100 kg | [UNVERIFIED: from model knowledge] | `lm_pdi_nominal.json` `initial.mass_kg` |
| Usable descent propellant at PDI | 8,200 kg | [UNVERIFIED: from model knowledge] | `lm_pdi_nominal.json` `usable_propellant_kg` |
| PDI altitude | 15,240 m (50,000 ft) | [UNVERIFIED: from model knowledge] | `lm_pdi_nominal.json` `initial.position_m[2]` |
| PDI horizontal speed | 1690 m/s | [UNVERIFIED: from model knowledge] | `lm_pdi_nominal.json` `initial.velocity_mps[0]` |
| PDI range to landing site | 480 km | [UNVERIFIED: from model knowledge] | `lm_pdi_nominal.json` `initial.position_m[0]` |
| Apollo guidance cycle | 2 s | [UNVERIFIED: from model knowledge] | `lm_pdi_nominal.json` `guidance_period_s` |
| Glide-slope angle | 1° | Modelling placeholder, not historical | `lm_pdi_nominal.json` `glide_slope_deg` |
| Rocket equation, constant-thrust closed form | `v = v0 + ve ln(m0/m) u + g t`; `r = r0 + v0 t + g t²/2 + ve u [t − (m/ṁ) ln(m0/m)]` | Derived in `tests/test_dynamics.py` docstring (standard result) | `tests/test_dynamics.py` |
