"""Spacecraft engines and lunar-arrival target definitions shared by the phase-2A modules.

Engines (docs/derivation_2A_translunar.md, "Engines"):
- SPS (CSM service propulsion): Isp and thrust DERIVED from the SP-4029
  LOI-1 record (Δv 2,917.5 ft/s, CSM/LM 96,061.6 lb at ignition and
  72,037.6 lb at cutoff, 357.53 s):
      Isp = Δv / (g0 ln(m0/mf)),  thrust = Isp g0 (m0 - mf) / duration.
  This treats the tabulated Δv as the sensed (thrust) Δv of a constant-
  thrust burn.
- SM RCS used for small translations: 4 x 445 N, Isp 290 s
  [UNVERIFIED: from model knowledge].
- LM DPS: the same maximum thrust and Isp as descent/scenarios/lm_pdi_nominal.json
  (45,040 N, 311 s; UNVERIFIED there), so the DOI and the powered descent
  use one engine model.
"""

import json
from pathlib import Path

import numpy as np

from mission.constants import G0, NMI, R_MOON
from mission.frames import mci_to_mcmf_matrix, selenographic_to_mcmf
from mission.phases.maneuver import Engine
from mission.reference import lb, maneuver, parse_get, site_deg

RCS_THRUST_N = 4 * 445.0      # [UNVERIFIED: from model knowledge]
RCS_ISP_S = 290.0             # [UNVERIFIED: from model knowledge]
TOUCHDOWN_GET_S = parse_get("102:45:39.9")   # SP-4029 / ALSJ lunar landing

_SCENARIO = Path(__file__).resolve().parents[2] / "descent" / "scenarios" / "lm_pdi_nominal.json"


def sps_engine():
    """SPS Engine with Isp and thrust derived from SP-4029 LOI-1 (see module docstring)."""
    m0, mf = lb("csm_lm_loi_ignition"), lb("csm_lm_loi_cutoff")
    ref = maneuver("loi1")
    isp = ref["dv_mps"] / (G0 * np.log(m0 / mf))
    thrust = isp * G0 * (m0 - mf) / ref["duration_s"]
    return Engine("SPS", float(thrust), float(isp), "SM")


def rcs_engine():
    return Engine("SM RCS (4 thrusters)", RCS_THRUST_N, RCS_ISP_S, "SM")


def descent_scenario():
    return json.loads(_SCENARIO.read_text())


def dps_engine():
    v = descent_scenario()["vehicle"]
    return Engine("LM DPS", float(v["max_thrust_N"]), float(v["isp_s"]), "LM_DS")


def site_unit_mci(get_s):
    """Unit vector to the landing site (SP-4029 coordinates) in MCI axes at GET (s)."""
    lat, lon = (np.radians(x) for x in site_deg("landing_site"))
    s = mci_to_mcmf_matrix(get_s).T @ selenographic_to_mcmf(lat, lon, 0.0)
    return s / np.linalg.norm(s)


def site_crossrange_m(r_mci, v_mci, get_site_s=TOUCHDOWN_GET_S):
    """Signed distance (m, on the R_MOON sphere) of the landing site from the orbit plane of
    (r, v) MCI, with the site taken at GET get_site_s. Positive on the angular-momentum side."""
    h = np.cross(r_mci, v_mci)
    return float(R_MOON * np.arcsin(np.clip(h @ site_unit_mci(get_site_s) / np.linalg.norm(h), -1, 1)))


# How much the finite LOI-1 burn lowers the perilune below the arrival hyperbola's
# perilune in this model (m). Measured once in this project's chained run
# (docs/derivation_2A_translunar.md, "Arrival perilune"); a design calibration,
# like the ground's choice of the arrival pericynthion that gives the desired LOI orbit.
LOI1_PERILUNE_DROP_M = 11100.0


def lunar_arrival_targets():
    """Translunar targets (SI): perilune altitude = SP-4029 LOI-1 cutoff perilune (60.0 n mi)
    plus LOI1_PERILUNE_DROP_M; perilune GET = LOI-1 ignition + half the LOI-1 duration
    (SP-4029); site in the orbit plane at touchdown. Design choices built from historical values."""
    from mission.reference import raw
    loi = maneuver("loi1")
    return {"perilune_alt_m": raw()["states"]["loi1_cutoff"]["perilune_nmi"] * NMI + LOI1_PERILUNE_DROP_M,
            "perilune_get_s": loi["get_ignition_s"] + 0.5 * loi["duration_s"],
            "site_crossrange_m": 0.0}
