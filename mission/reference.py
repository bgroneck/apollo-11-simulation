"""Historical reference values (SI) and reference hand-off states.

Loads mission/data/apollo11_reference.json (raw source units) and converts
to SI. Builds reference HandoffStates at phase boundaries so that the phase
threads can be developed in parallel before the full mission is chained
(docs/MISSION_CONTRACT.md, "Reference start states"):

    pad_state()            GET 0, Saturn V on LC-39A                 (2A start)
    eoi_state()            parking-orbit insertion, from SP-4029      (2A check)
    touchdown_state()      LM at Tranquility Base, CSM overhead       (2B start)
    entry_interface_state()  CM at entry interface, from 70-FM-30     (2C start)
    tei_cutoff_state()     EI state coasted backwards to TEI cutoff   (2A TEC dev)

Which of these are historical and which are constructed is stated in each
docstring and in docs/MISSION_CONTRACT.md. Mass split into modules is derived
from SP-4029 weights in module_masses(); see that docstring.
"""

import json
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from mission.constants import FT, LBM, MU_MOON, NMI, R_MOON
from mission.contract import HandoffState, Module, VehicleState
from mission.frames import (earth_pole_eci, ecef_to_eci, geocentric_latitude, geodetic_to_ecef, mcmf_to_mci,
                            mci_to_eci, mci_to_mcmf_matrix, selenographic_to_mcmf,
                            velocity_from_flight_angles)
from mission.timescales import parse_get

DATA_DIR = Path(__file__).resolve().parent / "data"


@lru_cache(maxsize=1)
def raw():
    """The reference JSON as a dict (source units)."""
    return json.loads((DATA_DIR / "apollo11_reference.json").read_text())


def get_of(key, field="get"):
    """GET (s) of a reference state, or of a maneuver's 'ignition'/'cutoff'."""
    d = raw()
    if key in d["states"]:
        return parse_get(d["states"][key][field])
    return parse_get(d["maneuvers"][key][field])


def maneuver(key):
    """Reference maneuver in SI: dict with get_ignition_s, duration_s, dv_mps (as available)."""
    m = raw()["maneuvers"][key]
    out = {"source": m["source"]}
    if "ignition" in m:
        out["get_ignition_s"] = parse_get(m["ignition"])
    if "cutoff" in m:
        out["get_cutoff_s"] = parse_get(m["cutoff"])
    if "duration_s" in m:
        out["duration_s"] = float(m["duration_s"])
    if "dv_fps" in m:
        out["dv_mps"] = float(m["dv_fps"]) * FT
    return out


def lb(key, group="events"):
    """A mass from the reference, kg."""
    return float(raw()["masses_lb"][group][key]) * LBM


def site_deg(name):
    """(lat deg, lon deg) of a reference site (landing site, splashdown, ...)."""
    s = raw()["sites"][name]
    return float(s.get("lat_deg", s.get("lat_geocentric_deg"))), float(s["lon_deg"])


def module_masses():
    """Module dry and propellant masses (kg) at launch, derived from SP-4029 weights.

    Derivation (all weights from SP-4029; the split is this project's
    approximation, not a source value):
      launch-vehicle stages: dry = 'dry' + 'other' (other = residuals,
        frost, etc. lumped as dry); propellant = oxidizer + fuel.
      CM: 'CM after pre-entry separation' weight, held constant (consumables
        and CM RCS use ignored).
      SM: dry = 'SM after pre-entry separation' weight (includes residual
        SPS propellant); SPS propellant = CSM at ignition - CM - SM dry.
      LM ascent stage: dry = 'after post-docking jettison' weight; propellant =
        weight at lunar liftoff - dry.
      LM descent stage: dry = LM landing weight - ascent stage at liftoff -
        (post-flight remaining fuel 770 lb, ALSJ); propellant = LM at
        ignition - ascent stage at liftoff - descent dry.
    """
    g = raw()["masses_lb"]["ground_ignition"]
    cm = lb("cm_after_separation")
    sm_dry = lb("sm_after_separation")
    lm_as_dry = lb("lm_as_after_jettison")
    lm_as_liftoff = lb("lm_as_liftoff")
    lm_ds_dry = lb("lm_landing") - lm_as_liftoff - raw()["landing"]["fuel_remaining_lb_postflight"] * LBM
    stage = lambda p: Module(p.upper().replace("_", "-"), (g[f"{p}_dry"] + g[f"{p}_other"]) * LBM,
                             (g[f"{p}_oxidizer"] + g[f"{p}_fuel"]) * LBM)
    return {
        "S-IC": stage("s_ic"),
        "S-IC/S-II_interstage": Module("S-IC/S-II_interstage", g["s_ic_s_ii_interstage"] * LBM),
        "S-II": stage("s_ii"),
        "S-II/S-IVB_interstage": Module("S-II/S-IVB_interstage", g["s_ii_s_ivb_interstage"] * LBM),
        "S-IVB": stage("s_ivb"),
        "IU": Module("IU", g["instrument_unit"] * LBM),
        "SLA": Module("SLA", g["sla"] * LBM),
        "LES": Module("LES", g["les"] * LBM),
        "CM": Module("CM", cm),
        "SM": Module("SM", sm_dry, g["csm"] * LBM - cm - sm_dry),
        "LM_AS": Module("LM_AS", lm_as_dry, lm_as_liftoff - lm_as_dry),
        "LM_DS": Module("LM_DS", lm_ds_dry, g["lm"] * LBM - lm_as_liftoff - lm_ds_dry),
    }


# ---------------------------------------------------------------- reference states

def pad_state():
    """HandoffState at GET 0: the whole Saturn V on the pad (historical site and masses).

    The pad position is the SP-4029 liftoff row (geocentric latitude 28.4470,
    longitude -80.6041, 0.032 n mi) converted to WGS-84 geodetic; velocity is
    the Earth's rotation. Masses are ground-ignition weights (at -6.4 s, so
    they include the propellant burned during hold-down).
    """
    s = raw()["sites"]["launch_pad"]
    h = s["alt_nmi"] * NMI
    lat = _geodetic_from_geocentric(np.radians(s["lat_geocentric_deg"]), h)
    r_ecef = geodetic_to_ecef(lat, np.radians(s["lon_deg"]), h)
    r, v = ecef_to_eci(0.0, r_ecef, np.zeros(3))
    m = module_masses()
    mods = tuple(m[k] for k in ("S-IC", "S-IC/S-II_interstage", "S-II", "S-II/S-IVB_interstage",
                                "S-IVB", "IU", "SLA", "LES", "CM", "SM", "LM_DS", "LM_AS"))
    return HandoffState(0.0, {"SATURN": VehicleState("SATURN", 0.0, r, v, mods)}, "SATURN")


def _geodetic_from_geocentric(lat_c, h):
    """Geodetic latitude (rad) of the point with geocentric latitude lat_c at height h (m)."""
    return brentq(lambda la: geocentric_latitude(geodetic_to_ecef(la, 0.0, h)) - lat_c,
                  lat_c - 0.01, lat_c + 0.01, xtol=1e-14)


def earth_state_from_table(entry, get_s):
    """ECI (r, v) from an SP-4029 style row: geocentric lat/lon, altitude (n mi),
    space-fixed speed (ft/s), flight-path angle and heading (deg).

    Altitude is taken above the WGS-84 ellipsoid along the geodetic normal and
    the flight angles relative to the geocentric radial direction; the
    source does not define either precisely, so expect errors of the order
    of 1 km and 0.01 deg (docs/ASSUMPTIONS.md M9).
    """
    h = entry["alt_nmi"] * NMI
    lat = _geodetic_from_geocentric(np.radians(entry["lat_geocentric_deg"]), h)
    r_ecef = geodetic_to_ecef(lat, np.radians(entry["lon_deg"]), h)
    r, _ = ecef_to_eci(get_s, r_ecef, np.zeros(3))
    v = velocity_from_flight_angles(r, entry["v_space_fps"] * FT, np.radians(entry["fpa_deg"]),
                                    np.radians(entry["heading_deg"]), earth_pole_eci(get_s))
    return r, v


def eoi_state():
    """HandoffState at Earth orbit insertion from SP-4029 (historical state, constructed masses).

    The vehicle is the S-IVB/IU/SLA/spacecraft stack (LES, S-IC, S-II and
    interstages gone). S-IVB propellant at insertion is not in the sources;
    it is set so the stack's total equals the S-IVB ground-ignition total
    minus 50 % of its propellant, a placeholder [UNVERIFIED modelling
    placeholder] that phase 2A replaces with its own ascent result.
    """
    e = raw()["states"]["earth_orbit_insertion"]
    t = parse_get(e["get"])
    r, v = earth_state_from_table(e, t)
    m = module_masses()
    sivb = Module("S-IVB", m["S-IVB"].dry_kg, 0.5 * m["S-IVB"].propellant_kg)
    mods = (sivb, m["IU"], m["SLA"], m["CM"], m["SM"], m["LM_DS"], m["LM_AS"])
    return HandoffState(t, {"SATURN": VehicleState("SATURN", t, r, v, mods)}, "SATURN")


def touchdown_state(csm_altitude_m=None):
    """HandoffState at touchdown (GET 102:45:39.9): LM on the surface, CSM in lunar orbit.

    LM: at the SP-4029 landing-site coordinates on the R_MOON sphere, at rest
    on the rotating Moon (historical site; sphere radius is a model choice).
    Masses: descent stage with 770 lb remaining propellant (ALSJ post-flight),
    ascent stage full (module_masses).
    CSM: CONSTRUCTED, not historical: circular orbit at the mean of the
    SP-4029 post-separation apolune/perilune (63.7 / 56.0 n mi) unless
    csm_altitude_m is given, directly over the landing site at touchdown,
    moving west in the Moon-fixed frame (retrograde-equatorial-like plane
    through the site). Phase 2B chooses the liftoff time for its rendezvous.
    CSM mass: 'CSM at separation for lunar landing' (SP-4029) minus the
    separation burn is ignored.
    """
    t = parse_get("102:45:39.9")
    lat, lon = (np.radians(x) for x in site_deg("landing_site"))
    r_lm_f = selenographic_to_mcmf(lat, lon, 0.0)
    r_lm, v_lm = mci_to_eci(t, *mcmf_to_mci(t, r_lm_f, np.zeros(3)))
    m = module_masses()
    ds = Module("LM_DS", m["LM_DS"].dry_kg, raw()["landing"]["fuel_remaining_lb_postflight"] * LBM)
    lm = VehicleState("LM", t, r_lm, v_lm, (ds, m["LM_AS"]))

    st = raw()["states"]["csm_lm_separation_cutoff"]
    h = csm_altitude_m if csm_altitude_m is not None else 0.5 * (st["apolune_nmi"] + st["perilune_nmi"]) * NMI
    radius = R_MOON + h
    up_f = r_lm_f / np.linalg.norm(r_lm_f)
    C = mci_to_mcmf_matrix(t)
    up_i = C.T @ up_f
    pole_i = C[2, :]
    west_i = -np.cross(pole_i, up_i)
    west_i -= (west_i @ up_i) * up_i
    west_i /= np.linalg.norm(west_i)
    r_c_mci = radius * up_i
    v_c_mci = np.sqrt(MU_MOON / radius) * west_i
    r_c, v_c = mci_to_eci(t, r_c_mci, v_c_mci)
    csm_mass = lb("csm_after_undocking")
    sm = Module("SM", m["SM"].dry_kg, csm_mass - m["CM"].dry_kg - m["SM"].dry_kg)
    csm = VehicleState("CSM", t, r_c, v_c, (m["CM"], sm))
    return HandoffState(t, {"LM": lm, "CSM": csm}, "LM")


def entry_interface_state():
    """HandoffState at entry interface from 70-FM-30 (historical BET values).

    Uses altitude 400,000.72 ft (taken above WGS-84 along the geodetic
    normal), inertial speed 36,194.368 ft/s, inertial flight-path angle
    -6.48 deg, inertial azimuth 50.1761 deg, latitude -3.1933 deg (taken as
    geodetic; the source text does not say), longitude 171.9603 E, at GET
    195:03:05.66. CM mass at entry 12,095.5 lb (SP-4029).
    """
    e = raw()["states"]["entry_interface"]
    t = parse_get(e["get"])
    r_ecef = geodetic_to_ecef(np.radians(e["lat_deg"]), np.radians(e["lon_deg"]), e["alt_ft"] * FT)
    r, _ = ecef_to_eci(t, r_ecef, np.zeros(3))
    v = velocity_from_flight_angles(r, e["v_inertial_fps"] * FT, np.radians(e["fpa_inertial_deg"]),
                                    np.radians(e["azimuth_inertial_deg"]), earth_pole_eci(t))
    cm = Module("CM", lb("cm_entry"))
    return HandoffState(t, {"CM": VehicleState("CM", t, r, v, (cm,))}, "CM")


def tei_cutoff_state(step_s=60.0):
    """HandoffState at TEI cutoff, CONSTRUCTED by coasting the entry-interface
    state backwards with the n-body model (no midcourse corrections, so the
    4.8 ft/s MCC is ignored). Vehicle: CSM with the SP-4029 'CSM at TEI
    cutoff' mass split as in module_masses(). For developing the transearth
    coast before phases 2B and 3 exist; also a check of the frames and
    ephemeris (it should come out near the Moon at a low altitude).
    """
    from mission.phasekit import coast_handoff  # local import: phasekit imports this module's deps
    ei = entry_interface_state()
    t = get_of("tei", "cutoff")
    vs = ei.vehicles["CM"]
    m = module_masses()
    csm_mass = lb("csm_tei_cutoff")
    sm = Module("SM", m["SM"].dry_kg, csm_mass - m["CM"].dry_kg - m["SM"].dry_kg)
    csm = VehicleState("CSM", ei.get_s, vs.r_m, vs.v_mps, (m["CM"], sm))
    back, _ = coast_handoff(HandoffState(ei.get_s, {"CSM": csm}, "CSM"), t, step_s=step_s)
    return back
