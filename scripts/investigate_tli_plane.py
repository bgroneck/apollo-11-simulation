"""Investigation of the TLI out-of-plane Δv (mission Phase 3, finding F1 in report/mission/index.md).

Usage: python3 scripts/investigate_tli_plane.py      (about 3 minutes)

Runs launch -> parking orbit -> TLI, then prints:
1. Orbit planes (inclination to the true equator of date, descending node
   measured eastward from the launch-site meridian at GET 0, the AS-506
   flight-evaluation convention) at insertion, TLI ignition and TLI cutoff,
   next to AS506EVAL Table 4-5 (insertion) and Table 4-2 (TLI cutoff).
2. The angle of the Moon's direction at LOI-1 ignition from the simulated
   and historical post-TLI planes.
3. The impulsive TLI design re-solved (a) as in tli.py, (b) without the
   evasive maneuver, (c) with the out-of-plane Δv forced to zero and the
   site-crossrange target dropped, reporting the lunar-orbit inclination
   to the lunar equator and the site crossrange.
"""

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from mission import reference  # noqa: E402
from mission.contract import MissionContext  # noqa: E402
from mission.frames import earth_pole_eci, eci_to_ecef_matrix, lvlh_matrix, mci_to_mcmf_matrix  # noqa: E402
from mission.ephemeris import moon_state  # noqa: E402
from mission.phases import cislunar, coast  # noqa: E402
from mission.phases.launch import LaunchAscent  # noqa: E402
from mission.phases.parking_orbit import EarthParkingOrbit  # noqa: E402
from mission.phases.spacecraft import lunar_arrival_targets, site_crossrange_m  # noqa: E402
from mission.phases.tli import TranslunarInjection  # noqa: E402
from mission.reference import get_of, maneuver  # noqa: E402
from mission.runner import run_mission  # noqa: E402
from mission.targeting import shoot  # noqa: E402

LAUNCH_LON = np.radians(reference.raw()["sites"]["launch_pad"]["lon_deg"])
HIST = {"insertion (AS506EVAL Table 4-5)": (32.521, 123.088), "TLI cutoff (AS506EVAL Table 4-2)": (31.386, 121.850)}


def plane(get_s, r, v):
    """(inclination deg, descending node deg from the launch meridian at GET 0, unit normal ECI)."""
    h = np.cross(r, v)
    h /= np.linalg.norm(h)
    k = earth_pole_eci(get_s)
    dn = -np.cross(k, h)
    d = eci_to_ecef_matrix(0.0) @ (dn / np.linalg.norm(dn))
    return float(np.degrees(np.arccos(h @ k))), float((np.degrees(np.arctan2(d[1], d[0])) - np.degrees(LAUNCH_LON)) % 360), h


def hist_normal(inc_deg, dn_deg):
    """Unit orbit normal (ECI) from inclination and descending node in the convention above
    (pole taken as the ECEF z axis at GET 0)."""
    node = np.radians(dn_deg + 180.0) + LAUNCH_LON
    i = np.radians(inc_deg)
    return eci_to_ecef_matrix(0.0).T @ np.array([np.sin(node) * np.sin(i), -np.cos(node) * np.sin(i), np.cos(i)])


def out_of_plane_deg(h, u):
    return float(np.degrees(np.arcsin(h @ u / np.linalg.norm(u))))


def main():
    ctx = MissionContext(reference=reference)
    run = run_mission([LaunchAscent(), EarthParkingOrbit(), TranslunarInjection()], reference.pad_state(), ctx)
    res = {r.phase_id: r for r in run.results}
    t_loi = get_of("loi1", "ignition")
    moon = moon_state(t_loi)[0]
    print("1. Orbit planes (inclination deg, descending node deg)")
    normals = {}
    for name, st in (("insertion", res["launch_ascent"].end), ("TLI ignition", res["tli"].start),
                     ("TLI cutoff", res["tli"].end)):
        v = st.vehicles["SATURN"]
        inc, dn, h = plane(st.get_s, v.r_m, v.v_mps)
        normals[name] = h
        print(f"   simulated {name:13s} GET {st.get_s:9.1f} s: {inc:.3f}  {dn:.3f}")
    for name, (inc, dn) in HIST.items():
        print(f"   historical {name}: {inc:.3f}  {dn:.3f}")
    print("2. Moon direction at LOI-1 ignition, angle from plane (deg)")
    print(f"   simulated post-TLI plane:  {out_of_plane_deg(normals['TLI cutoff'], moon):+.3f}")
    print(f"   simulated parking plane at TLI ignition: {out_of_plane_deg(normals['TLI ignition'], moon):+.3f}")
    h_hist = hist_normal(*HIST["TLI cutoff (AS506EVAL Table 4-2)"])
    print(f"   historical post-TLI plane: {out_of_plane_deg(h_hist, moon):+.3f}")
    print(f"   angle between simulated and historical post-TLI planes: "
          f"{np.degrees(np.arccos(np.clip(h_hist @ normals['TLI cutoff'], -1, 1))):.3f}")

    sat = res["tli"].start.vehicles["SATURN"]
    t_mid = sat.get_s + 0.5 * maneuver("tli")["duration_s"]
    pre = cislunar.coast(sat.get_s, sat.r_m, sat.v_mps, sat.mass_kg, get_end=t_mid, record_every_s=1e9)
    r0, v0 = pre.r_m, pre.v_mps
    targets = lunar_arrival_targets()

    def fly(dv, evasive):
        v1 = v0 + lvlh_matrix(r0, v0).T @ dv
        c1 = cislunar.coast(t_mid, r0, v1, 1.0, get_end=coast.EVASIVE_GET, record_every_s=1e9)
        v2 = c1.v_mps + lvlh_matrix(c1.r_m, c1.v_mps).T @ evasive
        return cislunar.coast(coast.EVASIVE_GET, c1.r_m, v2, 1.0, stop_perilune=True, record_every_s=1e9)

    def describe(label, p, evasive, status):
        r_arr = fly(p, evasive)
        r, v = cislunar.perilune_state(r_arr)
        h = np.cross(r, v)
        inc = np.degrees(np.arccos(h @ mci_to_mcmf_matrix(r_arr.get_s)[2, :] / np.linalg.norm(h)))
        print(f"   {label}: status {status}, Δv LVLH {np.round(p, 1)} m/s, lunar-orbit inclination {inc:.2f} deg, "
              f"site crossrange {site_crossrange_m(r, v) / 1e3:.1f} km")

    print("3. Impulsive TLI design variants")
    guess = np.array([-47.0, 3147.0, -441.0])
    s = shoot(lambda p: coast.arrival_residual(fly(p, coast.EVASIVE_DV_LVLH), targets), guess, [0.01] * 3,
              [100.0, 1.0, 100.0], max_iter=25)
    describe("(a) as in tli.py", s.p, coast.EVASIVE_DV_LVLH, s.status)
    s = shoot(lambda p: coast.arrival_residual(fly(p, np.zeros(3)), targets), guess, [0.01] * 3,
              [100.0, 1.0, 100.0], max_iter=25)
    describe("(b) no evasive maneuver", s.p, np.zeros(3), s.status)
    s = shoot(lambda q: coast.arrival_residual(fly(np.r_[q, 0.0], coast.EVASIVE_DV_LVLH), targets)[:2], guess[:2],
              [0.01] * 2, [100.0, 1.0], max_iter=25)
    describe("(c) out-of-plane Δv = 0, crossrange free", np.r_[s.p, 0.0], coast.EVASIVE_DV_LVLH, s.status)


if __name__ == "__main__":
    main()
