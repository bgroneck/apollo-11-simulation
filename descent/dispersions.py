"""Monte Carlo dispersions of the initial state and vehicle (Phase 3).

A dispersion is a set of Gaussian errors drawn from a per-trial generator:

    rng_i = numpy.random.default_rng([base_seed, i])      (trial i)

so trial i gets the same errors whichever method flies it ("matched seeds"),
and every trial can be re-created from (base_seed, i), which are logged.

What is dispersed (the truth the simulator flies), all one-sigma values in
DispersionSigmas:
  * initial position along the local downrange, crossrange and up axes at the
    nominal initial point, m;
  * initial velocity along the same axes, m/s;
  * initial mass, kg (dry mass held at nominal: the error is in the propellant
    load);
  * Isp, s;
  * thrust magnitude scale (actual / commanded), dimensionless.

What the guidance laws know: the true state (position, velocity, mass) at each
update, as in the nominal runs. They do NOT know the dispersed Isp or thrust
scale: both laws are built from the nominal scenario (docs/ASSUMPTIONS.md, C2).

Local axes at the nominal initial point r0 (frame L): up = local vertical
(gravity model), fwd = horizontal part of v0 (unit), cross = up x fwd. The
position error is applied as a straight offset along these axes; for a 1 km
offset the height error this introduces on the sphere is 1000^2 / (2 R) =
0.3 m, which is ignored.
"""

from dataclasses import asdict, dataclass, replace

import numpy as np

# Order in which the errors are drawn from the generator. Changing it changes
# every trial, so it is fixed here.
FIELDS = ("downrange_m", "crossrange_m", "altitude_m",
          "v_downrange_mps", "v_crossrange_mps", "v_vertical_mps",
          "mass_kg", "isp_s", "thrust_scale_rel")


@dataclass(frozen=True)
class DispersionSigmas:
    """One-sigma dispersions (SI). Values are modelling choices, see docs/SOURCES.md."""

    downrange_m: float = 1000.0
    crossrange_m: float = 200.0
    altitude_m: float = 300.0
    v_downrange_mps: float = 3.0
    v_crossrange_mps: float = 1.0
    v_vertical_mps: float = 3.0
    mass_kg: float = 100.0
    isp_s: float = 3.0
    thrust_scale_rel: float = 0.02


DEFAULT_SIGMAS = DispersionSigmas()


def trial_rng(base_seed, trial):
    """Generator for one trial, seeded with the sequence [base_seed, trial]."""
    return np.random.default_rng([int(base_seed), int(trial)])


def sample_dispersion(rng, sigmas=DEFAULT_SIGMAS):
    """Draw one dispersion: dict field -> error (same units as DispersionSigmas)."""
    s = asdict(sigmas)
    z = rng.standard_normal(len(FIELDS))
    return {name: float(z[i] * s[name]) for i, name in enumerate(FIELDS)}


def local_axes(scenario):
    """(fwd, cross, up) unit vectors (frame L) at the nominal initial point."""
    up = np.asarray(scenario.gravity_model.local_up(scenario.r0_m), dtype=float)
    v = np.asarray(scenario.v0_mps, dtype=float)
    horiz = v - (v @ up) * up
    fwd = horiz / np.linalg.norm(horiz)
    return fwd, np.cross(up, fwd), up


def apply_dispersion(scenario, d):
    """Return a copy of scenario with the dispersion d (from sample_dispersion) applied."""
    fwd, cross, up = local_axes(scenario)
    r0 = scenario.r0_m + d["downrange_m"] * fwd + d["crossrange_m"] * cross + d["altitude_m"] * up
    v0 = (scenario.v0_mps + d["v_downrange_mps"] * fwd + d["v_crossrange_mps"] * cross
          + d["v_vertical_mps"] * up)
    veh = scenario.vehicle
    vehicle = replace(veh, isp_s=veh.isp_s + d["isp_s"],
                      thrust_scale=veh.thrust_scale * (1.0 + d["thrust_scale_rel"]))
    return replace(scenario, r0_m=r0, v0_mps=v0, m0_kg=scenario.m0_kg + d["mass_kg"], vehicle=vehicle)


def dispersed_scenario(scenario, base_seed, trial, sigmas=DEFAULT_SIGMAS):
    """(dispersed scenario, dispersion dict) for trial number `trial`."""
    d = sample_dispersion(trial_rng(base_seed, trial), sigmas)
    return apply_dispersion(scenario, d), d
