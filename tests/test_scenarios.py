"""Scenario loading."""

import numpy as np

from descent.scenarios import load_scenario


def test_nominal_scenario_loads_consistently():
    sc = load_scenario("lm_pdi_nominal")
    x0 = sc.initial_state()
    assert x0.shape == (7,)
    assert x0[6] == sc.m0_kg
    assert sc.vehicle.dry_mass_kg < sc.m0_kg
    # Gravity at the site: mu/R^2 down, reduced by the centrifugal term
    # omega^2 R (about 1.2e-5 m/s^2 at the equator, where omega is horizontal).
    grav = sc.gravity_model
    g_site = grav.mu / grav.radius**2
    w2 = grav.omega @ grav.omega - grav.omega[2] ** 2
    np.testing.assert_allclose(sc.gravity_mps2, [0.0, 0.0, -g_site + w2 * grav.radius], atol=1e-12)
    assert abs(g_site - 1.62) < 0.01
    assert sc.gravity_model.altitude(sc.r0_m) > 0
    assert 0 < sc.glide_slope_range_m
    assert len(sc.file_sha256) == 64
    # The guidance period must be a whole number of RK4 steps.
    n = sc.guidance_period_s / sc.integration_step_s
    assert abs(n - round(n)) < 1e-9
