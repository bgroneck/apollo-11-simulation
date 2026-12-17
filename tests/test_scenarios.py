"""Scenario loading."""

import numpy as np

from descent.scenarios import load_scenario


def test_nominal_scenario_loads_consistently():
    sc = load_scenario("lm_pdi_nominal")
    x0 = sc.initial_state()
    assert x0.shape == (7,)
    assert x0[6] == sc.m0_kg
    assert sc.vehicle.dry_mass_kg < sc.m0_kg
    np.testing.assert_array_equal(sc.gravity_mps2, [0.0, 0.0, -1.62])
    assert sc.r0_m[2] > sc.ground_z_m
    assert len(sc.file_sha256) == 64
    # The guidance period must be a whole number of RK4 steps.
    n = sc.guidance_period_s / sc.integration_step_s
    assert abs(n - round(n)) < 1e-9
