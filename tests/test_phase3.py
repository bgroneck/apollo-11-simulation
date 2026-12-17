"""Tests for the Phase 3 dispersion model, comparison helpers, and statistics."""

from dataclasses import replace

import numpy as np
import pytest

from descent.comparison import margin_metrics, speeds_at_altitude, surface_coordinates
from descent.dispersions import (DEFAULT_SIGMAS, DispersionSigmas, FIELDS, apply_dispersion,
                                 dispersed_scenario, local_axes, sample_dispersion, trial_rng)
from descent.scenarios import load_scenario
from descent.sim import SimResult
from descent.stats import paired_bootstrap, summarize


@pytest.fixture(scope="module")
def nominal():
    return load_scenario("lm_pdi_nominal")


def test_trial_seeds_are_reproducible_and_distinct():
    a = sample_dispersion(trial_rng(7, 3))
    b = sample_dispersion(trial_rng(7, 3))
    c = sample_dispersion(trial_rng(7, 4))
    assert a == b
    assert a != c


def test_sample_statistics_match_sigmas():
    # 4000 draws: sample std within 5 % of sigma (standard error of std ~ 1.1 %).
    draws = [sample_dispersion(trial_rng(11, i)) for i in range(4000)]
    for name in FIELDS:
        x = np.array([d[name] for d in draws])
        sigma = getattr(DEFAULT_SIGMAS, name)
        assert abs(np.std(x) / sigma - 1) < 0.05
        assert abs(np.mean(x)) < 4 * sigma / np.sqrt(len(x))


def test_zero_dispersion_is_nominal(nominal):
    zero = DispersionSigmas(**{f: 0.0 for f in FIELDS})
    truth, d = dispersed_scenario(nominal, 1, 0, zero)
    assert all(v == 0.0 for v in d.values())
    np.testing.assert_array_equal(truth.r0_m, nominal.r0_m)
    np.testing.assert_array_equal(truth.v0_mps, nominal.v0_mps)
    assert truth.m0_kg == nominal.m0_kg and truth.vehicle == nominal.vehicle


def test_dispersion_lands_on_the_named_axes(nominal):
    fwd, cross, up = local_axes(nominal)
    np.testing.assert_allclose([fwd @ up, cross @ up, fwd @ cross], 0, atol=1e-12)
    d = {f: 0.0 for f in FIELDS} | {"altitude_m": 100.0, "crossrange_m": -50.0,
                                    "v_downrange_mps": 2.0, "mass_kg": 30.0,
                                    "isp_s": -2.0, "thrust_scale_rel": 0.01}
    truth = apply_dispersion(nominal, d)
    alt0 = nominal.gravity_model.altitude(nominal.r0_m)
    assert truth.gravity_model.altitude(truth.r0_m) - alt0 == pytest.approx(100.0, abs=0.01)
    _, y, _ = surface_coordinates(nominal.gravity_model, truth.r0_m)
    # Crossrange is measured as a surface arc, so a 50 m offset at altitude h maps to 50 R / (R + h).
    R = nominal.gravity_model.radius
    assert y[0] == pytest.approx(-50.0 * R / (R + alt0), abs=0.01)
    assert np.linalg.norm(truth.v0_mps) - np.linalg.norm(nominal.v0_mps) == pytest.approx(2.0, abs=1e-6)
    assert truth.m0_kg == nominal.m0_kg + 30.0
    assert truth.vehicle.dry_mass_kg == nominal.vehicle.dry_mass_kg   # error is in the propellant load
    assert truth.vehicle.isp_s == nominal.vehicle.isp_s - 2.0
    assert truth.vehicle.thrust_scale == pytest.approx(1.01)


def test_surface_coordinates_of_initial_point(nominal):
    down, cross, alt = surface_coordinates(nominal.gravity_model, nominal.r0_m)
    assert down[0] == pytest.approx(-480000.0, abs=1e-3)
    assert cross[0] == pytest.approx(0.0, abs=1e-6)
    assert alt[0] == pytest.approx(15240.0, abs=1e-6)


def test_speeds_at_altitude_interpolates_first_downward_crossing():
    alt = np.array([200.0, 120.0, 80.0, 150.0, 50.0])
    v_h = np.array([10.0, 8.0, 6.0, 0.0, 0.0])
    v_up = np.array([-5.0, -4.0, -2.0, 0.0, 0.0])
    h, d = speeds_at_altitude(alt, v_h, v_up, 100.0)
    assert h == pytest.approx(7.0) and d == pytest.approx(3.0)   # halfway between samples 1 and 2
    assert np.isnan(speeds_at_altitude(alt, v_h, v_up, 300.0)[0])


def test_margin_metrics_on_synthetic_run(nominal):
    # Vertical drop along z at the site over 100 s; full thrust for the last 30 s.
    t = np.arange(0.0, 100.1, 1.0)
    states = np.zeros((t.size, 7))
    states[:, 2] = 1000.0 - 10.0 * t
    states[:, 5] = -10.0
    states[:, 6] = 10000.0
    thrust = np.zeros((t.size - 1, 3))
    thrust[:, 2] = 0.5 * nominal.vehicle.max_thrust_N
    thrust[70:, 2] = nominal.vehicle.max_thrust_N
    res = SimResult(t, states, thrust, thrust, t[:-1:2], thrust[::2], np.zeros(50), "touchdown")
    m = margin_metrics(res, nominal)
    assert m["full_throttle_frac_last60"] == pytest.approx(0.5)
    assert m["throttle_margin_last60_mean"] == pytest.approx(0.25)
    assert m["descent_speed_at_100m_mps"] == pytest.approx(10.0, rel=1e-3)


def test_summarize_counts_nans():
    s = summarize([1.0, 2.0, 3.0, np.nan])
    assert s["n"] == 3 and s["n_nan"] == 1 and s["mean"] == 2.0 and s["median"] == 2.0


def test_paired_bootstrap_constant_difference_and_coverage():
    rng = np.random.default_rng(0)
    a = np.arange(50.0)
    out = paired_bootstrap(a + 3.0, a, rng)
    assert out["mean"] == out["mean_lo"] == out["mean_hi"] == pytest.approx(3.0)
    # Known-mean normal differences: the 95 % CI should contain the true mean in
    # about 95 % of repetitions; with 200 repetitions require at least 88 %.
    hits = 0
    for k in range(200):
        d = np.random.default_rng(1000 + k).normal(1.0, 2.0, 40)
        ci = paired_bootstrap(d, np.zeros(40), np.random.default_rng(k), n_resamples=2000)
        hits += ci["mean_lo"] <= 1.0 <= ci["mean_hi"]
    assert hits >= 176


def test_paired_bootstrap_drops_nan_pairs():
    out = paired_bootstrap([1.0, np.nan, 3.0], [0.0, 0.0, np.nan], np.random.default_rng(0))
    assert out["n"] == 1 and out["n_dropped"] == 2


# ---- report helpers ------------------------------------------------------------------

def _tiny_traj():
    return {"t_s": [0.0, 2.0], "downrange_m": [-100.0, 0.0], "crossrange_m": [0.0, 0.0],
            "altitude_m": [50.0, 0.0], "v_horizontal_mps": [5.0, 0.0], "v_up_mps": [-2.0, -1.0],
            "throttle": [0.5, 0.5], "mass_kg": [1000.0, 990.0], "glide_margin_m": [None, 0.0]}


def test_interactive_page_is_self_contained():
    from descent.interactive import build_html
    page = build_html([{"label": "x", "description": "y", "runs": {"convex": _tiny_traj()}}],
                      [0.65, 0.925], 0.1, "2026-01-01T00:00:00+00:00", "abc")
    lowered = page.lower()
    for needle in ("http://", "https://", "src=", "fetch(", "xmlhttprequest", "@import", "url("):
        assert needle not in lowered, needle
    assert "__DATA__" not in page and '"convex"' in page


def test_meta_validation():
    from descent.reporting import validate_meta
    good = {"slug": "s", "title": "t", "summary": "x" * 200, "status": "complete", "date_started": "d",
            "date_updated": "d", "role": "r", "tags": [], "thumbnail": "t.png", "links": [],
            "results": [{"metric": "m", "value": 1, "unit": "kg", "conditions": "c"}],
            "provenance": {"git_hash": "h", "generated_at": "g", "scenario_hash": "s"}}
    assert validate_meta(good) is good
    with pytest.raises(ValueError):
        validate_meta(good | {"summary": "x" * 201})
    with pytest.raises(ValueError):
        validate_meta({k: v for k, v in good.items() if k != "provenance"})
    with pytest.raises(ValueError):
        validate_meta(good | {"results": [{"metric": "m", "value": 1}]})


def test_outcome_counts_classifies_without_excluding():
    from descent.reporting import outcome_counts
    def run(trial, tdv, tdh, landed=True, error=None):
        m = None if error else {"landed": landed, "touchdown_vertical_speed_mps": tdv,
                                "touchdown_horizontal_speed_mps": tdh}
        return {"method": "a", "trial": trial, "metrics": m, "solver_stats": None, "error": error}
    mc = {"runs": [run(0, 1.0, 0.1), run(1, 3.5, 0.1), run(2, 1.0, 2.0), run(3, 0, 0, error="E"),
                   run(4, 0.5, 0.0, landed=False)]}
    o = outcome_counts(mc, "a")
    assert o["n"] == 5 and o["errors"] == [3] and o["not_landed"] == [4]
    assert o["outside_touchdown_limits"] == [1, 2]
