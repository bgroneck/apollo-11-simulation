"""Summary statistics and paired bootstrap confidence intervals for Monte Carlo results.

All functions ignore NaN entries and report how many values were used, so an
excluded value is always visible in the sample count.
"""

import numpy as np


def summarize(values):
    """Dict with n (finite values used), n_nan, mean, median, p95, min, max of a 1-D sample.

    p95 is numpy's default (linear-interpolation) 95th percentile.
    """
    x = np.asarray(values, dtype=float)
    finite = x[np.isfinite(x)]
    out = {"n": int(finite.size), "n_nan": int(x.size - finite.size)}
    if finite.size == 0:
        return out | {k: float("nan") for k in ("mean", "median", "p95", "min", "max")}
    return out | {"mean": float(np.mean(finite)), "median": float(np.median(finite)),
                  "p95": float(np.percentile(finite, 95)), "min": float(np.min(finite)),
                  "max": float(np.max(finite))}


def paired_bootstrap(a, b, rng, n_resamples=10000, level=0.95):
    """Paired difference a - b: mean, median, and percentile-bootstrap CIs for both.

    a, b: same-length samples from matched trials (index i is the same trial).
    Pairs where either value is NaN are dropped (count in n_dropped).
    rng: numpy Generator (pass a seeded one for reproducibility).
    Resamples trial indices with replacement n_resamples times; the CI is the
    ((1 - level)/2, (1 + level)/2) percentile of the resampled statistic.
    """
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    if a.shape != b.shape:
        raise ValueError("paired samples must have the same length")
    ok = np.isfinite(a) & np.isfinite(b)
    d = a[ok] - b[ok]
    out = {"n": int(d.size), "n_dropped": int(a.size - d.size), "n_resamples": int(n_resamples),
           "level": float(level)}
    if d.size == 0:
        return out | {k: float("nan") for k in ("mean", "mean_lo", "mean_hi", "median", "median_lo", "median_hi")}
    idx = rng.integers(0, d.size, size=(n_resamples, d.size))
    samples = d[idx]
    q = [100 * (1 - level) / 2, 100 * (1 + level) / 2]
    mean_lo, mean_hi = np.percentile(samples.mean(axis=1), q)
    med_lo, med_hi = np.percentile(np.median(samples, axis=1), q)
    return out | {"mean": float(d.mean()), "mean_lo": float(mean_lo), "mean_hi": float(mean_hi),
                  "median": float(np.median(d)), "median_lo": float(med_lo), "median_hi": float(med_hi)}
