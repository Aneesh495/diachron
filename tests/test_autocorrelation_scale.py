"""Real finite autocorrelations must not disappear or overflow with units."""
import numpy as np
from diachron.diagnostics.convergence import autocorrelation


def test_finite_scaling_and_translation():
    base = np.array([1., -2., 3., -4., 2.])
    centered = base - base.mean()
    expected = np.array([np.dot(centered[:len(base)-lag], centered[lag:]) /
                         np.dot(centered,centered) for lag in range(len(base))])
    for scale in (1e-200, 1., 1e200, 1e307):
        np.testing.assert_allclose(autocorrelation(base*scale), expected, atol=1e-12)
    shifted=1e16+np.array([0.,2.,4.,6.,2.])
    centered=(shifted-shifted[0]);centered-=centered.mean()
    direct=[np.dot(centered[:5-lag],centered[lag:])/np.dot(centered,centered) for lag in range(5)]
    np.testing.assert_allclose(autocorrelation(shifted),direct,atol=1e-12)


def test_undefined_input_and_lag_validation():
    for values in ([], [np.nan, 2], np.ones((2,2)), np.array([np.inf,0])):
        with np.testing.assert_raises(ValueError): autocorrelation(values)
    for lag in (-1, 1.2, True):
        with np.testing.assert_raises(ValueError): autocorrelation([1.,2.],lag)
    np.testing.assert_array_equal(autocorrelation([4.,4.],8),np.zeros(2))

def test_odd_chain_middle_nonfinite_cannot_disappear_from_diagnostics():
    from diachron.diagnostics.convergence import (
        split_rhat, rank_normalized_rhat, bulk_ess, tail_ess,
    )
    good = np.tile([1., 3., 2., 4., 3., 2., 1., 4., 3.], (2, 1))
    assert np.isfinite(split_rhat(good))
    assert np.isfinite(rank_normalized_rhat(good))
    assert bulk_ess(good) > 0 and tail_ess(good) > 0
    for invalid in (np.nan, np.inf, -np.inf):
        damaged = good.copy()
        damaged[0, 4] = invalid
        assert np.isnan(split_rhat(damaged))
        assert np.isnan(rank_normalized_rhat(damaged))
        assert bulk_ess(damaged) == 0
        assert tail_ess(damaged) == 0
