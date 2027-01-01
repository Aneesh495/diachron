"""Independent high-precision controls for actual dating prior densities."""
from decimal import Decimal, localcontext
import math

import pytest

from diachron.models.priors import normal_logpdf, lognormal_logpdf


def oracle(x, mu, sigma, lognormal=False):
    with localcontext() as ctx:
        ctx.prec = 1500
        x, mu, sigma = map(Decimal.from_float, (x, mu, sigma))
        value = x.ln() if lognormal else x
        z = (value - mu) / sigma
        result = -z*z/2 - sigma.ln() - Decimal.from_float(2*math.pi).ln()/2
        if lognormal:
            result -= x.ln()
        return float(result)


def test_prior_log_densities_are_finite_when_only_intermediates_overflow():
    tiny = math.ulp(0.0)
    cases = [
        (normal_logpdf, 1e308, -1e308, 1e308, False),
        (normal_logpdf, 0., 0., tiny, False),
        (normal_logpdf, 1.8e154, 0., 1., False),
        (lognormal_logpdf, 1e308, 0., 1e308, True),
        (lognormal_logpdf, tiny, math.log(tiny), 0.1, True),
        (lognormal_logpdf, 1., 0., tiny, True),
        (lognormal_logpdf, 2., 0.3, 0.5, True),
    ]
    observed = []
    for func, x, mu, sigma, ln in cases:
        expected = oracle(x, mu, sigma, ln)
        try:
            actual = func(x, mu, sigma)
        except (ValueError, OverflowError, ZeroDivisionError) as error:
            actual = type(error).__name__
        observed.append((actual, expected))
    print("prior log density oracle:", observed)
    assert all(isinstance(a, float) and math.isfinite(a) and
               math.isclose(a, e, rel_tol=1e-14, abs_tol=1e-12) for a,e in observed)
    assert normal_logpdf(1e308, 0., 1.) == -math.inf
    assert lognormal_logpdf(0., 0., 1.) == -math.inf
    for sigma in (0., -1., float("inf"), float("nan")):
        with pytest.raises(ValueError):
            normal_logpdf(1., 0., sigma)
        with pytest.raises(ValueError):
            lognormal_logpdf(1., 0., sigma)
