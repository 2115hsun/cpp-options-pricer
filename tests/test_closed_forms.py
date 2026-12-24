"""Drawdown formulas: known special cases and one worked value."""

import math

import pytest

from pricer_ref.closed_forms import lehoczky_mean_max, taylor_laplace

SIGMA, D = 0.3, 0.2


def test_worked_values():
    assert taylor_laplace(1.0, 0.05, SIGMA, D) == pytest.approx(0.6595, abs=5e-5)
    assert lehoczky_mean_max(0.05, SIGMA, D) == pytest.approx(0.2240, abs=5e-5)


@pytest.mark.parametrize("mu", [-0.1, 0.0, 0.1])
def test_drawdown_always_happens_eventually(mu):
    # As lam goes to 0, E[exp(-lam * tau)] becomes P(tau is finite) = 1.
    assert taylor_laplace(1e-10, mu, SIGMA, D) == pytest.approx(1.0, abs=1e-6)


def test_taylor_without_drift():
    expected = 1 / math.cosh(D * math.sqrt(2.0) / SIGMA)
    assert taylor_laplace(1.0, 0.0, SIGMA, D) == pytest.approx(expected, abs=1e-12)


def test_lehoczky_without_drift():
    assert lehoczky_mean_max(0.0, SIGMA, D) == pytest.approx(D, abs=1e-12)


def test_upward_drift_delays_the_drawdown():
    assert taylor_laplace(1.0, 0.1, SIGMA, D) < taylor_laplace(1.0, -0.1, SIGMA, D)
    assert lehoczky_mean_max(0.1, SIGMA, D) > lehoczky_mean_max(-0.1, SIGMA, D)
