"""C++ Heston model, run through the existing Monte Carlo and drawdown engines."""

import numpy as np
import pytest

import pricer
from pricer_ref.closed_forms import taylor_laplace
from pricer_ref.engines import heston_fourier
from pricer_ref.instruments import EuropeanOption, OptionType
from pricer_ref.models import Heston as RefHeston

MILD = dict(r=0.05, q=0.02, v0=0.09, kappa=2.0, theta=0.04, xi=0.3, rho=-0.6)
HARD = dict(r=0.0, q=0.0, v0=0.0175, kappa=1.5768, theta=0.0398, xi=0.5751, rho=-0.5711)


def option(kind, strike=100.0):
    return pricer.EuropeanOption(strike=strike, maturity=1.0, kind=getattr(pricer.OptionType, kind))


@pytest.mark.parametrize("kind", ["CALL", "PUT"])
def test_no_randomness_in_variance_gives_black_scholes(kind):
    heston = pricer.Heston(r=0.05, q=0.02, v0=0.04, kappa=2.0, theta=0.04, xi=0.0, rho=-0.6)
    result = pricer.MonteCarloEngine(n_paths=100_000, n_steps=50).price(heston, option(kind), 100.0)
    exact = pricer.analytic_price(pricer.BlackScholes(r=0.05, q=0.02, sigma=0.2), option(kind), 100.0)
    assert abs(result.price - exact) < 3 * result.std_error


def test_matches_published_price():
    """Allow 0.02 for the step-size error, on top of the random error."""
    result = pricer.MonteCarloEngine(n_paths=50_000, n_steps=400).price(pricer.Heston(**HARD), option("CALL"), 100.0)
    assert abs(result.price - 5.785155450) < 0.02 + 3 * result.std_error


@pytest.mark.parametrize("strike", [80.0, 100.0, 120.0])
def test_matches_python_fourier(strike):
    result = pricer.MonteCarloEngine(n_paths=50_000, n_steps=200).price(
        pricer.Heston(**MILD), option("CALL", strike), 100.0)
    exact = heston_fourier.price(
        RefHeston(**MILD), EuropeanOption(strike=strike, maturity=1.0, kind=OptionType.CALL), 100.0)
    assert abs(result.price - exact) < 0.02 + 3 * result.std_error


def test_drawdown_engine_accepts_heston():
    """With xi = 0 this is Black-Scholes, so Taylor's formula applies."""
    r, sigma, d, lam, dt = 0.05, 0.2, 0.15, 1.0, 0.002
    model = pricer.Heston(r=r, q=0.0, v0=sigma**2, kappa=2.0, theta=sigma**2, xi=0.0, rho=-0.6)
    result = pricer.simulate_drawdown(
        model, d=pricer.adjusted_threshold(d, sigma, dt), dt=dt, horizon=15.0, n_paths=20_000)
    y = np.exp(-lam * np.array(result.tau))
    se = y.std(ddof=1) / np.sqrt(len(y))
    assert abs(y.mean() - taylor_laplace(lam, r - 0.5 * sigma**2, sigma, d)) < 3 * se


@pytest.mark.parametrize("bad", [
    {"v0": -0.01}, {"kappa": 0.0}, {"theta": 0.0}, {"xi": -0.1},
    {"rho": -1.1}, {"rho": 1.1}, {"kappa": float("nan")}, {"rho": float("nan")},
])
def test_rejects_bad_inputs(bad):
    with pytest.raises(ValueError):
        pricer.Heston(**{**MILD, **bad})
