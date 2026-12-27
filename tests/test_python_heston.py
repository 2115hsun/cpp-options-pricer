"""Heston Monte Carlo: against Black-Scholes, exact averages and a published price."""

import numpy as np
import pytest

from pricer_ref.engines import analytic
from pricer_ref.engines.heston_monte_carlo import HestonMonteCarloEngine
from pricer_ref.instruments import EuropeanOption, OptionType
from pricer_ref.models import BlackScholes, Heston

CALL = EuropeanOption(strike=100.0, maturity=1.0, kind=OptionType.CALL)
PUT = EuropeanOption(strike=100.0, maturity=1.0, kind=OptionType.PUT)

# The numbers from the worked example, but starting above the average variance.
MILD = dict(r=0.05, q=0.0, v0=0.09, kappa=2.0, theta=0.04, xi=0.3, rho=-0.6)

# Published test case: v hits zero often, so truncation matters.
HARD = dict(r=0.0, q=0.0, v0=0.0175, kappa=1.5768, theta=0.0398, xi=0.5751, rho=-0.5711)
HARD_CALL_PRICE = 5.785155450


@pytest.mark.parametrize("option", [CALL, PUT])
def test_no_randomness_in_variance_gives_black_scholes(option):
    """xi = 0 and v0 = theta: the variance never moves."""
    heston = Heston(r=0.05, q=0.02, v0=0.04, kappa=2.0, theta=0.04, xi=0.0, rho=-0.6)
    result = HestonMonteCarloEngine(n_paths=100_000, n_steps=50).price(heston, option, 100.0)
    exact = analytic.price(BlackScholes(r=0.05, q=0.02, sigma=0.2), option, 100.0)
    assert abs(result.price - exact) < 3 * result.std_error


def test_average_variance():
    """On average, v moves from v0 toward theta: theta + (v0 - theta) e^(-kappa T)."""
    model = Heston(**MILD)
    _, v = HestonMonteCarloEngine(n_paths=50_000, n_steps=200).simulate(model, 1.0, 100.0)
    exact = model.theta + (model.v0 - model.theta) * np.exp(-model.kappa)
    assert v.mean() == pytest.approx(exact, rel=0.02)


def test_average_stock_price():
    """On average, the stock grows at r - q."""
    log_spot, _ = HestonMonteCarloEngine(n_paths=50_000, n_steps=100).simulate(Heston(**MILD), 1.0, 100.0)
    s = np.exp(log_spot)
    assert abs(s.mean() - 100.0 * np.exp(0.05)) < 3 * s.std(ddof=1) / np.sqrt(len(s))


@pytest.mark.parametrize("rho", [-0.6, 0.6])
def test_correlation_has_the_right_sign(rho):
    log_spot, v = HestonMonteCarloEngine(n_paths=20_000, n_steps=50).simulate(
        Heston(**{**MILD, "rho": rho}), 0.1, 100.0)
    assert np.corrcoef(log_spot, v)[0, 1] == pytest.approx(rho, abs=0.05)


def test_matches_published_price():
    """Allow 0.02 for the step-size error, on top of the random error."""
    result = HestonMonteCarloEngine(n_paths=50_000, n_steps=400).price(Heston(**HARD), CALL, 100.0)
    assert np.isfinite(result.price)
    assert abs(result.price - HARD_CALL_PRICE) < 0.02 + 3 * result.std_error


def test_same_seed_same_price():
    def run(seed):
        return HestonMonteCarloEngine(n_paths=1_000, n_steps=20, seed=seed).price(Heston(**MILD), CALL, 100.0)

    assert run(1) == run(1)
    assert run(1).price != run(2).price


@pytest.mark.parametrize("bad", [
    {"v0": -0.01}, {"kappa": 0.0}, {"theta": 0.0}, {"xi": -0.1},
    {"rho": -1.1}, {"rho": 1.1}, {"kappa": float("nan")}, {"rho": float("nan")},
])
def test_model_rejects_bad_inputs(bad):
    with pytest.raises(ValueError):
        Heston(**{**MILD, **bad})


@pytest.mark.parametrize("bad", [{"n_paths": 1}, {"n_steps": 0}])
def test_engine_rejects_bad_inputs(bad):
    with pytest.raises(ValueError):
        HestonMonteCarloEngine(**{"n_paths": 1_000, "n_steps": 10, **bad})
