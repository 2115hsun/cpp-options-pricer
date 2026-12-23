"""C++ Monte Carlo engine against the exact price."""

import math

import pytest

import pricer

# (T, K, sigma, r, q, S)
BATCHES = [
    (0.25, 65.0, 0.30, 0.08, 0.00, 60.0),
    (1.0, 100.0, 0.20, 0.00, 0.00, 100.0),
    (1.0, 10.0, 0.50, 0.12, 0.00, 5.0),
    (30.0, 100.0, 0.30, 0.08, 0.00, 100.0),
    (1.0, 100.0, 0.25, 0.05, 0.03, 105.0),
]

MODEL = pricer.BlackScholes(r=0.05, q=0.0, sigma=0.2)
CALL = pricer.EuropeanOption(strike=100.0, maturity=1.0, kind=pricer.OptionType.CALL)


def run(**settings):
    return pricer.MonteCarloEngine(**settings).price(MODEL, CALL, 100.0)


@pytest.mark.parametrize("T, K, sigma, r, q, S", BATCHES)
@pytest.mark.parametrize("kind", ["CALL", "PUT"])
def test_within_three_standard_errors(T, K, sigma, r, q, S, kind):
    model = pricer.BlackScholes(r=r, q=q, sigma=sigma)
    option = pricer.EuropeanOption(strike=K, maturity=T, kind=getattr(pricer.OptionType, kind))
    result = pricer.MonteCarloEngine(n_paths=200_000, seed=0).price(model, option, S)
    exact = pricer.analytic_price(model, option, S)
    assert abs(result.price - exact) < 3 * result.std_error


def test_same_seed_same_price():
    assert run(n_paths=10_000, seed=7).price == run(n_paths=10_000, seed=7).price


def test_different_seed_different_price():
    assert run(n_paths=10_000, seed=1).price != run(n_paths=10_000, seed=2).price


def test_antithetic_reduces_standard_error():
    plain = run(n_paths=200_000, antithetic=False)
    paired = run(n_paths=200_000, antithetic=True)
    assert 0 < paired.std_error < plain.std_error


def test_step_count_does_not_bias_price():
    one = run(n_paths=200_000, n_steps=1, seed=1)
    many = run(n_paths=200_000, n_steps=50, seed=2)
    assert abs(one.price - many.price) < 3 * math.hypot(one.std_error, many.std_error)


def test_rejects_odd_paths_with_antithetic():
    with pytest.raises(ValueError):
        pricer.MonteCarloEngine(n_paths=1001, antithetic=True)
