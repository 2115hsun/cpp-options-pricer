"""Analytic Black-Scholes engine against the Level 9 reference values."""

from math import exp

import pytest

from pricer_ref.engines import analytic
from pricer_ref.instruments import EuropeanOption, OptionType
from pricer_ref.models import BlackScholes

# Level 9 batches (stock options, so q = 0).
# (T, K, sigma, r, S, call, put)
BATCHES = [
    (0.25, 65.0, 0.30, 0.08, 60.0, 2.13337, 5.84628),
    (1.0, 100.0, 0.20, 0.00, 100.0, 7.96557, 7.96557),
    (1.0, 10.0, 0.50, 0.12, 5.0, 0.204058, 4.07326),
    (30.0, 100.0, 0.30, 0.08, 100.0, 92.17570, 1.24750),
]

@pytest.mark.parametrize("T, K, sigma, r, S, call, put", BATCHES)
def test_prices_match_level9(T, K, sigma, r, S, call, put):
    model = BlackScholes(sigma=sigma, r=r, q=0.0)
    call_option = EuropeanOption(strike=K, maturity=T, kind=OptionType.CALL)
    put_option = EuropeanOption(strike=K, maturity=T, kind=OptionType.PUT)
    assert analytic.price(model, call_option, S) == pytest.approx(call, abs=1e-4)
    assert analytic.price(model, put_option, S) == pytest.approx(put, abs=1e-4)
    # raise NotImplementedError


@pytest.mark.parametrize("T, K, sigma, r, S, call, put", BATCHES)
def test_put_call_parity(T, K, sigma, r, S, call, put):
    # TODO: C - P = S e^{-qT} - K e^{-rT}
    model = BlackScholes(sigma=sigma, r=r, q=0.0)
    call_option = EuropeanOption(strike=K, maturity=T, kind=OptionType.CALL)
    put_option = EuropeanOption(strike=K, maturity=T, kind=OptionType.PUT)
    lhs = analytic.price(model, call_option, S) - analytic.price(model, put_option, S)
    rhs = S * 1 - K * exp(-r * T)  # q = 0, so e^{-qT} = 1
    assert lhs == pytest.approx(rhs, abs=1e-4)


def test_delta_futures_option():
    # Level 9 Group A: K=100, S=105, T=0.5, r=0.1, b=0 (so q=r), sigma=0.36
    # Expected: call delta 0.5946, put delta -0.3566
    # TODO: build the model and the options, compare deltas with expected values
    model = BlackScholes(sigma=0.36, r=0.1, q=0.1)  # b=0 => q=r
    call_option = EuropeanOption(strike=100, maturity=0.5, kind=OptionType.CALL)
    put_option = EuropeanOption(strike=100, maturity=0.5, kind=OptionType.PUT)
    call_delta = analytic.delta(model, call_option, 105)
    put_delta = analytic.delta(model, put_option, 105)
    assert call_delta == pytest.approx(0.5946, abs=1e-10)
    assert put_delta == pytest.approx(-0.3566, abs=1e-10)


def test_gamma_matches_central_difference():
    # TODO: (V(S+h) - 2V(S) + V(S-h)) / h^2 with h = 0.01
    h = 0.01
    model = BlackScholes(sigma=0.36, r=0.1, q=0.1)
    option = EuropeanOption(strike=100, maturity=0.5, kind=OptionType.CALL)
    S = 105
    V_plus = analytic.price(model, option, S + h)
    V = analytic.price(model, option, S)
    V_minus = analytic.price(model, option, S - h)
    gamma_central = (V_plus - 2 * V + V_minus) / h**2
    gamma_analytic = analytic.gamma(model, option, S)
    assert gamma_analytic == pytest.approx(gamma_central, abs=1e-5)
