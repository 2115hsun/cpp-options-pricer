"""Crank-Nicolson engine against the analytic engine."""

import pytest

from pricer_ref.engines import analytic
from pricer_ref.engines.pde import CrankNicolsonEngine
from pricer_ref.instruments import EuropeanOption, OptionType
from pricer_ref.models import BlackScholes

# (T, K, sigma, r, S, call, put), q = 0
BATCHES = [
    (0.25, 65.0, 0.30, 0.08, 60.0, 2.13337, 5.84628),
    (1.0, 100.0, 0.20, 0.00, 100.0, 7.96557, 7.96557),
    (1.0, 10.0, 0.50, 0.12, 5.0, 0.204058, 4.07326),
    (30.0, 100.0, 0.30, 0.08, 100.0, 92.17570, 1.24750),
]


@pytest.mark.parametrize("T, K, sigma, r, S, call, put", BATCHES)
@pytest.mark.parametrize("kind", [OptionType.CALL, OptionType.PUT])
def test_matches_analytic(T, K, sigma, r, S, call, put, kind): # Test that the Crank-Nicolson engine matches the analytic solution
    model = BlackScholes(sigma=sigma, r=r, q=0.0)
    option = EuropeanOption(maturity=T, strike=K, kind=kind)
    engine = CrankNicolsonEngine(n_space=400, n_time=400)
    assert engine.price(model, option, spot=S) == pytest.approx(analytic.price(model, option, spot=S), abs=1e-3)


def test_second_order_convergence():
    model = BlackScholes(sigma=0.20, r=0.00, q=0.0) # default Black-Scholes model
    option = EuropeanOption(maturity=1.0, strike=100.0, kind=OptionType.PUT)
    spots = [100.0]
    errors = []
    for n in [200, 400, 800]:
        engine = CrankNicolsonEngine(n_space=n, n_time=n) # Crank-Nicolson engine with increasing resolution
        price = engine.price(model, option, spot=spots[0]) # Compute the option price for the current resolution
        expected = 7.96557  # from BATCHES
        errors.append(abs(price - expected)) # Store the absolute error for the current resolution
    for i in range(1, len(errors)): # Check the convergence ratio between successive resolutions
        ratio = errors[i-1] / errors[i]
        assert 3.5 < ratio < 4.5, f"Error ratio {ratio} not in expected range"


def test_rannacher_reduces_error():
    model = BlackScholes(sigma=0.20, r=0.00, q=0.0) # default Black-Scholes model
    option = EuropeanOption(maturity=1.0, strike=100.0, kind=OptionType.PUT)
    spot = 100.0

    engine_no_rannacher = CrankNicolsonEngine(n_space=400, n_time=10, rannacher_steps=0) # Engine without Rannacher steps
    price_no_rannacher = engine_no_rannacher.price(model, option, spot=spot)

    engine_rannacher = CrankNicolsonEngine(n_space=400, n_time=10, rannacher_steps=4) # Engine with Rannacher steps
    price_rannacher = engine_rannacher.price(model, option, spot=spot)

    expected = 7.96557  # from BATCHES
    error_no_rannacher = abs(price_no_rannacher - expected)
    error_rannacher = abs(price_rannacher - expected)

    assert error_rannacher < error_no_rannacher, "Rannacher steps did not reduce the error" # Check that Rannacher steps improve accuracy

