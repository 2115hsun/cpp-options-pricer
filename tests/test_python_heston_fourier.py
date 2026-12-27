"""Heston Fourier pricing: against a published price, Black-Scholes and Monte Carlo."""

import numpy as np
import pytest

from pricer_ref.engines import analytic, heston_fourier
from pricer_ref.engines.heston_monte_carlo import HestonMonteCarloEngine
from pricer_ref.instruments import EuropeanOption, OptionType
from pricer_ref.models import BlackScholes, Heston

# Delete this line when you start on heston_fourier.py.
pytestmark = pytest.mark.skip(reason="Fourier engine not written yet")

MILD = dict(r=0.05, q=0.02, v0=0.09, kappa=2.0, theta=0.04, xi=0.3, rho=-0.6)
HARD = dict(r=0.0, q=0.0, v0=0.0175, kappa=1.5768, theta=0.0398, xi=0.5751, rho=-0.5711)


def option(kind, strike=100.0):
    return EuropeanOption(strike=strike, maturity=1.0, kind=kind)


def test_characteristic_function_basics():
    """E[1] = 1, and E[S_T / S_0] = e^((r - q) T)."""
    model = Heston(**MILD)
    assert heston_fourier.characteristic_function(0.0, model, 1.0) == pytest.approx(1.0)
    assert heston_fourier.characteristic_function(-1j, model, 1.0) == pytest.approx(np.exp(0.03))


def test_matches_published_price():
    price = heston_fourier.price(Heston(**HARD), option(OptionType.CALL), 100.0, n_terms=512)
    assert price == pytest.approx(5.785155450, abs=1e-5)


@pytest.mark.parametrize("kind", [OptionType.CALL, OptionType.PUT])
def test_tiny_xi_gives_black_scholes(kind):
    model = Heston(r=0.05, q=0.02, v0=0.04, kappa=2.0, theta=0.04, xi=1e-3, rho=-0.6)
    exact = analytic.price(BlackScholes(r=0.05, q=0.02, sigma=0.2), option(kind), 100.0)
    assert heston_fourier.price(model, option(kind), 100.0) == pytest.approx(exact, abs=1e-3)


@pytest.mark.parametrize("strike", [80.0, 100.0, 120.0])
def test_put_call_parity(strike):
    model = Heston(**MILD)
    call, put = (heston_fourier.price(model, option(k, strike), 100.0) for k in (OptionType.CALL, OptionType.PUT))
    assert call - put == pytest.approx(100.0 * np.exp(-0.02) - strike * np.exp(-0.05), abs=1e-5)


@pytest.mark.parametrize("strike", [80.0, 100.0, 120.0])
def test_matches_monte_carlo(strike):
    model = Heston(**MILD)
    mc = HestonMonteCarloEngine(n_paths=50_000, n_steps=200).price(model, option(OptionType.CALL, strike), 100.0)
    fourier = heston_fourier.price(model, option(OptionType.CALL, strike), 100.0)
    assert abs(mc.price - fourier) < 0.02 + 3 * mc.std_error
