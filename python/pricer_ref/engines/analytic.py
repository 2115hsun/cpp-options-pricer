"""Closed-form Black-Scholes engine.

Formulas: build guide, section 2.4. This engine is the reference that every
numerical engine is tested against, so clarity matters more than speed.
"""

from math import exp, log, sqrt

from scipy.stats import norm

from pricer_ref.instruments import EuropeanOption, OptionType
from pricer_ref.models import BlackScholes


def _d1_d2(model: BlackScholes, option: EuropeanOption, spot: float):
    """Return (d1, d2). Shared by price, delta and gamma."""
    r = model.r
    q = model.q
    sigma = model.sigma
    K = option.strike
    T = option.maturity
    d1 = (log(spot / K) + (r - q + 0.5 * sigma ** 2) * T) / (sigma * sqrt(T))
    d2 = d1 - sigma * sqrt(T)
    return d1, d2


def price(model: BlackScholes, option: EuropeanOption, spot: float) -> float:
    """Black-Scholes price of a European call or put."""
    # Black-Scholes formula for European options
    if not spot > 0:
        raise ValueError(f"Spot must be positive, got {spot}.")
    d1, d2 = _d1_d2(model, option, spot)
    r = model.r
    q = model.q
    K = option.strike
    T = option.maturity
    if option.kind == OptionType.CALL:
        return spot * exp(-q * T) * norm.cdf(d1) - K * exp(-r * T) * norm.cdf(d2)
    else:
        return K * exp(-r * T) * norm.cdf(-d2) - spot * exp(-q * T) * norm.cdf(-d1)


def delta(model: BlackScholes, option: EuropeanOption, spot: float) -> float:
    """dV/dS."""
    d1, _ = _d1_d2(model, option, spot)
    q = model.q
    T = option.maturity
    if option.kind == OptionType.CALL:
        return exp(-q * T) * norm.cdf(d1)
    else:
        return exp(-q * T) * (norm.cdf(d1) - 1)


def gamma(model: BlackScholes, option: EuropeanOption, spot: float) -> float:
    """d2V/dS2. Same for calls and puts (why?)."""
    d1, _ = _d1_d2(model, option, spot)
    q = model.q
    T = option.maturity
    sigma = model.sigma
    return exp(-q * T) * norm.pdf(d1) / (spot * sigma * sqrt(T))
