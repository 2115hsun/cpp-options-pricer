"""Fourier (COS) pricing for Heston: no random numbers.

Method: Fang and Oosterlee (2008).
"""

import numpy as np
from pricer_ref.models import Heston
from pricer_ref.instruments import EuropeanOption, OptionType


def characteristic_function(u, model: Heston, maturity: float):
    """E[exp(i u X)], where X = ln(S_T / S_0). u can be an array."""
    beta = (model.kappa - model.rho * model.xi * 1j * u)
    delta = np.sqrt(beta**2 + model.xi**2 *(u**2 + 1j * u))
    g = (beta - delta) / (beta + delta)
    decay = np.exp(-delta * maturity)
    D = (beta - delta) / (model.xi**2) * (1 - decay) / (1 - g * decay)
    C = model.kappa * model.theta / (model.xi**2) * ((beta - delta) * maturity - 2 * np.log((1 - g * decay) / (1 - g)))
    return np.exp(1j* u * (model.r - model.q) * maturity + C + D * model.v0)


def price(model: Heston, option: EuropeanOption, spot: float, n_terms: int = 256) -> float:
    """European option price by the COS method."""
    x0 = np.log(spot / option.strike)
    total_var = model.theta * option.maturity + (model.v0 - model.theta) * (1 - np.exp(-model.kappa * option.maturity)) / model.kappa
    center = x0 + (model.r - model.q) * option.maturity - 0.5 * total_var
    a = center - 20 * np.sqrt(total_var)
    b = center + 20 * np.sqrt(total_var)
    u = np.arange(n_terms) * np.pi / (b - a)
    A = 2 / (b - a) * np.real(np.exp(1j * u * (x0 - a)) * characteristic_function(u, model, option.maturity))
    A[0] *= 0.5
    psi = np.empty(n_terms)
    psi[0] = -a
    psi[1:] = np.sin(-u[1:] * a) / u[1:]
    chi = (np.cos(-u * a) + u * np.sin(-u * a) - np.exp(a)) / (1 + u**2)
    put = np.exp(-model.r * option.maturity) * np.sum(A * option.strike * (psi - chi))
    call = put + spot * np.exp(-model.q * option.maturity) - option.strike * np.exp(-model.r * option.maturity)
    return call if option.kind == OptionType.CALL else put