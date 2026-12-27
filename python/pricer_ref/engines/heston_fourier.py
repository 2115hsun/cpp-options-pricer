"""Fourier (COS) pricing for Heston: no random numbers.

Method: Fang and Oosterlee (2008).
"""

import numpy as np

from pricer_ref.instruments import EuropeanOption
from pricer_ref.models import Heston


def characteristic_function(u, model: Heston, maturity: float):
    """E[exp(i u X)], where X = ln(S_T / S_0). u can be an array."""
    raise NotImplementedError


def price(model: Heston, option: EuropeanOption, spot: float, n_terms: int = 256) -> float:
    """European option price by the COS method."""
    raise NotImplementedError
