"""Instruments: what a contract pays.

An instrument knows its payoff. It does not know how to price itself;
that is an engine's job.
"""
from dataclasses import dataclass
from enum import Enum

import numpy as np


class OptionType(Enum):
    CALL = 1
    PUT = -1


@dataclass(frozen=True)
class EuropeanOption:
    """Pays payoff(S_T) at maturity."""

    strike: float
    maturity: float  # in years
    kind: OptionType

    def __post_init__(self):
        if not self.maturity > 0:
            raise ValueError(f"Maturity must be positive, got {self.maturity}.")

        if not self.strike > 0:
            raise ValueError(f"Strike must be positive, got {self.strike}.")

    def payoff(self, S):
        """Payoff at maturity.

        S can be a single float or a NumPy array of prices; the result has the
        same shape. Monte Carlo will pass an array of 200,000 terminal prices.
        """
        return np.maximum(self.kind.value * (S - self.strike), 0) # works for both calls and puts
