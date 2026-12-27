"""Monte Carlo engine for Heston, using full truncation.

Unlike the Black-Scholes log step, this step is approximate, so it needs many
small steps.
"""

import numpy as np

from pricer_ref.engines.monte_carlo import MCResult
from pricer_ref.instruments import EuropeanOption
from pricer_ref.models import Heston


class HestonMonteCarloEngine:
    def __init__(self, n_paths: int, n_steps: int, seed: int = 0):
        if not n_paths >= 2:
            raise ValueError(f"Number of paths must be greater than 2, got {n_paths}.")
        if not n_steps >= 1:
            raise ValueError(f"Number of steps must be at least 1, got {n_steps}.")
        self.n_paths = n_paths
        self.n_steps = n_steps
        self.seed = seed

    def simulate(self, model: Heston, maturity: float, spot: float):
        """Return (log_spot, variance) at maturity, one entry per path."""
        # Setup


        # Loop over time steps


        raise NotImplementedError

    def price(self, model: Heston, option: EuropeanOption, spot: float) -> MCResult:
        """Discounted mean payoff and its standard error."""
        raise NotImplementedError
