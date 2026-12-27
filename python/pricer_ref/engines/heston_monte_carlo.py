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
        rng = np.random.default_rng(self.seed)  # random number generator for the simulation
        dt = maturity / self.n_steps
        x = np.full(self.n_paths, np.log(spot))
        v = np.full(self.n_paths, model.v0)

        for _ in range(self.n_steps):
            z1 = rng.normal(size=self.n_paths) # standard normal random numbers for the spot process
            z2 = rng.normal(size=self.n_paths) # standard normal random numbers for the variance process
            zv = model.rho*z1 + np.sqrt(1 - model.rho**2)*z2 
            v_plus = np.maximum(v, 0.0)
            x += (model.r - model.q - v_plus/2) * dt + np.sqrt(v_plus*dt) * z1
            v += model.kappa * (model.theta - v_plus) * dt + model.xi * np.sqrt(v_plus * dt) * zv

        return x, v


    def price(self, model: Heston, option: EuropeanOption, spot: float) -> MCResult:
        """Discounted mean payoff and its standard error."""
        x, _ = self.simulate(model, option.maturity, spot)
        payoffs = option.payoff(np.exp(x))
        price = np.exp(-model.r * option.maturity) * np.mean(payoffs)
        std_error = np.exp(-model.r * option.maturity) * np.std(payoffs, ddof=1) / np.sqrt(len(payoffs))
        return MCResult(price=price, std_error=std_error, n_paths=self.n_paths)
