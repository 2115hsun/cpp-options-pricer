"""Monte Carlo engine for Black-Scholes.

Build guide, section 2.5. Simulates log-price paths exactly (no Euler bias),
returns a price together with its standard error.
"""

from dataclasses import dataclass

import numpy as np

from pricer_ref.instruments import EuropeanOption
from pricer_ref.models import BlackScholes


@dataclass(frozen=True)
class MCResult:
    """A Monte Carlo price is only meaningful with its standard error."""

    price: float
    std_error: float
    n_paths: int


class MonteCarloEngine:
    def __init__(self, n_paths: int, n_steps: int = 1, seed: int = 0, antithetic: bool = True):
        # TODO: validate inputs (what must be true of n_paths when antithetic=True?)
        if antithetic and n_paths % 2 != 0:
            raise ValueError(f"n_paths must be even when antithetic=True, got {n_paths}")
        if not n_paths > 0:
            raise ValueError(f"n_paths must be positive, got {n_paths}")
        if not n_steps > 0:
            raise ValueError(f"n_steps must be positive, got {n_steps}")
        self.n_paths = n_paths
        self.n_steps = n_steps
        self.seed = seed
        self.antithetic = antithetic

    def _normals(self, rng: np.random.Generator) -> np.ndarray:
        """Standard normals of shape (n_paths, n_steps).

        With antithetic=True, the second half of the rows is the negative of
        the first half: row i and row i + n_paths/2 form a pair.
        """
        if self.antithetic:
            half = self.n_paths // 2
            Z = rng.standard_normal((half, self.n_steps))
            Z = np.vstack([Z, -Z])
        else:
            Z = rng.standard_normal((self.n_paths, self.n_steps))
        return Z

    def _log_paths(self, model: BlackScholes, maturity: float, spot: float,
                   Z: np.ndarray) -> np.ndarray:
        """ln S at times dt, 2dt, ..., T for every path. Shape (n_paths, n_steps).

        Exact log step: ln S_{t+dt} = ln S_t + (r - q - sigma^2/2) dt + sigma sqrt(dt) Z
        """
        dt = maturity / self.n_steps
        drift = (model.r - model.q - 0.5 * model.sigma ** 2) * dt 
        diffusion = model.sigma * np.sqrt(dt) * Z
        log_paths = np.log(spot) + np.cumsum(drift + diffusion, axis=1)
        return log_paths


    def price(self, model: BlackScholes, option: EuropeanOption, spot: float) -> MCResult:
        """Discounted mean payoff and its standard error.

        With antithetic=True the SE must come from the pair averages, not from
        all n_paths payoffs (the two members of a pair are correlated).
        """
        rng = np.random.default_rng(self.seed)
        Z = self._normals(rng)
        log_paths = self._log_paths(model, option.maturity, spot, Z)
        payoffs = option.payoff(np.exp(log_paths[:, -1]))
        if self.antithetic:
            half = self.n_paths // 2
            payoffs = 0.5 * (payoffs[:half] + payoffs[half:])
        price = np.exp(-model.r * option.maturity) * np.mean(payoffs)
        std_error = np.exp(-model.r * option.maturity) * np.std(payoffs, ddof=1) / np.sqrt(len(payoffs))
        return MCResult(price=price, std_error=std_error, n_paths=self.n_paths)
