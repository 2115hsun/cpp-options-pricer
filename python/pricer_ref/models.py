"""Models: how the underlying moves.

A model holds only the parameters of the dynamics. It knows nothing about
payoffs (instruments) or numerical methods (engines).
"""

from dataclasses import dataclass


@dataclass(frozen=True)
class BlackScholes:
    """Geometric Brownian motion under the risk-neutral measure:

        dS = (r - q) S dt + sigma S dW

    r     : continuously compounded risk-free rate
    q     : continuous dividend yield (Level 9's cost of carry is b = r - q)
    sigma : volatility
    """

    r: float
    q: float
    sigma: float

    def __post_init__(self):
        if not self.sigma > 0:
            raise ValueError(f"Volatility must be positive, got {self.sigma}.")
    
