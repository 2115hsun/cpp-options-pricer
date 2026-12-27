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


@dataclass(frozen=True)
class Heston:
    """Heston (1993): the variance v moves randomly too.

        d(ln S) = (r - q - v/2) dt + sqrt(v) dW_S
        dv      = kappa (theta - v) dt + xi sqrt(v) dW_v
        corr(dW_S, dW_v) = rho

    Fields: r, q, v0, kappa, theta, xi, rho
    """

    r: float
    q: float
    v0: float
    kappa: float
    theta: float
    xi: float
    rho: float


    def __post_init__(self):
        # Check the inputs
        if not self.v0 > 0:
            raise ValueError(f"Initial variance must be positive, got {self.v0}.")
        if not self.kappa > 0:
            raise ValueError(f"Mean reversion speed must be positive, got {self.kappa}.")
        if not self.theta > 0:
            raise ValueError(f"Long-term variance must be positive, got {self.theta}.")
        if not self.xi >= 0:
            raise ValueError(f"Volatility of variance must be non-negative, got {self.xi}.")
        if not -1 <= self.rho <= 1:
            raise ValueError(f"Correlation must be between -1 and 1, got {self.rho}.")
