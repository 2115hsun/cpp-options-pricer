"""Exact drawdown results for Brownian motion with drift.

X = ln S has drift mu and volatility sigma. tau is the first time X falls
d below its running maximum. These are the answer key for the simulation.
"""
import numpy as np

def taylor_laplace(lam: float, mu: float, sigma: float, d: float) -> float:
    """Taylor (1975): E[exp(-lam * tau)]."""
    # Implement the Laplace transform of the drawdown time for Brownian motion with drift
    k = np.sqrt(mu**2 + 2 * lam * sigma**2) / sigma**2
    c = mu / sigma**2

    return (k * np.exp(-c * d)) / (k * np.cosh(k * d) - c * np.sinh(k * d))


def lehoczky_mean_max(mu: float, sigma: float, d: float) -> float:
    """Lehoczky (1977): expected running maximum of X (above its start) at time tau."""

    if mu == 0:
        return d
    c = mu / sigma**2
    return np.expm1(2 * c * d) / (2 * c)

