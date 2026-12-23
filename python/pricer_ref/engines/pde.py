"""Crank-Nicolson finite-difference engine for Black-Scholes.

Build guide, section 2.6. Solves the pricing PDE in log-price x = ln S and
time to maturity tau = T - t, on a uniform grid centered on ln(spot).
"""

import numpy as np
from scipy.linalg import solve_banded

from pricer_ref.instruments import EuropeanOption, OptionType
from pricer_ref.models import BlackScholes

class CrankNicolsonEngine:
    def __init__(self, n_space: int, n_time: int, width: float = 5.0, rannacher_steps: int = 4):
        """
        n_space         : J, number of space intervals (grid has J + 1 nodes)
        n_time          : N, number of time steps
        width           : half-width of the grid in standard deviations (sigma * sqrt(T))
        rannacher_steps : number of fully implicit half-steps at the start (0 = pure CN)
        """
        if not n_space > 0 or n_space % 2 != 0:
            raise ValueError(f"n_space must be a positive even integer, got {n_space}")
        if not n_time > 0:
            raise ValueError(f"n_time must be a positive integer, got {n_time}")
        if not rannacher_steps >= 0 or rannacher_steps % 2 != 0:
            raise ValueError(f"rannacher_steps must be a non-negative even integer, got {rannacher_steps}")
        if not width > 0:
            raise ValueError(f"width must be a positive number, got {width}")
        if n_time < rannacher_steps // 2:
            raise ValueError(f"n_time must be at least half of rannacher_steps, got n_time={n_time}, rannacher_steps={rannacher_steps}")
    
        self.n_space = n_space
        self.n_time = n_time
        self.width = width
        self.rannacher_steps = rannacher_steps

    def _grid(self, model: BlackScholes, maturity: float, spot: float):
        """Return (x, dx): J + 1 log-price nodes centered on ln(spot).

        Half-width L = width * sigma * sqrt(T) + |nu| * T, nu = r - q - sigma^2/2.
        """
        sigma = model.sigma
        r = model.r
        q = model.q 
        nu = r - q - 0.5 * sigma**2
        L = self.width * sigma * np.sqrt(maturity) + abs(nu) * maturity
        dx = 2 * L / self.n_space
        x = np.linspace(np.log(spot) - L, np.log(spot) + L, self.n_space + 1)
        return x, dx

    def _coefficients(self, model: BlackScholes, dx: float):
        """Return (a, b, c): (L V)_j = a V_{j-1} + b V_j + c V_{j+1}.

        a = sigma^2/(2 dx^2) - nu/(2 dx)
        b = -sigma^2/dx^2 - r
        c = sigma^2/(2 dx^2) + nu/(2 dx)
        """
        sigma = model.sigma 
        r = model.r
        q = model.q
        nu = r - q - 0.5 * sigma**2
        a = sigma**2 / (2 * dx**2) - nu / (2 * dx)
        b = -sigma**2 / dx**2 - r
        c = sigma**2 / (2 * dx**2) + nu / (2 * dx)
        return a, b, c

    def _put_boundaries(self, model: BlackScholes, strike: float,
                        S_min: float, S_max: float, tau: float):
        """Put values at the two grid edges at time to maturity tau: (lower, upper)."""
        r = model.r
        q = model.q
        lower = strike * np.exp(-r * tau)  - S_min * np.exp(-q * tau)
        upper = 0.0  # put value at upper boundary is 0
        return lower, upper

    def _step(self, V: np.ndarray, a: float, b: float, c: float, h: float, theta: float,
              lower: float, upper: float) -> np.ndarray:
        """Advance V by one time step of size h with the theta-scheme.

        (I - theta h L) V_new = (I + (1 - theta) h L) V_old
        theta = 1/2 is Crank-Nicolson, theta = 1 is fully implicit.
        lower/upper are the boundary values at the NEW time level.
        """
        V_mid = V[1:-1] #V_j
        V_left = V[:-2]   #V_j-1
        V_right = V[2:]  #V_j+1
        rhs = V_mid + (1-theta) * h * (a * V_left + b * V_mid + c * V_right)
        # Incorporate boundary conditions
        rhs[0] += theta * h * a * lower
        rhs[-1] += theta * h * c * upper

        # Solve the linear system (I - theta h L) V_new = rhs
        n_linear = len(V_mid)
        ab = np.zeros((3, n_linear))
        ab[0, 1:] = -theta * h * c  # upper diagonal
        ab[1, :] = 1 - theta * h * b  # main diagonal
        ab[2, :-1] = -theta * h * a  # lower diagonal
        V_new = solve_banded((1, 1), ab, rhs)
        V[1:-1] = V_new
        V[0] = lower
        V[-1] = upper
        return V



    def price(self, model: BlackScholes, option: EuropeanOption, spot: float) -> float:
        """Solve for the put; return the call through put-call parity."""
        x, dx = self._grid(model, option.maturity, spot)
        S = np.exp(x)
        V = np.maximum(option.strike - S, 0)  # terminal condition for put option
        a, b, c = self._coefficients(model, dx)
        dt = option.maturity / self.n_time
        tau = 0.0 

        for _ in range(self.rannacher_steps):
            tau += dt/2
            lower, upper = self._put_boundaries(model, option.strike, S[0], S[-1], tau)
            V = self._step(V, a, b, c, dt/2, 1, lower, upper)

        for _ in range(self.n_time - self.rannacher_steps // 2):
            tau += dt
            lower, upper = self._put_boundaries(model, option.strike, S[0], S[-1], tau)
            V = self._step(V, a, b, c, dt, 0.5, lower, upper)

        # Add parity lines 
        if option.kind == OptionType.CALL:
            put_price = V[self.n_space // 2]
            return put_price + spot * np.exp(-model.q * option.maturity) - option.strike * np.exp(-model.r * option.maturity)
        return V[self.n_space // 2]
    
