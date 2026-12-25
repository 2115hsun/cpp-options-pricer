import numpy as np

def simulate_drawdown(mu, sigma, d, dt, horizon, n, seed=0):
    """Return (tau, peak): when each path first falls d below its peak, and that peak."""
    rng = np.random.default_rng(seed)
    x = np.zeros(n)
    m = np.zeros(n)
    tau = np.full(n, np.inf)
    peak = np.full(n, np.nan)
    active = np.arange(n)

    for step in range(1, int(round(horizon / dt))+1):
        if active.size == 0:
            break
        z = rng.standard_normal(active.size)
        dx = mu * dt + sigma * np.sqrt(dt) * z
        x[active] += dx
        m[active] = np.maximum(m[active], x[active])
        hit = m[active] - x[active] >= d
        tau[active[hit]] = step * dt
        peak[active[hit]] = m[active[hit]]
        active = active[~hit]

    return tau, peak


BETA = 0.5826 # Broadie, Glasserman adjustment factor for discrete monitoring

def adjusted_threshold(d, sigma, dt):
    """Return the adjusted threshold for discrete monitoring."""
    return d - 2 * BETA * sigma * np.sqrt(dt)


    