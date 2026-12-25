import numpy as np

from pricer_ref.drawdown import BETA, simulate_drawdown, adjusted_threshold
from pricer_ref.closed_forms import lehoczky_mean_max, taylor_laplace

mu, sigma, d, lam = 0.05, 0.3, 0.2, 1.0
dt = 0.01
horizon = 10
n = 50_000

def test_corrected_time_matches_taylor():
    trigger = adjusted_threshold(d, sigma, dt)
    tau, _ = simulate_drawdown(mu, sigma, trigger, dt, horizon=horizon, n=n)
    y = np.exp(-lam * tau)
    assert np.isclose(y.mean(), taylor_laplace(lam, mu, sigma, d), rtol=0.05)

    se = y.std(ddof=1) / np.sqrt(n)

    exact = taylor_laplace(lam, mu, sigma, d)
    assert np.abs(y.mean() - exact) <= 2 * se

def test_uncorrected_time_is_biased_low():
    trigger = d
    tau, _ = simulate_drawdown(mu, sigma, trigger, dt, horizon=horizon, n=n)
    y = np.exp(-lam * tau)
    se = y.std(ddof=1) / np.sqrt(n)

    exact = taylor_laplace(lam, mu, sigma, d)
    assert exact - y.mean() > 10 * se
    
def test_corrected_peak_matches_lehoczky():
    trigger = adjusted_threshold(d, sigma, dt)
    _, peak = simulate_drawdown(mu, sigma, trigger, dt, horizon=horizon, n=n)
    peak_mean = np.nanmean(peak) + BETA * sigma * np.sqrt(dt)
    se = np.nanstd(peak, ddof=1) / np.sqrt(n)

    exact = lehoczky_mean_max(mu, sigma, d)
    assert np.abs(peak_mean - exact) < 3 * se


def test_same_seed_same_result():
    trigger = adjusted_threshold(d, sigma, dt)
    seed = 1
    tau1, peak1 = simulate_drawdown(mu, sigma, trigger, dt, horizon=horizon, n=n, seed=seed)
    tau2, peak2 = simulate_drawdown(mu, sigma, trigger, dt, horizon=horizon, n=n, seed=seed)
    assert np.array_equal(tau1, tau2)
    assert np.array_equal(peak1, peak2)