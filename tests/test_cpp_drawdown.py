"""C++ drawdown simulation against the exact formulas and the Python version."""

import numpy as np
import pytest

import pricer
from pricer_ref import drawdown as ref
from pricer_ref.closed_forms import lehoczky_mean_max, taylor_laplace

MU, SIGMA, D, LAM = 0.05, 0.3, 0.2, 1.0   # MU is the drift of ln S
DT, HORIZON, N = 0.01, 10.0, 50_000

# The drift of ln S is r - q - sigma^2/2, so pick r to make it equal MU.
MODEL = pricer.BlackScholes(r=MU + 0.5 * SIGMA**2, q=0.0, sigma=SIGMA)


def simulate(d, dt=DT, horizon=HORIZON, n_paths=N, seed=0):
    result = pricer.simulate_drawdown(MODEL, d=d, dt=dt, horizon=horizon, n_paths=n_paths, seed=seed)
    return np.array(result.tau), np.array(result.peak)


def mean_and_se(values):
    return values.mean(), values.std(ddof=1) / np.sqrt(len(values))


def test_adjusted_threshold_matches_python():
    assert pricer.adjusted_threshold(D, SIGMA, DT) == pytest.approx(ref.adjusted_threshold(D, SIGMA, DT), abs=1e-15)


def test_corrected_time_matches_taylor():
    tau, _ = simulate(pricer.adjusted_threshold(D, SIGMA, DT))
    mean, se = mean_and_se(np.exp(-LAM * tau))
    assert abs(mean - taylor_laplace(LAM, MU, SIGMA, D)) < 3 * se


def test_uncorrected_time_is_biased_low():
    tau, _ = simulate(D)
    assert np.isfinite(tau).all()   # every path should finish within the horizon
    mean, se = mean_and_se(np.exp(-LAM * tau))
    assert taylor_laplace(LAM, MU, SIGMA, D) - mean > 10 * se


def test_corrected_peak_matches_lehoczky():
    _, peak = simulate(pricer.adjusted_threshold(D, SIGMA, DT))
    assert not np.isnan(peak).any()   # every path should finish within the horizon
    mean, se = mean_and_se(peak)
    mean += ref.BETA * SIGMA * np.sqrt(DT)   # one shift: only the high was missed
    assert abs(mean - lehoczky_mean_max(MU, SIGMA, D)) < 3 * se


def test_matches_python():
    """Different random numbers, same answer within the combined standard error."""
    cpp_tau, cpp_peak = simulate(D)
    py_tau, py_peak = ref.simulate_drawdown(MU, SIGMA, D, DT, HORIZON, N, seed=1)
    for cpp, py in [(np.exp(-LAM * cpp_tau), np.exp(-LAM * py_tau)), (cpp_peak, py_peak)]:
        (a, se_a), (b, se_b) = mean_and_se(cpp), mean_and_se(py)
        assert abs(a - b) < 3 * np.hypot(se_a, se_b)


def test_times_land_on_the_grid():
    """A tiny trigger is hit almost at once, and never before the first step."""
    tau, _ = simulate(1e-9, n_paths=1_000)
    assert tau.min() == pytest.approx(DT)
    assert np.allclose(tau / DT, np.round(tau / DT))


def test_last_step_counts():
    """With a horizon of one step, that one step must still be taken."""
    tau, _ = simulate(1e-9, horizon=DT, n_paths=1_000)
    assert np.isfinite(tau).any()


def test_unfinished_paths():
    """A huge drawdown never happens: tau is infinity and peak is NaN."""
    tau, peak = simulate(50.0, horizon=0.1, n_paths=100)
    assert np.isinf(tau).all()
    assert np.isnan(peak).all()


def test_same_seed_same_result():
    a, b, c = simulate(D, seed=7), simulate(D, seed=7), simulate(D, seed=8)
    assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])
    assert np.isfinite(a[0]).any()
    assert not np.array_equal(a[0], c[0])


@pytest.mark.parametrize("bad", [
    {"d": 0.0}, {"d": float("nan")}, {"dt": 0.0}, {"horizon": -1.0}, {"n_paths": 0},
])
def test_rejects_bad_settings(bad):
    settings = {"d": D, "dt": DT, "horizon": 0.1, "n_paths": 10, **bad}
    with pytest.raises(ValueError):
        simulate(**settings)
