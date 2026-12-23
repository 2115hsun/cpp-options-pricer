"""Monte Carlo engine: statistical agreement with the analytic engine."""
import pytest
import numpy as np
from pricer_ref.engines import analytic
from pricer_ref.engines.monte_carlo import MonteCarloEngine
from pricer_ref.instruments import EuropeanOption, OptionType
from pricer_ref.models import BlackScholes

# (T, K, sigma, r, S, call, put), q = 0
BATCHES = [
    (0.25, 65.0, 0.30, 0.08, 60.0, 2.13337, 5.84628),
    (1.0, 100.0, 0.20, 0.00, 100.0, 7.96557, 7.96557),
    (1.0, 10.0, 0.50, 0.12, 5.0, 0.204058, 4.07326),
    (30.0, 100.0, 0.30, 0.08, 100.0, 92.17570, 1.24750),
]


@pytest.mark.parametrize("T, K, sigma, r, S, call, put", BATCHES)
@pytest.mark.parametrize("kind", [OptionType.CALL, OptionType.PUT])
def test_within_three_standard_errors(T, K, sigma, r, S, call, put, kind):
    #200,000 paths, fixed seed; |MC - analytic| < 3 * SE
    n_paths = 200_000
    seed = 0
    mc_engine = MonteCarloEngine(n_paths=n_paths, seed=seed)
    model = BlackScholes(sigma=sigma, r=r, q=0.0)
    option = EuropeanOption(maturity=T, strike=K, kind=kind)
    mc_result = mc_engine.price(model, option, spot=S)
    analytic_price = analytic.price(model, option, spot=S)
    assert abs(mc_result.price - analytic_price) < 3 * mc_result.std_error


def test_same_seed_same_price():
    n_paths = 200_000
    seed = 0
    mc_engine1 = MonteCarloEngine(n_paths=n_paths, seed=seed)
    mc_engine2 = MonteCarloEngine(n_paths=n_paths, seed=seed)
    model = BlackScholes(sigma=0.2, r=0.05, q=0.0)
    option = EuropeanOption(maturity=1.0, strike=100.0, kind=OptionType.CALL)
    price1 = mc_engine1.price(model, option, spot=100.0)
    price2 = mc_engine2.price(model, option, spot=100.0)
    assert price1.price == price2.price
    assert price1.std_error == price2.std_error


def test_different_seed_different_price():
    n_paths = 200_000
    seed = 0
    mc_engine1 = MonteCarloEngine(n_paths=n_paths, seed=seed)
    mc_engine2 = MonteCarloEngine(n_paths=n_paths, seed=seed+1)
    model = BlackScholes(sigma=0.2, r=0.05, q=0.0)
    option = EuropeanOption(maturity=1.0, strike=100.0, kind=OptionType.CALL)
    price1 = mc_engine1.price(model, option, spot=100.0)
    price2 = mc_engine2.price(model, option, spot=100.0)
    assert price1.price != price2.price
    assert price1.std_error != price2.std_error


def test_antithetic_reduces_standard_error():    
    n_paths = 200_000
    seed = 0
    mc_engine_no_antithetic = MonteCarloEngine(n_paths=n_paths, seed=seed, antithetic=False)
    mc_engine_antithetic = MonteCarloEngine(n_paths=n_paths, seed=seed, antithetic=True)
    model = BlackScholes(sigma=0.2, r=0.05, q=0.0)
    option = EuropeanOption(maturity=1.0, strike=100.0, kind=OptionType.CALL)
    result_no_antithetic = mc_engine_no_antithetic.price(model, option, spot=100.0)
    result_antithetic = mc_engine_antithetic.price(model, option, spot=100.0)
    assert result_antithetic.std_error < result_no_antithetic.std_error


def test_step_count_does_not_bias_european_price():
    #n_steps=1 vs n_steps=50 agree within error (the log step is exact)
    n_paths = 200_000
    mc_engine_1_step = MonteCarloEngine(n_paths=n_paths, n_steps=1, seed=0)
    mc_engine_50_steps = MonteCarloEngine(n_paths=n_paths, n_steps=50, seed=0)
    model = BlackScholes(sigma=0.2, r=0.05, q=0.0)
    option = EuropeanOption(maturity=1.0, strike=100.0, kind=OptionType.CALL)
    result_1_step = mc_engine_1_step.price(model, option, spot=100.0)
    result_50_steps = mc_engine_50_steps.price(model, option, spot=100.0)
    combined_se = np.sqrt(result_1_step.std_error**2 + result_50_steps.std_error**2)
    assert abs(result_1_step.price - result_50_steps.price) < 3 * combined_se

