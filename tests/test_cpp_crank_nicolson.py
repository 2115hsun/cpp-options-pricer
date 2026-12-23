"""C++ Crank-Nicolson engine: solver, agreement with Python, convergence."""

import numpy as np
import pytest

import pricer
from pricer_ref.engines.pde import CrankNicolsonEngine as RefEngine
from pricer_ref.instruments import EuropeanOption, OptionType
from pricer_ref.models import BlackScholes

# (T, K, sigma, r, q, S)
BATCHES = [
    (0.25, 65.0, 0.30, 0.08, 0.00, 60.0),
    (1.0, 100.0, 0.20, 0.00, 0.00, 100.0),
    (1.0, 10.0, 0.50, 0.12, 0.00, 5.0),
    (30.0, 100.0, 0.30, 0.08, 0.00, 100.0),
    (1.0, 100.0, 0.25, 0.05, 0.03, 105.0),
]


def test_solver_on_hand_example():
    x = pricer.solve_tridiagonal(lower=[0, 1, 1], diag=[2, 3, 2], upper=[1, 1, 0], rhs=[4, 10, 8])
    assert x == pytest.approx([1, 2, 3], abs=1e-12)


def test_solver_matches_numpy():
    rng = np.random.default_rng(0)
    n = 50
    lower, upper, rhs = rng.random(n), rng.random(n), rng.random(n)
    diag = 3 + rng.random(n)
    matrix = np.diag(diag) + np.diag(lower[1:], -1) + np.diag(upper[:-1], 1)
    x = pricer.solve_tridiagonal(lower=lower, diag=diag, upper=upper, rhs=rhs)
    assert x == pytest.approx(np.linalg.solve(matrix, rhs), abs=1e-12)


@pytest.mark.parametrize("T, K, sigma, r, q, S", BATCHES)
@pytest.mark.parametrize("kind", ["CALL", "PUT"])
def test_matches_python_and_exact(T, K, sigma, r, q, S, kind):
    model = pricer.BlackScholes(r=r, q=q, sigma=sigma)
    option = pricer.EuropeanOption(strike=K, maturity=T, kind=getattr(pricer.OptionType, kind))
    price = pricer.CrankNicolsonEngine(n_space=400, n_time=400).price(model, option, S)

    ref = RefEngine(n_space=400, n_time=400).price(
        BlackScholes(r=r, q=q, sigma=sigma),
        EuropeanOption(strike=K, maturity=T, kind=OptionType[kind]), S)
    assert price == pytest.approx(ref, abs=1e-8)
    assert price == pytest.approx(pricer.analytic_price(model, option, S), abs=1e-3)


def test_second_order_convergence():
    model = pricer.BlackScholes(r=0.0, q=0.0, sigma=0.2)
    option = pricer.EuropeanOption(strike=100.0, maturity=1.0, kind=pricer.OptionType.PUT)
    exact = pricer.analytic_price(model, option, 100.0)
    errors = [abs(pricer.CrankNicolsonEngine(n_space=n, n_time=n).price(model, option, 100.0) - exact)
              for n in (200, 400, 800)]
    assert 3.5 < errors[0] / errors[1] < 4.5
    assert 3.5 < errors[1] / errors[2] < 4.5


@pytest.mark.parametrize("bad", [
    dict(n_space=401, n_time=400),
    dict(n_space=0, n_time=400),
    dict(n_space=400, n_time=0),
    dict(n_space=400, n_time=400, width=-1.0),
    dict(n_space=400, n_time=400, rannacher_steps=3),
    dict(n_space=400, n_time=1, rannacher_steps=4),
])
def test_rejects_bad_settings(bad):
    with pytest.raises(ValueError):
        pricer.CrankNicolsonEngine(**bad)
