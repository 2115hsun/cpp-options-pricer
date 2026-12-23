"""The C++ random numbers must be reproducible and standard normal."""

import numpy as np

import pricer

N = 1_000_000


def test_same_seed_same_draws():
    assert pricer.normal_draws(seed=42, n=1000) == pricer.normal_draws(seed=42, n=1000)


def test_different_seed_different_draws():
    assert pricer.normal_draws(seed=1, n=1000) != pricer.normal_draws(seed=2, n=1000)


def test_draws_look_standard_normal():
    z = np.array(pricer.normal_draws(seed=0, n=N))
    assert abs(z.mean()) < 4 * np.sqrt(1 / N)
    assert abs(np.mean(z**2) - 1) < 4 * np.sqrt(2 / N)
    assert abs(np.mean(z**4) - 3) < 4 * np.sqrt(96 / N)


def test_neighbouring_draws_are_uncorrelated():
    z = np.array(pricer.normal_draws(seed=0, n=N))
    # Box-Muller makes draws in pairs, so check that neighbours are unrelated.
    assert abs(np.mean(z[:-1] * z[1:])) < 4 / np.sqrt(N)
