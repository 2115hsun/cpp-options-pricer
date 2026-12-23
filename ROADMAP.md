# Roadmap

## Phase 0: Setup (Sun 12/20 night + Mon 12/21 morning)
Goal: one command builds the project, and Python can import the C++ module.

- [ ] GitHub repo, local clone, conda environment
- [ ] Visual Studio Build Tools (MSVC), CMake, pybind11, scikit-build-core
- [ ] Hello-world binding: `pricer.add(1, 2)` returns 3

Done when: `pip install -e .` then `pytest` passes on a trivial test.

## Phase 1: Python reference engines for Black-Scholes (Mon 12/21)
Goal: a correct, readable reference that everything else gets checked against.

- [ ] `models`: `BlackScholes(r, q, sigma)`
- [ ] `instruments`: `EuropeanOption(K, T, call/put)`
- [ ] `engines`: analytic, Monte Carlo (vectorized NumPy, returns price and standard error), Crank–Nicolson PDE
- [ ] Tests: Level 9 Batches 1–4 and the delta check
- [ ] Convergence plots: MC error ~ 1/√N, PDE error ~ (grid spacing)²

Done when: all three engines match the batches, and the plots show the expected convergence rates.

## Phase 2: C++ core with pybind11 (Tue 12/22)
Goal: the same three engines in C++, callable from Python.

- [ ] C++ classes following the model/instrument/engine split, written fresh
- [ ] `std::mt19937_64` for random numbers, Crank–Nicolson with a tridiagonal solver
- [ ] Bindings in `cpp/python_bindings.cpp`
- [ ] Tests: C++ = Python = exact formula, for every batch
- [ ] Benchmark: C++ MC vs. NumPy MC at equal paths

Done when: three-way agreement holds and the speedup is measured.

## Phase 3: Drawdown claim and closed-form validation (Wed 12/23)
Goal: validate the drawdown claim under Black-Scholes.

- [ ] Instrument: digital claim paying 1 if the price falls a set fraction from its running peak before maturity
- [ ] MC engine tracks the running maximum along each path
- [ ] Validation: Taylor's result is a Laplace transform E[e^(−λτ)], i.e. the probability the drawdown happens before an Exponential(λ) maturity. Simulate with exponential maturity and compare directly.
- [ ] Discrete-monitoring bias: show it, then fix it with the Broadie–Glasserman–Kou continuity correction

Done when: corrected MC matches Taylor/Lehoczky within standard error, and a plot shows the bias shrinking as the time step decreases.

## Phase 4: Heston (Sat 12/26)
- [ ] MC: full truncation, then Andersen QE; compare bias at equal step sizes
- [ ] Fourier: COS method with Heston's characteristic function
- [ ] Checks: MC = Fourier on vanillas; vol-of-vol → 0 reproduces BS

## Phase 5: Local vol and Bates (Sun 12/27 – Mon 12/28)
- [ ] Local vol: parametric σ(S,t) in MC and Crank–Nicolson PDE; constant σ reproduces BS
- [ ] Bates: jumps in the Heston MC and characteristic function; λ = 0 reproduces Heston

## Phase 6: The study (Tue 12/29 – Wed 12/30)
- [ ] Generate a smile from Bates with typical parameters (synthetic market)
- [ ] Fit Heston (least squares via Fourier) and local vol (Dupire) to that smile
- [ ] Price drawdown claims under all models across several thresholds and maturities
- [ ] Report the model gap next to each engine's numerical error
