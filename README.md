# C++ Option Pricer

An option pricing library with a C++ core that you can call from Python.

I spent most of the effort on checking that the prices are right. European options are priced three different ways, and the results have to agree. I also wrote a separate NumPy version to compare with the C++ closed form and Crank-Nicolson engines. The drawdown simulation is tested against exact formulas from the 1970s.

## What it does

| | C++ (`pricer`) | NumPy reference (`pricer_ref`) |
|---|---|---|
| Black-Scholes closed form, with delta and gamma | Yes | Yes |
| Monte Carlo with antithetic paths and standard errors | Yes | Yes |
| Crank-Nicolson finite differences | Yes | Yes |
| Drawdown simulation and exact formulas | Not yet | Yes |

## European option results

One-year options with spot = strike = 100, r = 5%, σ = 20%, priced in C++:

| | Call | Put |
|---|---|---|
| Closed form | 10.4506 | 5.5735 |
| Monte Carlo, 1,000,000 paths | 10.4451 ± 0.0104 | 5.5707 ± 0.0066 |
| Crank-Nicolson, 400 × 400 grid | 10.4500 | 5.5729 |

The ± is one standard error.

The errors shrink at the expected rate. In theory, the slope on a log-log plot is −1/2 for Monte Carlo and −2 for Crank-Nicolson, and I measured −0.50 and −2.00 with the NumPy engines.

<p>
  <img src="research/mc_convergence.png" width="48%" alt="Monte Carlo standard error against number of paths">
  <img src="research/pde_convergence.png" width="48%" alt="Crank-Nicolson error against grid size">
</p>

An option's payoff has a sharp corner at the strike, and plain Crank-Nicolson handles it badly when the time steps are large. To smooth the corner, the engine takes four fully implicit half-steps first (a Rannacher start). For the put above, on a grid with 400 price steps and only 10 time steps, that cuts the error from 0.173 to 0.0075.

## Drawdown simulation

A drawdown happens when the price falls a set distance below its highest point so far. It depends on the whole path, so the Black-Scholes formula can't check the simulation. I used two other exact results instead.

Taylor (1975) gives E[e^(−λτ)], where τ is the time of the first drawdown. This is also the value of a claim that pays 1 when the drawdown happens, discounted at rate λ. Lehoczky (1977) gives the average peak reached before the drawdown.

My first simulation didn't match. With a time step of 0.01, it was about 87 standard errors away from Taylor's value, because it only looks at the price once per time step. It misses part of the true high and part of the true low, so it sees drawdowns too late.

Broadie, Glasserman and Kou (1997) worked out the size of this effect for a single barrier: 0.5826 σ√Δt. A drawdown depends on both a high and a low, so I apply the shift twice. I checked that factor of two numerically but haven't proved it.

```
adjusted drawdown = d − 2 × 0.5826 σ√Δt
```

| Time step | No correction | Corrected | Exact |
|---|---|---|---|
| 0.01 | 0.5734 | 0.6588 | 0.6595 |
| 0.001 | 0.6318 | 0.6590 | 0.6595 |
| 0.0001 | 0.6498 | 0.6597 | 0.6595 |

*Log-price drift 0.05, σ = 0.3, d = 0.2 in log price (about an 18% fall), λ = 1, 50,000 paths. One standard error is about 0.001.*

All three corrected values are within one standard error of the exact answer. Putting the same shift into Taylor's formula also predicts the size of the uncorrected error, which is the dashed line below.

<img src="research/drawdown_bias.png" width="60%" alt="Drawdown bias against the square root of the time step, before and after correction">

## Speed

On my PC, the C++ Monte Carlo engine runs 2.1 to 2.8 times faster than a vectorized NumPy version with the same paths, steps and antithetic sampling. Both are single-threaded.

| Paths | Steps | NumPy | C++ | Speedup |
|---|---|---|---|---|
| 1,000,000 | 1 | 0.061 s | 0.028 s | 2.1× |
| 100,000 | 100 | 0.287 s | 0.120 s | 2.4× |
| 100,000 | 250 | 0.837 s | 0.297 s | 2.8× |

The C++ engine keeps running totals instead of storing paths, so its memory use doesn't grow with the number of paths.

## Install

You need Python 3.10 or later and a C++17 compiler (on Windows, the MSVC Build Tools).

```bash
git clone https://github.com/2115hsun/cpp-options-pricer.git
cd cpp-options-pricer
pip install pybind11 scikit-build-core cmake ninja numpy pytest
pip install -e . --no-build-isolation
python -m pytest
```

Run the second `pip install` again after changing any C++ file.

## Example

```python
import pricer

model = pricer.BlackScholes(r=0.05, q=0.0, sigma=0.2)
call = pricer.EuropeanOption(strike=100.0, maturity=1.0, kind=pricer.OptionType.CALL)

pricer.analytic_price(model, call, spot=100.0)                                 # 10.4506

mc = pricer.MonteCarloEngine(n_paths=1_000_000, seed=0).price(model, call, spot=100.0)
mc.price, mc.std_error                                                         # 10.4451, 0.0104

pricer.CrankNicolsonEngine(n_space=400, n_time=400).price(model, call, spot=100.0)  # 10.4500
```

## How it's organized

Models, instruments and engines are separate pieces of code. The C++ Monte Carlo engine works with any model that can step a path forward, so I can add a new model without changing the engine.

```
cpp/
  models/        how the price moves
  instruments/   what is being priced
  engines/       closed form, Monte Carlo, Crank-Nicolson
  util/          random numbers, normal distribution, tridiagonal solver
python/pricer_ref/   the NumPy version, plus the drawdown work
tests/               93 tests
research/            notebooks and figures
```

## What's next

1. Price a one-year claim on a 20% drawdown
2. Move the drawdown simulation to C++
3. Add the Heston model, with Monte Carlo and Fourier pricing checked against each other
4. Later: local volatility, Bates, and calibration to market prices

## References

- Taylor, H. M. (1975). A stopped Brownian motion formula. *Annals of Probability*.
- Lehoczky, J. P. (1977). Formulas for stopped diffusion processes with stopping times based on the maximum. *Annals of Probability*.
- Broadie, M., Glasserman, P. and Kou, S. (1997). A continuity correction for discrete barrier options. *Mathematical Finance*.

## License

MIT. See [LICENSE](LICENSE).
