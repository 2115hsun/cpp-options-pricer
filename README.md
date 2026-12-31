# C++ Option Pricer

An option pricing library with a C++ core that you can call from Python.

It covers two models. Black-Scholes keeps volatility constant, and Heston lets it move, usually up when the stock falls. I use both to price a claim that pays when a stock falls far enough below its highest point.

I spent most of the effort on checking that the prices are right. Every method is compared with an exact formula, a published price or a second method, and the C++ and Python versions are compared with each other.

## Main result

The claim pays $1 at the moment a stock has fallen a set percentage below its highest point, if that happens within a year.

| Fall from the peak | Black-Scholes | Heston | Heston ÷ Black-Scholes |
|---|---|---|---|
| 10% | 0.9672 | 0.7875 | 0.81 |
| 20% | 0.4661 | 0.3771 | 0.81 |
| 30% | 0.1162 | 0.1677 | 1.44 |
| 40% | 0.0145 | 0.0696 | 4.80 |

*C++ engine, 1,000,000 paths, 1,000 time steps, r = 5%. Black-Scholes uses σ = 20%. Heston uses v₀ = θ = 0.04, κ = 2, ξ = 0.5, ρ = −0.7, so both models have the same long-run average variance. The standard errors are 0.0005 or less.*

<img src="research/drawdown_bs_vs_heston.png" width="90%" alt="Price of the one-year drawdown claim under Black-Scholes and Heston, on linear and log scales">

Under Heston most years are calmer than the average, so a small fall is less likely. A few years are wild, and volatility rises while the stock is falling, so a large fall is far more likely. With ρ = 0 the 40% claim costs 0.0402, so about half of the gap comes from that link between the stock and its volatility.

I chose these Heston parameters by hand. They aren't fitted to market prices, so the table shows how the two models differ and isn't an estimate for a real stock.

## What it does

| | C++ (`pricer`) | Python (`pricer_ref`) |
|---|---|---|
| Black-Scholes formula, with delta and gamma | Yes | Yes |
| Black-Scholes by Monte Carlo and Crank-Nicolson | Yes | Yes |
| Heston by Monte Carlo | Yes | Yes |
| Heston by Fourier (COS) | No | Yes |
| Drawdown simulation | Yes | Yes |
| Exact drawdown formulas | No | Yes |

## Black-Scholes results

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

## Heston results

Heston has no simple formula like Black-Scholes, so I price it two ways that share only the model. Monte Carlo simulates the price and the variance step by step, using full truncation to handle a variance that goes below zero. The COS method (Fang and Oosterlee, 2008) uses Heston's characteristic function and has no random numbers.

| At-the-money call, published price 5.785155 | Price |
|---|---|
| Fourier (COS) | 5.785155 |
| C++ Monte Carlo, 400,000 paths, 1,000 steps | 5.7898 ± 0.0106 |

*S = K = 100, one year, r = q = 0, v₀ = 0.0175, κ = 1.5768, θ = 0.0398, ξ = 0.5751, ρ = −0.5711. The variance often reaches zero in this case.*

<img src="research/heston_fourier_vs_mc.png" width="60%" alt="Heston call prices by Fourier and Monte Carlo across strikes, with the difference between them">

The difference in the lower panel stays within the random error, shown as two standard errors. With no randomness in the variance, the Monte Carlo price also returns to Black-Scholes.

This test case caught a real mistake. My first version reset a negative variance to zero at every step. That passed the easier tests but made this option about 3% too expensive, because each reset adds a little variance.

## Checking the drawdown simulation

A drawdown happens when the price falls a set distance below its highest point so far. It depends on the whole path, so the Black-Scholes formula can't check the simulation. For constant volatility there are two other exact results.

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

The C++ engine gives 0.6599 ± 0.0004 for the same quantity, with 200,000 paths and a time step of 0.001. It also gives an average peak of 0.2235 ± 0.0005, against 0.2240 from Lehoczky's formula.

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
pip install pybind11 scikit-build-core cmake ninja numpy scipy pytest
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

Models, instruments and engines are separate pieces of code. The C++ simulations work with any model that can step a path forward. Heston was added as one new class, and the Monte Carlo and drawdown engines didn't change.

```
cpp/
  models/        how the price moves
  instruments/   what is being priced
  engines/       closed form, Monte Carlo, Crank-Nicolson, drawdown
  util/          random numbers, normal distribution, tridiagonal solver
python/pricer_ref/   the NumPy version, plus Heston Fourier and the exact drawdown formulas
tests/               150 tests
research/            notebooks and figures
```

## What's next

1. Calibrate Heston to market option prices
2. Improve the trigger correction for Heston. It assumes constant volatility, so it's approximate there
3. Later: Bates and local volatility

## References

- Taylor, H. M. (1975). A stopped Brownian motion formula. *Annals of Probability*.
- Lehoczky, J. P. (1977). Formulas for stopped diffusion processes with stopping times based on the maximum. *Annals of Probability*.
- Heston, S. L. (1993). A closed-form solution for options with stochastic volatility. *Review of Financial Studies*.
- Fang, F. and Oosterlee, C. W. (2008). A novel pricing method for European options based on Fourier-cosine series expansions. *SIAM Journal on Scientific Computing*.
- Broadie, M., Glasserman, P. and Kou, S. (1997). A continuity correction for discrete barrier options. *Mathematical Finance*.

## License

MIT. See [LICENSE](LICENSE).
