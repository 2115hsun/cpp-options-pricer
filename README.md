# C++ Pricing Library

> Work in progress. This README is a rough draft.

A derivatives pricing library with a C++ core exposed to Python through pybind11,
checked against plain NumPy reference engines.

The design follows a **model / instrument / engine** split:

- **Models**: Black-Scholes, Heston, local volatility, Bates
- **Instruments**: European options, a drawdown digital claim
- **Engines**: analytic, Monte Carlo, Crank–Nicolson PDE, Fourier (COS)

The end goal is a study of **model risk for drawdown claims**: fit Heston and local vol
to the same smile, price drawdown claims under each, and report the gap between models
next to each engine's numerical error.

## Layout

```
include/pricer/{models,instruments,engines}/   C++ headers
src/                                           C++ sources
bindings/module.cpp                            pybind11 bindings
python/pricer_ref/                             NumPy reference engines
tests/                                         pytest
research/                                      notebooks and figures
```

## Build

Coming in Phase 0: `pip install -e .` followed by `pytest`.

## Roadmap

See [ROADMAP.md](ROADMAP.md).

## License

MIT. See [LICENSE](LICENSE).
