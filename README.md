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

Requires a C++17 compiler (MSVC Build Tools on Windows), Python 3.10+.

```bash
pip install pybind11 scikit-build-core cmake ninja numpy pytest
pip install -e . --no-build-isolation   # rerun after changing any C++ file
pytest
```

## Roadmap

See [ROADMAP.md](ROADMAP.md).

## License

MIT. See [LICENSE](LICENSE).
