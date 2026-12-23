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
cpp/                        the fast C++ library (import pricer)
  models/                     market models: Black-Scholes, ...
  instruments/                what is priced: European options, ...
  engines/                    how it is priced: analytic, ...
  util/                       shared math helpers
  python_bindings.cpp         exposes the C++ code to Python
python/pricer_ref/          the NumPy reference version (import pricer_ref)
  models.py  instruments.py  engines/
tests/
  test_python_*.py            check the NumPy version
  test_cpp_matches_python.py  check C++ against NumPy
research/                   notebooks and figures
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
