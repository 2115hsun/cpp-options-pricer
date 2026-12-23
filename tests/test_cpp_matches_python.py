"""C++ engines must agree with the Python reference engines."""

import pytest

import pricer
from pricer_ref.engines import analytic as ref_analytic
from pricer_ref.instruments import EuropeanOption, OptionType
from pricer_ref.models import BlackScholes

# (T, K, sigma, r, S), q = 0
BATCHES = [
    (0.25, 65.0, 0.30, 0.08, 60.0),
    (1.0, 100.0, 0.20, 0.00, 100.0),
    (1.0, 10.0, 0.50, 0.12, 5.0),
    (30.0, 100.0, 0.30, 0.08, 100.0),
]


@pytest.mark.parametrize("T, K, sigma, r, S", BATCHES)
@pytest.mark.parametrize("kind", ["CALL", "PUT"])
def test_analytic_price_matches_reference(T, K, sigma, r, S, kind):
    # TODO: build the Python objects AND the C++ objects (pricer.BlackScholes, pricer.EuropeanOption,
    # pricer.OptionType.CALL / PUT). Same formula in two languages: agree to abs=1e-12.
    raise NotImplementedError


def test_cpp_rejects_bad_sigma():
    with pytest.raises(ValueError):
        pricer.BlackScholes(r=0.05, q=0.0, sigma=-0.2)
