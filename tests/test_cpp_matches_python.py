"""C++ engines must agree with the Python reference engines."""
import pytest

import pricer
from pricer_ref.engines import analytic as ref_analytic
from pricer_ref.instruments import EuropeanOption, OptionType
from pricer_ref.models import BlackScholes

# (T, K, sigma, r, S), q = 0
BATCHES = [
    (0.25, 65.0, 0.30, 0.08, 0.0, 60.0),
    (1.0, 100.0, 0.20, 0.00, 0.0, 100.0),
    (1.0, 10.0, 0.50, 0.12, 0.0, 5.0),
    (30.0, 100.0, 0.30, 0.08, 0.0, 100.0),
    (1.0, 100.0, 0.25, 0.05, 0.03, 105.0)
]


@pytest.mark.parametrize("T, K, sigma, r, q, S", BATCHES)
@pytest.mark.parametrize("kind", ["CALL", "PUT"])
def test_analytic_price_matches_reference(T, K, sigma, r, q, S, kind):

    ref_model = BlackScholes(r=r, q=q, sigma=sigma)
    ref_option = EuropeanOption(strike=K, maturity=T, kind=OptionType[kind])
    cpp_model = pricer.BlackScholes(r=r, q=q, sigma=sigma)
    cpp_option = pricer.EuropeanOption(strike=K, maturity=T, kind=getattr(pricer.OptionType, kind))
    assert abs(pricer.analytic_price(cpp_model, cpp_option, S) - ref_analytic.price(ref_model, ref_option, S)) < 1e-12

    ref_delta = ref_analytic.delta(ref_model, ref_option, S)
    ref_gamma = ref_analytic.gamma(ref_model, ref_option, S)
    cpp_delta = pricer.analytic_delta(cpp_model, cpp_option, S)
    cpp_gamma = pricer.analytic_gamma(cpp_model, cpp_option, S)
    assert abs(cpp_delta - ref_delta) < 1e-12
    assert abs(cpp_gamma - ref_gamma) < 1e-12


def test_cpp_rejects_bad_sigma():
    with pytest.raises(ValueError):
        pricer.BlackScholes(r=0.05, q=0.0, sigma=-0.2)
