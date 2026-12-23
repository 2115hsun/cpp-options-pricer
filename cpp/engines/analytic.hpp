// Closed-form Black-Scholes engine. Mirrors pricer_ref.engines.analytic.
#pragma once

#include "instruments/european.hpp"
#include "models/black_scholes.hpp"

namespace pricer::analytic {

double price(const BlackScholes& model, const EuropeanOption& option, double spot);
double delta(const BlackScholes& model, const EuropeanOption& option, double spot);
double gamma(const BlackScholes& model, const EuropeanOption& option, double spot);

} // namespace pricer::analytic
