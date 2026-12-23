// Closed-form Black-Scholes engine. Formulas: build guide, section 2.4.
#include "engines/analytic.hpp"

#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

#include "util/normal.hpp"

namespace pricer::analytic {

namespace {   // helpers visible only inside this file (like Python's leading underscore)

// Returns {d1, d2}. Also checks spot > 0.
std::pair<double, double> d1_d2(const BlackScholes& model, const EuropeanOption& option, double spot)
{
    // TODO
    return {0.0, 0.0};
}

} // namespace

double price(const BlackScholes& model, const EuropeanOption& option, double spot)
{
    // TODO
    return 0.0;
}

double delta(const BlackScholes& model, const EuropeanOption& option, double spot)
{
    // TODO
    return 0.0;
}

double gamma(const BlackScholes& model, const EuropeanOption& option, double spot)
{
    // TODO
    return 0.0;
}

} // namespace pricer::analytic
