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
    if (!(spot > 0.0)) { // Same check as in python, spot must be positive
        throw std::invalid_argument("spot must be positive, got " + std::to_string(spot));
    }
    const double S = spot;
    const double K = option.strike();
    const double T = option.maturity();
    const double r = model.r();
    const double q = model.q();
    const double sigma = model.sigma();
    const double d1 = (std::log(S / K) + (r - q + 0.5 * sigma * sigma) * T) / (sigma * std::sqrt(T)); // Formula for d1 in Black-Scholes model
    const double d2 = d1 - sigma * std::sqrt(T);
    return {d1, d2};
}

} // namespace

double price(const BlackScholes& model, const EuropeanOption& option, double spot)
{
    const auto [d1, d2] = d1_d2(model, option, spot);
    const double r = model.r();
    const double q = model.q();
    const double K = option.strike();
    const double T = option.maturity();
    const int sign = static_cast<int>(option.kind());
    return sign * (spot * std::exp(-q * T) * norm_cdf(sign * d1) - K * std::exp(-r * T) * norm_cdf(sign * d2)); // Black-Scholes price formula for European options
}

double delta(const BlackScholes& model, const EuropeanOption& option, double spot)
{
    const auto [d1, d2] = d1_d2(model, option, spot);
    const double q = model.q();
    const double T = option.maturity();
    const int sign = static_cast<int>(option.kind());
    return sign * std::exp(-q * T) * norm_cdf(sign * d1); // Black-Scholes delta formula for European options
}

double gamma(const BlackScholes& model, const EuropeanOption& option, double spot)
{
    const auto [d1, d2] = d1_d2(model, option, spot);
    const double q = model.q();
    const double T = option.maturity();
    const double sigma = model.sigma();
    return std::exp(-q * T) * norm_pdf(d1) / (spot * sigma * std::sqrt(T)); // Black-Scholes gamma formula for European options
}

} // namespace pricer::analytic
