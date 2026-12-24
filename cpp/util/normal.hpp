// Standard normal density and distribution function.
#pragma once

#include <cmath>

namespace pricer {

    inline constexpr double kPi = 3.14159265358979323846;

// n(x) = exp(-x^2 / 2) / sqrt(2 pi)
inline double norm_pdf(double x)
{
    return std::exp(-x * x / 2) / std::sqrt(2.0 * kPi);

}

// N(x) = 0.5 * erfc(-x / sqrt(2))   (std::erfc is in <cmath>)
inline double norm_cdf(double x)
{
    // Compute the standard normal cumulative distribution function using the complementary error function
    return 0.5 * std::erfc(-x / std::sqrt(2.0));
}

} // namespace pricer
