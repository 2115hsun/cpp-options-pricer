// Standard normal density and distribution function.
#pragma once

#include <cmath>

namespace pricer {

// n(x) = exp(-x^2 / 2) / sqrt(2 pi)
inline double norm_pdf(double x)
{
    // TODO
    return 0.0;
}

// N(x) = 0.5 * erfc(-x / sqrt(2))   (std::erfc is in <cmath>)
inline double norm_cdf(double x)
{
    // TODO
    return 0.0;
}

} // namespace pricer
