// Solver for tridiagonal systems (Thomas algorithm). Replaces SciPy's solve_banded.
#pragma once

#include <cstddef>
#include <vector>

namespace pricer {

// Solves, for j = 0 .. n-1:
//   lower[j] * x[j-1] + diag[j] * x[j] + upper[j] * x[j+1] = rhs[j]
// lower[0] and upper[n-1] are never used. All four vectors have length n.
// diag and rhs are passed by value on purpose: they are yours to overwrite.
inline std::vector<double> solve_tridiagonal(const std::vector<double>& lower,
                                             std::vector<double> diag,
                                             const std::vector<double>& upper,
                                             std::vector<double> rhs)
{
    for (std::size_t j = 1; j < diag.size(); ++j) {
        const double m = lower[j] / diag[j - 1];
        diag[j] -= m * upper[j - 1];
        rhs[j] -= m * rhs[j - 1];
    }
    rhs[diag.size() - 1] /= diag[diag.size() - 1];
    for (std::size_t j = diag.size() - 1; j-- > 0;) {
        rhs[j] = (rhs[j] - upper[j] * rhs[j + 1]) / diag[j];
    }
    return rhs;
}

} // namespace pricer
