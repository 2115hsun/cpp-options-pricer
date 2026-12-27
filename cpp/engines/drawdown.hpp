// Drawdown simulation: when does ln S first fall d below its running peak?
// Works with any PathModel. Mirrors pricer_ref.drawdown.
#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "models/interfaces.hpp"

namespace pricer {

// kBeta
constexpr double kBeta = 0.5826;

struct DrawdownResult
{
    std::vector<double> tau;
    std::vector<double> peak;
};

double adjusted_threshold(double d, double sigma, double dt);

DrawdownResult simulate_drawdown(const PathModel& model, double d, double dt, double horizon,
                                 std::size_t n_paths, std::uint64_t seed);

} // namespace pricer
