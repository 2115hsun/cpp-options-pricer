// Monte Carlo engine: works with any PathModel.
// Mirrors pricer_ref.engines.monte_carlo.
#pragma once

#include <cstddef>
#include <cstdint>

#include "instruments/european.hpp"
#include "models/interfaces.hpp"

namespace pricer {

struct MCResult
{
    double price;
    double std_error;
    std::size_t n_paths;
};

class MonteCarloEngine
{
public:
    MonteCarloEngine(std::size_t n_paths, std::size_t n_steps, std::uint64_t seed, bool antithetic);

    MCResult price(const PathModel& model, const EuropeanOption& option, double spot) const;

private:
    std::size_t m_n_paths;
    std::size_t m_n_steps;
    std::uint64_t m_seed;
    bool m_antithetic;
};

} // namespace pricer
