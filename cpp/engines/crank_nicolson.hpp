// Crank-Nicolson PDE engine in log-price, with a Rannacher start.
// Mirrors pricer_ref.engines.pde.
#pragma once

#include <cstddef>

#include "instruments/european.hpp"
#include "models/black_scholes.hpp"

namespace pricer {

class CrankNicolsonEngine
{
public:
    CrankNicolsonEngine(std::size_t n_space, std::size_t n_time, double width, std::size_t rannacher_steps);

    double price(const BlackScholes& model, const EuropeanOption& option, double spot) const;

private:
    std::size_t m_n_space;
    std::size_t m_n_time;
    double m_width;
    std::size_t m_rannacher_steps;
};

} // namespace pricer
