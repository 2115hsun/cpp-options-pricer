// Black-Scholes model: dS = (r - q) S dt + sigma S dW.
// Mirrors pricer_ref.models.BlackScholes.
#pragma once

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>

#include "models/interfaces.hpp"

namespace pricer {

class BlackScholes : public PathModel
{
public:
    BlackScholes(double r, double q, double sigma)
        : m_r(r), m_q(q), m_sigma(sigma)
    {
        if (!(sigma > 0.0)) { // This is the python equivalent check for not sigma < 0 so it also catches NaN values
            throw std::invalid_argument("sigma must be positive"); 
        }
    }

    double r() const override { return m_r; }
    double q() const { return m_q; }
    double sigma() const { return m_sigma; }

    // ---- PathModel promise, used by Monte Carlo ----
    PathState initial_state(double spot) const override
    {
        PathState state;
        state.log_spot = std::log(spot);
        return state;
    }

    std::size_t normals_per_step() const override { return 1; }

    void step(PathState& state, double dt, const double* z) const override
    {
        // The exact log step from _log_paths in monte_carlo.py:
        // ln S  +=  (r - q - 0.5 sigma^2) dt  +  sigma sqrt(dt) z[0]
        state.log_spot += (m_r - m_q - 0.5 * m_sigma * m_sigma) * dt + m_sigma * std::sqrt(dt) * z[0];
        // (void)state; (void)dt; (void)z;   
    }

private:
    double m_r;
    double m_q;
    double m_sigma;
};

} // namespace pricer
