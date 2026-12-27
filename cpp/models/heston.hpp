// Heston model: the variance moves randomly too.
// Mirrors pricer_ref.models.Heston and the step in heston_monte_carlo.py.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "models/interfaces.hpp"

namespace pricer {

class Heston : public PathModel
{
public:
    Heston(double r, double q, double v0, double kappa, double theta, double xi, double rho)
    {
        m_r = r;
        m_q = q;
        m_v0 = v0;
        m_kappa = kappa;
        m_theta = theta;
        m_xi = xi;
        m_rho = rho;

        if (!(v0 >= 0.0)) {
            throw std::invalid_argument("Initial variance must be non-negative");
        }
        if (!(xi >= 0.0)) {
            throw std::invalid_argument("Volatility of variance must be non-negative");
        }
        if (!(rho >= -1.0 && rho <= 1.0)) {
            throw std::invalid_argument("Correlation must be between -1 and 1");
        }
        if (!(kappa > 0.0)) {
            throw std::invalid_argument("Mean reversion speed must be positive");
        }
        if (!(theta > 0.0)) {
            throw std::invalid_argument("Long-term variance must be positive");
        }

    }

    double r() const override
    {
        return m_r;
    }

    PathState initial_state(double spot) const override
    {
        PathState state;
        state.log_spot = std::log(spot);
        state.variance = m_v0;

        return state;
    }

    std::size_t normals_per_step() const override
    {
        return 2;
    }

    void step(PathState& state, double dt, const double* z) const override
    {
        const double z1 = z[0];
        const double z2 = z[1];
        double zv = m_rho * z1 + std::sqrt(1.0 - m_rho * m_rho) * z2;
        double v_plus = std::max(state.variance, 0.0);
        state.log_spot += (m_r - m_q - 0.5 * v_plus) * dt + std::sqrt(v_plus * dt) * z1;
        state.variance += m_kappa * (m_theta - v_plus) * dt + m_xi * std::sqrt(v_plus * dt) * zv;
    }

private:
    double m_r;
    double m_q;
    double m_v0;
    double m_kappa;
    double m_theta;
    double m_xi;
    double m_rho;

};

} // namespace pricer
