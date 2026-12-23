// Black-Scholes model: dS = (r - q) S dt + sigma S dW.
// Mirrors pricer_ref.models.BlackScholes.
#pragma once

#include <stdexcept>
#include <string>

namespace pricer {

class BlackScholes
{
public:
    BlackScholes(double r, double q, double sigma)
        : m_r(r), m_q(q), m_sigma(sigma)
    {
        if (!(sigma > 0.0)) { // This is the python equivalent check for not sigma < 0 so it also catches NaN values
            throw std::invalid_argument("sigma must be positive"); 
        }
    }

    double r() const { return m_r; }
    double q() const { return m_q; }
    double sigma() const { return m_sigma; }

private:
    double m_r;
    double m_q;
    double m_sigma;
};

} // namespace pricer
