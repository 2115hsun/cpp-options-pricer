// European call or put. Mirrors pricer_ref.instruments.EuropeanOption.
#pragma once

#include <algorithm>
#include <stdexcept>
#include <string>

namespace pricer {

enum class OptionType { Call = 1, Put = -1 };

class EuropeanOption
{
public:
    EuropeanOption(double strike, double maturity, OptionType kind)
        : m_strike(strike), m_maturity(maturity), m_kind(kind)
    {
        if (!(strike > 0.0)) { // Same check as in python, strike must be positive
            throw std::invalid_argument("strike must be positive, got " + std::to_string(strike));
        }
        if (!(maturity > 0.0)) { // Same check as in python, maturity must be positive
            throw std::invalid_argument("maturity must be positive, got " + std::to_string(maturity));
        }
    }

    double strike() const { return m_strike; }
    double maturity() const { return m_maturity; }
    OptionType kind() const { return m_kind; }

    // Payoff at maturity for one terminal price.
    double payoff(double S) const
    {
        return std::max(static_cast<int>(m_kind) * (S - m_strike), 0.0); 
    }

private:
    double m_strike;
    double m_maturity;
    OptionType m_kind;
};

} // namespace pricer
