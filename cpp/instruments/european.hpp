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
        // TODO: validate strike and maturity (same rules as Python).
    }

    double strike() const { return m_strike; }
    double maturity() const { return m_maturity; }
    OptionType kind() const { return m_kind; }

    // Payoff at maturity for one terminal price.
    double payoff(double S) const
    {
        // TODO: same one-liner as Python. static_cast<int>(m_kind) gives +1 or -1.
        return 0.0;
    }

private:
    double m_strike;
    double m_maturity;
    OptionType m_kind;
};

} // namespace pricer
