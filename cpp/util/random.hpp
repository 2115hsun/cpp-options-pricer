// Seeded random numbers: same seed, same draws.
#pragma once

#include <cmath>
#include <cstdint>
#include <random>

#include "util/normal.hpp"   // kPi

namespace pricer {

class RandomSource
{
public:
    explicit RandomSource(std::uint64_t seed) : m_engine(seed) {}

    // Uniform number, never 0 (so log(u) is always safe).
    double uniform()
    {
        // Keep the top 53 of 64 random bits: a double holds 53 bits of precision.
        // 0x1.0p-53 is 2^-53.
        return (static_cast<double>(m_engine() >> 11) + 0.5) * 0x1.0p-53;
    }

    // Standard normal number, by the Box-Muller method.
    double normal()
    {
        // If m_has_spare is true, set it to false and return m_spare.
        if (m_has_spare)
        {
            m_has_spare = false;
            return m_spare;
        }

        // Draw u1 and u2 with uniform().
        double u1 = uniform();
        double u2 = uniform();

        // Radius = sqrt(-2 ln u1),  angle = 2 pi u2
        double radius = std::sqrt(-2.0 * std::log(u1));
        double angle = 2.0 * kPi * u2;

        // Compute the two standard normal numbers.
        m_spare = radius * std::sin(angle);
        m_has_spare = true;
        return radius * std::cos(angle);
    }

private:
    std::mt19937_64 m_engine;
    bool m_has_spare = false;
    double m_spare = 0.0;
};

} // namespace pricer
