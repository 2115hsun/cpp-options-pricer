// Monte Carlo engine. Simulates one path (or antithetic pair) at a time,
// so memory use does not grow with the number of paths.
#include "engines/monte_carlo.hpp"

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "util/random.hpp"

namespace pricer {

MonteCarloEngine::MonteCarloEngine(std::size_t n_paths, std::size_t n_steps, std::uint64_t seed, bool antithetic)
    : m_n_paths(n_paths), m_n_steps(n_steps), m_seed(seed), m_antithetic(antithetic)
{
    if (n_steps == 0) {
        throw std::invalid_argument("n_steps must be positive");
    }
    if (antithetic && n_paths % 2 != 0) {
        throw std::invalid_argument("n_paths must be even when antithetic is true, got " + std::to_string(n_paths));
    }
    // The standard error needs at least two samples; an antithetic pair is one sample.
    if (n_paths < (antithetic ? 4u : 2u)) {
        throw std::invalid_argument("n_paths is too small, got " + std::to_string(n_paths));
    }
}

MCResult MonteCarloEngine::price(const PathModel& model, const EuropeanOption& option, double spot) const
{
    if (!(spot > 0.0)) {
        throw std::invalid_argument("spot must be positive, got " + std::to_string(spot));
    }

    // ---- Setup ---------------------------------------------------------
    const double T = option.maturity();
    const double dt = T / static_cast<double>(m_n_steps);
    const double discount = std::exp(-model.r() * T);
    const std::size_t n_samples = m_antithetic ? m_n_paths / 2 : m_n_paths;

    RandomSource rng(m_seed);
    std::vector<double> z(model.normals_per_step());       // draws for one step
    std::vector<double> z_neg(model.normals_per_step());   // the same draws, negated

    // Running statistics, so no payoffs are stored.
    double mean = 0.0;
    double sum_sq_dev = 0.0;   // sum of squared deviations from the mean

    // ---- One sample per loop: a path, or an antithetic pair -------------
    for (std::size_t i = 0; i < n_samples; ++i) {
        PathState path = model.initial_state(spot);
        PathState mirror = model.initial_state(spot);

        for (std::size_t s = 0; s < m_n_steps; ++s) {
            for (std::size_t k = 0; k < z.size(); ++k) {
                z[k] = rng.normal();
                z_neg[k] = -z[k];
            }
            // step `path` with z.data().
            // If m_antithetic, also step `mirror` with z_neg.data().
            model.step(path, dt, z.data());
            if (m_antithetic) {
                model.step(mirror, dt, z_neg.data());
            }
        }

        // Sample = payoff of `path`; remember path.log_spot is ln S.
        //         If m_antithetic, sample = average of the two payoffs.
        //         Then multiply by the discount factor.
        double sample = option.payoff(std::exp(path.log_spot));
        if (m_antithetic) {
            sample = 0.5 * (sample + option.payoff(std::exp(mirror.log_spot)));
        }
        sample *= discount;

        // Update the running mean and sum of squares (Welford):
        //   delta      = sample - mean
        //   mean       = mean + delta / (i + 1)
        //   sum_sq_dev = sum_sq_dev + delta * (sample - mean)     <- the NEW mean
        const double delta = sample - mean;
        mean += delta / static_cast<double>(i + 1);
        sum_sq_dev += delta * (sample - mean);   // the NEW mean
    }

    // Variance and standard error (Welford):
    const double variance = sum_sq_dev / static_cast<double>(n_samples - 1);
    const double std_error = std::sqrt(variance / static_cast<double>(n_samples));

    return {mean, std_error, m_n_paths};
}

} // namespace pricer
