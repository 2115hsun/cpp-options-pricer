// Drawdown simulation, one path at a time.
#include "engines/drawdown.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "util/random.hpp"

namespace pricer {

double adjusted_threshold(double d, double sigma, double dt)
{

    return d - 2 * kBeta * sigma * std::sqrt(dt);
}

DrawdownResult simulate_drawdown(const PathModel& model, double d, double dt, double horizon,
                                 std::size_t n_paths, std::uint64_t seed)
{
    // Check the inputs
    if (!(d > 0.0)) {
        throw std::invalid_argument("d must be positive");
    }
    if (!(dt > 0.0)) {
        throw std::invalid_argument("dt must be positive");
    }
    if (!(horizon > 0.0)) {
        throw std::invalid_argument("horizon must be positive");
    }
    if ((n_paths == 0)) {
        throw std::invalid_argument("n_paths must be non-zero");
    }

    // Setup
    std::size_t n_steps = static_cast<std::size_t>(std::llround(horizon / dt)); // number of steps in the simulation
    RandomSource rng(seed); // random number generator for the simulation
    std::vector<double> z(model.normals_per_step());       // draws for one step

    // Loop over paths
    DrawdownResult result;
    result.tau.assign(n_paths, std::numeric_limits<double>::infinity());
    result.peak.assign(n_paths, std::numeric_limits<double>::quiet_NaN());

    for (std::size_t i = 0; i < n_paths; ++i) {
        PathState state(model.initial_state(1.0)); // initial state for this path
        double running_max = state.log_spot; // initialize the running maximum for this path

        for (std::size_t j = 1; j <= n_steps; ++j) { // counter should start at 1, by the time we check the path has already taken one step
            for (std::size_t k = 0; k < z.size(); ++k) {
            z[k] = rng.normal();
            }

            model.step(state, dt, z.data()); // advance the state by one step using the generated draws
            if (state.log_spot > running_max) {
                running_max = state.log_spot;
            }
            if (running_max - state.log_spot >= d) {
                result.tau[i] = static_cast<double>(j) * dt;
                result.peak[i] = running_max;
                break;
            }
        }
    }


    return result;

}

} // namespace pricer
