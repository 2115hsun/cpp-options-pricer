// What an engine needs from a model. An engine depends on these promises,
// never on a specific model, so a new model needs no engine changes.
#pragma once

#include <cstddef>

namespace pricer {

// Where one simulated path is right now.
struct PathState
{
    double log_spot = 0.0;   // ln S
    double variance = 0.0;   // used by Heston; Black-Scholes ignores it
};

// Promise made to the Monte Carlo engine.
class PathModel
{
public:
    virtual ~PathModel() = default;

    // Interest rate, for discounting.
    virtual double r() const = 0;

    // Where a path starts.
    virtual PathState initial_state(double spot) const = 0;

    // How many normal draws one step uses (Black-Scholes 1, Heston 2).
    virtual std::size_t normals_per_step() const = 0;

    // Move the path forward by dt, using the draws z[0], z[1], ...
    virtual void step(PathState& state, double dt, const double* z) const = 0;
};

} // namespace pricer
