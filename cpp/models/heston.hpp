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

    }

    double r() const override
    {

    }

    PathState initial_state(double spot) const override
    {

    }

    std::size_t normals_per_step() const override
    {

    }

    void step(PathState& state, double dt, const double* z) const override
    {

    }

private:

};

} // namespace pricer
