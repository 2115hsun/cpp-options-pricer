// Crank-Nicolson PDE engine. Same steps as pde.py.
#include "engines/crank_nicolson.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "util/tridiagonal.hpp"

namespace pricer {

namespace {   // helpers visible only in this file

// One time step of size h: returns the new values of V on the whole grid.
// lower_edge and upper_edge are the boundary values at the NEW time.
std::vector<double> theta_step(const std::vector<double>& V, double a, double b, double c,
                               double h, double theta, double lower_edge, double upper_edge)
{
    const std::size_t n = V.size()-2;

    // 1. Right-hand side for the linear system
    std::vector<double> rhs(n);
    for (std::size_t i = 0; i < n; ++i) {
        rhs[i] = V[i + 1] + (1 - theta) * h * (a * V[i] + b * V[i + 1] + c * V[i + 2]);
    }

    // 2. Edge values
    rhs[0] += theta * h * a * lower_edge;
    rhs[n - 1] += theta * h * c * upper_edge;

    // 3. The three diagonals of the linear system
    std::vector<double> lower(n), diag(n), upper(n);
    for (std::size_t i = 0; i < n; ++i) {
        lower[i] = -theta * h * a;
        diag[i] = 1 - theta * h * b;
        upper[i] = -theta * h * c;
    }

    // 4. Solve the linear system
    std::vector<double> new_V_inner = solve_tridiagonal(lower, diag, upper, rhs);

    // 5. Construct the new V including the boundaries
    std::vector<double> new_V(V.size());
    new_V[0] = lower_edge;
    for (std::size_t i = 0; i < n; ++i) {
        new_V[i + 1] = new_V_inner[i];
    }
    new_V[n + 1] = upper_edge;

    return new_V;
}

} // namespace

CrankNicolsonEngine::CrankNicolsonEngine(std::size_t n_space, std::size_t n_time, double width, std::size_t rannacher_steps)
    : m_n_space(n_space), m_n_time(n_time), m_width(width), m_rannacher_steps(rannacher_steps) // Same checks as python 
{
    if (n_time == 0) {
        throw std::invalid_argument("Number of time steps must be positive, got " + std::to_string(n_time));
    }
    if (n_space == 0 || n_space % 2 != 0) {
        throw std::invalid_argument("Number of space steps must be positive and even, got " + std::to_string(n_space));
    }
    if (!(width > 0)) {
        throw std::invalid_argument("Width must be positive, got " + std::to_string(width));
    }
    if (rannacher_steps % 2 != 0) {
        throw std::invalid_argument("Number of Rannacher steps must be even, got " + std::to_string(rannacher_steps));
    }
    if (n_time < 0.5 * rannacher_steps) {
        throw std::invalid_argument("Number of time steps must be at least half the number of Rannacher steps, got " + std::to_string(n_time));
    }

}

double CrankNicolsonEngine::price(const BlackScholes& model, const EuropeanOption& option, double spot) const
{
    if (!(spot > 0)) {
        throw std::invalid_argument("Spot must be positive, got " + std::to_string(spot));
    }
    // Define every parameters
    const double K = option.strike();
    const double T = option.maturity();
    const double r = model.r();
    const double q = model.q();
    const double sigma = model.sigma();
    const double nu = r - q - 0.5 * sigma * sigma;
    const double L = m_width * sigma * std:: sqrt(T) + std::abs(nu) * T;

    //  1. Grid in log-price, centered on ln(spot)
    const double log_spot = std::log(spot);
    const double dX = 2 * L / m_n_space;
    std::vector<double> x(m_n_space + 1);
    for (std::size_t i = 0; i <= m_n_space; ++i) {
        x[i] = log_spot - L + i * dX;
    }

    //  2. Put payoff on the grid
    std::vector<double> V(m_n_space + 1);
    for (std::size_t i = 0; i <= m_n_space; ++i) {
        V[i] = std::max(K - std::exp(x[i]), 0.0);
    }

    //  3. Coefficients a, b, c
    const double dt = T / m_n_time;
    const double a = (sigma * sigma) / (2 * dX * dX) - nu / (2 * dX);
    const double b = -(sigma * sigma) / (dX * dX) - r;
    const double c = (sigma * sigma) / (2 * dX * dX) + nu / (2 * dX);
    

    //  4. March in time: Rannacher half-steps, then Crank-Nicolson
    const double S_min = std::exp(x.front());
    double tau = 0.0;
    for (std::size_t s = 0; s < m_rannacher_steps; ++s) {
        tau += dt / 2;
        const double lower_edge = K * std::exp(-model.r() * tau) - S_min * std::exp(-model.q() * tau);
        V = theta_step(V, a, b, c, dt / 2, 1.0, lower_edge, 0.0); 
    }

    for (std::size_t t = m_rannacher_steps / 2; t < m_n_time; ++t) {
        tau += dt;
        const double lower_edge = K * std::exp(-model.r() * tau) - S_min * std::exp(-model.q() * tau);
        V = theta_step(V, a, b, c, dt, 0.5, lower_edge, 0.0);

    }
    //  5. Read the center node; use parity for a call
    const std::size_t center = m_n_space / 2;
    const double put = V[center];
    if (option.kind() == OptionType::Put) {
        return put;
    } else if (option.kind() == OptionType::Call) {
        return put + spot * std::exp(-q * T) - K * std::exp(-r * T);
    } else {
        throw std::invalid_argument("Unknown option type");
    }
}

} // namespace pricer
