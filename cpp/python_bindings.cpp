// pybind11 bindings: everything Python can see from the C++ core is declared here.
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>   // converts std::vector to a Python list

#include <cstddef>
#include <cstdint>
#include <vector>

#include "engines/analytic.hpp"
#include "engines/monte_carlo.hpp"
#include "instruments/european.hpp"
#include "models/black_scholes.hpp"
#include "models/heston.hpp"
#include "models/interfaces.hpp"
#include "util/random.hpp"
#include "version.hpp"
#include "util/tridiagonal.hpp"
#include "engines/crank_nicolson.hpp"
#include "engines/drawdown.hpp"

namespace py = pybind11;

PYBIND11_MODULE(pricer, m)
{
    m.doc() = "C++ option pricing core (pybind11 bindings).";
    m.attr("__version__") = pricer::version;

    // ---- Models --------------------------------------------------------
    // Worked example: a C++ class with a constructor and read-only properties.
    py::class_<pricer::PathModel>(m, "PathModel");   // so Python knows BlackScholes is a PathModel
    py::class_<pricer::BlackScholes, pricer::PathModel>(m, "BlackScholes")
        .def(py::init<double, double, double>(), py::arg("r"), py::arg("q"), py::arg("sigma"))
        .def_property_readonly("r", &pricer::BlackScholes::r) // Read-only property for r
        .def_property_readonly("q", &pricer::BlackScholes::q) // Read-only property for q
        .def_property_readonly("sigma", &pricer::BlackScholes::sigma); // Read-only property for sigma

    py::class_<pricer::Heston, pricer::PathModel>(m, "Heston")
        .def(py::init<double, double, double, double, double, double, double>(),
             py::arg("r"), py::arg("q"), py::arg("v0"), py::arg("kappa"),
             py::arg("theta"), py::arg("xi"), py::arg("rho"));

    // ---- Instruments ---------------------------------------------------
    py::enum_<pricer::OptionType>(m, "OptionType")
        .value("CALL", pricer::OptionType::Call)
        .value("PUT", pricer::OptionType::Put);

    py::class_<pricer::EuropeanOption>(m, "EuropeanOption")
        .def(py::init<double, double, pricer::OptionType>(), py::arg("strike"), py::arg("maturity"), py::arg("kind"))
        .def_property_readonly("strike", &pricer::EuropeanOption::strike) // Read-only property for strike
        .def_property_readonly("maturity", &pricer::EuropeanOption::maturity) // Read-only property for maturity
        .def_property_readonly("kind", &pricer::EuropeanOption::kind) // Read-only property for kind
        .def("payoff", &pricer::EuropeanOption::payoff, py::arg("S"));
    //   constructor (strike, maturity, kind), properties strike / maturity / kind,
    //   and .def("payoff", &pricer::EuropeanOption::payoff, py::arg("S"))

    // ---- Engines -------------------------------------------------------
    m.def("analytic_price", &pricer::analytic::price,
          py::arg("model"), py::arg("option"), py::arg("spot"),
          "Black-Scholes closed-form price.");

    m.def("analytic_delta", &pricer::analytic::delta,
          py::arg("model"), py::arg("option"), py::arg("spot"),
          "Black-Scholes closed-form delta.");
    m.def("analytic_gamma", &pricer::analytic::gamma,
          py::arg("model"), py::arg("option"), py::arg("spot"),
          "Black-Scholes closed-form gamma.");

    py::class_<pricer::MCResult>(m, "MCResult")
        .def_readonly("price", &pricer::MCResult::price)
        .def_readonly("std_error", &pricer::MCResult::std_error)
        .def_readonly("n_paths", &pricer::MCResult::n_paths);

    py::class_<pricer::MonteCarloEngine>(m, "MonteCarloEngine")
        .def(py::init<std::size_t, std::size_t, std::uint64_t, bool>(),
             py::arg("n_paths"), py::arg("n_steps") = 1, py::arg("seed") = 0, py::arg("antithetic") = true)
        .def("price", &pricer::MonteCarloEngine::price,
             py::arg("model"), py::arg("option"), py::arg("spot"));

    // ---- Random numbers (exposed so the tests can check them) ----------
    m.def("normal_draws",
          [](std::uint64_t seed, std::size_t n) {
              pricer::RandomSource rng(seed);
              std::vector<double> draws(n);
              for (double& z : draws) z = rng.normal();
              return draws;
          },
          py::arg("seed"), py::arg("n"),
          "n standard normal draws from a given seed.");

    // ---- Tridiagonal solver --------------------------------------------
    m.def("solve_tridiagonal", &pricer::solve_tridiagonal,
          py::arg("lower"), py::arg("diag"), py::arg("upper"), py::arg("rhs"),
          "Solve a tridiagonal system using the Thomas algorithm.");

    // ---- Crank-Nicolson engine -----------------------------------------
    py::class_<pricer::CrankNicolsonEngine>(m, "CrankNicolsonEngine")
        .def(py::init<std::size_t, std::size_t, double, std::size_t>(),
             py::arg("n_space"), py::arg("n_time"), py::arg("width")=5.0, py::arg("rannacher_steps") = 4)
        .def("price", &pricer::CrankNicolsonEngine::price,
             py::arg("model"), py::arg("option"), py::arg("spot"));

    // ---- Drawdown simulation -------------------------------------------
    py::class_<pricer::DrawdownResult>(m, "DrawdownResult")
        .def_readonly("tau", &pricer::DrawdownResult::tau)
        .def_readonly("peak", &pricer::DrawdownResult::peak);

    m.def("adjusted_threshold", &pricer::adjusted_threshold,
          py::arg("d"), py::arg("sigma"), py::arg("dt"),
          "Drawdown trigger corrected for checking only every dt.");

    m.def("simulate_drawdown", &pricer::simulate_drawdown,
          py::arg("model"), py::arg("d"), py::arg("dt"), py::arg("horizon"),
          py::arg("n_paths"), py::arg("seed") = 0,
          "First time ln S falls d below its peak, and that peak, for every path.");
}
