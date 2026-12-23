// pybind11 bindings: everything Python can see from the C++ core is declared here.
#include <pybind11/pybind11.h>

#include "engines/analytic.hpp"
#include "instruments/european.hpp"
#include "models/black_scholes.hpp"
#include "version.hpp"

namespace py = pybind11;

PYBIND11_MODULE(pricer, m)
{
    m.doc() = "C++ option pricing core (pybind11 bindings).";
    m.attr("__version__") = pricer::version;

    // ---- Models --------------------------------------------------------
    // Worked example: a C++ class with a constructor and read-only properties.
    py::class_<pricer::BlackScholes>(m, "BlackScholes")
        .def(py::init<double, double, double>(), py::arg("r"), py::arg("q"), py::arg("sigma"))
        .def_property_readonly("r", &pricer::BlackScholes::r) // Read-only property for r
        .def_property_readonly("q", &pricer::BlackScholes::q) // Read-only property for q
        .def_property_readonly("sigma", &pricer::BlackScholes::sigma); // Read-only property for sigma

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
}
