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
        .def_property_readonly("r", &pricer::BlackScholes::r)
        .def_property_readonly("q", &pricer::BlackScholes::q)
        .def_property_readonly("sigma", &pricer::BlackScholes::sigma);

    // ---- Instruments ---------------------------------------------------
    py::enum_<pricer::OptionType>(m, "OptionType")
        .value("CALL", pricer::OptionType::Call)
        .value("PUT", pricer::OptionType::Put);

    // TODO: bind EuropeanOption the same way as BlackScholes above:
    //   constructor (strike, maturity, kind), properties strike / maturity / kind,
    //   and .def("payoff", &pricer::EuropeanOption::payoff, py::arg("S"))

    // ---- Engines -------------------------------------------------------
    // Worked example: a free function.
    m.def("analytic_price", &pricer::analytic::price,
          py::arg("model"), py::arg("option"), py::arg("spot"),
          "Black-Scholes closed-form price.");

    // TODO: analytic_delta and analytic_gamma the same way.
}
