// pybind11 bindings: everything Python can see from the C++ core is declared here.
#include <pybind11/pybind11.h>

#include "pricer/version.hpp"

namespace py = pybind11;

PYBIND11_MODULE(pricer, m)
{
    m.doc() = "C++ option pricing core (pybind11 bindings).";
    m.attr("__version__") = pricer::version;

    // Toolchain check for Phase 0. Removed once real engines are bound.
    m.def("add", [](double a, double b) { return a + b; },
          py::arg("a"), py::arg("b"),
          "Add two numbers. Used only to confirm the build works.");
}
