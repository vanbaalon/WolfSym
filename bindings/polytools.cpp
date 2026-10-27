// Python bindings for the polynomial toolkit kernels (cpp/poly/polytools).
#include <nanobind/nanobind.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

#include "core/deadline.hpp"
#include "expr/expr.hpp"
#include "poly/polytools.hpp"

namespace nb = nanobind;
using namespace wolfsymb;

void bind_polytools(nb::module_& m) {
    using Release = nb::call_guard<InterruptScope, nb::gil_scoped_release>;
    m.def("factor_square_free_q", [](const Expr& e) {
        SquareFree r;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            r = factor_square_free(e);
        }
        return std::make_pair(r.constant, r.factors);
    });
    m.def("polynomial_reduce", &polynomial_reduce, nb::arg("f"), nb::arg("polys"), nb::arg("gens"), nb::arg("order"),
          Release());
    m.def("polynomial_divrem_q", &polynomial_divrem_q, nb::arg("p"), nb::arg("q"), nb::arg("x"), Release());
    m.def("lcm_poly_q", &lcm_poly_q, nb::arg("a"), nb::arg("b"), Release());
    m.def("interpolate_q", &interpolate_q, nb::arg("xs"), nb::arg("ys"), nb::arg("x"), Release());
    m.def("decompose_q", &decompose_q, nb::arg("f"), nb::arg("x"), Release());
    m.def("root_intervals_q", &root_intervals_q, nb::arg("p"), nb::arg("x"), nb::arg("width"), Release());
    m.def("real_root_intervals", &real_root_intervals, nb::arg("coeffs"), Release());
}
