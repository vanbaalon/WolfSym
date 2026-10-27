// Python bindings for exact algebraic numbers (python/wolfsymb/algebraic.py): the class AlgNum over cpp/algebraic.
#include <nanobind/nanobind.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

#include "algebraic/algebraic.hpp"

namespace nb = nanobind;
using namespace wolfsymb::algebraic;

void bind_algebraic(nb::module_& m) {
    nb::class_<AlgNum>(m, "AlgNum")
        .def_static("integer", &AlgNum::from_integer)
        .def_static("rational", &AlgNum::from_rational)
        .def_static("imaginary_unit", &AlgNum::imaginary_unit)
        .def_static("root", &AlgNum::from_root, nb::arg("coefficients"), nb::arg("k"))
        .def_static("all_roots", &AlgNum::all_roots, nb::arg("coefficients"))
        .def_static("rational_poly_root", &AlgNum::from_rational_poly_root, nb::arg("coefficients"), nb::arg("k"))
        .def_static("from_cbor", [](nb::bytes b) { return AlgNum::from_cbor(std::string(b.c_str(), b.size())); })
        .def("to_cbor", [](const AlgNum& a) { std::string s = a.to_cbor(); return nb::bytes(s.data(), s.size()); })
        .def("add", &AlgNum::add, nb::arg("other"), nb::arg("degree_limit") = kDefaultDegreeLimit)
        .def("sub", &AlgNum::sub, nb::arg("other"), nb::arg("degree_limit") = kDefaultDegreeLimit)
        .def("mul", &AlgNum::mul, nb::arg("other"), nb::arg("degree_limit") = kDefaultDegreeLimit)
        .def("div", &AlgNum::div, nb::arg("other"), nb::arg("degree_limit") = kDefaultDegreeLimit)
        .def("evaluate_rational_poly", &AlgNum::evaluate_rational_poly)
        .def("neg", &AlgNum::neg)
        .def("inv", &AlgNum::inv)
        .def("conj", &AlgNum::conj)
        .def("re", &AlgNum::re)
        .def("im", &AlgNum::im)
        .def("sqrt", &AlgNum::sqrt)
        .def("pow_integer", &AlgNum::pow_integer)
        .def("pow_rational", &AlgNum::pow_rational)
        .def("is_zero", &AlgNum::is_zero)
        .def("is_rational", &AlgNum::is_rational)
        .def("is_real", &AlgNum::is_real)
        .def("degree", &AlgNum::degree)
        .def("equals", &AlgNum::equals)
        .def("sign", &AlgNum::sign)
        .def("compare_real", &AlgNum::compare_real)
        .def("compare_root_order", &AlgNum::compare_root_order)
        .def("minimal_polynomial", &AlgNum::minimal_polynomial)
        .def("index", &AlgNum::index)
        .def("rational_value", &AlgNum::rational_value)
        .def("enclosure", [](const AlgNum& a, long digits) {
            Enclosure e = a.enclosure(digits);
            return std::make_tuple(e.real, e.imag, e.real_d, e.imag_d, e.radius, true);
        })
        .def("to_facet", &AlgNum::to_facet)
        .def("to_mathematica", &AlgNum::to_mathematica)
        .def("__eq__", &AlgNum::equals)
        .def("__repr__", &AlgNum::to_facet);
    // Pre-warm FLINT/GMP/Arb state (allocator pools, page faults, caches) with one 2000-digit enclosure: the first
    // N[root, 2000] otherwise costs 130 us instead of 40 us (about 0.3 ms at import).
    try {
        AlgNum::from_root({"1", "-1", "0", "0", "0", "1"}, 1).enclosure(2000);
    } catch (...) {
    }
}
