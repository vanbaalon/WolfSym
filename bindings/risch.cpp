// Python bindings for the C++ Risch core (cpp/integrate/risch.hpp; core plan wave 10, W10-3).
// python/wolfsymb/risch.py calls these unless WOLFSYMB_PY_REFERENCE=1 selects its Python reference.
#include <Python.h>

#include <optional>

#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include "core/deadline.hpp"
#include "integrate/risch.hpp"

namespace nb = nanobind;
using namespace wolfsymb;

int wolfsymb_display_mode();  // module.cpp: 0 FacetIR surface, 1 Mathematica

namespace {

const char* projection() { return wolfsymb_display_mode() ? "mathematica" : "surface"; }

// Runs fn without the GIL; the Python built-in exceptions of the reference are raised with their classes.
template <class F>
auto run_released(F&& fn) {
    using R = decltype(fn());
    int pyclass = 0;
    std::string msg;
    std::optional<R> out;
    {
        nb::gil_scoped_release release;
        InterruptScope interruptible;
        try {
            out.emplace(fn());
        } catch (const risch::PyValueError& e) {
            pyclass = 1;
            msg = e.what();
        } catch (const risch::PyZeroDivisionError& e) {
            pyclass = 2;
            msg = e.what();
        } catch (const risch::PyInternalError& e) {
            pyclass = 3;
            msg = e.what();
        }
    }
    if (pyclass == 1) throw nb::value_error(msg.c_str());
    if (pyclass == 2) {
        PyErr_SetString(PyExc_ZeroDivisionError, msg.c_str());
        throw nb::python_error();
    }
    if (pyclass == 3) {
        PyErr_SetString(PyExc_RuntimeError, ("risch: " + msg).c_str());
        throw nb::python_error();
    }
    return std::move(*out);
}

}  // namespace

void bind_risch(nb::module_& m) {
    m.def(
        "risch_integrate_core",
        [](const Expr& f, const Expr& x, double seconds) {
            std::string proj = projection();
            risch::RischOutcome r = run_released([&] { return risch::risch_integrate(f, x, seconds, proj); });
            if (r.status == "elementary") return nb::make_tuple(r.status, r.value);
            return nb::make_tuple(r.status, r.text);
        },
        nb::arg("f"), nb::arg("x"), nb::arg("seconds"),
        "The transcendental Risch algorithm (wolfsymb.risch.risch_integrate in C++): (status, value or text).");
    m.def(
        "risch_norman_core",
        [](const Expr& f, const Expr& x, bool special, double seconds, long max_unknowns) -> nb::object {
            std::string proj = projection();
            risch::NormanOutcome r =
                run_released([&] { return risch::risch_norman(f, x, special, seconds, max_unknowns, proj); });
            if (!r.found) return nb::none();
            return nb::make_tuple(r.value, r.has_tan);
        },
        nb::arg("f"), nb::arg("x"), nb::arg("special"), nb::arg("seconds"), nb::arg("max_unknowns"),
        "The Risch-Norman ansatz (wolfsymb.risch.risch_norman in C++, before the real form): (G, has_tan) or None.");
    m.def("risch_hidden_zero_candidates", &risch::has_hidden_zero_candidates, nb::arg("f"), nb::arg("x"),
          "True when f has a sum whose constants may cancel through relations the kernel does not canonicalise.");
    m.def("risch_special_exponent_order", &risch::special_exponent_order, nb::arg("num_keys"), nb::arg("in_num"),
          nb::arg("den_keys"), nb::arg("in_den"), nb::arg("od"));
}
