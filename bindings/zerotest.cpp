// Python bindings of the zero-test / sign-oracle library (cpp/zerotest, core plan wave 10, W10-2). The Python modules
// zerotest.py, trig.py, assumptions.py and simpsearch.py call these behind a switch (wolfsymb._native; the environment
// variable WOLFSYMB_PY_REFERENCE=1 selects the Python reference). ZtFallback means "run the Python reference".
#include <cmath>
#include <limits>
#include <optional>
#include <string>
#include <tuple>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

#include "zerotest/cancel.hpp"
#include "zerotest/facts.hpp"
#include "zerotest/trig_identity.hpp"
#include "zerotest/zerotest.hpp"

namespace nb = nanobind;
using namespace wolfsymb;
using namespace wolfsymb::zt;

namespace {

nb::object tri(Tri t) {
    if (t == Tri::None) return nb::none();
    return nb::bool_(t == Tri::True);
}

double seconds_of(std::optional<double> s) { return s ? *s : std::numeric_limits<double>::quiet_NaN(); }

nb::object fraction_cls() {
    static nb::object cls = nb::module_::import_("fractions").attr("Fraction");
    return cls;
}

nb::object py_int(const fmpz_t z) {
    char* s = fmpz_get_str(nullptr, 10, z);
    nb::object v = nb::steal(PyLong_FromString(s, nullptr, 10));
    flint_free(s);
    return v;
}

nb::object ext_to_py(const ExtQ& x) {
    switch (x.k) {
        case ExtQ::PInf: return nb::float_(INFINITY);
        case ExtQ::NInf: return nb::float_(-INFINITY);
        case ExtQ::NaN: return nb::float_(NAN);
        default: break;
    }
    const fmpq* q = x.q.re();
    if (x.pyint) return py_int(fmpq_numref(q));
    return fraction_cls()(py_int(fmpq_numref(q)), py_int(fmpq_denref(q)));
}

Num num_from_py_int(nb::handle h) { return Num::from_string(nb::cast<std::string>(nb::str(h))); }

ExtQ ext_from_py(nb::handle h) {
    if (PyFloat_Check(h.ptr())) {
        double v = PyFloat_AsDouble(h.ptr());
        if (v == INFINITY) return ExtQ::inf(true);
        if (v == -INFINITY) return ExtQ::inf(false);
        throw Fallback("a finite float in a fact");
    }
    if (PyBool_Check(h.ptr())) throw Fallback("a bool in a fact");
    if (PyLong_Check(h.ptr())) return ExtQ::fin(num_from_py_int(h), true);
    Num p = num_from_py_int(h.attr("numerator")), q = num_from_py_int(h.attr("denominator"));
    return ExtQ::fin(p / q, false);
}

Num rational_from_py(nb::handle h) {
    if (PyLong_Check(h.ptr())) return num_from_py_int(h);
    return num_from_py_int(h.attr("numerator")) / num_from_py_int(h.attr("denominator"));
}

void need_default(const Expr& e) {
    if (e.ctx() != Context::default_context()) throw Fallback("context");
}

}  // namespace

void bind_zerotest(nb::module_& m) {
    nb::exception<Fallback>(m, "ZtFallback");

    // ---------------------------------------------------------------- zero tests
    m.def("zt_zero_test", [](const Expr& e, std::optional<double> seconds) {
        ZeroVerdict v = zero_test(e, seconds_of(seconds));
        return std::make_pair(tri(v.value), v.rung);
    }, nb::arg("expr"), nb::arg("seconds").none());
    m.def("zt_proved_zero", [](const Expr& e, std::optional<double> seconds) {
        need_default(e);
        return proved_zero(e, seconds_of(seconds));
    }, nb::arg("expr"), nb::arg("seconds").none());
    m.def("zt_point_nonzero", [](const Expr& e) { return point_nonzero(e); });
    m.def("zt_point_nonconstant", [](const Expr& e) { return point_nonconstant(e); });
    m.def("zt_clear_caches", &clear_caches);
    m.def("zt_equivalent_zero", [](const Expr& d) {
        need_default(d);
        ZeroVerdict v = equivalent_zero(d);
        return std::make_pair(tri(v.value), v.rung);
    });
    m.def("zt_pyrandom", [](uint64_t seed, const std::vector<std::pair<long, long>>& ranges) {
        PyRandom r(seed);
        std::vector<long> out;
        for (auto& [a, b] : ranges) out.push_back(r.randint(a, b));
        return out;
    });

    // ---------------------------------------------------------------- trigonometric identities
    m.def("zt_trig_identity", [](const Expr& d) { return tri(trig_identity(d)); });
    m.def("zt_fourier_constant", [](const Expr& e) -> nb::object {
        need_default(e);
        FourierConstant f = fourier_constant_core(e);
        return nb::make_tuple(f.kind, f.value ? nb::cast(f.value) : nb::none());
    });
    m.def("zt_constant_value", [](const Expr& e) -> std::optional<Expr> {
        Expr v = constant_value(e);
        if (!v) return std::nullopt;
        return v;
    });
    m.def("zt_exp_variables", [](const Expr& e) -> nb::object {
        need_default(e);
        Expr z;
        long L = 0;
        Expr r = exp_variables(e, &z, &L);
        return nb::make_tuple(r ? nb::cast(r) : nb::none(), z ? nb::cast(z) : nb::none(), L);
    });

    // ---------------------------------------------------------------- the sign / interval oracle
    nb::class_<Facts>(m, "ZtFacts")
        .def("__init__", [](Facts* self, const std::vector<Expr>& predicates, const std::vector<Expr>& residual,
                            nb::list table) {
            new (self) Facts();
            for (auto& p : predicates) need_default(p);
            for (auto& p : residual) need_default(p);
            self->predicates = predicates;
            self->residual = residual;
            for (nb::handle row : table) {
                nb::tuple t = nb::cast<nb::tuple>(row);
                Expr s = nb::cast<Expr>(t[0]);
                need_default(s);
                Fact f;
                f.real = nb::cast<bool>(t[1]);
                f.integer = nb::cast<bool>(t[2]);
                f.lo = ext_from_py(t[3]);
                f.hi = ext_from_py(t[4]);
                f.lo_closed = nb::cast<bool>(t[5]);
                f.hi_closed = nb::cast<bool>(t[6]);
                for (nb::handle x : nb::cast<nb::list>(t[7])) f.excluded.push_back(rational_from_py(x));
                self->table[s] = f;
            }
        })
        .def("ask", [](const Facts& f, const Expr& p) {
            need_default(p);
            return tri(f.ask(p));
        })
        .def("real", [](const Facts& f, const Expr& e) {
            need_default(e);
            return f.real(e);
        })
        .def("interval", [](const Facts& f, const Expr& e) -> nb::object {
            need_default(e);
            auto r = f.interval(e);
            if (!r) return nb::none();
            return nb::make_tuple(ext_to_py(r->lo), ext_to_py(r->hi), nb::bool_(r->lc), nb::bool_(r->hc));
        })
        .def("sign", [](const Facts& f, const Expr& e, int depth) -> nb::object {
            need_default(e);
            const char* s = sign_name(f.sign(e, depth));
            return s ? nb::object(nb::str(s)) : nb::object(nb::none());
        }, nb::arg("expr"), nb::arg("depth") = 0)
        .def("holds", [](const Facts& f, const Expr& p) {
            need_default(p);
            return f.holds(p);
        })
        .def("search_sign", [](const Facts& f, const Expr& e) -> nb::object {
            need_default(e);
            int s = search_sign(e, f);
            return s == kSignNone ? nb::object(nb::none()) : nb::object(nb::int_(s));
        });

    // ---------------------------------------------------------------- simpsearch.cancel_sums
    m.def(
        "zt_cancel_sums",
        [](const Expr& e, const Facts& facts, int subset, int max_tests, double seconds_left, nb::dict signs,
           nb::callable forms) {
            CancelHooks hooks;
            hooks.sign_get = [&](const Expr& t, int& out) {
                nb::object key = nb::cast(t);
                PyObject* v = PyDict_GetItemWithError(signs.ptr(), key.ptr());
                if (!v) {
                    if (PyErr_Occurred()) throw nb::python_error();
                    return false;
                }
                if (v == Py_None) out = kSignNone;
                else out = (int)nb::cast<long>(nb::handle(v));
                return true;
            };
            hooks.sign_set = [&](const Expr& t, int v) {
                nb::object key = nb::cast(t);
                nb::object val = v == kSignNone ? nb::object(nb::none()) : nb::object(nb::int_(v));
                if (PyDict_SetItem(signs.ptr(), key.ptr(), val.ptr()) != 0) throw nb::python_error();
            };
            hooks.forms = [&](const Expr& d) -> Expr {
                nb::object r = forms(d);
                if (r.is_none()) return Expr();
                return nb::cast<Expr>(r);
            };
            CancelLimits lim;
            lim.subset = subset;
            lim.max_tests = max_tests;
            lim.seconds_left = seconds_left;
            return cancel_sums(e, facts, lim, hooks);
        },
        nb::arg("expr"), nb::arg("facts"), nb::arg("subset"), nb::arg("max_tests"), nb::arg("seconds_left"),
        nb::arg("signs"), nb::arg("forms"));
}
