// Python bindings of the C++ Gruntz limit driver (cpp/series/gruntz, core plan wave 10, W10-4). wolfsymb.gruntz calls
// these behind a switch (wolfsymb.gruntz_native; WOLFSYMB_PY_REFERENCE=1 selects the Python reference). The hooks
// are Python callables for the decisions that stay in Python (zero test, equivalent, complex-valued limits).
#include <optional>
#include <string>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

#include "core/deadline.hpp"
#include "core/error.hpp"
#include "series/gruntz.hpp"

namespace nb = nanobind;
using namespace wolfsymb;

namespace {

// wolfsymb.gruntz._Fail and wolfsymb.errors.WolfSymbError (never released, like the hooks).
nb::object* g_fail_cls = nullptr;
nb::object* g_error_cls = nullptr;

// A Python exception raised by a hook, as the C++ exception the ported code expects: _Fail -> GruntzFail; a
// WolfSymbError keeps its class name and code; plain ArithmeticError / ValueError / TypeError / RecursionError become
// errors of those names (the ported code catches by class name, as the reference); anything else propagates as is.
[[noreturn]] void translate(nb::python_error& e) {
    nb::handle v = e.value();
    std::string msg = nb::cast<std::string>(nb::str(v));
    if (g_fail_cls && nb::isinstance(v, *g_fail_cls)) throw gruntz::GruntzFail(msg);
    std::string cls = nb::cast<std::string>(nb::handle(v.type()).attr("__name__"));
    if (g_error_cls && nb::isinstance(v, *g_error_cls)) {
        std::string code = "E_PYTHON";
        if (nb::hasattr(v, "code")) {
            nb::object c = v.attr("code");
            if (nb::isinstance<nb::str>(c)) code = nb::cast<std::string>(c);
        }
        throw Error(cls, code, msg);
    }
    auto builtin_exc = [](const char* name) { return nb::module_::import_("builtins").attr(name); };
    if (nb::isinstance(v, builtin_exc("RecursionError"))) throw Error("RecursionError", "E_PYTHON", msg);
    if (nb::isinstance(v, builtin_exc("ArithmeticError"))) throw Error("ArithmeticError", "E_PYTHON", msg);
    if (nb::isinstance(v, builtin_exc("ValueError"))) throw Error("ValueError", "E_PYTHON", msg);
    if (nb::isinstance(v, builtin_exc("TypeError"))) throw Error("TypeError", "E_PYTHON", msg);
    throw;
}

std::optional<bool> tri(nb::handle r) {
    if (r.is_none()) return std::nullopt;
    return nb::cast<bool>(r);
}

LimitResult from_pair(nb::handle h) {
    nb::tuple t = nb::cast<nb::tuple>(h);
    std::string k = nb::cast<std::string>(t[0]);
    LimitResult r;
    if (k == "finite") r.kind = LimitKind::Finite, r.value = nb::cast<Expr>(t[1]);
    else if (k == "+oo") r.kind = LimitKind::PlusInfinity;
    else if (k == "-oo") r.kind = LimitKind::MinusInfinity;
    else if (k == "zoo") r.kind = LimitKind::ComplexInfinity;
    else if (k == "indeterminate") r.kind = LimitKind::Indeterminate;
    else if (k == "directed") r.kind = LimitKind::DirectedInfinity, r.value = nb::cast<Expr>(t[1]);
    else r.kind = LimitKind::Unknown;
    return r;
}

nb::object to_pair(const LimitResult& r) {
    static const char* names[] = {"finite", "+oo", "-oo", "zoo", "indeterminate", "unknown", "directed"};
    nb::object value =
        (r.kind == LimitKind::Finite || r.kind == LimitKind::DirectedInfinity) ? nb::cast(r.value) : nb::none();
    return nb::make_tuple(names[(int)r.kind], value);
}

}  // namespace

void bind_gruntz(nb::module_& m) {
    // set_hooks(zero_test, is_zero, equivalent, complex_limit, full_limit, fail_class, error_class): zero_test(e) and
    // equivalent(a, b) return True/False/None, is_zero(e) a bool, complex_limit(e, x) and full_limit(e, x) a pair
    // (kind, value) as _core.limit returns it ("fail" or a raised _Fail: undecided).
    m.def("gruntz_set_hooks", [](nb::object zero_test, nb::object is_zero, nb::object equivalent, nb::object complex_limit,
                                 nb::object full_limit, nb::object fail_cls, nb::object error_cls) {
        // Kept for the life of the process (the hooks may outlive the module's teardown order).
        auto keep = [](nb::object o) { return new nb::object(std::move(o)); };
        nb::object* zt = keep(zero_test);
        nb::object* iz = keep(is_zero);
        nb::object* eq = keep(equivalent);
        nb::object* cl = keep(complex_limit);
        nb::object* fl = keep(full_limit);
        g_fail_cls = keep(fail_cls);
        g_error_cls = keep(error_cls);
        gruntz::Hooks h;
        h.zero_test = [zt](const Expr& e) -> std::optional<bool> {
            nb::gil_scoped_acquire gil;
            try {
                return tri((*zt)(e));
            } catch (nb::python_error& ex) {
                translate(ex);
            }
        };
        h.is_zero = [iz](const Expr& e) -> bool {
            nb::gil_scoped_acquire gil;
            try {
                return nb::cast<bool>((*iz)(e));
            } catch (nb::python_error& ex) {
                translate(ex);
            }
        };
        h.equivalent = [eq](const Expr& a, const Expr& b) -> std::optional<bool> {
            nb::gil_scoped_acquire gil;
            try {
                return tri((*eq)(a, b));
            } catch (nb::python_error& ex) {
                translate(ex);
            }
        };
        h.complex_limit = [cl](const Expr& e, const Expr& x) -> LimitResult {
            nb::gil_scoped_acquire gil;
            nb::object r;
            try {
                r = (*cl)(e, x);
            } catch (nb::python_error& ex) {
                translate(ex);
            }
            nb::tuple t = nb::cast<nb::tuple>(r);
            if (nb::cast<std::string>(t[0]) == "fail") throw gruntz::GruntzFail("complex limit undecided");
            return from_pair(r);
        };
        h.full_limit = [fl](const Expr& e, const Expr& x) -> LimitResult {
            nb::gil_scoped_acquire gil;
            try {
                return from_pair((*fl)(e, x));
            } catch (nb::python_error& ex) {
                translate(ex);
            }
        };
        gruntz::set_hooks(std::move(h));
    });
    m.def("gruntz_hooks_ready", &gruntz::hooks_ready);
    // gruntz._one: the limit at x -> +oo by Gruntz's algorithm, then limitprep's rewrites; (kind, value).
    m.def("gruntz_one", [](const Expr& e, const Expr& x) {
        LimitResult r;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            r = gruntz::limit_at_infinity(e, x);
        }
        return to_pair(r);
    });
    // gruntz.gruntz_asymptotic: list of terms or None.
    m.def("gruntz_asymptotic", [](const Expr& e, const Expr& x, long n) {
        std::optional<std::vector<Expr>> r;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            r = gruntz::asymptotic_terms(e, x, n);
        }
        return r;
    });
    m.def("gruntz_stats", []() {
        gruntz::Stats& s = gruntz::stats();
        return nb::make_tuple(s.zero_test_calls, s.is_zero_calls, s.equivalent_calls, s.complex_calls,
                              s.full_limit_calls);
    });
    m.def("gruntz_stats_reset", []() { gruntz::stats() = gruntz::Stats{}; });
}
