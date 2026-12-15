// Python bindings (nanobind). The public API lives in python/wolfsymb/api.py;
// this module exposes the kernel objects and operations it builds on.
#include <algorithm>
#include <atomic>
#include <cstdlib>
#include <cstring>

#include <nanobind/nanobind.h>
#include "core/cite.hpp"
#include <nanobind/stl/map.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

#include <thread>

#include "core/threads.hpp"
#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "core/deadline.hpp"
#include "io/cbor.hpp"
#include "tools/simplify.hpp"
#include "tools/tools.hpp"
#include "tools/trig.hpp"
#include "tools/warmup.hpp"
#include "tensor/canon.hpp"
#include "io/kernel.hpp"
#include "io/series_io.hpp"
#include "series/series.hpp"

#ifdef WOLFSYMB_WITH_NEURAL
#include "neural/bind.hpp"
#endif
#include "io/lower.hpp"
#include "numeric/eval.hpp"
#include "poly/poly.hpp"
#include "stream/terms.hpp"
#include "dirac/trace.hpp"
#include "manybody/wick.hpp"
#include "core/progress.hpp"
#include "integrate/rational.hpp"
#include "holonomic/sources.hpp"  // HG3 holonomic continuation
#include "holonomic/pfaffian.hpp"  // HG5 Pfaffian transport, Horn sums
#include "hypergeom/derivative.hpp"  // HG4 parameter series
#include "hypergeom/appell.hpp"  // Appell heads: the numeric hook
#include "hypergeom/fast.hpp"  // HG6 fast double-precision path
#include <nanobind/ndarray.h>

namespace nb = nanobind;
using namespace wolfsymb;

void bind_algebra(nb::module_& m);  // bindings/algebra.cpp
void bind_polylog(nb::module_& m);  // bindings/polylog.cpp
void bind_polytools(nb::module_& m);  // bindings/polytools.cpp
void bind_rewrite(nb::module_& m);  // bindings/rewrite.cpp
void bind_numbertheory(nb::module_& m);  // bindings/numbertheory.cpp
void bind_algebraic(nb::module_& m);  // bindings/algebraic.cpp
void bind_numberfield(nb::module_& m);  // bindings/numberfield.cpp
void bind_numeric_spectra(nb::module_& m);
void bind_numeric_linear(nb::module_& m);
void bind_numeric_roots(nb::module_& m);
void bind_numeric_interpolation(nb::module_& m);
void bind_lambertw(nb::module_& m);  // bindings/lambertw.cpp
void bind_calcium(nb::module_& m);  // bindings/calcium.cpp
void bind_cad(nb::module_& m);  // bindings/cad.cpp
void bind_gruntz(nb::module_& m);  // bindings/gruntz.cpp
void bind_risch(nb::module_& m);  // bindings/risch.cpp
void bind_zerotest(nb::module_& m);  // bindings/zerotest.cpp
void bind_simplify_pipeline(nb::module_& m);  // bindings/simplify_pipeline.cpp
void bind_eta_packet(nb::module_& m);  // bindings/eta_packet.cpp
void bind_hep(nb::module_& m);  // bindings/hep.cpp
void bind_modular(nb::module_& m);  // bindings/modular.cpp
void bind_dataio(nb::module_& m);  // bindings/dataio.cpp: JSON, JSON Lines, CBOR, MessagePack
int wolfsymb_display_mode();

namespace {

using Release = nb::call_guard<InterruptScope, nb::gil_scoped_release>;

Context* default_ctx() { return Context::default_context(); }

// Display syntax for repr/str: presentation only, never part of identity.
std::atomic<int> g_display{0};  // 0: FacetIR surface, 1: Mathematica InputForm

std::string display(const Expr& e) { return print_text(e, g_display.load() ? "mathematica" : "surface"); }
Expr need(nb::handle h, Context* ctx);

std::string display_series(const SeriesResult& s) { return print_series(s, g_display.load() ? "mathematica" : "surface"); }

nb::object fraction_of(long p, long q) {
    return nb::module_::import_("fractions").attr("Fraction")(p, q);
}

nb::object limit_to_python(const LimitResult& r) {
    static const char* names[] = {"finite", "+oo", "-oo", "zoo", "indeterminate", "unknown", "directed"};
    nb::object value = (r.kind == LimitKind::Finite || r.kind == LimitKind::DirectedInfinity) ? nb::cast(r.value) : nb::none();
    return nb::make_tuple(names[(int)r.kind], value);
}

Num num_from_python(nb::handle h) {
    Expr e = need(h, default_ctx());
    if (!is_number(e) || !num_of(e).is_real()) throw nb::type_error("expected a rational number");
    return num_of(e);
}

nb::object run_to_python(const RunResult& r) {
    switch (r.kind) {
        case RunResult::Kind::Expression: return nb::make_tuple("expression", r.expr);
        case RunResult::Kind::Series: return nb::make_tuple("series", r.series);
        case RunResult::Kind::Limit: return nb::make_tuple("limit", limit_to_python(r.limit));
        case RunResult::Kind::Numeric:
            return nb::make_tuple("numeric", nb::make_tuple(r.numeric.real, r.numeric.imag, r.numeric.real_d,
                                                           r.numeric.imag_d, r.numeric.radius, r.numeric.certified));
    }
    return nb::none();
}

// Python scalar -> Expr in `ctx`. Floats and complex numbers are rejected
// (PLAN-V4 §3.7); unknown types yield nullopt so operators can return
// NotImplemented.
std::optional<Expr> coerce(nb::handle h, Context* ctx) {
    if (nb::isinstance<Expr>(h)) return nb::cast<Expr>(h);
    if (PyBool_Check(h.ptr())) throw ExactnessError("booleans are not numbers in WolfSymb");
    if (PyLong_Check(h.ptr())) {
        int overflow = 0;
        long long v = PyLong_AsLongLongAndOverflow(h.ptr(), &overflow);
        if (!overflow) return number(ctx, Num((long)v));
        return number(ctx, Num::from_string(nb::cast<std::string>(nb::str(h))));
    }
    if (PyFloat_Check(h.ptr()) || PyComplex_Check(h.ptr()))
        throw ExactnessError("Python floats and complex numbers are not converted to exact numbers; "
                             "use rational(p, q) or I");
    nb::object fractions = nb::module_::import_("fractions");
    if (nb::isinstance(h, fractions.attr("Fraction"))) {
        Expr p = *coerce(h.attr("numerator"), ctx);
        Expr q = *coerce(h.attr("denominator"), ctx);
        return div(p, q);
    }
    return std::nullopt;
}

Expr need(nb::handle h, Context* ctx) {
    auto e = coerce(h, ctx);
    if (!e) throw nb::type_error("expected a WolfSymb expression or an exact Python number");
    return *e;
}

template <class F>
nb::object binop(const Expr& self, nb::handle other, F f) {
    auto o = coerce(other, self.ctx());
    if (!o) return nb::borrow(Py_NotImplemented);
    return nb::cast(f(self, *o));
}

std::string kind_name(Kind k) {
    switch (k) {
        case Kind::Number: return "number";
        case Kind::Constant: return "constant";
        case Kind::Symbol: return "symbol";
        case Kind::Call: return "call";
        case Kind::Pow: return "pow";
        case Kind::Mul: return "mul";
        case Kind::Add: return "add";
        default: return "reserved";
    }
}

// SymPy-like argument view: sums list their terms (with coefficients) and
// constant, products their coefficient and factors.
std::vector<Expr> args_of(const Expr& e) {
    Context* c = e.ctx();
    switch (e.kind()) {
        case Kind::Add: {
            auto& a = as<AddNode>(e);
            std::vector<Expr> r;
            if (!a.constant.is_zero()) r.push_back(number(c, a.constant));
            for (size_t i = 0; i < a.terms.size(); ++i) r.push_back(scale(a.coeffs[i], a.terms[i]));
            return r;
        }
        case Kind::Mul: {
            auto& m = as<MulNode>(e);
            std::vector<Expr> r;
            if (!m.coeff.is_one()) r.push_back(number(c, m.coeff));
            r.insert(r.end(), m.factors.begin(), m.factors.end());
            return r;
        }
        default:
            return children(e);
    }
}

nb::object number_to_python(const Expr& e) {
    if (!is_number(e)) throw nb::type_error("not a number");
    const Num& v = num_of(e);
    if (!v.is_real()) throw nb::type_error("not a real number");
    nb::object py_int = nb::module_::import_("builtins").attr("int");
    char* n = fmpz_get_str(nullptr, 10, fmpq_numref(v.re()));
    char* d = fmpz_get_str(nullptr, 10, fmpq_denref(v.re()));
    nb::object num = py_int(nb::str(n)), den = py_int(nb::str(d));
    flint_free(n);
    flint_free(d);
    if (v.is_integer()) return num;
    return nb::module_::import_("fractions").attr("Fraction")(num, den);
}

// simplify actions cross the boundary as dicts:
// {"path", "op", "indices", "inner_op", "var" (Expr or None), "prior"}.
nb::dict action_to_py(const Action& a) {
    nb::dict d;
    d["path"] = a.path;
    d["op"] = a.op;
    d["indices"] = a.indices;
    d["inner_op"] = a.inner_op;
    d["var"] = a.var ? nb::cast(a.var) : nb::none();
    d["prior"] = a.prior;
    return d;
}

Action action_from_py(nb::handle h) {
    nb::dict d = nb::cast<nb::dict>(h);
    Action a;
    a.op = nb::cast<std::string>(d["op"]);
    if (d.contains("path")) a.path = nb::cast<std::vector<int>>(d["path"]);
    if (d.contains("indices")) a.indices = nb::cast<std::vector<int>>(d["indices"]);
    if (d.contains("inner_op")) a.inner_op = nb::cast<std::string>(d["inner_op"]);
    if (d.contains("var") && !d["var"].is_none()) a.var = nb::cast<Expr>(d["var"]);
    if (d.contains("prior")) a.prior = nb::cast<double>(d["prior"]);
    return a;
}

nb::list placed_to_python(const tensor::TermResult& r) {
    nb::list placed;
    for (const auto& p : r.placed) {
        nb::list slots;
        for (const auto& s : p.slot) slots.append(nb::make_tuple(s[0], s[1], s[2]));
        placed.append(nb::make_tuple(p.factor, nb::tuple(nb::cast(p.perm)), slots));
    }
    return placed;
}

}  // namespace

int wolfsymb_display_mode() { return g_display.load(); }

NB_MODULE(_core, m) {
    m.doc() = "WolfSymb kernel (C++20, FLINT)";
    // Module-level constants (I, pi, ...) legitimately outlive interpreter
    // teardown; nanobind's leak report would be noise.
    nb::set_leak_warnings(false);

    // Multithreaded by default (results do not depend on the thread count).
    {
        unsigned hw = std::thread::hardware_concurrency();
        set_threads((int)std::max(1u, std::min(hw ? hw : 1u, 8u)));
    }
    m.def("set_threads", &set_threads, nb::arg("n"));
    m.def("version", [] { return std::string(WOLFSYMB_VERSION); });  // the C++ kernel version (CMake project)
    // the citation registry (core/cite.hpp; wolfsymb.citations)
    m.def("cite_use", [](const std::string& k) { cite::use(k); });
    m.def("cite_used", [] { return cite::used(); });
    m.def("cite_reset", [] { cite::reset(); });
    m.def("cite_begin", [] { return cite::begin_scope(); });
    m.def("cite_end", [](long id) { return cite::end_scope(id); });
    m.def("cite_scope_keys", [](long id) { return cite::scope_keys(id); });
    m.def("get_threads", &get_threads);
    m.def("gamma_trace", [](const std::vector<Expr>& labels, const std::vector<bool>& momentum, const Expr& D,
                            const Expr& trace_norm) {
        if (labels.size() != momentum.size()) throw UnsupportedDomainError("gamma_trace: labels and momentum flags differ in length");
        if (!is_number(trace_norm)) throw UnsupportedDomainError("gamma_trace: the trace normalisation must be a number");
        std::vector<dirac::Slot> slots;
        for (size_t i = 0; i < labels.size(); ++i) slots.push_back({labels[i], momentum[i]});
        Expr r;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            r = dirac::gamma_trace(D.ctx(), slots, D, num_of(trace_norm));
        }
        return nb::make_tuple(r, dirac::last_matchings());
    }, nb::arg("labels"), nb::arg("momentum"), nb::arg("D"), nb::arg("trace_norm"));
    // Fermi-vacuum Wick contractions (flagship F4): plain integer data in and out; python/wolfsymb/manybody.py
    // builds the products and the expressions.
    using WickFactor = std::pair<uint32_t, std::vector<uint32_t>>;
    using WickProduct = std::tuple<long, unsigned long, std::vector<WickFactor>,
                                   std::vector<std::vector<std::pair<bool, uint32_t>>>, int, std::vector<int>>;
    using WickSym = std::vector<std::vector<std::pair<std::vector<uint32_t>, int>>>;
    auto wick_problem = [](const std::vector<int>& spaces, const std::vector<bool>& external, const WickSym& symmetry,
                           const std::vector<uint32_t>& pool_occ, const std::vector<uint32_t>& pool_vir) {
        if (spaces.size() != external.size()) throw UnsupportedDomainError("wick: spaces and external flags differ in length");
        manybody::Problem P;
        for (int s : spaces) P.space.push_back(s ? manybody::Space::Virtual : manybody::Space::Occupied);
        for (bool e : external) P.external.push_back(e ? 1 : 0);
        for (const auto& group : symmetry) {
            std::vector<manybody::SignedPerm> g;
            for (const auto& [perm, sign] : group) g.push_back({perm, sign});
            P.symmetry.push_back(std::move(g));
        }
        P.pool[0] = pool_occ;
        P.pool[1] = pool_vir;
        return P;
    };
    auto wick_out = [](const std::vector<manybody::Term>& terms) {
        std::vector<std::pair<std::string, std::vector<WickFactor>>> out;
        for (const auto& t : terms) {
            std::vector<WickFactor> fs;
            for (const auto& f : t.factors) fs.push_back({f.tensor, f.labels});
            out.push_back({t.coeff.to_string(), std::move(fs)});
        }
        return out;
    };
    m.def("wick_vacuum", [wick_problem, wick_out](const std::vector<int>& spaces, const std::vector<bool>& external,
                                                  const WickSym& symmetry, const std::vector<uint32_t>& pool_occ,
                                                  const std::vector<uint32_t>& pool_vir,
                                                  const std::vector<WickProduct>& products) {
        manybody::Problem P = wick_problem(spaces, external, symmetry, pool_occ, pool_vir);
        std::vector<manybody::Product> prs;
        for (const auto& [num, den, factors, groups, hub, need] : products) {
            manybody::Product pr;
            pr.coeff = Num(num, den);
            for (const auto& [t, l] : factors) pr.factors.push_back({t, l});
            for (const auto& g : groups) {
                std::vector<manybody::Op> ops;
                for (const auto& [d, l] : g) ops.push_back({d, l});
                pr.groups.push_back(std::move(ops));
            }
            pr.hub = hub;
            pr.need = need;
            prs.push_back(std::move(pr));
        }
        std::vector<manybody::Term> terms;
        manybody::Stats st;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            terms = manybody::vacuum_expectation(P, prs, &st);
        }
        return nb::make_tuple(wick_out(terms), st.contractions);
    }, nb::arg("spaces"), nb::arg("external"), nb::arg("symmetry"), nb::arg("pool_occ"), nb::arg("pool_vir"),
       nb::arg("products"));
    m.def("wick_canonicalize", [wick_problem, wick_out](const std::vector<int>& spaces, const std::vector<bool>& external,
                                                        const WickSym& symmetry, const std::vector<uint32_t>& pool_occ,
                                                        const std::vector<uint32_t>& pool_vir,
                                                        const std::vector<std::tuple<long, unsigned long, std::vector<WickFactor>>>& terms) {
        manybody::Problem P = wick_problem(spaces, external, symmetry, pool_occ, pool_vir);
        std::vector<manybody::Term> ts;
        for (const auto& [num, den, factors] : terms) {
            manybody::Term t{Num(num, den), {}};
            for (const auto& [f, l] : factors) t.factors.push_back({f, l});
            ts.push_back(std::move(t));
        }
        return wick_out(manybody::canonicalize(P, ts));
    }, nb::arg("spaces"), nb::arg("external"), nb::arg("symmetry"), nb::arg("pool_occ"), nb::arg("pool_vir"),
       nb::arg("terms"));
    m.def("progress", []() {
        // the kernel operation running now in this process (a job's peek reads it from its watchdog thread)
        progress::Snapshot s = progress::snapshot();
        nb::dict d;
        d["op"] = s.op;
        d["unit"] = s.unit;
        d["done"] = s.done;
        d["total"] = s.total;
        d["partial"] = s.partial;
        d["serial"] = s.serial;
        d["seconds"] = s.seconds;
        d["active"] = s.active;
        return d;
    });
    m.def("term_slice", [](const Expr& e, size_t offset, size_t limit) {
        // terms [offset, offset + limit) of a sum without building the list of all terms (PLAN-V4 §9.3 paging)
        std::vector<Expr> out;
        if (e.kind() != Kind::Add) {
            if (offset == 0 && limit > 0) out.push_back(e);
            return out;
        }
        auto& a = as<AddNode>(e);
        size_t start = a.constant.is_zero() ? 0 : 1, n = a.terms.size() + start;
        for (size_t i = offset; i < n && out.size() < limit; ++i) {
            if (i < start) out.push_back(number(e.ctx(), a.constant));
            else out.push_back(a.coeffs[i - start].is_one() ? a.terms[i - start] : scale(a.coeffs[i - start], a.terms[i - start]));
        }
        return out;
    }, nb::arg("expr"), nb::arg("offset"), nb::arg("limit"));
    m.def("term_count", [](const Expr& e) -> size_t {
        if (e.kind() != Kind::Add) return 1;
        auto& a = as<AddNode>(e);
        return a.terms.size() + (a.constant.is_zero() ? 0 : 1);
    });

    nb::register_exception_translator([](const std::exception_ptr& p, void*) {
        try {
            std::rethrow_exception(p);
        } catch (const Error& e) {
            nb::object errors = nb::module_::import_("wolfsymb.errors");
            nb::object cls = errors.attr("lookup")(e.cls());
            const char* what = e.what();
            nb::object msg = nb::steal(PyUnicode_DecodeUTF8(what, (Py_ssize_t)std::strlen(what), "replace"));
            nb::object exc = cls(msg, e.code());
            PyErr_SetObject(cls.ptr(), exc.ptr());
        }
    });

    // ---------------------------------------------------------------- Context
    nb::class_<Context>(m, "Context")
        .def_prop_ro("id", &Context::id)
        .def_prop_ro("characteristic", [](const Context& c) { return c.settings().characteristic; })
        .def_prop_ro("conventions", [](const Context& c) { return c.settings().conventions; })
        .def_prop_ro("live_nodes", &Context::live_nodes)
        .def("__repr__", [](const Context& c) { return "<wolfsymb.Context " + c.id() + ">"; })
        .def("__eq__", [](const Context& a, const Context& b) { return &a == &b; })
        .def("__hash__", [](const Context& c) { return (Py_hash_t)c.id_hash(); });

    m.def("default_context", &default_ctx, nb::rv_policy::reference);
    m.def(
        "make_context",
        [](long characteristic, const std::map<std::string, std::string>& conventions) {
            ContextSettings s;
            s.characteristic = characteristic;
            s.conventions = conventions;
            return Context::get(s);
        },
        nb::rv_policy::reference);

    // ---------------------------------------------------------------- Head
    nb::class_<Head>(m, "FunctionHead")
        .def_ro("name", &Head::name)
        .def_ro("arity", &Head::arity)
        .def_prop_ro("orders", [](const Head& h) { return h.orders; })
        .def_prop_ro("is_builtin", [](const Head& h) { return h.builtin != Builtin::None; })
        .def("__repr__",
             [](const Head& h) {
                 return "<wolfsymb.FunctionHead " + h.name + "/" + std::to_string(h.arity) + ">";
             })
        .def(
            "__call__",
            [](const Head& h, nb::args args) {
                Context* ctx = nullptr;
                for (auto a : args)
                    if (nb::isinstance<Expr>(a)) { ctx = nb::cast<Expr>(a).ctx(); break; }
                if (!ctx) ctx = default_ctx();
                std::vector<Expr> v;
                for (auto a : args) v.push_back(need(a, ctx));
                return call(&h, v, ctx);
            });

    m.def(
        "function",
        [](const std::string& name, int arity, Context* ctx) { return (ctx ? ctx : default_ctx())->function(name, arity); },
        nb::arg("name"), nb::arg("arity"), nb::arg("context").none() = nb::none(), nb::rv_policy::reference);
    m.def(
        "builtin_function",
        [](const std::string& name, Context* ctx, int arity) {
            Builtin b = arity < 0 ? builtin_from_native(name) : builtin_from_native(name, arity);
            if (b == Builtin::None) throw nb::value_error("not a built-in function");
            return (ctx ? ctx : default_ctx())->builtin(b);
        },
        nb::arg("name"), nb::arg("context").none() = nb::none(), nb::arg("arity") = -1, nb::rv_policy::reference);

    // ---------------------------------------------------------------- Expr
    nb::class_<Expr>(m, "Expr")
        .def("__add__", [](const Expr& a, nb::handle b) { return binop(a, b, [](const Expr& x, const Expr& y) { return add(x, y); }); })
        .def("__radd__", [](const Expr& a, nb::handle b) { return binop(a, b, [](const Expr& x, const Expr& y) { return add(y, x); }); })
        .def("__sub__", [](const Expr& a, nb::handle b) { return binop(a, b, [](const Expr& x, const Expr& y) { return sub(x, y); }); })
        .def("__rsub__", [](const Expr& a, nb::handle b) { return binop(a, b, [](const Expr& x, const Expr& y) { return sub(y, x); }); })
        .def("__mul__", [](const Expr& a, nb::handle b) { return binop(a, b, [](const Expr& x, const Expr& y) { return mul(x, y); }); })
        .def("__rmul__", [](const Expr& a, nb::handle b) { return binop(a, b, [](const Expr& x, const Expr& y) { return mul(y, x); }); })
        .def("__truediv__", [](const Expr& a, nb::handle b) { return binop(a, b, [](const Expr& x, const Expr& y) { return div(x, y); }); })
        .def("__rtruediv__", [](const Expr& a, nb::handle b) { return binop(a, b, [](const Expr& x, const Expr& y) { return div(y, x); }); })
        .def("__pow__", [](const Expr& a, nb::handle b) { return binop(a, b, [](const Expr& x, const Expr& y) { return pow(x, y); }); })
        .def("__rpow__", [](const Expr& a, nb::handle b) { return binop(a, b, [](const Expr& x, const Expr& y) { return pow(y, x); }); })
        .def("__neg__", [](const Expr& a) { return neg(a); })
        .def("__pos__", [](const Expr& a) { return a; })
        .def("__xor__", [](const Expr&, nb::handle) -> Expr {
            throw nb::type_error("'^' is not exponentiation in Python; use ** for powers");
        })
        .def("__rxor__", [](const Expr&, nb::handle) -> Expr {
            throw nb::type_error("'^' is not exponentiation in Python; use ** for powers");
        })
        .def("__eq__", [](const Expr& a, nb::handle b) {
            // L0 structural equality (PLAN-V4 §3.2): a bool, consistent with __hash__.
            if (PyFloat_Check(b.ptr()) || PyComplex_Check(b.ptr())) return false;
            std::optional<Expr> o;
            try { o = coerce(b, a.ctx()); } catch (const Error&) { return false; }
            return o && *o == a;
        })
        .def("__ne__", [](const Expr& a, nb::handle b) {
            if (PyFloat_Check(b.ptr()) || PyComplex_Check(b.ptr())) return true;
            std::optional<Expr> o;
            try { o = coerce(b, a.ctx()); } catch (const Error&) { return true; }
            return !(o && *o == a);
        })
        .def("__hash__", [](const Expr& a) { return (Py_hash_t)(a.hash() & 0x7FFFFFFFFFFFFFFFull); })
        .def("__bool__", [](const Expr&) -> bool {
            throw nb::type_error("the truth value of an expression is ambiguous; compare with == or use equivalent()");
        })
        .def("__repr__", &display)
        .def("__str__", &display)
        .def("_repr_latex_", [](const Expr& e) { return "$" + print_latex(e) + "$"; })
        .def_prop_ro("kind", [](const Expr& e) { return kind_name(e.kind()); })
        .def_prop_ro("context", [](const Expr& e) { return e.ctx(); }, nb::rv_policy::reference)
        .def_prop_ro("args", &args_of)
        .def_prop_ro("children", [](const Expr& e) { return children(e); })
        .def_prop_ro("name", [](const Expr& e) -> std::string {
            if (e.kind() == Kind::Symbol) return as<SymbolNode>(e).name;
            if (e.kind() == Kind::Call) return as<CallNode>(e).head->name;
            throw nb::type_error("only symbols and calls have a name");
        })
        .def_prop_ro("head", [](const Expr& e) -> const Head* {
            if (e.kind() != Kind::Call) throw nb::type_error("only calls have a head");
            return as<CallNode>(e).head;
        }, nb::rv_policy::reference)
        .def_prop_ro("assumptions", [](const Expr& e) {
            if (e.kind() != Kind::Symbol) throw nb::type_error("only symbols have assumptions");
            return as<SymbolNode>(e).assumptions;
        })
        .def("to_python", &number_to_python)
        .def("is_number", [](const Expr& e) { return is_number(e); })
        .def("is_symbol", [](const Expr& e) { return e.kind() == Kind::Symbol; })
        .def("__int__", [](const Expr& e) {
            nb::object v = number_to_python(e);
            if (!is_integer_number(e)) throw nb::type_error("not an integer");
            return v;
        });

    // ---------------------------------------------------------------- atoms
    m.def("number", [](nb::handle v, Context* ctx) { return need(v, ctx ? ctx : default_ctx()); },
          nb::arg("value"), nb::arg("context").none() = nb::none());
    m.def(
        "rational",
        [](nb::handle p, nb::handle q, Context* ctx) {
            Context* c = ctx ? ctx : default_ctx();
            Expr a = need(p, c), b = need(q, c);
            if (!is_integer_number(a) || !is_integer_number(b)) throw nb::type_error("rational(p, q) needs integers");
            return div(a, b);
        },
        nb::arg("p"), nb::arg("q") = 1, nb::arg("context").none() = nb::none());
    m.def("symbol", [](const std::string& name, uint32_t assumptions, Context* ctx) {
              return symbol(ctx ? ctx : default_ctx(), name, assumptions);
          },
          nb::arg("name"), nb::arg("assumptions") = 0, nb::arg("context").none() = nb::none());
    m.def("imaginary_unit", [](Context* ctx) { return imaginary_unit(ctx ? ctx : default_ctx()); },
          nb::arg("context").none() = nb::none());
    m.def(
        "constant",
        [](const std::string& name, Context* ctx) {
            Context* c = ctx ? ctx : default_ctx();
            if (name == "pi") return constant(c, ConstantId::Pi);
            if (name == "E") return constant(c, ConstantId::E);
            if (name == "EulerGamma") return constant(c, ConstantId::EulerGamma);
            if (name == "Catalan") return constant(c, ConstantId::Catalan);
            throw nb::value_error("unknown constant");
        },
        nb::arg("name"), nb::arg("context").none() = nb::none());
    m.def("assumption_bits", []() {
        return std::map<std::string, uint32_t>{{"real", kReal}, {"positive", kPositive}, {"negative", kNegative},
                                               {"nonnegative", kNonnegative}, {"nonzero", kNonzero},
                                               {"integer", kInteger}};
    });

    // ---------------------------------------------------------------- operations
    m.def("free_symbols", &free_symbols);
    m.def("substitute", [](const Expr& e, const std::vector<std::pair<Expr, Expr>>& pairs) {
        ExprMap<Expr> map;
        for (auto& [k, v] : pairs) map[k] = v;
        return substitute(e, map);
    });
    m.def("replace", &replace);
    m.def("canonical", &canonical);
    m.def("diff", &diff, nb::arg("expr"), nb::arg("var"), nb::arg("n") = 1, Release());
    m.def("add_n", [](const std::vector<Expr>& xs, Context* ctx) {
        return add(ctx ? ctx : (xs.empty() ? default_ctx() : xs[0].ctx()), xs);
    }, nb::arg("terms"), nb::arg("context").none() = nb::none(), Release());
    m.def("mul_n", [](const std::vector<Expr>& xs, Context* ctx) {
        return mul(ctx ? ctx : (xs.empty() ? default_ctx() : xs[0].ctx()), xs);
    }, nb::arg("factors"), nb::arg("context").none() = nb::none(), Release());
    m.def("gradient", &gradient, nb::arg("expr"), nb::arg("vars"), Release());
    m.def("hessian", &hessian, nb::arg("expr"), nb::arg("vars"), Release());
    m.def(
        "jacobian",
        [](const std::vector<Expr>& fs, const std::vector<Expr>& vars) {
            std::vector<std::vector<Expr>> J;
            {
                nb::gil_scoped_release release;
            InterruptScope interruptible;
                J = jacobian(fs, vars);
            }
            // Expressions are immutable, so every zero entry shares one object.
            nb::object zero;
            PyObject* rows = PyList_New((Py_ssize_t)J.size());
            for (size_t i = 0; i < J.size(); ++i) {
                PyObject* row = PyList_New((Py_ssize_t)J[i].size());
                for (size_t j = 0; j < J[i].size(); ++j) {
                    Expr& e = J[i][j];
                    PyObject* item;
                    if (is_number(e) && num_of(e).is_zero()) {
                        if (!zero.is_valid()) zero = nb::cast(e);
                        item = zero.inc_ref().ptr();
                    } else {
                        item = nb::cast(std::move(e)).release().ptr();
                    }
                    PyList_SET_ITEM(row, (Py_ssize_t)j, item);
                }
                PyList_SET_ITEM(rows, (Py_ssize_t)i, row);
            }
            return nb::steal<nb::list>(rows);
        },
        nb::arg("exprs"), nb::arg("vars"));
    m.def(
        "expand",
        [](const Expr& e, long max_terms) {
            Budget b;
            b.max_terms = max_terms;
            return expand(e, b);
        },
        nb::arg("expr"), nb::arg("max_terms") = -1, Release());
    m.def("together", &together, Release());
    m.def("cancel", &cancel, Release());
    m.def("fraction", &fraction, Release());
    m.def("factor", [](const Expr& e, bool gaussian) { return factor(e, gaussian); }, nb::arg("expr"),
          nb::arg("gaussian") = false, Release());
    m.def("gcd_poly", &gcd_poly, Release());
    m.def("resultant", &resultant, Release());
    m.def("discriminant", &discriminant, Release());
    m.def("coeff", &coeff, Release());
    m.def("degree", &degree, Release());
    m.def("coefficients", &coefficients, Release());
    m.def("coefficients_rational", &coefficients_rational, Release());
    m.def("stream_expand", [](const Expr& e) {
        stream::StreamStats st;
        Expr r;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            r = stream::stream_expand(e, &st);
        }
        nb::dict d;
        d["atoms"] = st.atoms;
        d["terms"] = st.terms;
        d["peak_terms"] = st.peak_terms;
        d["products"] = st.products;
        d["bytes"] = st.bytes;
        d["seconds_streams"] = st.seconds_streams;
        d["seconds_output"] = st.seconds_output;
        return nb::make_tuple(r, d);
    }, nb::arg("expr"), "expand() through term streams (sparse monomials, hash merging); (result, stats)");
    m.def("stream_expand_to_file", [](const Expr& e, const std::string& path, size_t memory_limit,
                                      const std::string& spill_dir, const std::string& format) {
        stream::SpillResult r;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            r = stream::expand_to_file(e, path, memory_limit, spill_dir, format);
        }
        nb::dict d;
        d["terms"] = r.terms;
        d["runs"] = r.runs;
        d["spilled_terms"] = r.spilled_terms;
        d["peak_bytes"] = r.peak_bytes;
        d["atoms"] = r.atoms;
        return d;
    }, nb::arg("expr"), nb::arg("path"), nb::arg("memory_limit"), nb::arg("spill_dir"), nb::arg("format") = "text");
    m.def("is_rational_zero", &is_rational_zero, Release());
    m.def("is_rational_in_symbols", &is_rational_in_symbols);
    m.def("depends_on", &depends_on);
    m.def("truth_arb", [](const Expr& e, long digits) { return truth_arb(e, digits); }, nb::arg("expr"),
          nb::arg("digits") = 30, Release());
    m.def(
        "integrate_arb",
        [](const Expr& f, const Expr& x, const Expr& a, const Expr& b, long digits) {
            IntegralResult r = integrate_arb(f, x, a, b, digits);
            return std::make_tuple(r.ball.real, r.ball.imag, r.ball.real_d, r.ball.imag_d, r.ball.radius, r.accurate,
                                   r.converged);
        },
        nb::arg("f"), nb::arg("x"), nb::arg("a"), nb::arg("b"), nb::arg("digits") = 30, Release());
    m.def(
        "integrate_de",
        [](const Expr& f, const Expr& x, const Expr& a, const Expr& b, long digits) {
            IntegralResult r = integrate_de(f, x, a, b, digits);
            return std::make_tuple(r.ball.real, r.ball.imag, r.ball.real_d, r.ball.imag_d, r.ball.radius, false,
                                   r.converged);
        },
        nb::arg("f"), nb::arg("x"), nb::arg("a"), nb::arg("b"), nb::arg("digits") = 30, Release());
    m.def(
        "integrate_de_infinite",
        [](const Expr& f, const Expr& x, const Expr& a, long digits) {
            IntegralResult r = integrate_de_infinite(f, x, a, digits);
            return std::make_tuple(r.ball.real, r.ball.imag, r.ball.real_d, r.ball.imag_d, r.ball.radius, false,
                                   r.converged);
        },
        nb::arg("f"), nb::arg("x"), nb::arg("a"), nb::arg("digits") = 30, Release());
    m.def(
        "evaluate_box",
        [](const std::vector<Expr>& outputs, const std::vector<Expr>& inputs,
           const std::vector<std::vector<std::vector<Expr>>>& boxes, long prec) {
            BoxResult r = evaluate_box(outputs, inputs, boxes, prec);
            std::vector<std::tuple<double, double, double, double, int, std::string>> out;
            for (auto& row : r.values)
                for (auto& v : row) out.emplace_back(v.re_lo, v.re_hi, v.im_lo, v.im_hi, (int)v.status, v.message);
            return std::make_pair(out, r.dependency);
        },
        nb::arg("outputs"), nb::arg("inputs"), nb::arg("boxes"), nb::arg("prec") = 64, Release());
    m.def(
        "evaluate_batch",
        [](const std::vector<Expr>& outputs, const std::vector<Expr>& inputs,
           const std::vector<std::vector<Expr>>& points, long digits) {
            // rows of (real, imag, real_d, imag_d, radius, certified, status, message), point-major
            std::vector<std::tuple<std::string, std::string, double, double, double, bool, int, std::string>> out;
            for (auto& row : evaluate_batch(outputs, inputs, points, digits))
                for (auto& v : row)
                    out.emplace_back(v.ball.real, v.ball.imag, v.ball.real_d, v.ball.imag_d, v.ball.radius,
                                     v.ball.certified, (int)v.status, v.message);
            return out;
        },
        nb::arg("outputs"), nb::arg("inputs"), nb::arg("points"), nb::arg("digits") = 30, Release());
    m.def(
        "evaluate_arb",
        [](const Expr& e, long digits) {
            BallResult r = evaluate_arb(e, digits);
            return std::make_tuple(r.real, r.imag, r.real_d, r.imag_d, r.radius, r.certified, r.radius_exact);
        },
        Release());
    m.def("node_stats", [](const Expr& e) {
        NodeStats s = node_stats(e);
        return std::make_tuple(s.unique_nodes, s.tree_size, s.depth);
    });
    m.def("has_imaginary", [](const Expr& e) {
        // an explicit non-real number anywhere (number nodes, product and sum coefficients)
        for (const Expr& n : postorder(e)) {
            if (n.kind() == Kind::Number && !num_of(n).is_real()) return true;
            if (n.kind() == Kind::Mul && !as<MulNode>(n).coeff.is_real()) return true;
            if (n.kind() == Kind::Add) {
                auto& a = as<AddNode>(n);
                if (!a.constant.is_real()) return true;
                for (auto& c : a.coeffs)
                    if (!c.is_real()) return true;
            }
        }
        return false;
    });
    m.def("function_names", [](const Expr& e) {
        std::vector<std::string> names;
        for (const Expr& n : postorder(e))
            if (n.kind() == Kind::Call) names.push_back(as<CallNode>(n).head->name);
        std::sort(names.begin(), names.end());
        names.erase(std::unique(names.begin(), names.end()), names.end());
        return names;
    });

    // ---------------------------------------------------------------- I/O
    m.def(
        "parse",
        [](const std::string& text, const std::string& dialect, const std::map<std::string, Expr>& symbols,
           Context* ctx, bool strict) {
            ReadOptions o;
            o.ctx = ctx ? ctx : default_ctx();
            o.symbols = &symbols;
            o.strict = strict;
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            if (dialect == "mathematica") return from_mathematica(text, o);
            return parse_text(text, dialect, o);
        },
        nb::arg("text"), nb::arg("dialect") = "surface", nb::arg("symbols") = std::map<std::string, Expr>{},
        nb::arg("context").none() = nb::none(), nb::arg("strict") = false);
    m.def("to_text", &print_text, nb::arg("expr"), nb::arg("projection") = "surface");
    // ---------------------------------------------------------------- series
    nb::class_<SeriesResult>(m, "Series")
        .def_prop_ro("var", [](const SeriesResult& s) { return s.var; })
        .def_prop_ro("point", [](const SeriesResult& s) -> nb::object {
            return s.at_infinity ? nb::none() : nb::cast(s.point);
        })
        .def_prop_ro("at_infinity", [](const SeriesResult& s) { return s.at_infinity; })
        .def_prop_ro("prefactor", [](const SeriesResult& s) { return s.prefactor; })
        .def_prop_ro("den", [](const SeriesResult& s) { return s.den; })
        .def_prop_ro("remainder_exponent", [](const SeriesResult& s) { return fraction_of(s.end, s.den); })
        .def_prop_ro("valuation", [](const SeriesResult& s) { return fraction_of(s.valuation(), s.den); })
        .def("terms", [](const SeriesResult& s) {
            nb::list out;
            for (size_t i = 0; i < s.coeffs.size(); ++i)
                if (!is_zero(s.coeffs[i]))
                    out.append(nb::make_tuple(fraction_of(s.start + (long)i, s.den), s.coeffs[i]));
            return out;
        })
        .def("coefficient", [](const SeriesResult& s, nb::handle q) { return s.coefficient(num_from_python(q)); })
        .def("map_coefficients", [](const SeriesResult& s, nb::callable f) {
            SeriesResult r = s;  // same exponents and remainder; f maps each coefficient
            for (auto& c : r.coeffs) c = nb::cast<Expr>(f(c));
            return r;
        })
        .def("truncate", &SeriesResult::truncate)
        .def("normal", &SeriesResult::truncate)
        .def("diff", &series_diff, Release())
        .def("inverse", &series_inverse, nb::arg("var"), Release())
        .def("to_text", [](const SeriesResult& s, const std::string& p) { return print_series(s, p); },
             nb::arg("projection") = "surface")
        .def("__add__", [](const SeriesResult& a, nb::handle b) -> nb::object {
            if (nb::isinstance<SeriesResult>(b)) return nb::cast(series_add(a, nb::cast<SeriesResult>(b)));
            auto e = coerce(b, a.var.ctx());
            if (!e) return nb::borrow(Py_NotImplemented);
            return nb::cast(series_add(a, series_from_expr_like(*e, a)));
        })
        .def("__radd__", [](const SeriesResult& a, nb::handle b) -> nb::object {
            auto e = coerce(b, a.var.ctx());
            if (!e) return nb::borrow(Py_NotImplemented);
            return nb::cast(series_add(series_from_expr_like(*e, a), a));
        })
        .def("__neg__", &series_neg)
        .def("__sub__", [](const SeriesResult& a, nb::handle b) -> nb::object {
            if (nb::isinstance<SeriesResult>(b)) return nb::cast(series_add(a, series_neg(nb::cast<SeriesResult>(b))));
            auto e = coerce(b, a.var.ctx());
            if (!e) return nb::borrow(Py_NotImplemented);
            return nb::cast(series_add(a, series_neg(series_from_expr_like(*e, a))));
        })
        .def("__rsub__", [](const SeriesResult& a, nb::handle b) -> nb::object {
            auto e = coerce(b, a.var.ctx());
            if (!e) return nb::borrow(Py_NotImplemented);
            return nb::cast(series_add(series_from_expr_like(*e, a), series_neg(a)));
        })
        .def("__mul__", [](const SeriesResult& a, nb::handle b) -> nb::object {
            if (nb::isinstance<SeriesResult>(b)) return nb::cast(series_mul(a, nb::cast<SeriesResult>(b)));
            auto e = coerce(b, a.var.ctx());
            if (!e) return nb::borrow(Py_NotImplemented);
            return nb::cast(series_mul(a, series_from_expr_for_product(*e, a)));
        })
        .def("__rmul__", [](const SeriesResult& a, nb::handle b) -> nb::object {
            auto e = coerce(b, a.var.ctx());
            if (!e) return nb::borrow(Py_NotImplemented);
            return nb::cast(series_mul(series_from_expr_for_product(*e, a), a));
        })
        .def("__truediv__", [](const SeriesResult& a, nb::handle b) -> nb::object {
            if (nb::isinstance<SeriesResult>(b))
                return nb::cast(series_mul(a, series_inv(nb::cast<SeriesResult>(b))));
            auto e = coerce(b, a.var.ctx());
            if (!e) return nb::borrow(Py_NotImplemented);
            return nb::cast(series_mul(a, series_inv(series_from_expr_for_product(*e, a))));
        })
        .def("__rtruediv__", [](const SeriesResult& a, nb::handle b) -> nb::object {
            auto e = coerce(b, a.var.ctx());
            if (!e) return nb::borrow(Py_NotImplemented);
            return nb::cast(series_mul(series_from_expr_for_product(*e, a), series_inv(a)));
        })
        .def("__pow__", [](const SeriesResult& a, long k) { return series_pow(a, k); })
        .def("__repr__", &display_series)
        .def("__str__", &display_series)
        .def("_repr_latex_", [](const SeriesResult& s) { return "$" + print_series(s, "latex") + "$"; });

    m.def(
        "series",
        [](const Expr& e, const Expr& var, nb::handle point, bool at_infinity, nb::handle order) {
            Expr p = at_infinity ? var.ctx()->zero() : need(point, var.ctx());
            Num n = num_from_python(order);
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            return series(e, var, p, at_infinity, n);
        },
        nb::arg("expr"), nb::arg("var"), nb::arg("point"), nb::arg("at_infinity"), nb::arg("order"));
    m.def(
        "series_parts",
        [](const Expr& e, const Expr& var, nb::handle point, bool at_infinity, nb::handle order, int side) {
            Expr p = at_infinity ? var.ctx()->zero() : need(point, var.ctx());
            Num n = num_from_python(order);
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            SeriesSide scope(side);
            return series_parts(e, var, p, at_infinity, n);
        },
        nb::arg("expr"), nb::arg("var"), nb::arg("point"), nb::arg("at_infinity"), nb::arg("order"), nb::arg("side") = 1);
    m.def(
        "series_parts_minus_infinity",
        [](const Expr& e, const Expr& var, nb::handle order) {
            Num n = num_from_python(order);
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            return series_parts_minus_infinity(e, var, n);
        },
        nb::arg("expr"), nb::arg("var"), nb::arg("order"));
    m.def(
        "series_terms",
        [](const Expr& e, const Expr& var, nb::handle point, bool at_infinity, long count) {
            Expr p = at_infinity ? var.ctx()->zero() : need(point, var.ctx());
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            return series_terms(e, var, p, at_infinity, count);
        });
    m.def(
        "limit",
        [](const Expr& e, const Expr& var, nb::handle point, int infinity, int direction) {
            Expr p = infinity ? var.ctx()->zero() : need(point, var.ctx());
            LimitResult r;
            {
                nb::gil_scoped_release release;
            InterruptScope interruptible;
                r = limit(e, var, p, infinity, direction);
            }
            return limit_to_python(r);
        });
    m.def(
        "run",
        [](const std::string& text, const std::string& dialect, const std::map<std::string, Expr>& symbols,
           Context* ctx, bool strict) {
            ReadOptions o;
            o.ctx = ctx ? ctx : default_ctx();
            o.symbols = &symbols;
            o.strict = strict;
            RunResult r;
            {
                nb::gil_scoped_release release;
            InterruptScope interruptible;
                r = run_text(text, dialect, o);
            }
            return run_to_python(r);
        },
        nb::arg("text"), nb::arg("dialect") = "surface", nb::arg("symbols") = std::map<std::string, Expr>{},
        nb::arg("context").none() = nb::none(), nb::arg("strict") = false);

    // ---------------------------------------------------------------- tools for search and learning
    m.def("rebuild", &from_args);
    m.def("subexpr", &subexpr_at, nb::arg("expr"), nb::arg("path"));
    m.def("replace_at", &replace_at, nb::arg("expr"), nb::arg("path"), nb::arg("value"));
    m.def("leaf_count", &leaf_count);
    m.def("trig_reduce_fourier", [](const Expr& e) -> std::optional<Expr> {
        Expr r = trig_reduce_fourier(e);
        if (!r) return std::nullopt;
        return r;
    });
    m.def("exp_to_trig", &exp_to_trig);
    m.def("tensor_group", [](std::vector<std::pair<std::vector<int>, int>> g) { return tensor::register_group(std::move(g)); });
    m.def("tensor_canonical_term",
          [](std::vector<int> head, std::vector<int> group, std::vector<std::vector<int>> label,
             std::vector<std::vector<int>> up, std::vector<std::vector<int>> space, std::vector<int> rank,
             std::vector<int> flip, bool anonymous) {
              tensor::TermInput in{std::move(head), std::move(group), std::move(label), std::move(up),
                                   std::move(space), std::move(rank), std::move(flip), anonymous};
              tensor::TermResult r = tensor::canonical_term(in);
              return nb::make_tuple(r.sign, placed_to_python(r));
          });
    m.def("tensor_antisymmetrize",
          [](std::vector<int> head, std::vector<int> group, std::vector<std::vector<int>> label,
             std::vector<std::vector<int>> up, std::vector<std::vector<int>> space, std::vector<int> rank,
             std::vector<int> flip, std::vector<std::pair<int, int>> pos, std::vector<std::pair<int, int>> pairs) {
              tensor::TermInput in{std::move(head), std::move(group), std::move(label), std::move(up),
                                   std::move(space), std::move(rank), std::move(flip), false};
              nb::list out;
              for (const auto& [c, r] : tensor::antisymmetrize(in, pos, pairs))
                  out.append(nb::make_tuple(c, placed_to_python(r)));
              return out;
          });
    m.def("digest", &digest);
    m.def("stats", [](const Expr& e) {
        Stats s = stats(e);
        nb::dict d;
        d["unique_nodes"] = s.unique_nodes;
        d["tree_size"] = s.tree_size;
        d["depth"] = s.depth;
        d["term_count"] = s.term_count;
        d["leaf_count"] = s.leaf_count;
        d["rational_in_symbols"] = s.rational_in_symbols;
        d["polynomial"] = s.polynomial;
        d["gaussian"] = s.gaussian;
        d["max_coefficient_bits"] = s.max_coefficient_bits;
        d["symbols"] = s.symbols;
        d["calls"] = s.calls;
        return d;
    });
    m.def("poly_info", [](const Expr& e, const std::vector<Expr>& vars) {
        PolyInfo p;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            p = poly_info(e, vars);
        }
        nb::dict d;
        d["vars"] = p.vars;
        d["degrees"] = p.degrees;
        d["total_degree"] = p.total_degree;
        d["term_count"] = p.term_count;
        d["coefficient_bits"] = p.coefficient_bits;
        d["content"] = number(e.ctx(), p.content);
        d["numeric_coefficients"] = p.numeric_coefficients;
        return d;
    });
    m.def("numerator", &numerator, Release());
    m.def("denominator", &denominator, Release());
    m.def("factor_terms", &factor_terms, Release());
    m.def("collect", &collect, nb::arg("expr"), nb::arg("vars"), nb::arg("coeff_op") = "", Release());
    m.def("apart", &apart, Release());
    // integration of rational functions (integration plan P4, integrate/rational.hpp)
    auto rational_forms = [](const std::string& mode) {
        if (mode == "auto") return ratint::Forms::Auto;
        if (mode == "radicals") return ratint::Forms::Radicals;
        if (mode == "rootsum") return ratint::Forms::RootSum;
        throw std::invalid_argument("rational_forms must be 'auto', 'radicals' or 'rootsum'");
    };
    m.def("integrate_rational", [rational_forms](const Expr& f, const Expr& x, const Expr& t, long max_leaves,
                                                 const std::string& mode) {
        return ratint::integrate_rational_expr(f, x, t, max_leaves, rational_forms(mode));
    }, nb::arg("f"), nb::arg("x"), nb::arg("t"), nb::arg("max_leaves") = 600, nb::arg("mode") = "auto", Release());
    m.def("integrate_rational_parts", [](const Expr& f, const Expr& x, const Expr& t)
              -> std::optional<std::tuple<Expr, Expr, std::vector<std::tuple<Expr, Expr, Expr, Expr>>>> {
        auto r = ratint::integrate_rational(f, x, t);
        if (!r) return std::nullopt;
        std::vector<std::tuple<Expr, Expr, Expr, Expr>> logs;  // (R, C, S, the part as rootSum)
        for (auto& p : r->logs) logs.emplace_back(p.R, p.C, p.S, ratint::log_part_root_sum(p, t));
        return std::make_tuple(r->polynomial, r->rational, logs);
    }, nb::arg("f"), nb::arg("x"), nb::arg("t"), Release());
    // per logarithmic part: (the part as rootSum, its explicit form under the policy or None, uses a cubic)
    m.def("integrate_rational_terms", [rational_forms](const Expr& f, const Expr& x, const Expr& t,
                                                       const std::string& mode, long max_leaves)
              -> std::optional<std::tuple<Expr, Expr, std::vector<std::tuple<Expr, std::optional<Expr>, bool>>>> {
        auto forms = rational_forms(mode);
        auto r = ratint::integrate_rational(f, x, t);
        if (!r) return std::nullopt;
        std::vector<std::tuple<Expr, std::optional<Expr>, bool>> logs;
        for (auto& p : r->logs) {
            bool cubic = false;
            auto e = ratint::log_part_explicit_mode(p, x, t, forms, max_leaves, &cubic);
            logs.emplace_back(ratint::log_part_root_sum(p, t), e, cubic);
        }
        return std::make_tuple(r->polynomial, r->rational, logs);
    }, nb::arg("f"), nb::arg("x"), nb::arg("t"), nb::arg("mode") = "auto", nb::arg("max_leaves") = 600, Release());
    m.def("root_sum_explicit", &ratint::root_sum_explicit, nb::arg("expr"), nb::arg("max_leaves") = 600, Release());
    m.def("log_part_explicit", [](const Expr& R, const Expr& C, const Expr& S, const Expr& x, const Expr& t,
                                  long max_leaves) { return ratint::log_part_explicit({R, C, S, Expr(), Expr()}, x, t, max_leaves); },
          nb::arg("R"), nb::arg("C"), nb::arg("S"), nb::arg("x"), nb::arg("t"), nb::arg("max_leaves") = 600, Release());
    m.def("log_part_explicit_mode", [rational_forms](const Expr& R, const Expr& C, const Expr& S, const Expr& x,
                                                     const Expr& t, const std::string& mode, long max_leaves)
              -> std::optional<std::tuple<Expr, bool>> {
        bool cubic = false;
        auto e = ratint::log_part_explicit_mode({R, C, S, Expr(), Expr()}, x, t, rational_forms(mode), max_leaves, &cubic);
        if (!e) return std::nullopt;
        return std::make_tuple(*e, cubic);
    }, nb::arg("R"), nb::arg("C"), nb::arg("S"), nb::arg("x"), nb::arg("t"), nb::arg("mode") = "auto",
       nb::arg("max_leaves") = 600, Release());
    m.def(
        "merge_terms",
        [](const Expr& e, const std::vector<int>& idx, const std::string& op, std::optional<Expr> var) {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            return merge_terms(e, idx, op, var ? *var : Expr());
        },
        nb::arg("expr"), nb::arg("indices"), nb::arg("op"), nb::arg("var").none() = nb::none());
    m.def(
        "apply_op",
        [](const Expr& e, const std::string& op, std::optional<Expr> var) {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            return apply_op(e, op, var ? *var : Expr());
        },
        nb::arg("expr"), nb::arg("op"), nb::arg("var").none() = nb::none());
    m.def("is_expanded", &is_expanded, Release());
    m.def("is_together", &is_together, Release());
    m.def("is_factored", &is_factored, Release());
    m.def("is_collected", &is_collected, Release());
    m.def("is_apart", &is_apart, Release());
    m.def(
        "evaluate_mod",
        [](const Expr& e, const std::vector<Expr>& vars, const std::vector<std::vector<uint64_t>>& points, uint64_t p) {
            std::vector<std::optional<uint64_t>> r;
            {
                nb::gil_scoped_release release;
            InterruptScope interruptible;
                r = evaluate_mod(e, vars, points, p);
            }
            return r;
        });
    m.def("set_deadline", &set_deadline);
    m.def("clear_deadline", &clear_deadline);
    m.def("clear_poly_memo", &clear_poly_memo);  // W8-1: per-thread canonical-form memo (poly.cpp)
    m.def("deadline_remaining", &deadline_remaining);
    m.def("interrupt_all", &interrupt_all);
    nb::class_<AbortController>(m, "AbortController")
        .def(nb::init<>())
        .def("abort", &AbortController::abort)
        .def_prop_ro("requested", &AbortController::requested);
    nb::class_<AbortScope>(m, "AbortScope")
        .def(nb::init<const AbortController&>())
        .def("close", &AbortScope::close);
    m.def("check_abort", &check_abort);
    // E2: pausing inside kernel loops; the wait releases the GIL so that the side channel can resume
    set_pause_wait_hook([](void (*wait)()) {
        if (Py_IsInitialized() && PyGILState_Check()) {
            PyThreadState* ts = PyEval_SaveThread();
            wait();
            PyEval_RestoreThread(ts);
        } else {
            wait();
        }
    });
    m.def("set_pause", &set_pause, nb::arg("on"));
    m.def("pause_state", []() {
        nb::dict d;
        d["requested"] = pause_requested();
        d["paused_threads"] = paused_threads();
        return d;
    });
    m.def("abort_current", &abort_current);
    m.def("measure", &measure, Release());
    m.def("default_actions", [](const Expr& e, long max_candidates) {
        std::vector<Action> acts;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            acts = default_actions(e, max_candidates);
        }
        nb::list out;
        for (const Action& a : acts) out.append(action_to_py(a));
        return out;
    }, nb::arg("expr"), nb::arg("max_candidates") = 64);
    m.def("apply_action", [](const Expr& e, nb::handle action) {
        Action a = action_from_py(action);
        nb::gil_scoped_release release;
            InterruptScope interruptible;
        return apply_action(e, a);
    });
    m.def(
        "simplify",
        [](const Expr& e, nb::object propose, nb::object estimate, const std::string& measure_name, double seconds,
           long max_states, long max_candidates, long patience, long egraph) {
            SimplifyStrategy st;
            // Python callbacks run with the GIL; the search itself releases it.
            if (!propose.is_none())
                st.propose = [propose](const Expr& x) {
                    nb::gil_scoped_acquire acquire;
                    nb::object r = propose(x);
                    std::vector<Action> acts;
                    if (!r.is_none())
                        for (nb::handle h : r) acts.push_back(action_from_py(h));
                    return acts;
                };
            if (!estimate.is_none())
                st.estimate = [estimate](const Expr& x) {
                    nb::gil_scoped_acquire acquire;
                    return nb::cast<double>(estimate(x));
                };
            SimplifyOptions o;
            o.measure = measure_name;
            o.seconds = seconds;
            o.max_states = max_states;
            o.max_candidates = max_candidates;
            o.patience = patience;
            o.egraph = egraph;
            SimplifyResult r;
            {
                nb::gil_scoped_release release;
            InterruptScope interruptible;
                r = simplify(e, st, o);
            }
            nb::list trace;
            for (const Step& s : r.trace) {
                nb::dict d;
                d["action"] = action_to_py(s.action);
                d["result"] = s.result;
                d["cost"] = s.cost;
                trace.append(d);
            }
            nb::dict d;
            d["value"] = r.value;
            d["cost_before"] = r.cost_before;
            d["cost_after"] = r.cost_after;
            d["trace"] = trace;
            d["states"] = r.states;
            d["status"] = r.status;
            d["trust"] = r.trust;
            if (r.egraph_rounds) d["egraph"] = nb::make_tuple(r.egraph_nodes, r.egraph_classes, r.egraph_rounds);
            return d;
        },
        nb::arg("expr"), nb::arg("propose").none() = nb::none(), nb::arg("estimate").none() = nb::none(),
        nb::arg("measure") = "leaf_count", nb::arg("seconds") = 1.0, nb::arg("max_states") = 2000,
        nb::arg("max_candidates") = 64, nb::arg("patience") = 200, nb::arg("egraph") = 0);

    bind_algebra(m);
    bind_polylog(m);
    bind_polytools(m);
    bind_rewrite(m);
    bind_numbertheory(m);
    bind_algebraic(m);
    bind_numberfield(m);
    bind_lambertw(m);
    bind_numeric_interpolation(m);
    bind_numeric_roots(m);
    bind_numeric_linear(m);
    bind_numeric_spectra(m);
    bind_calcium(m);
    bind_cad(m);
    bind_gruntz(m);
    bind_risch(m);
    bind_zerotest(m);
    bind_simplify_pipeline(m);
    bind_eta_packet(m);
    bind_hep(m);
    bind_dataio(m);
    bind_modular(m);

    m.def("set_display_syntax", [](const std::string& s) {
        if (s == "facet") g_display = 0;
        else if (s == "mathematica") g_display = 1;
        else throw nb::value_error("syntax must be 'facet' or 'mathematica'");
    });
    m.def(
        "facet_convert",
        [](const std::string& text, const std::string& src, const std::string& dst) {
            // Tree-level conversion between FacetIR projections, without lowering
            // to WolfSymb expressions (used for syntax conformance).
            facet::Ref t;
            if (src == "surface") t = facet::read_surface(text);
            else if (src == "strict") t = facet::read_strict(text);
            else if (src == "core") t = facet::read_core(text);
            else if (src == "object") t = facet::read_object(text);
            else if (src == "mathematica") t = read_mathematica_tree(text);
            else throw nb::value_error("unknown source projection");
            if (dst == "surface") return facet::print_surface(t);
            if (dst == "strict") return facet::print_strict(t);
            if (dst == "core") return facet::print_core(t);
            if (dst == "object") return facet::print_object(t);
            if (dst == "latex") return facet::print_latex(t);
            throw nb::value_error("unknown target projection");
        },
        nb::arg("text"), nb::arg("source") = "surface", nb::arg("target") = "core");
    m.def("latex", &print_latex);
    m.def("to_mathematica", &to_mathematica, nb::arg("expr"), nb::arg("full_form") = false);
    m.def("serialize", [](const Expr& e) {
        std::string s = serialize(e);
        return nb::bytes(s.data(), s.size());
    });
    m.def(
        "deserialize",
        [](nb::bytes data, Context* ctx, size_t max_bytes) {
            std::string s(data.c_str(), data.size());
            return deserialize(s, ctx, max_bytes);
        },
        nb::arg("data"), nb::arg("context").none() = nb::none(), nb::arg("max_bytes") = (size_t)256 << 20);

    // ---------------------------------------------------------------- HG3: holonomic continuation
    // (cpp/holonomic; Python: wolfsymb.hypergeom.continuation). Numbers cross as "sources": an Expr or a
    // Python number (evaluated at each working precision) or an exact ball dump string.
    {
        namespace H = wolfsymb::holo;
        auto src_of = [](nb::handle h) -> H::Source {
            if (nb::isinstance<nb::str>(h)) return H::ball_source(nb::cast<std::string>(h));
            return H::expr_source(need(h, default_ctx()));
        };
        auto srcs_of = [src_of](nb::handle h) {
            std::vector<H::Source> v;
            for (auto x : h) v.push_back(src_of(x));
            return v;
        };
        auto ode_of = [srcs_of](nb::handle h) {
            H::Ode o;
            for (auto row : h) o.p.push_back(srcs_of(row));
            return o;
        };
        auto basis_of = [src_of, srcs_of](nb::handle h) {
            nb::dict d = nb::cast<nb::dict>(h);
            H::LocalBasis b;
            for (auto row : d["Q"]) b.Q.push_back(srcs_of(row));
            for (auto g : d["groups"]) {
                nb::tuple t = nb::cast<nb::tuple>(g);
                H::FrobGroup G;
                G.leader = src_of(t[0]);
                G.offsets = nb::cast<std::vector<long>>(t[1]);
                G.mult = nb::cast<std::vector<int>>(t[2]);
                b.groups.push_back(G);
            }
            b.at_infinity = nb::cast<bool>(d["infinity"]);
            b.sigma = src_of(d["sigma"]);
            if (!b.at_infinity) b.point = src_of(d["point"]);
            return b;
        };
        auto mat_dict = [](const H::BallMatrix& B) {
            nb::dict d;
            d["rows"] = B.rows;
            d["cols"] = B.cols;
            d["dump"] = B.dump;
            d["display"] = B.display;
            d["prec"] = B.prec;
            d["steps"] = B.steps;
            d["terms"] = B.terms;
            return d;
        };
        m.def(
            "holo_connect",
            [=](nb::handle ode, nb::handle path, nb::handle src, nb::handle dst, nb::handle right, long digits,
                long max_prec, double safety) {
                H::Ode o = ode_of(ode);
                std::vector<H::Source> pts = srcs_of(path);
                std::optional<H::LocalBasis> sb, db;
                if (!src.is_none()) sb = basis_of(src);
                if (!dst.is_none()) db = basis_of(dst);
                std::optional<std::vector<std::vector<H::Source>>> rt;
                if (!right.is_none()) {
                    rt.emplace();
                    for (auto row : right) rt->push_back(srcs_of(row));
                }
                H::ConnectOptions opt;
                opt.digits = digits;
                opt.max_prec = max_prec;
                opt.safety = safety;
                H::BallMatrix B;
                {
                    InterruptScope guard;
                    B = H::connect(o, pts, sb ? &*sb : nullptr, db ? &*db : nullptr, rt ? &*rt : nullptr, opt);
                }
                return mat_dict(B);
            },
            nb::arg("ode"), nb::arg("path"), nb::arg("src").none(), nb::arg("dst").none(), nb::arg("right").none(),
            nb::arg("digits") = 30, nb::arg("max_prec") = 1 << 16, nb::arg("safety") = 0.5);
        m.def("holo_frobenius_coefficients", [=](nb::handle basis, long nterms, long digits) {
            return H::frobenius_coefficients(basis_of(basis), nterms, digits);
        });
        m.def("holo_frobenius_radius", [=](nb::handle basis) { return H::frobenius_radius(basis_of(basis)); });
        m.def("holo_frobenius_remainder", [=](nb::handle basis, long N, double tau, double logbound, long digits) {
            return H::frobenius_remainder(basis_of(basis), N, tau, logbound, digits);
        });
        m.def("holo_singular_disks", [=](nb::handle ode, long digits) { return H::singular_disks(ode_of(ode), digits); });
        m.def(
            "holo_arb_jet",
            [=](const std::string& kind, nb::handle params, long p, nb::handle z, long order, long digits, bool regularized,
                int flags) { return H::arb_hyp_jet(kind, srcs_of(params), p, src_of(z), order, digits, regularized, flags); },
            nb::arg("kind"), nb::arg("params"), nb::arg("p"), nb::arg("z"), nb::arg("order"), nb::arg("digits"),
            nb::arg("regularized"), nb::arg("flags") = 0);
        m.def("holo_eval_2f1_terms", [=](nb::handle terms, long digits) {
            std::vector<std::vector<H::Source>> t;
            for (auto row : terms) t.push_back(srcs_of(row));
            return H::eval_2f1_terms(t, digits);
        });
        // HG4: Taylor/Laurent coefficients in t of pFq(a0 + alpha t; b0 + beta t; z0 + gamma t) (hypergeom/derivative.hpp);
        // returns (valuation, [ball dumps]).
        m.def(
            "hyp_parameter_series",
            [=](nb::handle a0, nb::handle alpha, nb::handle b0, nb::handle beta, nb::handle z0, nb::handle gz,
                const std::vector<long>& poles, long nterms, long len, long digits, bool regularized) {
                long val = 0;
                std::vector<std::string> out;
                {
                    InterruptScope guard;
                    out = wolfsymb::hypergeom::parameter_series(srcs_of(a0), srcs_of(alpha), srcs_of(b0), srcs_of(beta),
                                                                src_of(z0), src_of(gz), poles, nterms, len, digits,
                                                                regularized, val);
                }
                return nb::make_tuple(val, out);
            },
            nb::arg("a0"), nb::arg("alpha"), nb::arg("b0"), nb::arg("beta"), nb::arg("z0"), nb::arg("gz"),
            nb::arg("poles"), nb::arg("nterms"), nb::arg("len"), nb::arg("digits"), nb::arg("regularized") = false);
        m.def("holo_matrix_op", [=](const std::string& op, long n1, long m1, const std::vector<std::string>& a, long n2,
                                    long m2, const std::vector<std::string>& b, long digits) {
            return mat_dict(H::matrix_op(op, n1, m1, a, n2, m2, b, digits));
        });
    }

    // ---------------------------------------------------------------- HG5: Pfaffian systems and Horn sums
    // (cpp/holonomic/pfaffian.hpp; Python: wolfsymb.hypergeom.horn). A system crosses as a dict
    // {"nvars", "rank", "den": [(exps, coef)], "num": [[[(exps, coef)] per entry] per variable]}; numbers are
    // sources (Expr / Python number / ball dump string) as in the HG3 block.
    {
        namespace H = wolfsymb::holo;
        auto src_of = [](nb::handle h) -> H::Source {
            if (nb::isinstance<nb::str>(h)) return H::ball_source(nb::cast<std::string>(h));
            return H::expr_source(need(h, default_ctx()));
        };
        auto srcs_of = [src_of](nb::handle h) {
            std::vector<H::Source> v;
            for (auto x : h) v.push_back(src_of(x));
            return v;
        };
        auto mpoly_of = [src_of](nb::handle h) {
            H::MPoly p;
            for (auto term : h) {
                nb::tuple t = nb::cast<nb::tuple>(term);
                p.exps.push_back(nb::cast<std::vector<int>>(t[0]));
                p.coef.push_back(src_of(t[1]));
            }
            return p;
        };
        auto system_of = [mpoly_of](nb::handle h) {
            nb::dict d = nb::cast<nb::dict>(h);
            H::PfaffianSystem s;
            s.nvars = nb::cast<int>(d["nvars"]);
            s.rank = nb::cast<int>(d["rank"]);
            s.den = mpoly_of(d["den"]);
            for (auto mat : d["num"]) {
                s.num.emplace_back();
                for (auto entry : mat) s.num.back().push_back(mpoly_of(entry));
            }
            return s;
        };
        auto factors_of = [src_of](nb::handle h) {
            std::vector<H::HornFactor> v;
            for (auto f : h) {
                nb::tuple t = nb::cast<nb::tuple>(f);
                v.push_back(H::HornFactor{src_of(t[0]), nb::cast<std::vector<int>>(t[1])});
            }
            return v;
        };
        m.def(
            "holo_pfaffian_transport",
            [=](nb::handle system, nb::handle path, nb::handle right, long digits, long max_prec, double safety) {
                H::PfaffianSystem s = system_of(system);
                std::vector<std::vector<H::Source>> pts;
                for (auto p : path) pts.push_back(srcs_of(p));
                std::optional<std::vector<std::vector<H::Source>>> rt;
                if (!right.is_none()) {
                    rt.emplace();
                    for (auto row : right) rt->push_back(srcs_of(row));
                }
                H::ConnectOptions opt;
                opt.digits = digits;
                opt.max_prec = max_prec;
                opt.safety = safety;
                H::TransportResult R;
                {
                    InterruptScope guard;
                    R = H::pfaffian_transport(s, pts, rt ? &*rt : nullptr, opt);
                }
                nb::dict d;
                d["rows"] = R.matrix.rows;
                d["cols"] = R.matrix.cols;
                d["dump"] = R.matrix.dump;
                d["display"] = R.matrix.display;
                d["prec"] = R.matrix.prec;
                d["steps"] = R.matrix.steps;
                d["terms"] = R.matrix.terms;
                d["min_distance"] = R.min_distance;
                return d;
            },
            nb::arg("system"), nb::arg("path"), nb::arg("right").none(), nb::arg("digits") = 30,
            nb::arg("max_prec") = 1 << 16, nb::arg("safety") = 0.5);
        m.def(
            "holo_pfaffian_segment_singularities",
            [=](nb::handle system, nb::handle P, nb::handle Q, long digits) {
                return H::pfaffian_segment_singularities(system_of(system), srcs_of(P), srcs_of(Q), digits);
            },
            nb::arg("system"), nb::arg("P"), nb::arg("Q"), nb::arg("digits") = 30);
        m.def(
            "holo_horn_sum",
            [=](int nvars, nb::handle num, nb::handle den, nb::handle scale, nb::handle z,
                const std::vector<std::vector<int>>& thetas, long digits, long max_prec) {
                H::HornSum hs;
                hs.nvars = nvars;
                hs.num = factors_of(num);
                hs.den = factors_of(den);
                hs.scale = src_of(scale);
                std::vector<H::Source> zz = srcs_of(z);
                H::HornSumResult R;
                {
                    InterruptScope guard;
                    R = H::horn_sum(hs, zz, thetas, digits, max_prec);
                }
                nb::dict d;
                d["dump"] = R.dump;
                d["display"] = R.display;
                d["terms"] = R.terms;
                d["prec"] = R.prec;
                d["tail"] = R.tail;
                d["ratio"] = R.ratio;
                return d;
            },
            nb::arg("nvars"), nb::arg("num"), nb::arg("den"), nb::arg("scale"), nb::arg("z"), nb::arg("thetas"),
            nb::arg("digits") = 30, nb::arg("max_prec") = 1 << 16);
    }

    // ---------------------------------------------------------------- Appell heads: the numeric hook
    // (cpp/hypergeom/appell.hpp): outside the region of the double series, evaluate() calls
    // fn(kind, args, digits) -> ball dump (wolfsymb.hypergeom.appell, Pfaffian transport). Python errors become
    // the kernel's typed errors (WolfSymbError subclasses keep their class name and code).
    m.def("set_appell_hook", [](nb::object fn) {
        if (fn.is_none()) {
            wolfsymb::hypergeom::set_appell_hook(nullptr);
            return;
        }
        auto* keep = new nb::object(fn);  // never released: the hook may outlive the module's teardown order
        wolfsymb::hypergeom::set_appell_hook([keep](int kind, const std::vector<Expr>& args, long digits) {
            nb::gil_scoped_acquire gil;
            try {
                nb::list py;
                for (const Expr& e : args) py.append(nb::cast(e));
                return nb::cast<std::string>((*keep)(kind, py, digits));
            } catch (nb::python_error& e) {
                nb::handle v = e.value();
                std::string cls = nb::cast<std::string>(nb::handle(v.type()).attr("__name__"));
                std::string msg = nb::cast<std::string>(nb::str(v));
                if (nb::hasattr(v, "code")) {
                    nb::object code = v.attr("code");
                    if (nb::isinstance<nb::str>(code)) throw Error(cls, nb::cast<std::string>(code), msg);
                }
                throw UnsupportedDomainError(cls + ": " + msg);
            }
        });
    });

    // ---------------------------------------------------------------- HG6: fast double-precision path
    // (cpp/hypergeom/fast.hpp; Python: wolfsymb.hypergeom.fast). Complex arrays cross as contiguous float64 views
    // of complex128 data: params (rows, 2 (p + q)) with rows 1 (broadcast) or n, z (n, 2); the outputs are
    // written into caller-allocated arrays (values (n, 2), err (n), status (n), method (n), int8).
    {
        using DArr = nb::ndarray<const double, nb::c_contig, nb::device::cpu>;
        using DOut = nb::ndarray<double, nb::c_contig, nb::device::cpu>;
        using IOut = nb::ndarray<int8_t, nb::c_contig, nb::device::cpu>;
        m.def(
            "hyp_fast_eval",
            [](const std::string& kind, int p, int q, DArr params, DArr z, bool regularized, double tol, int fallback,
               int threads, long max_prec, int force_method, DOut values, DOut err, IOut status, IOut method) {
                namespace F = wolfsymb::hypergeom::fast;
                if (p < 0 || q < 0) throw std::invalid_argument("hyp_fast_eval: negative parameter count");
                size_t n = z.size() / 2, npar = (size_t)(p + q);
                size_t rows = npar ? params.size() / (2 * npar) : 1;
                if (npar && rows * 2 * npar != params.size()) throw std::invalid_argument("hyp_fast_eval: params shape");
                if (values.size() != 2 * n || err.size() != n || status.size() != n || method.size() != n)
                    throw std::invalid_argument("hyp_fast_eval: output shapes");
                F::Options opt;
                opt.tol = tol;
                opt.fallback = fallback;
                opt.regularized = regularized;
                opt.threads = threads;
                opt.max_prec = max_prec;
                opt.force_method = force_method;
                F::Kind k = F::kind_from_name(kind);
                static const F::cd kNoParams[1] = {F::cd(0.0)};
                const F::cd* pp = npar ? reinterpret_cast<const F::cd*>(params.data()) : kNoParams;
                {
                    InterruptScope guard;
                    nb::gil_scoped_release release;
                    F::eval_batch(k, p, q, pp, rows, reinterpret_cast<const F::cd*>(z.data()), n, opt,
                                  reinterpret_cast<F::cd*>(values.data()), err.data(), status.data(), method.data());
                }
            },
            nb::arg("kind"), nb::arg("p"), nb::arg("q"), nb::arg("params"), nb::arg("z"), nb::arg("regularized"),
            nb::arg("tol"), nb::arg("fallback"), nb::arg("threads"), nb::arg("max_prec"), nb::arg("force_method"),
            nb::arg("values"), nb::arg("err"), nb::arg("status"), nb::arg("method"));
    }

#ifdef WOLFSYMB_WITH_NEURAL
    // Neural simplifier runtime (wolf_neural_module/cpp), when built in.
    wolfsymb::neural::bind(m.def_submodule("neural"));
#endif
    // First series/diff/apart/factor calls without one-time page-in costs (tools/warmup.cpp); WOLFSYMB_NO_WARMUP=1
    // skips it.
    if (!std::getenv("WOLFSYMB_NO_WARMUP")) warm_up_kernel_paths();
}
