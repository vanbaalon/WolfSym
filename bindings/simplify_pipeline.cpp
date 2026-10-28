// Python bindings of the simplify pipeline (cpp/simplify, core plan wave 10, W10-1). The thin Python layer is
// wolfsymb.simppipe; the Python stages (simprules, powsimp, simpsearch, simplifyext) call it behind the wave-10 switch
// (wolfsymb._native; WOLFSYMB_PY_REFERENCE=1 selects the Python reference).
//
// The assumption oracle of a call is the C++ sign/interval oracle of the facts (cpp/zerotest/facts.hpp, W10-2) when
// the Assumptions object has one, else (and for a case the C++ oracle leaves to Python: ZtFallback) simprules.holds
// / simprules.ask on the Python object. The stages of other modules (trig.shift_reduce, contiguous_simplify,
// simpsearch.cancel_sums / radical_pairs, polylogsimp) are Python callables. Everything runs with the GIL held.
#include <cmath>
#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/stl/function.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include "core/deadline.hpp"
#include "expr/ops.hpp"
#include "poly/poly.hpp"
#include "simplify/pipeline.hpp"
#include "tools/simplify.hpp"
#include "tools/tools.hpp"
#include "simplify/powsimp.hpp"
#include "simplify/rules_db.hpp"
#include "simplify/valueprobe.hpp"
#include "zerotest/facts.hpp"

namespace wolfsymb {
void simplify_session(bool open);   // cpp/tools/simplify.cpp: the work budget shared by the searches of one call
}

namespace nb = nanobind;
using namespace wolfsymb;
using namespace wolfsymb::simp;

namespace {

// The Python callables, immortal (never released: their owners outlive the interpreter's finalisation otherwise).
struct PyFns {
    nb::object holds, ask, bind, unbind;  // simprules.holds, ask, bind, unbind (set by simp_configure)
};
PyFns& fns() {
    static PyFns* f = new PyFns();
    return *f;
}

// The oracle of one Assumptions object, kept for the top-level call (simp_clear_call_caches drops them).
class PyOracle final : public Oracle {
public:
    PyOracle(nb::object facts, bool native) : facts_(std::move(facts)) {
        if (native) {
            try {
                nb::object n = facts_.attr("_native_core")();
                if (!n.is_none()) {
                    native_obj_ = n;
                    native_ = nb::cast<const zt::Facts*>(n);
                }
            } catch (const std::exception&) {
                native_ = nullptr;
            }
        }
    }
    const nb::object& facts() const { return facts_; }

    Tri ask(const Expr& pred) override {
        auto it = asks_.find(pred);
        if (it != asks_.end()) return it->second;
        Tri r = Tri::Unknown;
        bool done = false;
        if (native_ && pred.ctx() == Context::default_context()) {
            try {
                zt::Tri t = native_->ask(pred);
                r = t == zt::Tri::True ? Tri::True : t == zt::Tri::False ? Tri::False : Tri::Unknown;
                done = true;
            } catch (const zt::Fallback&) {
            }
        }
        if (!done) {
            nb::object v = fns().ask(facts_, pred);
            r = v.is_none() ? Tri::Unknown : (nb::cast<bool>(v) ? Tri::True : Tri::False);
        }
        asks_.emplace(pred, r);
        return r;
    }

    bool holds(const Expr& pred) override {
        auto it = holds_.find(pred);
        if (it != holds_.end()) return it->second;
        bool r = false, done = false;
        if (native_ && pred.ctx() == Context::default_context()) {
            try {
                r = native_->holds(pred);
                done = true;
            } catch (const zt::Fallback&) {
            }
        }
        if (!done) r = nb::cast<bool>(fns().holds(facts_, pred));
        holds_.emplace(pred, r);
        return r;
    }

private:
    nb::object facts_, native_obj_;
    const zt::Facts* native_ = nullptr;
    ExprMap<Tri> asks_;
    ExprMap<bool> holds_;
};

struct OracleCache {
    std::unordered_map<PyObject*, std::shared_ptr<PyOracle>> by_facts;  // a call in progress holds its own reference
    bool native = true;
};
OracleCache& oracles() {
    static OracleCache* c = new OracleCache();
    return *c;
}

std::shared_ptr<PyOracle> oracle_for(nb::handle facts) {
    auto& c = oracles();
    auto it = c.by_facts.find(facts.ptr());
    if (it != c.by_facts.end()) return it->second;
    if (c.by_facts.size() > 64) c.by_facts.clear();
    auto o = std::make_shared<PyOracle>(nb::borrow(facts), c.native);
    c.by_facts.emplace(facts.ptr(), o);
    return o;
}

nb::object facts_of(Oracle& o) { return static_cast<PyOracle&>(o).facts(); }


struct PyBound {
    explicit PyBound(const nb::object& facts) { fns().bind(facts); }
    ~PyBound() {
        try {
            fns().unbind();
        } catch (...) {
        }
    }
};

std::vector<std::string> str_list(nb::handle h) {
    std::vector<std::string> out;
    for (nb::handle x : h) out.push_back(nb::cast<std::string>(x));
    return out;
}

class PyClock final : public simp::Clock {
public:
    explicit PyClock(nb::object c) : left_(c.attr("left")) {}
    double left() override { return nb::cast<double>(left_()); }

private:
    nb::object left_;
};

}  // namespace

namespace {

// simpsearch._extend through extend_core (simppipe.extend_core), shared by simp_extend and the rational pipeline.
Expr extend_impl(const Expr& e, nb::handle facts, std::function<Expr(const Expr&)> search_fn, nb::tuple lim_t,
                 nb::object clock, bool rules_on, bool equivalence, nb::object trace, nb::handle cancel_sums,
                 nb::handle radical_pairs, nb::handle polylog) {
    StageScope stage;
    std::shared_ptr<PyOracle> op = oracle_for(facts);
    PyOracle& o = *op;
    ExtendLimits lim;
    lim.max_states = nb::cast<long>(lim_t[0]);
    lim.max_moves = nb::cast<long>(lim_t[1]);
    lim.subset = nb::cast<long>(lim_t[2]);
    lim.max_tests = nb::cast<long>(lim_t[3]);
    lim.seconds = nb::cast<double>(lim_t[4]);
    PyClock ck(clock);
    nb::object lim_obj = lim_t[5];   // the SearchLimits object itself, for the Python tidy hooks
    nb::object facts_obj = nb::borrow(facts);
    nb::object cs = nb::borrow(cancel_sums), rp = nb::borrow(radical_pairs), pl = nb::borrow(polylog);
    nb::dict signs;
    TidyHooks th;
    th.cancel_sums = [&](const Expr& x, const std::function<Expr(const Expr&)>& s) {
        nb::object py_s = nb::cpp_function([&s](const Expr& y) { return s(y); });
        return nb::cast<Expr>(cs(x, facts_obj, clock, lim_obj, py_s, signs));
    };
    th.radical_pairs = [&](const Expr& x, const std::function<Expr(const Expr&)>& s) {
        nb::object py_s = nb::cpp_function([&s](const Expr& y) { return s(y); });
        return nb::cast<Expr>(rp(x, facts_obj, py_s, signs));
    };
    th.polylog_normal_form = [&](const Expr& x) {
        nb::object r = pl(x, facts_obj);
        return r.is_none() ? Expr() : nb::cast<Expr>(r);
    };
    std::vector<std::pair<std::string, Expr>> tr;
    Expr out = extend_core(e, o, search_fn, lim, ck, rules_on, equivalence, th, trace.is_none() ? nullptr : &tr);
    if (!trace.is_none())
        for (auto& [name, val] : tr) {
            nb::dict d;
            d["action"] = name;
            d["result"] = val;
            trace.attr("append")(d);
        }
    return out;
}

// The Python pieces of the rational pipeline (set by simp_rational_configure; immortal).
struct RationalFns {
    nb::object inner, cancel_sums, radical_pairs, polylog, clock_cls, simpsearch, simplifyext, hook;
    const HeadSet* gamma_heads = nullptr;
    bool ready = false;
};
RationalFns& rfns() {
    static RationalFns* f = new RationalFns();
    return *f;
}

// api._simplify_search for a rational input: no special values and no trigonometric stage can apply, so it is the
// kernel search alone. nullopt when the value is not rational (the caller then falls back to Python).
std::optional<Expr> rational_search(const Expr& x, long max_states, long max_candidates, long patience) {
    SimplifyStrategy st;
    SimplifyOptions o;
    o.measure = "leaf_count";
    o.seconds = 60.0;
    o.max_states = max_states;
    o.max_candidates = max_candidates;
    o.patience = patience;
    SimplifyResult r;
    {
        nb::gil_scoped_release release;
        InterruptScope interruptible;
        r = simplify(x, st, o);
    }
    if (!is_rational_in_symbols(r.value)) return std::nullopt;
    return r.value;
}

// pre_simplify for a rational expression: powsimp, the rule database, and the scan that decides whether the radical
// and Gamma passes could act (then nullopt: the Python pipeline runs).
std::optional<Expr> rational_pre(const Expr& e, Oracle& o, bool strict) {
    Expr x = powsimp(e, o, true, true, strict);
    x = apply_rules(x, o);
    auto [rad, gam] = scan(x, rfns().gamma_heads);
    if (rad || gam) return std::nullopt;
    return x;
}

// is_rational_in_symbols(e) with plain symbols (no assumption flags), by an early-exit traversal of at most `budget`
// nodes (shared subexpressions are visited again: the budget bounds that too); sets has_symbol.
bool plain_rational(const Expr& e, int& budget, bool& has_symbol) {
    if (--budget < 0) return false;
    switch (e.kind()) {
        case Kind::Number: return true;
        case Kind::Symbol:
            has_symbol = true;
            return as<SymbolNode>(e).assumptions == 0;
        case Kind::Add:
            for (const Expr& t : as<AddNode>(e).terms)
                if (!plain_rational(t, budget, has_symbol)) return false;
            return true;
        case Kind::Mul:
            for (const Expr& t : as<MulNode>(e).factors)
                if (!plain_rational(t, budget, has_symbol)) return false;
            return true;
        case Kind::Pow: {
            auto& p = as<PowNode>(e);
            if (!is_integer_number(p.exp) || is_number(p.base)) return false;
            return plain_rational(p.base, budget, has_symbol);
        }
        default: return false;
    }
}

// api._simplify_impl_body (defaults: simplify's budget and patience, no report) for a rational input without
// assumptions, the stages in the reference order. nullopt: some stage needs the Python pipeline.
std::optional<Expr> rational_pipeline(const Expr& original, nb::handle facts) {
    RationalFns& R = rfns();
    if (!R.ready && !R.hook.is_valid()) return std::nullopt;
    Kind k = original.kind();
    if (k != Kind::Add && k != Kind::Mul && k != Kind::Pow) return std::nullopt;
    if (original.ctx() != Context::default_context()) return std::nullopt;
    {
        int budget = 400;   // larger inputs take the Python pipeline
        bool has_symbol = false;
        if (!plain_rational(original, budget, has_symbol) || !has_symbol) return std::nullopt;
    }
    if (!R.ready) R.hook();   // the Python modules are bound at the first eligible call (simppipe._rational_configure)
    nb::handle limits = R.simpsearch.attr("SIMPLE");
    long patience;
    {
        nb::tuple ar = nb::cast<nb::tuple>(R.simplifyext.attr("AUTO_RATIONAL"));   // simplifyext.kernel_patience("auto", rational)
        long m = nb::cast<long>(ar[0]);
        patience = -(10000 * (m != 8 ? m : 0) + 100 * (long)std::lround(10 * nb::cast<double>(ar[1])) +
                     (long)std::lround(10 * nb::cast<double>(R.simplifyext.attr("AUTO_K"))));
    }
    StageScope stage;
    std::shared_ptr<PyOracle> op = oracle_for(facts);
    Oracle& o = *op;
    if (refine_needed(original)) return std::nullopt;
    auto pre = rational_pre(original, o, true);
    if (!pre) return std::nullopt;
    Expr e = *pre;
    if (shape(e) != 1) return std::nullopt;
    if (auto fp = fast_path_rational(e)) return *fp;
    if (!is_rational_in_symbols(e)) return std::nullopt;
    auto found = rational_search(e, 200, 64, patience);
    if (!found) return std::nullopt;
    Expr value = *found;
    auto post = rational_pre(value, o, false);
    if (!post) return std::nullopt;
    value = *post;
    RationalFns& F = rfns();
    std::function<Expr(const Expr&)> search_fn = [&F](const Expr& x) -> Expr {
        if (is_rational_in_symbols(x))
            if (auto r = rational_search(x, 40, 32, 15)) return *r;
        return nb::cast<Expr>(F.inner(x));
    };
    nb::tuple lim_t = nb::make_tuple(limits.attr("max_states"), limits.attr("max_moves"), limits.attr("subset"),
                                     limits.attr("max_tests"), limits.attr("seconds"), limits);
    nb::object clock = F.clock_cls(lim_t[4]);
    try {
        value = extend_impl(value, facts, search_fn, lim_t, clock, true, true, nb::none(), F.cancel_sums,
                            F.radical_pairs, F.polylog);
    } catch (const nb::python_error& ex) {   // simpsearch.extend: an unsupported shape leaves the first stage's value
        if (!(ex.matches(PyExc_ValueError) || ex.matches(PyExc_TypeError) || ex.matches(PyExc_ArithmeticError) ||
              ex.matches(PyExc_KeyError) || ex.matches(PyExc_IndexError)))
            throw;
    } catch (const TimeBudgetExceeded&) {
        throw;
    } catch (const ExpansionBudgetExceeded&) {
        throw;
    } catch (const OperationAborted&) {
        throw;
    } catch (const std::exception&) {
        return std::nullopt;   // another error: the Python pipeline maps it as the reference does
    }
    if (value != original && leaf_count(value) > leaf_count(original)) return original;   // never larger than the input
    return value;
}

}  // namespace

void bind_simplify_pipeline(nb::module_& m) {
    // simp_rational_configure(inner, cancel_sums, radical_pairs, polylog, clock_cls, gamma_heads, simpsearch, simplifyext)
    m.def("simp_rational_configure", [](nb::object inner, nb::object cs, nb::object rp, nb::object pl, nb::object clock_cls,
                                        nb::handle gamma_heads, nb::object ss, nb::object sx) {
        RationalFns& F = rfns();
        F.inner = inner;
        F.cancel_sums = cs;
        F.radical_pairs = rp;
        F.polylog = pl;
        F.clock_cls = clock_cls;
        F.simpsearch = ss;
        F.simplifyext = sx;
        std::vector<std::string> names;
        for (nb::handle h : gamma_heads) names.push_back(nb::cast<std::string>(h));
        F.gamma_heads = heads_of_names(names);
        F.ready = true;
    });
    m.def("simp_rational_hook", [](nb::object hook) { rfns().hook = hook; });
    // simp_rational(e, facts) -> the value of simplify(e) or None (see rational_pipeline)
    m.def("simp_rational", [](const Expr& e, nb::handle facts) -> std::optional<Expr> {
        return rational_pipeline(e, facts);
    });
    // simp_configure(index, loader, functions): index = (triggers, rules_heads, expanding_heads, n_moves, table_names,
    // by_head, by_kind, sat); loader(which, i, full) as RuleLoader (see rules_db.hpp); functions = dict of the Python
    // callables (holds, ask, bind, unbind, shift_reduce, contiguous).
    m.def("simp_configure", [](nb::tuple index, nb::callable loader, nb::dict py) {
        RuleIndex ix;
        ix.triggers = str_list(index[0]);
        for (int w = 0; w < 2; ++w)
            for (nb::handle row : index[1 + w]) {
                nb::tuple t = nb::cast<nb::tuple>(row);
                ix.heads[w].emplace_back(str_list(t[0]), str_list(t[1]));
            }
        ix.n_moves = nb::cast<size_t>(index[3]);
        ix.table_names = str_list(index[4]);
        for (auto [k, v] : nb::cast<nb::dict>(index[5])) {
            std::vector<int> ks;
            for (nb::handle x : v) ks.push_back(nb::cast<int>(x));
            ix.by_head[nb::cast<std::string>(k)] = ks;
        }
        for (auto [k, v] : nb::cast<nb::dict>(index[6])) {
            std::vector<int> ks;
            for (nb::handle x : v) ks.push_back(nb::cast<int>(x));
            ix.by_kind[nb::cast<std::string>(k)] = ks;
        }
        for (nb::handle row : index[7]) {
            nb::tuple t = nb::cast<nb::tuple>(row);
            ix.sat.emplace_back(nb::cast<int>(t[0]), str_list(t[1]), str_list(t[2]));
        }
        nb::object load = loader;
        RuleLoader rl = [load](int which, int i, bool full, RuleText& out) {
            nb::tuple t = nb::cast<nb::tuple>(load(which, i, full));
            if (!full) {
                out.name = nb::cast<std::string>(t[0]);
                out.lhs = nb::cast<Expr>(t[1]);
                out.vars = str_list(t[2]);
                out.sub_vars = str_list(t[3]);
                for (nb::handle p : t[4]) {
                    nb::tuple pt = nb::cast<nb::tuple>(p);
                    out.types.emplace_back(nb::cast<std::string>(pt[0]), nb::cast<std::string>(pt[1]));
                }
                out.cost = nb::cast<long>(t[5]);
                out.fn = nb::cast<std::string>(t[6]);
                out.has_when = nb::cast<bool>(t[7]);
            } else {
                if (!t[0].is_none()) out.rhs = nb::cast<Expr>(t[0]);
                out.when.clear();
                for (nb::handle alt : t[1]) {
                    std::vector<Expr> ps;
                    for (nb::handle p : alt) ps.push_back(nb::cast<Expr>(p));
                    out.when.push_back(std::move(ps));
                }
            }
        };
        set_rule_db(std::make_shared<RuleDb>(std::move(ix), std::move(rl)));
        fns().holds = py["holds"];
        fns().ask = py["ask"];
        fns().bind = py["bind"];
        fns().unbind = py["unbind"];
        nb::object shift = py["shift_reduce"], contig = py["contiguous"];
        Hooks& h = hooks();
        h.shift_reduce = [shift](const Expr& e, Oracle& o) {
            nb::object f = facts_of(o);
            PyBound bound(f);   // apply_rules runs shift_reduce inside simprules.bind(facts)
            return nb::cast<Expr>(shift(e, f));
        };
        h.contiguous = [contig](const Expr& e) { return nb::cast<Expr>(contig(e)); };
        h.fatal = [](const std::exception& ex) {
            if (auto* pe = dynamic_cast<const nb::python_error*>(&ex)) return !pe->matches(PyExc_Exception);
            return false;
        };
    });
    m.def("simp_set_native_oracle", [](bool on) {
        oracles().native = on;
        oracles().by_facts.clear();
    });
    m.def("simp_session", [](bool open) { simplify_session(open); });   // work budget shared by the searches of one call
    m.def("simp_clear_call_caches", []() {
        oracles().by_facts.clear();
        clear_call_caches();
    });
    m.def("simp_apply_rules", [](const Expr& e, nb::handle facts) {
        StageScope stage;
        return apply_rules(e, *oracle_for(facts));
    });
    m.def("simp_atan_linear", [](const Expr& e) {
        StageScope stage;
        return atan_linear(e);
    });
    m.def("simp_relevant", [](const Expr& e) {
        StageScope stage;
        return rule_db()->relevant(e);
    });
    m.def("simp_powsimp", [](const Expr& e, nb::handle facts, bool powers, bool logs, bool strict) {
        StageScope stage;
        return powsimp(e, *oracle_for(facts), powers, logs, strict);
    }, nb::arg("expr"), nb::arg("facts"), nb::arg("powers") = true, nb::arg("logs") = true, nb::arg("strict") = false);
    m.def("simp_has_powsimp_candidates", [](const Expr& e) {
        StageScope stage;
        return has_powsimp_candidates(e);
    });
    m.def("simp_rule_moves", [](const Expr& e, nb::handle facts, long max_moves) {
        StageScope stage;
        return rule_moves(e, *oracle_for(facts), max_moves);
    });
    // simp_extend(e, facts, search, (max_states, max_moves, subset, max_tests, seconds), clock, rules_on,
    //             equivalence, trace, cancel_sums, radical_pairs, polylog_normal_form): simpsearch._extend
    m.def("simp_extend", [](const Expr& e, nb::handle facts, nb::callable search, nb::tuple lim_t, nb::object clock,
                            bool rules_on, bool equivalence, nb::object trace, nb::callable cancel_sums,
                            nb::callable radical_pairs, nb::callable polylog) {
        std::function<Expr(const Expr&)> search_fn = [search](const Expr& x) { return nb::cast<Expr>(search(x)); };
        return extend_impl(e, facts, search_fn, lim_t, clock, rules_on, equivalence, trace, cancel_sums,
                           radical_pairs, polylog);
    });
    m.def("simp_two_roots", [](const Expr& e) {
        StageScope stage;
        return two_roots(e);
    });
    // simp_scan(e, heads): `heads` a frozenset of names (a module constant: its head set is kept per object)
    m.def("simp_scan", [](const Expr& e, nb::handle gamma_heads) {
        StageScope stage;
        static auto* sets = new std::unordered_map<PyObject*, std::pair<nb::object, const HeadSet*>>();
        auto it = sets->find(gamma_heads.ptr());
        if (it == sets->end()) {
            std::vector<std::string> names;
            for (nb::handle h : gamma_heads) names.push_back(nb::cast<std::string>(h));
            it = sets->emplace(gamma_heads.ptr(), std::make_pair(nb::borrow(gamma_heads), heads_of_names(names))).first;
        }
        auto [rad, gam] = scan(e, it->second.second);
        return nb::make_tuple(nb::bool_(rad), nb::bool_(gam));
    });
    // simp_values_possible(e, sv_heads): (special_values may change e, exact_values may change e); see valueprobe.hpp
    m.def("simp_values_possible", [](const Expr& e, nb::handle sv_heads) {
        StageScope stage;
        static auto* sets = new std::unordered_map<PyObject*, std::pair<nb::object, const HeadSet*>>();
        auto it = sets->find(sv_heads.ptr());
        if (it == sets->end()) {
            std::vector<std::string> names;
            for (nb::handle h : sv_heads) names.push_back(nb::cast<std::string>(h));
            it = sets->emplace(sv_heads.ptr(), std::make_pair(nb::borrow(sv_heads), heads_of_names(names))).first;
        }
        auto [sv, ex] = values_possible(e, it->second.second);
        return nb::make_tuple(nb::bool_(sv), nb::bool_(ex));
    });
    m.def("simp_radical_pass_possible", [](const Expr& e) {
        StageScope stage;
        return radical_pass_possible(e);
    });
    m.def("simp_has_complex_number", [](const Expr& e) {
        StageScope stage;
        return has_complex_number(e);
    });
    m.def("simp_refine_needed", [](const Expr& e) {
        StageScope stage;
        return refine_needed(e);
    });
    m.def("simp_refine_needed_plain", [](const Expr& e) {
        StageScope stage;
        return refine_needed_plain(e);
    });
    m.def("simp_shape", [](const Expr& e) -> nb::object {
        StageScope stage;
        int s = shape(e);
        if (s == 3) throw nb::type_error("not a real number");
        if (s == 0) return nb::none();
        return nb::str(s == 1 ? "rational" : "trig");
    });
    m.def("simp_fast_path_rational", [](const Expr& e) {
        StageScope stage;
        return fast_path_rational(e);
    });
    m.def("simp_heads", [](const Expr& e) -> nb::object {
        StageScope stage;
        const HeadSet* h = heads(e);
        if (!h) return nb::none();
        nb::list l;
        for (uint32_t id : h->ids) l.append(nb::str(name_of(id).c_str()));
        return nb::frozenset(l);
    });
}
