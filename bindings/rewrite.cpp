// Python bindings for the rewriting engine (cpp/rewrite). The thin Python layer is wolfsymb.rewrite.
//
// Patterns cross as nested tuples: ("lit", expr), ("blank", name, spec), ("seq", name, min, spec),
// ("call", head: FunctionHead | str, [args]), ("add", [args]), ("mul", [args]), ("pow", base, exp),
// ("cond", pattern, callable); spec is a tuple (type | None, kind | None, head | None, test | None).
// Callbacks run with the GIL held and receive a dict name -> Expr (or list of Expr for sequence variables).
#include <nanobind/nanobind.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include "expr/expr.hpp"
#include "rewrite/pattern.hpp"

namespace nb = nanobind;
using namespace wolfsymb;
using namespace wolfsymb::rw;

namespace {

Kind kind_from_string(const std::string& s) {
    if (s == "number") return Kind::Number;
    if (s == "constant") return Kind::Constant;
    if (s == "symbol") return Kind::Symbol;
    if (s == "call") return Kind::Call;
    if (s == "pow") return Kind::Pow;
    if (s == "mul") return Kind::Mul;
    if (s == "add") return Kind::Add;
    throw std::invalid_argument("unknown expression kind '" + s + "' (number, constant, symbol, call, pow, mul, add)");
}

Constraint parse_spec(nb::handle spec) {
    Constraint c;
    nb::tuple t = nb::cast<nb::tuple>(spec);
    if (!t[0].is_none()) {
        std::string name = nb::cast<std::string>(t[0]);
        auto ty = type_from_name(name);
        if (!ty) throw std::invalid_argument("unknown pattern type '" + name + "'");
        c.type = *ty;
    }
    if (!t[1].is_none()) c.kind = kind_from_string(nb::cast<std::string>(t[1]));
    if (!t[2].is_none()) {
        if (nb::isinstance<nb::str>(t[2])) c.head_name = nb::cast<std::string>(t[2]);
        else c.head = nb::cast<const Head*>(t[2]);
    }
    if (!t[3].is_none()) {
        nb::object fn = nb::borrow(t[3]);
        c.test = [fn](const Expr& e) { return nb::cast<bool>(fn(nb::cast(e))); };
    }
    return c;
}

nb::object binding_value(const Binding& s) {
    if (!s.is_seq) return nb::cast(s.one);
    nb::list l;
    for (const Expr& e : s.items) l.append(nb::cast(e));
    return std::move(l);
}

nb::dict to_dict(const Bindings& b) {
    nb::dict d;
    for (size_t i = 0; i < b.size(); ++i)
        if (b.slot(i).bound) d[nb::str(b.names()[i].c_str())] = binding_value(b.slot(i));
    return d;
}

PatPtr parse_pat(nb::handle h, Context* ctx);

std::vector<PatPtr> parse_list(nb::handle h, Context* ctx) {
    std::vector<PatPtr> out;
    for (nb::handle x : h) out.push_back(parse_pat(x, ctx));
    return out;
}

PatPtr parse_pat(nb::handle h, Context* ctx) {
    nb::tuple t = nb::cast<nb::tuple>(h);
    std::string tag = nb::cast<std::string>(t[0]);
    if (tag == "lit") return p_lit(nb::cast<Expr>(t[1]));
    if (tag == "blank") return p_blank(nb::cast<std::string>(t[1]), parse_spec(t[2]));
    if (tag == "seq") return p_seq(nb::cast<std::string>(t[1]), nb::cast<int>(t[2]), parse_spec(t[3]));
    if (tag == "call") {
        std::vector<PatPtr> args = parse_list(t[2], ctx);
        if (nb::isinstance<nb::str>(t[1])) {
            std::string name = nb::cast<std::string>(t[1]);
            bool has_seq = false;
            for (auto& a : args) has_seq |= a->kind == PKind::Seq;
            if (has_seq) return p_call_named(name, std::move(args));
            return p_call(ctx->function(name, (int)args.size()), std::move(args));
        }
        return p_call(nb::cast<const Head*>(t[1]), std::move(args));
    }
    if (tag == "add") return p_add(parse_list(t[1], ctx));
    if (tag == "mul") return p_mul(parse_list(t[1], ctx));
    if (tag == "pow") return p_pow(parse_pat(t[1], ctx), parse_pat(t[2], ctx));
    if (tag == "cond") {
        nb::object fn = nb::borrow(t[2]);
        return p_cond(parse_pat(t[1], ctx), [fn](const Bindings& b) { return nb::cast<bool>(fn(to_dict(b))); });
    }
    throw std::invalid_argument("unknown pattern node '" + tag + "'");
}

struct PyPattern {
    Pattern pat;
};

struct PyRule {
    Rule rule;
};

}  // namespace

void bind_rewrite(nb::module_& m) {
    nb::class_<PyPattern>(m, "RwPattern")
        .def("__init__", [](PyPattern* self, nb::handle tree, Context* ctx) {
            new (self) PyPattern{Pattern(parse_pat(tree, ctx ? ctx : Context::default_context()))};
        }, nb::arg("tree"), nb::arg("context").none() = nb::none())
        .def_prop_ro("names", [](const PyPattern& p) { return p.pat.names(); })
        // all matches (at most `limit` when nonzero), each a dict name -> Expr | list[Expr]
        .def("matches", [](const PyPattern& p, const Expr& e, size_t limit) {
            nb::list out;
            for_each_match(p.pat, e, [&](const Bindings& b) {
                out.append(to_dict(b));
                return limit == 0 || nb::len(out) < limit;
            });
            return out;
        }, nb::arg("expr"), nb::arg("limit") = 0)
        .def("match_q", [](const PyPattern& p, const Expr& e) { return first_match(p.pat, e).has_value(); });

    nb::class_<PyRule>(m, "RwRule")
        .def("__init__", [](PyRule* self, nb::handle lhs, nb::handle rhs, nb::handle cond, const std::string& name, Context* ctx) {
            Context* c = ctx ? ctx : Context::default_context();
            PatPtr l = parse_pat(lhs, c);
            CondFn cf;
            if (!cond.is_none()) {
                nb::object fn = nb::borrow(cond);
                cf = [fn](const Bindings& b) { return nb::cast<bool>(fn(to_dict(b))); };
            }
            if (nb::isinstance<nb::tuple>(rhs)) {
                new (self) PyRule{make_rule(l, parse_pat(rhs, c), cf, name)};
            } else {
                nb::object fn = nb::borrow(rhs);
                new (self) PyRule{make_rule_fn(l, [fn](const Bindings& b, Context*) { return nb::cast<Expr>(fn(to_dict(b))); }, cf, name)};
            }
        }, nb::arg("lhs"), nb::arg("rhs"), nb::arg("cond").none() = nb::none(), nb::arg("name") = "",
           nb::arg("context").none() = nb::none())
        // A rule compiled from an expression in one call (simprules: the rule database): the symbols named in
        // `variables` ([(name, test or None)]) become blanks, the rest is literal (pattern_from_expr, the same
        // tree as Pattern(lhs, variables=...)); with `rest` a sum or product left side also matches inside a larger
        // one (the other terms go to the possibly empty sequence variable `rest`). `rhs` is a callable on the
        // bindings dict returning an expression, `cond` an optional callable returning a bool.
        .def_static("from_expr", [](const Expr& lhs, nb::list variables, std::optional<std::string> rest, nb::object rhs,
                                    nb::object cond, const std::string& name) {
            std::vector<std::pair<std::string, VarSpec>> vars;
            for (nb::handle v : variables) {
                nb::tuple t = nb::cast<nb::tuple>(v);
                VarSpec spec;
                if (!t[1].is_none()) {
                    nb::object fn = nb::borrow(t[1]);
                    spec.con.test = [fn](const Expr& e) { return nb::cast<bool>(fn(nb::cast(e))); };
                }
                vars.emplace_back(nb::cast<std::string>(t[0]), std::move(spec));
            }
            PatPtr l = pattern_from_expr(lhs, vars);
            if (rest && (l->kind == PKind::Add || l->kind == PKind::Mul)) {
                std::vector<PatPtr> args = l->args;
                args.push_back(p_seq(*rest, 0));
                l = l->kind == PKind::Add ? p_add(std::move(args)) : p_mul(std::move(args));
            }
            CondFn cf;
            if (!cond.is_none()) cf = [cond](const Bindings& b) { return nb::cast<bool>(cond(to_dict(b))); };
            Context* ctx = lhs.ctx();
            // As rewrite.Rule: a right side returning a plain number gives that number in the rule's context.
            auto fn = [rhs, ctx](const Bindings& b, Context*) {
                nb::object v = rhs(to_dict(b));
                if (nb::isinstance<Expr>(v)) return nb::cast<Expr>(v);
                return nb::cast<Expr>(nb::module_::import_("wolfsymb._core").attr("number")(v, nb::cast(ctx, nb::rv_policy::reference)));
            };
            PyRule out{make_rule_fn(l, fn, cf, name)};
            return out;
        }, nb::arg("lhs"), nb::arg("variables"), nb::arg("rest").none(), nb::arg("rhs"), nb::arg("cond").none(),
           nb::arg("name") = "")
        .def_prop_ro("name", [](const PyRule& r) { return r.rule.name; })
        .def_prop_ro("names", [](const PyRule& r) { return r.rule.lhs.names(); });

    // (result, passes, rule applications)
    m.def("rw_rewrite", [](const Expr& e, const std::vector<PyRule*>& rules, bool fixpoint, size_t max_steps) {
        std::vector<const Rule*> rs;   // the rules by address (the list keeps them alive during the call)
        rs.reserve(rules.size());
        for (auto* r : rules) rs.push_back(&r->rule);
        RewriteStats st;
        Expr out = fixpoint ? rewrite_fixpoint(rs.data(), rs.size(), e, max_steps, &st) : rewrite(rs.data(), rs.size(), e, &st);
        return nb::make_tuple(out, st.steps, st.applications);
    }, nb::arg("expr"), nb::arg("rules"), nb::arg("fixpoint") = false, nb::arg("max_steps") = 65536);
}
