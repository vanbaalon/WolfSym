// E-graph (cpp/rewrite/egraph.hpp, core plan C9 part 2) and the equality-saturation stage of simplify.
#include <catch2/catch_test_macros.hpp>

#include "expr/expr.hpp"
#include "io/lower.hpp"
#include "poly/poly.hpp"
#include "rewrite/egraph.hpp"
#include "rewrite/pattern.hpp"
#include "tools/simplify.hpp"
#include "tools/tools.hpp"

using namespace wolfsymb;

namespace {

Context* C() { return Context::default_context(); }
Expr S(const std::string& text) {
    ReadOptions o;
    o.ctx = C();
    return parse_text(text, "surface", o);
}
double lc(const Expr& e) { return (double)leaf_count(e); }

}  // namespace

TEST_CASE("e-graph: hash-consing shares equal subexpressions", "[egraph]") {
    eg::EGraph g;
    eg::Id a = g.add(S("sin(x) + x*y"));
    eg::Id b = g.add(S("x*y + sin(x)"));   // the same L0 node
    REQUIRE(a == b);
    eg::Id xy = g.lookup(S("x*y"));
    REQUIRE(xy != eg::kNoClass);
    size_t nodes = g.num_nodes();
    g.add(S("x*y + 2"));                    // x*y is reused: one new sum and the constant
    REQUIRE(g.num_nodes() == nodes + 2);
}

TEST_CASE("e-graph: merging restores congruence on rebuild", "[egraph]") {
    eg::EGraph g;
    eg::Id fa = g.add(S("sin(a) + 1"));
    eg::Id fb = g.add(S("sin(b) + 1"));
    REQUIRE(g.find(fa) != g.find(fb));
    g.merge(g.add(S("a")), g.add(S("b")));
    REQUIRE(g.find(fa) != g.find(fb));   // deferred: congruence only after rebuild()
    REQUIRE(g.rebuild() >= 1);
    REQUIRE(g.find(fa) == g.find(fb));   // a = b gives sin(a) = sin(b), then sin(a) + 1 = sin(b) + 1
    REQUIRE(g.find(g.lookup(S("sin(a)"))) == g.find(g.lookup(S("sin(b)"))));
}

TEST_CASE("e-graph: extraction combines the cheapest member of every class", "[egraph]") {
    eg::EGraph g;
    Expr e = S("sin((x^2 - 1)/(x - 1)) * (y^2 + 2*y + 1)");   // a product: a sum inside a sum is flattened
    eg::Id root = g.add(e);
    g.merge(g.add(S("(x^2 - 1)/(x - 1)")), g.add(S("x + 1")));
    g.merge(g.add(S("y^2 + 2*y + 1")), g.add(S("(y + 1)^2")));
    g.rebuild();
    auto best = g.extract(lc);
    REQUIRE(best[g.find(root)].expr == S("sin(x + 1) * (y + 1)^2"));
    REQUIRE(best[g.find(root)].cost == lc(S("sin(x + 1) * (y + 1)^2")));
}

TEST_CASE("e-graph: rules from cpp/rewrite merge their right-hand sides", "[egraph]") {
    using namespace rw;
    eg::EGraph g;
    eg::Id root = g.add(S("sin(u)^2 + cos(u)^2 + z"));
    PatPtr lhs = p_add({p_pow(p_call(C()->builtin(Builtin::Sin), {p_blank("a")}), p_lit(S("2"))),
                        p_pow(p_call(C()->builtin(Builtin::Cos), {p_blank("a")}), p_lit(S("2"))), p_seq("rest", 0)});
    std::vector<Rule> rules{make_rule(lhs, p_add({p_lit(S("1")), p_seq("rest", 0)}), {}, "pythagoras")};
    REQUIRE(g.apply_rules(rules) == 1);
    auto best = g.extract(lc);
    REQUIRE(best[g.find(root)].expr == S("z + 1"));
    REQUIRE(g.find(g.lookup(S("z + 1"))) == g.find(root));
}

TEST_CASE("simplify: the e-graph stage agrees with the search on small inputs", "[egraph]") {
    const char* cases[] = {"(x^3 - 27)/(x - 3)", "1/(x - 3) - 1/(x + 3)", "1/(x*(x + 3)) + 1/(3*(x + 3))",
                           "(1/x + 1/3)/(1/x - 1/3)", "exp(y)*(x^2 - 9)/(x - 3)", "3*(cos(x)^4 - sin(x)^4)",
                           "3*m*w^2*(cos(t*w)^2 + sin(t*w)^2)/2", "(x^2 - 9)/(x + 3) + sin(y)"};
    for (const char* text : cases) {
        Expr e = S(text);
        SimplifyOptions o;
        o.patience = -160015;
        SimplifyResult search = simplify(e, SimplifyStrategy{}, o);
        o.egraph = 1;
        SimplifyResult eg = simplify(e, SimplifyStrategy{}, o);
        INFO(text);
        REQUIRE(eg.egraph_rounds >= 1);
        REQUIRE(eg.cost_after <= search.cost_after);
        REQUIRE(eg.cost_after == lc(eg.value));
        // Every move is an exact identity: the forms are equal as rational functions of their atoms.
        REQUIRE(together(sub(eg.value, search.value)) == S("0"));
    }
}

TEST_CASE("simplify: the e-graph stage stops at the proved lower bound", "[egraph]") {
    SimplifyOptions o;
    o.egraph = 1;
    SimplifyResult r = simplify(S("(x^2 - 4)/(x + 2) + sin(y)"), SimplifyStrategy{}, o);
    REQUIRE(r.status == "saturated");
    REQUIRE(r.value == S("x + sin(y) - 2"));
    REQUIRE(r.trace.size() == 1);
    REQUIRE(r.trace[0].action.op == "egraph");
}
