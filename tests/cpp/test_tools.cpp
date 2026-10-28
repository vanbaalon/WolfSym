// Kernel tools for search and learning: structure, transformations, digests,
// modular evaluation and time budgets.
#include <catch2/catch_test_macros.hpp>

#include <cstdlib>
#include <thread>

#include "core/deadline.hpp"
#include "core/sha256.hpp"
#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "poly/poly.hpp"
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
Expr V(const char* n) { return symbol(C(), n); }

}  // namespace

TEST_CASE("sha256 matches FIPS test vectors", "[tools]") {
    REQUIRE(sha256_hex("") == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");
    REQUIRE(sha256_hex("abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
    REQUIRE(sha256_hex("abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq") ==
            "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1");
    REQUIRE(sha256_hex(std::string(1000, 'a')).substr(0, 16) == "41edece42d63e8d9");
}

TEST_CASE("digest is stable and structural", "[tools]") {
    REQUIRE(digest(S("x + y")) == digest(S("y + x")));
    REQUIRE(digest(S("x + y")) != digest(S("x - y")));
    REQUIRE(digest(symbol(C(), "x", kPositive)) != digest(V("x")));
    REQUIRE(digest(S("x")).size() == 64);
}

TEST_CASE("argument view and paths", "[tools]") {
    Expr e = S("3 + 2*x*y + sin(x)^2");
    REQUIRE(args_view(e).size() == 3);
    REQUIRE(from_args(e, args_view(e)) == e);
    REQUIRE(subexpr_at(e, {}) == e);
    Expr t = subexpr_at(e, {2});
    REQUIRE((t == S("2*x*y") || t == S("sin(x)^2")));
    // Replace only one occurrence even when the subexpression is shared.
    Expr f = S("sin(x) + sin(x)^2");
    std::vector<int> path;
    auto a = args_view(f);
    for (size_t i = 0; i < a.size(); ++i)
        if (a[i] == S("sin(x)")) path = {(int)i};
    REQUIRE(replace_at(f, path, V("y")) == S("y + sin(x)^2"));
    REQUIRE_THROWS_AS(subexpr_at(e, {7}), UnsupportedDomainError);
}

TEST_CASE("leaf count follows Mathematica", "[tools]") {
    // Values computed with LeafCount in Mathematica 15.
    REQUIRE(leaf_count(S("x")) == 1);
    REQUIRE(leaf_count(S("1/2")) == 3);
    REQUIRE(leaf_count(S("x + 1")) == 3);
    REQUIRE(leaf_count(S("x - y")) == 5);           // Plus[x, Times[-1, y]]
    REQUIRE(leaf_count(S("x/2")) == 5);             // Times[Rational[1, 2], x]
    REQUIRE(leaf_count(S("1/(x + 1)^2")) == 5);     // Power[Plus[1, x], -2]
    REQUIRE(leaf_count(S("sqrt(x)")) == 5);         // Power[x, Rational[1, 2]]
    REQUIRE(leaf_count(S("exp(x)")) == 3);          // Power[E, x]
    REQUIRE(leaf_count(S("I*x")) == 5);             // Times[Complex[0, 1], x]
    REQUIRE(leaf_count(S("3*x*y - 2*x^2")) == 10);
    REQUIRE(leaf_count(S("sin(x)")) == 2);
    REQUIRE(leaf_count(S("diff[x](f(x))")) == 4);   // Derivative[1][f][x]
}

TEST_CASE("statistics and polynomial information", "[tools]") {
    Stats s = stats(S("x^2 + 3*x*y - 1/(z + 1)"));
    REQUIRE(s.term_count == 3);
    REQUIRE(s.rational_in_symbols);
    REQUIRE_FALSE(s.polynomial);
    REQUIRE(s.leaf_count == leaf_count(S("x^2 + 3*x*y - 1/(z + 1)")));
    REQUIRE(stats(S("(1 + I)*x")).gaussian);
    REQUIRE(stats(S("sin(x)")).calls == 1);

    PolyInfo p = poly_info(S("(2*x + 4*y)^2"), {});
    REQUIRE(p.degrees == std::vector<long>{2, 2});
    REQUIRE(p.total_degree == 2);
    REQUIRE(p.term_count == 3);
    REQUIRE(p.content == Num(4));
    REQUIRE(p.numeric_coefficients);
    PolyInfo q = poly_info(S("a*x^3 + x/3"), {V("x")});
    REQUIRE(q.degrees == std::vector<long>{3});
    REQUIRE_FALSE(q.numeric_coefficients);
    REQUIRE_THROWS_AS(poly_info(S("1/x"), {V("x")}), UnsupportedDomainError);
}

TEST_CASE("numerator, denominator and factor_terms", "[tools]") {
    REQUIRE(numerator(S("x/2 + 1/y")) == S("x*y + 2"));
    REQUIRE(denominator(S("x/2 + 1/y")) == S("2*y"));
    REQUIRE(factor_terms(S("6*x^2 + 4*x")) == S("2*x*(3*x + 2)"));
    REQUIRE(factor_terms(S("-2*x - 2")) == S("-2*(x + 1)"));
    REQUIRE(factor_terms(S("x/2 + y/4")) == S("(2*x + y)/4"));
    REQUIRE(factor_terms(S("x + y")) == S("x + y"));
    REQUIRE(factor_terms(S("x^2*y + x*y^3")) == S("x*y*(x + y^2)"));
}

TEST_CASE("collect", "[tools]") {
    REQUIRE(collect(S("a*x + b*x + c"), {V("x")}) == S("(a + b)*x + c"));
    REQUIRE(collect(S("(x + a)^2 + b*x"), {V("x")}) == S("x^2 + (2*a + b)*x + a^2"));
    REQUIRE(collect(S("a*x*y + b*x*y + x + y"), {V("x"), V("y")}) == S("x*((a + b)*y + 1) + y"));
    REQUIRE(collect(S("x/(a + 1) + x/(a - 1)"), {V("x")}, "together") == S("2*a*x/(a^2 - 1)"));
}

TEST_CASE("apart", "[tools]") {
    REQUIRE(apart(S("1/(x*(x + 1))"), V("x")) == S("1/x - 1/(x + 1)"));
    REQUIRE(apart(S("(x^3 + 1)/(x^2 - 1)"), V("x")) == S("x + 1/(x - 1)"));
    REQUIRE(apart(S("1/((x + 1)^2*(x - 2))"), V("x")) == S("1/(9*(x - 2)) - 1/(9*(x + 1)) - 1/(3*(x + 1)^2)"));
    REQUIRE(apart(S("1/(x^2 + 1)/(x + 1)"), V("x")) == S("1/(2*(x + 1)) - (x - 1)/(2*(x^2 + 1))"));
    REQUIRE(apart(S("1/((x - a)*(x - b))"), V("x")) == S("1/((a - b)*(x - a)) - 1/((a - b)*(x - b))"));
    REQUIRE(apart(S("(x + 1)^2"), V("x")) == S("x^2 + 2*x + 1"));
    REQUIRE(apart(S("1/(x*(x + 1))"), V("x")) != S("1/(x*(x + 1))"));
}

TEST_CASE("merge_terms combines a chosen subset of a sum", "[tools]") {
    Expr e = S("1/x + 1/(x + 1) + y");
    auto a = args_view(e);
    std::vector<int> pick;
    for (size_t i = 0; i < a.size(); ++i)
        if (a[i] != V("y")) pick.push_back((int)i);
    REQUIRE(merge_terms(e, pick, "together") == S("(2*x + 1)/(x^2 + x) + y"));
    REQUIRE_THROWS_AS(merge_terms(e, {0}, "together"), UnsupportedDomainError);
    REQUIRE_THROWS_AS(merge_terms(e, {0, 0}, "together"), UnsupportedDomainError);
    REQUIRE_THROWS_AS(merge_terms(S("x*y"), {0, 1}, "together"), UnsupportedDomainError);
}

TEST_CASE("form predicates", "[tools]") {
    REQUIRE(is_expanded(S("x^2 + 2*x + 1")));
    REQUIRE_FALSE(is_expanded(S("(x + 1)^2")));
    REQUIRE(is_together(S("(x + 1)/x")));
    REQUIRE_FALSE(is_together(S("1 + 1/x")));
    REQUIRE(is_factored(S("(x - 1)*(x + 1)")));
    REQUIRE_FALSE(is_factored(S("x^2 - 1")));
    REQUIRE(is_apart(S("1/x - 1/(x + 1)"), V("x")));
    REQUIRE_FALSE(is_apart(S("1/(x*(x + 1))"), V("x")));
    REQUIRE(is_collected(S("(a + b)*x + c"), {V("x")}));
}

TEST_CASE("modular evaluation", "[tools]") {
    uint64_t p = 1000003;  // = 3 mod 4
    auto r = evaluate_mod(S("x^2 + 3*x*y - 1/(y + 1)"), {V("x"), V("y")}, {{2, 5}, {7, p - 1}}, p);
    REQUIRE(r[0].has_value());
    // 4 + 30 - 1/6 mod p
    uint64_t inv6 = 0;
    for (uint64_t k = 1; k < p; ++k)
        if ((6 * k) % p == 1) { inv6 = k; break; }
    REQUIRE(*r[0] == (34 + p - inv6) % p);
    REQUIRE_FALSE(r[1].has_value());  // y + 1 = 0 mod p
    REQUIRE_THROWS_AS(evaluate_mod(S("I*x"), {V("x")}, {{1}}, p), UnsupportedDomainError);
    uint64_t q = 1000033;  // = 1 mod 4
    auto ri = evaluate_mod(S("(x + I)*(x - I) - x^2"), {V("x")}, {{3}, {11}}, q);
    REQUIRE(*ri[0] == 1);
    REQUIRE(*ri[1] == 1);
    REQUIRE_THROWS_AS(evaluate_mod(S("sin(x)"), {V("x")}, {{1}}, q), UnsupportedDomainError);
}

TEST_CASE("time budgets and interruption", "[tools]") {
    Expr big = S("(1 + x + y + z + w)^12 * ((1 + x + y + z + w)^12 + 1) / (x + y + 3)^5");
    {
        ScopedDeadline d(1e-6);
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
        REQUIRE_THROWS_AS(together(big), TimeBudgetExceeded);
    }
    REQUIRE(deadline_remaining() < 0);  // restored
    {
        ScopedDeadline d(60);
        interrupt_all();
        REQUIRE_THROWS_AS(together(big), TimeBudgetExceeded);
    }
    REQUIRE(expand(S("(x + 1)^2")) == S("x^2 + 2*x + 1"));  // later operations unaffected
}

TEST_CASE("simplify searches exact moves and keeps a trace", "[tools][simplify]") {
    SimplifyOptions o;
    o.seconds = 5;
    SimplifyResult r = simplify(S("(x^2 - 1)/(x - 1)"), SimplifyStrategy{}, o);
    REQUIRE(r.value == S("x + 1"));
    REQUIRE(r.cost_after < r.cost_before);
    REQUIRE_FALSE(r.trace.empty());
    // Replaying the trace reproduces the result.
    Expr cur = S("(x^2 - 1)/(x - 1)");
    for (const Step& s : r.trace) {
        cur = apply_action(cur, s.action);
        REQUIRE(cur == s.result);
    }
    REQUIRE(cur == r.value);

    // Expanded binomial: factoring wins.
    REQUIRE(simplify(S("x^3 + 3*x^2 + 3*x + 1"), SimplifyStrategy{}, o).value == S("(x + 1)^3"));
    // Already simple: unchanged, empty trace.
    SimplifyResult same = simplify(S("x + y"), SimplifyStrategy{}, o);
    REQUIRE(same.value == S("x + y"));
    REQUIRE(same.trace.empty());
    REQUIRE(same.status == "complete");
}

TEST_CASE("simplify strategies propose and are bounded", "[tools][simplify]") {
    SimplifyOptions o;
    o.seconds = 5;
    int calls = 0;
    SimplifyStrategy only_expand;
    only_expand.propose = [&](const Expr&) {
        ++calls;
        return std::vector<Action>{Action{{}, "expand", {}, "", Expr(), 0}};
    };
    // Expanding (x + 1)^2 - x^2 gives 2x + 1.
    SimplifyResult r = simplify(S("(x + 1)^2 - x^2"), only_expand, o);
    REQUIRE(r.value == S("2*x + 1"));
    REQUIRE(calls >= 1);
    // Value-changing operations are rejected as moves.
    REQUIRE_THROWS_AS(apply_action(S("1/x"), Action{{}, "numerator", {}, "", Expr(), 0}), UnsupportedDomainError);
    REQUIRE_THROWS_AS(apply_action(S("1/x + y"), Action{{}, "merge_terms", {0, 1}, "denominator", Expr(), 0}),
                      UnsupportedDomainError);
    // State budget.
    o.max_states = 1;
    REQUIRE(simplify(S("(x + 1)^3 - (x - 1)^3"), SimplifyStrategy{}, o).status == "budget");
    // Every default action applies or is skipped without changing the value.
    for (const Action& a : default_actions(S("1/x + 1/(x + 1) + (y + 1)^2"), 64)) {
        try {
            Expr v = apply_action(S("1/x + 1/(x + 1) + (y + 1)^2"), a);
            REQUIRE(together(sub(v, S("1/x + 1/(x + 1) + (y + 1)^2"))) == S("0"));
        } catch (const UnsupportedDomainError&) {
        }
    }
}

TEST_CASE("simplify search caches and early exits leave the answer unchanged", "[tools][simplify]") {
    // WOLFSYMB_SIMPLIFY_REFERENCE=1 runs the search without the per-search caches and exits: value and trace of
    // the cached search must be the same, move by move.
    SimplifyOptions o;
    o.seconds = 30;
    o.max_states = 200;
    o.patience = 50;
    auto run = [&](const Expr& e, bool reference) {
        if (reference) setenv("WOLFSYMB_SIMPLIFY_REFERENCE", "1", 1);
        else unsetenv("WOLFSYMB_SIMPLIFY_REFERENCE");
        SimplifyResult r = simplify(e, SimplifyStrategy{}, o);
        unsetenv("WOLFSYMB_SIMPLIFY_REFERENCE");
        return r;
    };
    const char* inputs[] = {
        "(x^2 - 1)/(x + 1) + sin(y)", "(x^2 - 1)/(x + 1) + log(exp(y))", "1/(x*(x + 1)) + 1/((x + 1)*(x + 2))",
        "(1/x + 1/y)/(1/x - 1/y)", "sin(x)^2 + cos(x)^2 + x", "x/(x + 3) + 3/(x + 3) + cos(y)",
        "(sqrt(a) + sqrt(b))/(sqrt(a) - sqrt(b)) - (a + b + 2*sqrt(a*b))/(a - b)", "cosh(x)^2 - sinh(x)^2 + 1/(y + 1)",
        "(a^4 + a^2*b^2 + b^4)/(a^2 + a*b + b^2)", "exp(x)^2/(exp(x) + 1) - exp(x) + 1/(exp(x) + 1)",
        "(s - M^2)/((s - M^2)^2 + 9*M^2) + 3*M^2/((s - M^2)^2 + 9*M^2)", "u^2 - (4*m^2 - s - t)^2 + 1"};
    for (const char* text : inputs) {
        INFO(text);
        Expr e = S(text);
        SimplifyResult a = run(e, true), b = run(e, false);
        REQUIRE(a.value == b.value);
        REQUIRE(a.cost_after == b.cost_after);
        REQUIRE(a.trace.size() == b.trace.size());
        for (size_t i = 0; i < a.trace.size(); ++i) {
            REQUIRE(a.trace[i].result == b.trace[i].result);
            REQUIRE(a.trace[i].action.op == b.trace[i].action.op);
            REQUIRE(a.trace[i].action.path == b.trace[i].action.path);
        }
        REQUIRE(b.states <= a.states);
    }
    // The leaf-count floor: x + sin(y) - 1 needs x, sin(y), a number and a head (5 leaves); found at once.
    SimplifyResult r = run(S("(x^2 - 1)/(x + 1) + sin(y)"), false);
    REQUIRE(r.value == S("x + sin(y) - 1"));
    REQUIRE(r.status == "optimal");
    REQUIRE(r.states == 1);
    // Zero is minimal for every input; the patience tail is skipped.
    r = run(S("1/(x - 1) - 1/(x + 1) - 2/(x^2 - 1)"), false);
    REQUIRE(r.value == S("0"));
    REQUIRE(r.status == "optimal");
    // sin(y) and cos(y) together: no formal floor (the Pythagorean rewrite can remove both); the trig move wins.
    r = run(S("sin(y)^2 + cos(y)^2 + x"), false);
    REQUIRE(r.value == S("x + 1"));
    // A monomial in symbols is minimal (W11-4): the search stops at the first state that reaches one, also when the
    // input's own floor cannot see it (the Pythagorean rewrite or a partial fraction sum), and the answers are the
    // ones of the full search.
    r = run(S("3*m*w^2*(cos(t*w)^2 + sin(t*w)^2)"), false);
    REQUIRE(r.value == S("3*m*w^2"));
    REQUIRE(r.status == "optimal");
    r = run(S("1/(6*(x + 6)) + 1/(x*(x + 6))"), false);
    REQUIRE(r.value == S("1/(6*x)"));
    REQUIRE(r.status == "optimal");
    // Not a minimal monomial (a function atom, a sum): the search goes on to its own end.
    r = run(S("sin(x)^2*(y + 1)/(y + 1)"), false);
    REQUIRE(r.value == S("sin(x)^2"));
    // A cached leaf count equals the plain one, also for shared subtrees.
    ExprMap<long> cache;
    for (const char* text : {"x + exp(x) + exp(1)", "Derivative(1)(f)(x)^2 + (x + I)/3", "(x + y)^2*(x + y)^3 + sin(x + y)"})
        REQUIRE(leaf_count_cached(S(text), cache) == leaf_count(S(text)));
    // collect given the expansion equals collect.
    Expr c = S("(x + y)^2*(x + 1) + x*y");
    REQUIRE(collect_expanded(c, expand(c), {V("x")}) == collect(c, {V("x")}));
}

TEST_CASE("optional search contracts preserve explicit empty catalogues and bounds", "[tools][simplify]") {
    auto e=S("x^3+3*x^2+3*x+1");SimplifyStrategy strategy;
    strategy.propose=[](const Expr&){return std::vector<Action>{};};strategy.default_on_empty=false;
    SimplifyOptions options;options.seconds=5;
    auto empty=simplify(e,strategy,options);REQUIRE(empty.value==e);REQUIRE(empty.actions_attempted==0);REQUIRE(empty.search_complete);
    strategy.default_on_empty=true;REQUIRE(simplify(e,strategy,options).value==S("(x+1)^3"));
    options.seconds=0;options.zero_seconds_is_limit=true;auto zero=simplify(e,strategy,options);
    REQUIRE(zero.value==e);REQUIRE(zero.states==0);REQUIRE(zero.status=="time");REQUIRE_FALSE(zero.search_complete);
    options.seconds=5;options.max_actions=1;auto one=simplify(e,strategy,options);REQUIRE(one.actions_attempted==1);REQUIRE_FALSE(one.search_complete);
    options.max_actions=-1;options.max_depth=0;auto depth=simplify(e,strategy,options);REQUIRE(depth.value==e);REQUIRE(depth.states==0);REQUIRE_FALSE(depth.search_complete);
}

TEST_CASE("default proposals use free symbols and occurrences as the uncached definitions (W9-2)", "[tools][simplify]") {
    // The search caches free symbols per node (from the children's sets) and tests "a term shares a symbol" on those
    // sets; the proposals must be those of free_symbols / depends_on / denominator node by node, also around a
    // rootSum (which binds its last argument: free in neither the free set nor a merge reason, but an occurrence).
    Context* ctx = Context::default_context();
    Expr t = V("t"), a = V("a"), b = V("b"), x = V("x");
    Expr rs = call(ctx->builtin(Builtin::RootSum), {add(pow_si(t, 3), add(t, integer(ctx, 1))), add(mul(t, a), b), t}, ctx);
    std::vector<Expr> inputs = {add(ctx, {rs, mul(a, x), t}), add(ctx, {rs, pow(add(x, integer(ctx, 1)), integer(ctx, -1)), b}),
                                S("1/x + 1/(x + 1) + (y + 1)^2"), S("a*x + b*y + c + x*y/(z + 1)")};
    for (const Expr& e : inputs) {
        INFO(to_mathematica(e));
        std::vector<Action> got = default_actions(e, 1000);
        // the root's own proposals, after the whole-expression rewrites (none here: no assumptions, trig, exp/log)
        std::vector<Action> want;
        for (const char* op : {"expand", "together", "cancel", "factor", "factor_terms"}) want.push_back(Action{{}, op, {}, "", Expr(), 0});
        std::vector<Expr> syms = free_symbols(e);
        for (size_t s = 0; s < syms.size() && s < 3; ++s) {
            want.push_back(Action{{}, "apart", {}, "", syms[s], 0});
            want.push_back(Action{{}, "collect", {}, "", syms[s], 0});
        }
        std::vector<Expr> args = args_view(e);
        int pairs = 0;
        for (size_t i = 0; i < args.size() && pairs < 10; ++i)
            for (size_t j = i + 1; j < args.size() && pairs < 10; ++j) {
                auto frac = [](const Expr& u) { return !is_one(denominator(u)); };
                bool fractions = frac(args[i]) || frac(args[j]);
                bool shared = false;
                for (const Expr& s : free_symbols(args[i]))
                    if (depends_on(args[j], s)) shared = true;
                if (!fractions && !shared) continue;
                want.push_back(Action{{}, "merge_terms", {(int)i, (int)j}, "together", Expr(), 0});
                if (!fractions) want.push_back(Action{{}, "merge_terms", {(int)i, (int)j}, "factor", Expr(), 0});
                ++pairs;
            }
        REQUIRE(got.size() >= want.size());
        for (size_t k = 0; k < want.size(); ++k) {
            REQUIRE(got[k].path.empty());
            REQUIRE(got[k].op == want[k].op);
            REQUIRE(got[k].var == want[k].var);
            REQUIRE(got[k].indices == want[k].indices);
            REQUIRE(got[k].inner_op == want[k].inner_op);
        }
    }
}
