// Pattern matching and rewriting engine (cpp/rewrite, core plan C9).
#include <catch2/catch_test_macros.hpp>

#include <set>

#include "expr/expr.hpp"
#include "rewrite/pattern.hpp"

using namespace wolfsymb;
using namespace wolfsymb::rw;

namespace {

Context* C() { return Context::default_context(); }
Expr V(const char* n) { return symbol(C(), n); }
Expr I(long n) { return integer(C(), n); }
const Head* F(const char* n, int arity = 1) { return C()->function(n, arity); }
Expr f(const char* n, std::vector<Expr> a) { return call(F(n, (int)a.size()), a, C()); }
Expr sinx(const Expr& x) { return call(C()->builtin(Builtin::Sin), {x}, C()); }
Expr cosx(const Expr& x) { return call(C()->builtin(Builtin::Cos), {x}, C()); }
const Head* SIN() { return C()->builtin(Builtin::Sin); }
const Head* COS() { return C()->builtin(Builtin::Cos); }

PatPtr b(const char* n, Type t = Type::Any) {
    Constraint c;
    c.type = t;
    return p_blank(n, c);
}
PatPtr s1(const char* n) { return p_seq(n, 1); }
PatPtr s0(const char* n) { return p_seq(n, 0); }

// Every match as a map name -> list of expressions, collected as strings of values.
std::vector<std::vector<std::vector<Expr>>> collect(const Pattern& p, const Expr& e, const std::vector<std::string>& names) {
    std::vector<std::vector<std::vector<Expr>>> out;
    for_each_match(p, e, [&](const Bindings& bd) {
        std::vector<std::vector<Expr>> row;
        for (auto& n : names) row.push_back(bd.values(n));
        out.push_back(row);
        return true;
    });
    return out;
}

}  // namespace

TEST_CASE("AC matching of a sum gives every assignment", "[rewrite]") {
    Expr x = V("x"), y = V("y"), z = V("z");
    Pattern p(p_add({b("a"), b("c")}));  // the last blank absorbs the rest
    auto ms = collect(p, add(add(x, y), z), {"a", "c"});
    REQUIRE(ms.size() == 3);
    std::set<std::pair<const void*, const void*>> seen;
    for (auto& m : ms) {
        REQUIRE(m[0].size() == 1);
        Expr a = m[0][0], c = m[1][0];
        REQUIRE(add(a, c) == add(add(x, y), z));  // a + c reassembles the sum
        seen.insert({a.get(), c.get()});
    }
    REQUIRE(seen.size() == 3);
    // Mul: x*y has two solutions for a_*c_
    Pattern q(p_mul({b("a"), b("c")}));
    REQUIRE(collect(q, mul(x, y), {"a", "c"}).size() == 2);
    // a sum does not match a product pattern, nor a different number of fixed arguments
    REQUIRE(collect(q, add(x, y), {"a"}).empty());
    Pattern three(p_add({b("a"), b("c"), b("d")}));
    REQUIRE(collect(three, add(x, y), {"a"}).empty());
    REQUIRE(collect(three, add(add(x, y), z), {"a", "c", "d"}).size() == 6);
}

TEST_CASE("AC matching follows the term view with coefficients and constants", "[rewrite]") {
    Expr x = V("x"), y = V("y");
    // 2*x_ matches 2*sin(y) with x = sin(y), but not 3*sin(y)
    Pattern p(p_mul({p_lit(I(2)), b("x")}));
    auto ms = collect(p, mul(I(2), sinx(y)), {"x"});
    REQUIRE(ms.size() == 1);
    REQUIRE(ms[0][0][0] == sinx(y));
    REQUIRE(collect(p, mul(I(3), sinx(y)), {"x"}).empty());
    // x_ + 1 inside x + y + 1
    Pattern q(p_add({b("t"), p_lit(I(1))}));
    auto m2 = collect(q, add(add(x, y), I(1)), {"t"});
    REQUIRE(m2.size() == 1);
    REQUIRE(m2[0][0][0] == add(x, y));
    // a sum with coefficients: a_ + b_ on 2x + 3y
    Pattern r(p_add({b("a"), b("c")}));
    auto m3 = collect(r, add(mul(I(2), x), mul(I(3), y)), {"a", "c"});
    REQUIRE(m3.size() == 2);
}

TEST_CASE("sequence blanks", "[rewrite]") {
    Expr one = I(1), two = I(2), three = I(3);
    // f(xs__, y_) on f(1,2,3)
    // arity is part of the head, so the patterns below use the arity-3 head g
    const Head* g3 = F("g", 3);
    Pattern q(p_call(g3, {s1("xs"), b("y")}));
    Expr e = call(g3, {one, two, three}, C());
    auto ms = collect(q, e, {"xs", "y"});
    // xs is the run of arguments before the last: arity 3 call, pattern has 2 slots, xs takes 2
    REQUIRE(ms.size() == 1);
    REQUIRE(ms[0][0].size() == 2);
    REQUIRE(ms[0][1][0] == three);
    // g(a___, b___): all splits of three arguments: 4 solutions
    Pattern r(p_call(g3, {s0("a"), s0("c")}));
    auto m2 = collect(r, e, {"a", "c"});
    REQUIRE(m2.size() == 4);
    REQUIRE(m2[0][0].size() == 0);  // shortest first
    REQUIRE(m2[3][0].size() == 3);
    // one-or-more: 2 solutions
    Pattern t(p_call(g3, {s1("a"), s1("c")}));
    REQUIRE(collect(t, e, {"a"}).size() == 2);
    // sequence in a sum: x_ + rest___ on a + b + c has three solutions, rest has two terms each
    Expr x = V("x"), y = V("y"), z = V("z");
    Pattern u(p_add({b("a"), s1("rest")}));
    auto m3 = collect(u, add(add(x, y), z), {"a", "rest"});
    REQUIRE(m3.size() == 3);
    for (auto& m : m3) REQUIRE(m[1].size() == 2);
    // two sequence variables in a sum share the terms: 2^3 - 2 distributions
    Pattern w(p_add({s1("p"), s1("q")}));
    REQUIRE(collect(w, add(add(x, y), z), {"p"}).size() == 6);
    // zero-or-more allows an empty rest: a_ + b_ + rest___ on x + y
    Pattern v(p_add({b("a"), b("c"), s0("rest")}));
    auto m4 = collect(v, add(x, y), {"a", "c", "rest"});
    REQUIRE(m4.size() == 2);
    REQUIRE(m4[0][2].empty());
}

TEST_CASE("repeated variables bind equal subtrees", "[rewrite]") {
    Expr x = V("x"), y = V("y");
    Pattern p(p_call(F("h", 2), {b("v"), b("v")}));
    REQUIRE(collect(p, f("h", {x, x}), {"v"}).size() == 1);
    REQUIRE(collect(p, f("h", {x, y}), {"v"}).empty());
    // structurally equal compound subtrees
    Expr s = sinx(add(x, y)), s2 = sinx(add(y, x));
    REQUIRE(collect(p, f("h", {s, s2}), {"v"}).size() == 1);
    // x_ * sin(x_) : the same variable inside a product
    Pattern q(p_mul({b("v"), p_call(SIN(), {b("v")})}));
    REQUIRE(collect(q, mul(x, sinx(x)), {"v"}).size() == 1);
    REQUIRE(collect(q, mul(x, sinx(y)), {"v"}).empty());
    // a repeated sequence variable
    Pattern r(p_call(F("k", 4), {s1("s"), s1("s")}));
    REQUIRE(collect(r, f("k", {x, y, x, y}), {"s"}).size() == 1);
    REQUIRE(collect(r, f("k", {x, y, y, x}), {"s"}).empty());
}

TEST_CASE("conditions are callbacks and matching is lazy", "[rewrite]") {
    Expr x = V("x"), y = V("y"), z = V("z");
    Expr sum = add(add(x, y), z);
    // Cond node: keep solutions where a is not x
    Pattern p(p_cond(p_add({b("a"), b("c")}), [&](const Bindings& bd) { return bd.value("a", C()) != x; }));
    REQUIRE(collect(p, sum, {"a"}).size() == 2);
    // the visitor stops the enumeration: the number of conditions evaluated is bounded
    int evals = 0;
    Pattern q(p_cond(p_add({b("a"), b("c")}), [&](const Bindings&) {
        ++evals;
        return true;
    }));
    auto first = first_match(q, sum);
    REQUIRE(first.has_value());
    REQUIRE(evals == 1);
    // a blank's own test
    Constraint odd;
    odd.test = [](const Expr& e) { return is_number(e) && num_of(e).is_integer() && num_of(e).get_si() % 2 != 0; };
    Pattern r(p_call(F("w", 1), {p_blank("n", odd)}));
    REQUIRE(collect(r, f("w", {I(3)}), {"n"}).size() == 1);
    REQUIRE(collect(r, f("w", {I(4)}), {"n"}).empty());
}

TEST_CASE("typed and head-constrained blanks", "[rewrite]") {
    Expr x = V("x");
    Expr xp = symbol(C(), "xp", kPositive);
    auto matches = [&](Type t, const Expr& e) {
        Pattern p(p_call(F("w", 1), {b("n", t)}));
        return collect(p, f("w", {e}), {"n"}).size();
    };
    Expr half = div(I(1), I(2));
    REQUIRE(matches(Type::Integer, I(3)) == 1);
    REQUIRE(matches(Type::Integer, half) == 0);
    REQUIRE(matches(Type::Rational, half) == 1);
    REQUIRE(matches(Type::Rational, x) == 0);
    REQUIRE(matches(Type::Number, I(2)) == 1);
    REQUIRE(matches(Type::Positive, xp) == 1);
    REQUIRE(matches(Type::Positive, x) == 0);
    REQUIRE(matches(Type::Negative, I(-2)) == 1);
    REQUIRE(matches(Type::Nonnegative, I(0)) == 1);
    REQUIRE(matches(Type::Nonzero, I(0)) == 0);
    REQUIRE(matches(Type::Symbol, x) == 1);
    REQUIRE(matches(Type::Symbol, sinx(x)) == 0);
    REQUIRE(matches(Type::Real, xp) == 1);
    // head constraint: f_[x_] restricted to sin calls
    Constraint c;
    c.head = SIN();
    Pattern p(p_call(F("w", 1), {p_blank("n", c)}));
    REQUIRE(collect(p, f("w", {sinx(x)}), {"n"}).size() == 1);
    REQUIRE(collect(p, f("w", {cosx(x)}), {"n"}).empty());
    // kind constraint
    Constraint k;
    k.kind = Kind::Add;
    Pattern pk(p_call(F("w", 1), {p_blank("n", k)}));
    REQUIRE(collect(pk, f("w", {add(x, I(1))}), {"n"}).size() == 1);
    REQUIRE(collect(pk, f("w", {x}), {"n"}).empty());
}

TEST_CASE("pattern_from_expr", "[rewrite]") {
    Expr x = V("x"), y = V("y");
    VarSpec any;
    Pattern p(pattern_from_expr(add(pow_si(sinx(x), 2), pow_si(cosx(x), 2)), {{"x", any}}));  // sin^2 x + cos^2 x
    REQUIRE(collect(p, add(pow_si(sinx(y), 2), pow_si(cosx(y), 2)), {"x"}).size() == 1);
    REQUIRE(collect(p, add(pow_si(sinx(y), 2), pow_si(cosx(x), 2)), {"x"}).empty());
}

TEST_CASE("rewrite is ReplaceAll: outermost first, results not searched again", "[rewrite]") {
    Expr x = V("x"), y = V("y");
    // sin(a_)^2 -> 1 - cos(a_)^2
    Rule r = make_rule(p_pow(p_call(SIN(), {b("a")}), p_lit(I(2))), p_add({p_lit(I(1)), p_mul({p_lit(I(-1)), p_pow(p_call(COS(), {b("a")}), p_lit(I(2)))})}));
    Expr e = f("h", {pow_si(sinx(x), 2), add(pow_si(sinx(y), 2), I(5))});
    Expr out = rewrite(e, {r});
    Expr want = f("h", {sub(I(1), pow_si(cosx(x), 2)), add(sub(I(1), pow_si(cosx(y), 2)), I(5))});
    REQUIRE(out == want);
    // the first rule in list order wins at a node
    Rule r1 = make_rule(p_blank("u", Constraint{Type::Symbol, std::nullopt, nullptr, {}}), p_lit(I(1)));
    Rule r2 = make_rule(p_blank("u", Constraint{Type::Symbol, std::nullopt, nullptr, {}}), p_lit(I(2)));
    REQUIRE(rewrite(x, {r1, r2}) == I(1));
    // splicing a sequence into a call
    Rule sp = make_rule(p_call(F("pp", 3), {b("a"), s1("rest")}), p_call(F("qq", 2), {s1("rest")}));
    Expr pe = call(F("pp", 3), {x, y, I(7)}, C());
    REQUIRE(rewrite(pe, {sp}) == call(F("qq", 2), {y, I(7)}, C()));
    // rule conditions try the next match
    int n = 0;
    Rule rc = make_rule(p_add({b("a"), b("c")}), p_call(F("pick", 1), {b("a")}), [&](const Bindings& bd) {
        ++n;
        return bd.value("a", C()) == y;
    });
    REQUIRE(rewrite(add(add(x, y), V("z")), {rc}) == call(F("pick", 1), {y}, C()));
    REQUIRE(n == 2);
}

TEST_CASE("rewrite_fixpoint terminates, detects cycles and honours the budget", "[rewrite]") {
    Expr x = V("x");
    // f(n_Integer, positive) -> f(n - 1) + 1, counts down to f(0)
    Constraint pos;
    pos.type = Type::Integer;
    Rule down = make_rule(p_call(F("cnt"), {p_blank("n", pos)}), p_add({p_call(F("cnt"), {p_add({b("n"), p_lit(I(-1))})}), p_lit(I(1))}),
                          [](const Bindings& bd) { return num_of(bd.value("n", C())).is_positive_real(); });
    RewriteStats st;
    Expr out = rewrite_fixpoint(f("cnt", {I(5)}), {down}, 100, &st);
    REQUIRE(out == add(f("cnt", {I(0)}), I(5)));
    REQUIRE(st.applications == 5);
    // one pass of rewrite does a single step
    REQUIRE(rewrite(f("cnt", {I(5)}), {down}) == add(f("cnt", {I(4)}), I(1)));

    // a cycle: sin^2 -> 1 - cos^2 and cos^2 -> 1 - sin^2
    auto sq = [](const Head* h) { return p_pow(p_call(h, {b("a")}), p_lit(I(2))); };
    Rule a = make_rule(sq(SIN()), p_add({p_lit(I(1)), p_mul({p_lit(I(-1)), p_pow(p_call(COS(), {b("a")}), p_lit(I(2)))})}));
    Rule c = make_rule(sq(COS()), p_add({p_lit(I(1)), p_mul({p_lit(I(-1)), p_pow(p_call(SIN(), {b("a")}), p_lit(I(2)))})}));
    try {
        rewrite_fixpoint(pow_si(sinx(x), 2), {a, c}, 100);
        FAIL("expected a cycle");
    } catch (const Error& e) {
        REQUIRE(e.code() == "E_REPLACE_LIMIT");
        REQUIRE(std::string(e.what()).find("cycle") != std::string::npos);
    }
    // the same rules with only the first one reach a fixed point
    REQUIRE(rewrite_fixpoint(pow_si(sinx(x), 2), {a}, 100) == sub(I(1), pow_si(cosx(x), 2)));

    // a diverging rule exhausts the budget
    Rule up = make_rule(p_call(F("up"), {p_blank("n", pos)}), p_call(F("up"), {p_add({b("n"), p_lit(I(1))})}));
    try {
        rewrite_fixpoint(f("up", {I(0)}), {up}, 50);
        FAIL("expected the budget error");
    } catch (const Error& e) {
        REQUIRE(e.code() == "E_REPLACE_LIMIT");
        REQUIRE(std::string(e.what()).find("50") != std::string::npos);
    }
}

TEST_CASE("rewriting shares work on a DAG", "[rewrite]") {
    // many terms containing the same subexpression: each distinct node is rewritten once
    Expr x = V("x");
    int calls = 0;
    Rule r = make_rule_fn(p_call(SIN(), {b("a")}), [&](const Bindings& bd, Context* ctx) {
        ++calls;
        return call(COS(), {bd.value("a", ctx)}, ctx);
    });
    Expr shared = sinx(x);
    std::vector<Expr> terms;
    for (int i = 1; i <= 50; ++i) terms.push_back(mul(I(i), pow_si(add(shared, I(i)), 2)));
    Expr e = add(C(), terms);
    Expr out = rewrite(e, {r});
    REQUIRE(calls == 1);
    REQUIRE(out != e);
    REQUIRE(rewrite(out, {r}) == out);
}

TEST_CASE("root dispatch keeps list order across root kinds (W9-2)", "[rewrite]") {
    // Only the rules whose left side can match a node's kind/head are tried there, in list order: the first one that
    // matches in the full list still fires.
    Expr x = V("x"), y = V("y");
    auto tag = [](const char* name) {
        return [name](const Bindings&, Context* ctx) { return call(ctx->function(name, 0), {}, ctx); };
    };
    Constraint any_call;
    any_call.kind = Kind::Call;
    Constraint named;
    named.head_name = "g";
    Constraint sin_head;
    sin_head.head = SIN();
    std::vector<Rule> rules = {
        make_rule_fn(p_add({b("a"), b("b")}), tag("addRule")),               // sums only
        make_rule_fn(p_blank("c", sin_head), tag("sinBlank")),               // blank restricted to sin calls
        make_rule_fn(p_call(COS(), {b("a")}), tag("cosCall")),
        make_rule_fn(p_call_named("g", {s0("r")}), tag("gNamed")),           // any arity, by name
        make_rule_fn(p_blank("d", any_call), tag("anyCall")),                // every call
        make_rule_fn(p_lit(y), tag("litY")),
        make_rule_fn(p_cond(p_pow(b("u"), b("v")), [](const Bindings&) { return true; }), tag("powCond")),
        make_rule_fn(b("z", Type::Symbol), tag("anySymbol")),               // every symbol
    };
    auto first = [&](const Expr& e) { return as<CallNode>(rewrite(e, rules)).head->name; };
    REQUIRE(first(sinx(x)) == "sinBlank");
    REQUIRE(first(cosx(x)) == "cosCall");
    REQUIRE(first(f("g", {x, y})) == "gNamed");
    REQUIRE(first(f("g", {x})) == "gNamed");
    REQUIRE(first(f("h", {x})) == "anyCall");
    REQUIRE(first(y) == "litY");
    REQUIRE(first(x) == "anySymbol");
    REQUIRE(first(pow_si(add(x, I(1)), 3)) == "powCond");
    REQUIRE(first(add(x, y)) == "addRule");
    // a derivative head is not matched by name
    const Head* dg = C()->derivative(F("g", 1), {1});
    REQUIRE(as<CallNode>(rewrite(call(dg, {x}, C()), rules)).head->name == "anyCall");
    // the same rules through the pointer interface
    std::vector<const Rule*> ptrs;
    for (const Rule& r : rules) ptrs.push_back(&r);
    REQUIRE(rewrite(ptrs.data(), ptrs.size(), cosx(x)) == rewrite(cosx(x), rules));
}

TEST_CASE("sum patterns on large sums (term views shared between rules)", "[rewrite]") {
    // more sums and products than the engine keeps term views for: results as for one sum at a time
    Expr x = V("x");
    Rule pyth = make_rule(p_add({p_pow(p_call(SIN(), {b("a")}), p_lit(I(2))),
                                 p_pow(p_call(COS(), {b("a")}), p_lit(I(2))), s0("r")}),
                          p_add({p_lit(I(1)), s0("r")}));
    Rule other = make_rule(p_mul({p_lit(I(7)), b("q"), s0("s")}), p_mul({p_lit(I(7)), b("q"), s0("s")}),
                           [](const Bindings&) { return false; });
    std::vector<Expr> terms;
    for (int i = 1; i <= 120; ++i) {
        Expr a = add(x, I(i));
        terms.push_back(f("box", {add(C(), {pow_si(sinx(a), 2), pow_si(cosx(a), 2), mul(I(i), x)})}));
    }
    Expr e = add(C(), terms);
    Expr out = rewrite_fixpoint(e, {other, pyth}, 10);
    for (int i = 1; i <= 120; ++i) {
        Expr want = f("box", {add(I(1), mul(I(i), x))});
        bool found = false;
        for (const Expr& t : as<AddNode>(out).terms) found |= t == want;
        REQUIRE(found);
    }
}
