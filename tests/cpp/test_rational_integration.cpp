// Integration of rational functions (integration plan P4): Hermite, Lazard-Rioboo-Trager, rootSum.
#include <catch2/catch_test_macros.hpp>

#include <string>

#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "integrate/rational.hpp"
#include "io/lower.hpp"
#include "numeric/eval.hpp"
#include "poly/poly.hpp"

using namespace wolfsymb;

namespace {

Context* C() { return Context::default_context(); }
Expr S(const std::string& text) {
    ReadOptions o;
    o.ctx = C();
    return parse_text(text, "surface", o);
}
Expr V(const char* n) { return symbol(C(), n); }

// F' - f = 0 as a rational function (logs and atans differentiate to rational functions)
bool derivative_matches(const Expr& F, const Expr& f, const Expr& x) {
    Expr d = together(sub(diff(F, x), f));
    return is_zero(d);
}

// numerically: F' - f at a sample point is tiny
double numeric_residual(const Expr& F, const Expr& f, const Expr& x, const char* at) {
    ExprMap<Expr> m;
    m.emplace(x, S(at));
    Expr r = substitute(sub(diff(F, x), f), m);
    BallResult b = evaluate_arb(r, 20);
    return std::abs(b.real_d) + std::abs(b.imag_d);
}

}  // namespace

TEST_CASE("rational integration: Hermite and LRT parts", "[integrate][rational]") {
    Expr x = V("x"), t = V("t");
    auto r = ratint::integrate_rational(S("(x^3 + 1)/(x^2 + 1)^2"), x, t);
    REQUIRE(r);
    REQUIRE(r->logs.size() >= 1);
    auto r2 = ratint::integrate_rational(S("1/(x^3 + x + 1)"), x, t);
    REQUIRE(r2);
    REQUIRE(r2->logs.size() == 1);
    REQUIRE(degree(r2->logs[0].R, t) == 3);
    REQUIRE(!ratint::integrate_rational(S("1/(x^2 + a)"), x, t));
    REQUIRE(!ratint::integrate_rational(S("sqrt(2)/(x^2 + 1)"), x, t));
}

TEST_CASE("rational integration: explicit forms are verified", "[integrate][rational]") {
    Expr x = V("x"), t = V("t");
    for (const char* f : {"1/(x^4 + 1)", "(x^2 + 1)/(x^4 - x^2 + 1)", "1/(x^5 + 1)", "1/(x^3 + 2)", "1/(x^2 - 2)",
                          "(x^4 - 3*x^2 + 6)/(x^6 - 5*x^4 + 5*x^2 + 4)", "x^7/(x^2 + 1)^3 + 1/(x - 1)^2",
                          "1/(x^4 + x^2 + 1)", "1/(x^4 - 2)", "1/(x^6 + 1)"}) {
        INFO(f);
        Expr fe = S(f);
        auto F = ratint::integrate_rational_expr(fe, x, t);
        REQUIRE(F);
        INFO(print_text(*F, "surface"));
        REQUIRE(!depends_on(*F, t));          // no rootSum left
        REQUIRE(numeric_residual(*F, fe, x, "3/7") < 1e-15);
        REQUIRE(numeric_residual(*F, fe, x, "-5/3") < 1e-15);
    }
}

TEST_CASE("rational integration: 1/(x^4+1) is two logs and two arctangents", "[integrate][rational]") {
    Expr x = V("x"), t = V("t");
    auto F = ratint::integrate_rational_expr(S("1/(x^4 + 1)"), x, t);
    REQUIRE(F);
    std::string s = print_text(*F, "surface");
    INFO(s);
    REQUIRE(derivative_matches(*F, S("1/(x^4 + 1)"), x));
    size_t logs = 0, atans = 0;
    for (size_t p = 0; (p = s.find("log(", p)) != std::string::npos; ++p) ++logs;
    for (size_t p = 0; (p = s.find("atan(", p)) != std::string::npos; ++p) ++atans;
    REQUIRE(logs == 2);
    REQUIRE(atans == 2);
}

TEST_CASE("rational integration: Rioboo's arctangents are continuous", "[integrate][rational]") {
    Expr x = V("x"), t = V("t");
    auto F = ratint::integrate_rational_expr(S("(x^2 + 1)/(x^4 - x^2 + 1)"), x, t);
    REQUIRE(F);
    INFO(print_text(*F, "surface"));
    // atan(x) + atan(x^3): polynomial arguments only
    REQUIRE(*F == S("atan(x) + atan(x^3)"));
}

TEST_CASE("rootSum: automatic values, derivative, numerics", "[integrate][rootsum]") {
    Expr x = V("x"), t = V("t");
    Context* ctx = C();
    const Head* rs = ctx->builtin(Builtin::RootSum);
    // sum over roots of t^2 + 1 of 1/(x - t) = 2x/(x^2 + 1)
    Expr v = call(rs, {S("t^2 + 1"), S("1/(x - t)"), t}, ctx);
    REQUIRE(is_zero(together(sub(v, S("2*x/(x^2 + 1)")))));
    // power sums
    REQUIRE(call(rs, {S("t^3 - 2*t + 5"), S("t^2"), t}, ctx) == S("4"));
    REQUIRE(call(rs, {S("t^3 - 2*t + 5"), S("7"), t}, ctx) == S("21"));
    // a log form stays, its derivative evaluates
    Expr L = call(rs, {S("t^3 + t + 1"), S("log(x - t)/(3*t^2 + 1)"), t}, ctx);
    REQUIRE(L.kind() == Kind::Call);
    REQUIRE((free_symbols(L) == std::vector<Expr>{x}));
    REQUIRE(is_zero(together(sub(diff(L, x), S("1/(x^3 + x + 1)")))));
    // numerical value at x = 2 against the derivative check (finite difference not needed: compare values)
    ExprMap<Expr> m;
    m.emplace(x, S("2"));
    BallResult b = evaluate_arb(substitute(L, m), 20);
    REQUIRE(b.radius < 1e-15);
    // substitution does not touch the bound symbol
    ExprMap<Expr> mt;
    mt.emplace(t, S("5"));
    REQUIRE(substitute(L, mt) == L);
    REQUIRE(to_mathematica(L).find("RootSum[Function[t,") == 0);
    ReadOptions o;
    o.ctx = ctx;
    REQUIRE(from_mathematica(to_mathematica(L), o) == L);
    REQUIRE(from_mathematica(to_mathematica(L, true), o) == L);
    REQUIRE(from_mathematica("RootSum[Function[s, s^3 + s + 1], Function[u, Log[x - u]/(3 u^2 + 1)]]", o) ==
            call(rs, {S("s^3 + s + 1"), S("log(x - s)/(3*s^2 + 1)"), V("s")}, ctx));
}

TEST_CASE("rootSum: 1/(x^3+x+1) stays a rootSum", "[integrate][rootsum]") {
    Expr x = V("x"), t = V("t");
    auto F = ratint::integrate_rational_expr(S("1/(x^3 + x + 1)"), x, t);
    REQUIRE(F);
    REQUIRE(to_mathematica(*F).find("RootSum") != std::string::npos);
    REQUIRE(derivative_matches(*F, S("1/(x^3 + x + 1)"), x));
    REQUIRE(numeric_residual(*F, S("1/(x^3 + x + 1)"), x, "1/3") < 1e-15);
}
