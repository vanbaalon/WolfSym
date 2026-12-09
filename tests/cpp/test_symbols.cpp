// Symbol calculus (cpp/symbols): symbols of classical and multiple polylogarithms (Duhr's conventions), shuffle,
// integrability, derivatives, and dimensions of integrable spaces (hexagon alphabet: Dixon et al. 1906.07116).
#include <catch2/catch_test_macros.hpp>

#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "poly/poly.hpp"
#include "symbols/symbol.hpp"

using namespace wolfsymb;

namespace {
Context* C() { return Context::default_context(); }
Expr S(const std::string& text) {
    ReadOptions o;
    o.ctx = C();
    return parse_text(text, "surface", o);
}
bool same(const Expr& a, const Expr& b) { return is_zero(together(expand(sub(a, b)))); }
}  // namespace

TEST_CASE("symbols: classical and multiple polylogarithms", "[symbols]") {
    CHECK(same(symbols::symbol_of(S("polyLog(2, 1 - x)")), S("-SB(x, 1 - x)")));
    CHECK(same(symbols::symbol_of(S("polyLog(3, z)")), S("-SB(1 - z, z, z)")));
    CHECK(same(symbols::symbol_of(S("log(x) * log(1 - x)")), S("SB(x, 1 - x) + SB(1 - x, x)")));
    CHECK(same(symbols::symbol_of(S("log(x)^2 / 2")), S("SB(x, x)")));
    CHECK(same(symbols::symbol_of(S("mpl(z, 0, 1)")), S("SB(1 - z, z)")));        // G(0,1;z) = -Li2(z)
    CHECK(same(symbols::symbol_of(S("hpl(x, 0, 1)")), S("-SB(1 - x, x)")));       // H(0,1;x) = Li2(x)
    CHECK(same(symbols::symbol_of(S("log(x*(1 - x)^2/(1 + x))")), S("SB(x) + 2*SB(1 - x) - SB(1 + x)")));
    CHECK(is_zero(symbols::symbol_of(S("zeta(3) * log(x) + pi^2"))));
    CHECK(same(symbols::symbol_of(S("log(2) * log(x)"), true), S("SB(2, x) + SB(x, 2)")));
    // Abel's identity (checked numerically to 1e-30):
    // Li2(x/(1-y)) + Li2(y/(1-x)) - Li2(xy/((1-x)(1-y))) - Li2(x) - Li2(y) - log(1-x) log(1-y) = 0
    Expr five = S("polyLog(2, x/(1 - y)) + polyLog(2, y/(1 - x)) - polyLog(2, x*y/((1 - x)*(1 - y))) - polyLog(2, x)"
                  " - polyLog(2, y) - log(1 - x)*log(1 - y)");
    CHECK(is_zero(symbols::symbol_of(five)));
}

TEST_CASE("symbols: integrability, derivative, last entries", "[symbols]") {
    CHECK(symbols::integrability_failures(symbols::symbol_of(S("polyLog(2, x*y) * log(1 - y)"))).empty());
    CHECK(symbols::integrability_failures(S("SB(x, y)")) == std::vector<int>{0});
    CHECK(symbols::integrability_failures(S("SB(x, y) + SB(y, x)")).empty());
    // d/dx Li2(1 - x) = log(x)/(1 - x)
    CHECK(same(symbols::symbol_derivative(S("-SB(x, 1 - x)"), S("x")), S("SB(x)/(1 - x)")));
    auto le = symbols::last_entries(S("SB(x, 1 - x) + 3*SB(y, x)"));
    REQUIRE(le.size() == 2);
    CHECK(same(symbols::symbol_shuffle(S("SB(x)"), S("SB(y)")), S("SB(x, y) + SB(y, x)")));
}

TEST_CASE("symbols: dimensions of integrable spaces", "[symbols]") {
    // one variable: every word is integrable
    CHECK(symbols::integrable_dimensions({S("x"), S("1 - x")}, 4) == std::vector<long>{2, 4, 8, 16});
    // 2dHPL alphabet (computed independently: 6, 27, 109, 417)
    CHECK(symbols::integrable_dimensions({S("x"), S("1 - x"), S("y"), S("1 - y"), S("x + y"), S("1 - x - y")}, 4) ==
          std::vector<long>{6, 27, 109, 417});
    // hexagon alphabet in Dixon–Drummond–Henn's y variables, first entries u, v, w: 3, 9, 26, 75 (1906.07116)
    Expr u = S("yu*(1 - yv)*(1 - yw)/((1 - yu*yv)*(1 - yu*yw))");
    Expr v = S("yv*(1 - yw)*(1 - yu)/((1 - yv*yw)*(1 - yv*yu))");
    Expr w = S("yw*(1 - yu)*(1 - yv)/((1 - yw*yu)*(1 - yw*yv))");
    std::vector<Expr> A{u, v, w, together(sub(C()->one(), u)), together(sub(C()->one(), v)), together(sub(C()->one(), w)),
                        S("yu"), S("yv"), S("yw")};
    CHECK(symbols::integrable_dimensions(A, 4, {u, v, w}) == std::vector<long>{3, 9, 26, 75});
}

TEST_CASE("symbols: hexagon alphabet to weight 6", "[symbols][slow]") {
    Expr u = S("yu*(1 - yv)*(1 - yw)/((1 - yu*yv)*(1 - yu*yw))");
    Expr v = S("yv*(1 - yw)*(1 - yu)/((1 - yv*yw)*(1 - yv*yu))");
    Expr w = S("yw*(1 - yu)*(1 - yv)/((1 - yw*yu)*(1 - yw*yv))");
    std::vector<Expr> A{u, v, w, together(sub(C()->one(), u)), together(sub(C()->one(), v)), together(sub(C()->one(), w)),
                        S("yu"), S("yv"), S("yw")};
    CHECK(symbols::integrable_dimensions(A, 6, {u, v, w}) == std::vector<long>{3, 9, 26, 75, 218, 643});
}
