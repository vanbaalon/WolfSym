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

namespace {
// hexagon letters in Caron-Huot–Dixon–McLeod–von Hippel's basis: a = u/(vw), m_u = (1 - u)/u, y_u (cyclic)
std::vector<Expr> hexagon_abc() {
    Expr u = S("yu*(1 - yv)*(1 - yw)/((1 - yu*yv)*(1 - yu*yw))");
    Expr v = S("yv*(1 - yw)*(1 - yu)/((1 - yv*yw)*(1 - yv*yu))");
    Expr w = S("yw*(1 - yu)*(1 - yv)/((1 - yw*yu)*(1 - yw*yv))");
    auto one = C()->one();
    auto q = [](const Expr& n, const Expr& d) { return together(div(n, d)); };
    return {q(u, mul(v, w)), q(v, mul(w, u)), q(w, mul(u, v)),
            q(sub(one, u), u), q(sub(one, v), v), q(sub(one, w), w), S("yu"), S("yv"), S("yw")};
}
symbols::SymbolConstraints steinmann(const std::vector<Expr>& L, bool extended) {
    symbols::SymbolConstraints c;
    c.first_entries = {L[0], L[1], L[2]};
    std::vector<std::pair<Expr, Expr>> pairs;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            if (i != j) pairs.emplace_back(L[(size_t)i], L[(size_t)j]);
    (extended ? c.adjacent_forbidden : c.initial_forbidden) = pairs;
    return c;
}
}  // namespace

TEST_CASE("symbols: Steinmann, adjacency and final-entry constraints", "[symbols]") {
    auto L = hexagon_abc();
    symbols::SymbolConstraints plain;
    plain.first_entries = {L[0], L[1], L[2]};
    CHECK(symbols::integrable_dimensions(L, 4, plain) == std::vector<long>{3, 9, 26, 75});
    // Steinmann 3, 6, 13, 29; extended Steinmann 3, 6, 13, 26 (Caron-Huot, Dixon, et al. 1906.07116, Table 1)
    CHECK(symbols::integrable_dimensions(L, 4, steinmann(L, false)) == std::vector<long>{3, 6, 13, 29});
    CHECK(symbols::integrable_dimensions(L, 4, steinmann(L, true)) == std::vector<long>{3, 6, 13, 26});
    // final entries: one-variable HPLs ending in x only = shuffle-regularised words ending in x: 1, 2, 4
    symbols::SymbolConstraints fin;
    fin.last_entries = {S("x")};
    CHECK(symbols::integrable_dimensions({S("x"), S("1 - x")}, 3, fin) == std::vector<long>{1, 2, 4});
}

TEST_CASE("symbols: exact bases of integrable symbols", "[symbols]") {
    // two variables: weight-2 integrable symbols over {x, y, 1 - x - y}... spanned by products and Li2-type symbols
    std::vector<Expr> L{S("x"), S("y"), S("1 - x - y")};
    auto B = symbols::integrable_basis(L, 2);
    CHECK(B.size() == (size_t)symbols::integrable_dimensions(L, 2)[1]);
    for (auto& b : B) CHECK(symbols::integrability_failures(b).empty());
    // the symbol of Li2(x/(1 - y)) - log stuff lies in the span over {x, y, 1-y, 1-x-y}? use a 2dHPL-type check:
    std::vector<Expr> L2{S("x"), S("1 - x"), S("y"), S("1 - y"), S("x + y"), S("1 - x - y")};
    auto B2 = symbols::integrable_basis(L2, 2);
    CHECK(B2.size() == 27);
    for (auto& b : B2) CHECK(symbols::integrability_failures(b).empty());
    // hexagon Steinmann weight 3: 13 exact integrable symbols obeying the constraint
    auto H = hexagon_abc();
    auto B3 = symbols::integrable_basis(H, 3, steinmann(H, false));
    CHECK(B3.size() == 13);
    // final-entry restricted basis for {x, 1 - x}: weight 2 ending in x: SB(x,x), SB(1-x,x)
    symbols::SymbolConstraints fin;
    fin.last_entries = {S("x")};
    auto B4 = symbols::integrable_basis({S("x"), S("1 - x")}, 2, fin);
    CHECK(B4.size() == 2);
    for (auto& b : B4)
        for (auto& [l, r] : symbols::last_entries(b)) CHECK(same(l, S("x")));
}

TEST_CASE("symbols: hexagon Steinmann spaces to weight 6", "[symbols][slow]") {
    auto L = hexagon_abc();
    CHECK(symbols::integrable_dimensions(L, 6, steinmann(L, false)) == std::vector<long>{3, 6, 13, 29, 63, 134});
    CHECK(symbols::integrable_dimensions(L, 6, steinmann(L, true)) == std::vector<long>{3, 6, 13, 26, 51, 98});
}

TEST_CASE("symbols: lifting symbols to multiple polylogarithms", "[symbols]") {
    auto roundtrip = [](const std::string& f, const std::vector<std::string>& vars) {
        Expr s = symbols::symbol_of(S(f));
        std::vector<Expr> v;
        for (auto& n : vars) v.push_back(S(n));
        Expr F = symbols::lift_symbol(s, v);
        INFO(f << " -> " << print_text(F, "surface"));
        CHECK(same(symbols::symbol_of(F), s));
        return F;
    };
    roundtrip("polyLog(2, x)", {"x"});
    roundtrip("polyLog(3, 1 - x) + log(x)^2*log(1 - x)", {"x"});
    roundtrip("hpl(x, -1, 0, 1)", {"x"});
    roundtrip("polyLog(2, x*y)", {"x", "y"});
    roundtrip("polyLog(2, x*y)", {"y", "x"});
    roundtrip("polyLog(2, x/(1 - y)) * log(y) + polyLog(3, 1 - x - y)", {"x", "y"});
    // the 27 integrable weight-2 symbols of the 2dHPL alphabet all lift
    std::vector<Expr> L2{S("x"), S("1 - x"), S("y"), S("1 - y"), S("x + y"), S("1 - x - y")};
    for (auto& b : symbols::integrable_basis(L2, 2)) CHECK(same(symbols::symbol_of(symbols::lift_symbol(b, {S("x"), S("y")})), b));
    // not integrable
    CHECK_THROWS(symbols::lift_symbol(S("SB(x, y)"), {S("x"), S("y")}));
    // not linearly reducible in x: 1 - x^2 y is fine (x is not linear) -> refused
    CHECK_THROWS(symbols::lift_symbol(S("SB(1 + x^2 + y)"), {S("x"), S("y")}));
}
