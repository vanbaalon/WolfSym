// Per-call fast paths of the polynomial kernels (W8-1): shared FLINT contexts, the canonical-form memo, the
// univariate and cheap-irreducibility factorisation paths and the expanded-polynomial shortcuts. Every result must
// equal what the general paths give (the expected strings below were produced by the code before these paths).
#include <catch2/catch_test_macros.hpp>

#include <string>
#include <thread>
#include <vector>

#include "core/error.hpp"
#include "expr/expr.hpp"
#include "io/lower.hpp"
#include "poly/poly.hpp"
#include "tools/tools.hpp"

using namespace wolfsymb;

namespace {

Context* C() { return Context::default_context(); }
Expr S(const std::string& text) {
    ReadOptions o;
    o.ctx = C();
    return parse_text(text, "surface", o);
}
std::string P(const Expr& e) { return print_text(e, "surface"); }

struct Row {
    const char* in;
    const char* factored;
    const char* together;
};
const Row kRows[] = {
    {"x^3 - 27", "(x^2 + 3 * x + 9) * (x - 3)", "x^3 - 27"},
    {"6*x^2 - 6", "6 * (x - 1) * (x + 1)", "6 * x^2 - 6"},
    {"-2*x^2 + 8", "-2 * (x - 2) * (x + 2)", "8 - 2 * x^2"},
    {"exp(y)*x + 3*exp(y)", "exp(y) * (x + 3)", "x * exp(y) + 3 * exp(y)"},
    {"x^2*y^2 - 1", "(x * y - 1) * (x * y + 1)", "x^2 * y^2 - 1"},
    {"x^2 + y^2", "x^2 + y^2", "x^2 + y^2"},
    {"s^2 - 2*s*M^2 + M^4 + 9*M^2", "M^4 - 2 * M^2 * s + 9 * M^2 + s^2", "M^4 - 2 * M^2 * s + 9 * M^2 + s^2"},
    {"x*y + x + y + 1", "(x + 1) * (y + 1)", "x * y + x + y + 1"},
    {"2*x^3*y - 2*x*y", "2 * x * y * (x - 1) * (x + 1)", "2 * x^3 * y - 2 * x * y"},
    {"x^2*y + x*y^2", "x * y * (x + y)", "x^2 * y + x * y^2"},
    {"(x^2 - 9)/(x^2 + 6*x + 9)", "(x - 3) / (x + 3)", "(x - 3) / (x + 3)"},
    {"x^4 - 4*y^2", "(x^2 - 2 * y) * (x^2 + 2 * y)", "x^4 - 4 * y^2"},
    {"3*x*y^2 - 3*x", "3 * x * (y - 1) * (y + 1)", "3 * x * y^2 - 3 * x"},
    {"a*x^2 + b*x", "x * (a * x + b)", "a * x^2 + b * x"},
    {"x^2 + 2*x*y + y^2 + z", "x^2 + 2 * x * y + y^2 + z", "x^2 + 2 * x * y + y^2 + z"},
    {"x^2 - 2*y^2", "x^2 - 2 * y^2", "x^2 - 2 * y^2"},
    {"(x*y - 1)^2*(x + 1)", "(x * y - 1)^2 * (x + 1)", "x^3 * y^2 + x^2 * y^2 - 2 * x^2 * y - 2 * x * y + x + 1"},
    {"1/(4*x^2 - 1)", "1 / ((2 * x - 1) * (2 * x + 1))", "1 / (4 * x^2 - 1)"},
    {"x^2*z^2 + 2*x*y*z + y^2", "(x * z + y)^2", "x^2 * z^2 + 2 * x * y * z + y^2"},
    {"sin(t)^2 + cos(t)^2", "cos(t)^2 + sin(t)^2", "cos(t)^2 + sin(t)^2"},
    {"x^6 - 1", "(x^2 - x + 1) * (x^2 + x + 1) * (x - 1) * (x + 1)", "x^6 - 1"},
};

}  // namespace

TEST_CASE("factor and together agree with the general paths", "[poly][fastpath]") {
    for (const Row& r : kRows) {
        clear_poly_memo();
        Expr e = S(r.in);
        CHECK(P(factor(e)) == r.factored);
        CHECK(P(together(e)) == r.together);
        // warm: the memoised canonical form gives the same nodes
        CHECK(P(factor(e)) == r.factored);
        CHECK(together(e) == together(e));
        auto [n, d] = fraction(e);
        CHECK(expand(sub(n, mul(d, together(e)))) == C()->zero());
    }
}

TEST_CASE("the canonical-form memo returns the cold results", "[poly][fastpath]") {
    const char* in[] = {"(x^3 - 8)/(x - 2)", "1/(x - 3) - 1/(x + 3)", "(1/x + 1/3)/(1/x - 1/3)", "exp(y)*(x^2 - 9)/(x - 3)",
                        "(sqrt(x) - sqrt(3))*(sqrt(3) + sqrt(x))", "(I*x + 1)/(x - I)", "x/2 + 1/3"};
    for (const char* s : in) {
        Expr e = S(s);
        clear_poly_memo();
        Expr t0 = together(e), f0 = factor(e), n0 = numerator(e), d0 = denominator(e);
        for (int i = 0; i < 3; ++i) {
            CHECK(together(e) == t0);
            CHECK(factor(e) == f0);
            CHECK(numerator(e) == n0);
            CHECK(denominator(e) == d0);
        }
        clear_poly_memo();
        CHECK(denominator(e) == d0);   // a different first operation fills the memo
        CHECK(together(e) == t0);
    }
}

TEST_CASE("together and fraction of an expanded polynomial are the polynomial itself", "[poly][fastpath]") {
    for (const char* s : {"x^2 + 3*x + 9", "2*x*y - 3*y^2 + 7", "x/2 + pi*y^3 - 1/3", "sin(t)^2 + 3*cos(t)"}) {
        Expr e = S(s);
        CHECK(together(e) == e);
    }
    Expr p = S("2*x*y - 3*y^2 + 7");
    CHECK(fraction(p).first == p);
    CHECK(fraction(p).second == C()->one());
    Expr q = S("x/2 + 1/3");
    CHECK(P(fraction(q).first) == "3 * x + 2");
    CHECK(P(fraction(q).second) == "6");
}

TEST_CASE("integer exponents too large to expand are still rejected", "[poly][fastpath]") {
    CHECK_THROWS_AS(together(S("x^(10^30) + 1")), ExpansionBudgetExceeded);
    CHECK_THROWS_AS(together(S("sin(x^(10^30)) + 1/x")), ExpansionBudgetExceeded);
    CHECK_THROWS_AS(factor(S("y*x^(10^30) - 1")), ExpansionBudgetExceeded);
}

TEST_CASE("polynomial kernels on shared contexts from several threads", "[poly][fastpath]") {
    std::vector<std::string> expect;
    for (const Row& r : kRows) expect.push_back(r.factored);
    std::vector<int> bad(4, 0);
    std::vector<std::thread> threads;
    for (int t = 0; t < 4; ++t)
        threads.emplace_back([&, t] {
            for (int rep = 0; rep < 20; ++rep)
                for (size_t i = 0; i < expect.size(); ++i) {
                    if (rep % 7 == t) clear_poly_memo();
                    if (P(factor(S(kRows[i].in))) != expect[i]) ++bad[t];
                    together(S(kRows[(i + t) % expect.size()].in));
                }
        });
    for (auto& th : threads) th.join();
    for (int b : bad) CHECK(b == 0);
}
