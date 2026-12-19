// Fast paths of wave 6 (W6-7), each cross-checked against the general path on random inputs:
// apart over Q with fmpq_poly, FLINT series at every order, the differentiator's flat memo, and the small-size
// paths of the add/mul builders.
#include <catch2/catch_test_macros.hpp>

#include <random>
#include <string>

#include "core/deadline.hpp"
#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "poly/poly.hpp"
#include "series/fast.hpp"
#include "series/series.hpp"
#include "tools/apart_fast.hpp"
#include "tools/tools.hpp"

using namespace wolfsymb;

namespace {

Context* C() { return Context::default_context(); }
Expr S(const std::string& text) {
    ReadOptions o;
    o.ctx = C();
    return parse_text(text, "surface", o);
}
Expr X() { return symbol(C(), "x"); }

struct Gen {
    std::mt19937 rng;
    explicit Gen(unsigned seed) : rng(seed) {}
    int r(int a, int b) { return std::uniform_int_distribution<int>(a, b)(rng); }
    std::string poly(int deg, bool param) {
        std::string s;
        for (int k = 0; k <= deg; ++k) {
            int c = r(-4, 4);
            if (!c) continue;
            s += " + (" + std::to_string(c) + (param && r(0, 3) == 0 ? "*y" : "") + ")*x^" + std::to_string(k);
        }
        return s.empty() ? "1" : s.substr(3);
    }
    std::string atom() {
        switch (r(0, 3)) {
            case 0: case 1: return "x";
            case 2: return std::to_string(r(-5, 5));
            default: return std::to_string(r(1, 7)) + "/" + std::to_string(r(2, 9));
        }
    }
    std::string expr(int d) {
        if (d == 0) return atom();
        static const char* fs[] = {"sin", "cos", "exp", "log", "atan", "tan", "sqrt", "sinh", "asin", "tanh"};
        switch (r(0, 5)) {
            case 0: return "(" + expr(d - 1) + " + " + expr(d - 1) + ")";
            case 1: return "(" + expr(d - 1) + " * " + expr(d - 1) + ")";
            case 2: return "(" + expr(d - 1) + ")^" + std::to_string(r(-3, 4));
            case 3: return "(" + expr(d - 1) + ")^(" + std::to_string(r(-3, 3)) + "/" + std::to_string(r(2, 3)) + ")";
            case 4: return std::string(fs[r(0, 9)]) + "(" + expr(d - 1) + ")";
            default: return "(" + expr(d - 1) + " - " + expr(d - 1) + ")";
        }
    }
};

bool same_series(const SeriesResult& a, const SeriesResult& b) {
    if (a.den != b.den || a.end != b.end || a.prefactor != b.prefactor) return false;
    // compare coefficient by index (one side may carry explicit zero coefficients the other omits)
    long lo = std::min(a.start, b.start);
    auto at = [](const SeriesResult& s, long k) {
        return (k < s.start || k - s.start >= (long)s.coeffs.size()) ? s.var.ctx()->zero() : s.coeffs[k - s.start];
    };
    for (long k = lo; k < a.end; ++k)
        if (at(a, k) != at(b, k)) return false;
    return a.valuation() == b.valuation();
}

}  // namespace

TEST_CASE("apart over Q: the fmpq_poly path agrees with the general path", "[fastpath][apart]") {
    Expr x = X();
    // the benchmark case and the structural cases of test_tools
    for (const char* t : {"(x^4 + 3*x + 1)/((x + 1)*(x + 2)^2*(x + 3)*(x^2 + 1)*(x - 4)^2*(x - 5))",
                          "1/(x*(x + 1))", "(x^3 + 1)/(x^2 - 1)", "1/((x + 1)^2*(x - 2))", "1/(x^2 + 1)/(x + 1)",
                          "(x^2 - 1)*(x^2 + 1)/((x - 1)*(x + 1)^3)", "1/((2*x + 2)*(1 - x)^3)", "x^5/(3*x^2 - 6)",
                          "1/((x^2 - 2)*(x^4 - 4))", "(x + 1/2)/(x/3 - 1/7)^2"}) {
        Expr e = S(t);
        INFO(t);
        REQUIRE(apart(e, x) == apart_general(e, x));
    }
    Gen g(20261027);
    int fast = 0;
    for (int i = 0; i < 150; ++i) {
        bool param = i % 5 == 0;
        std::string den;
        int nf = g.r(1, 4);
        for (int k = 0; k < nf; ++k)
            den += (k ? "*" : "") + std::string("(") + g.poly(g.r(1, 3), param && k == 0) + ")^" + std::to_string(g.r(1, 3));
        std::string t = "(" + g.poly(g.r(0, 9), false) + ")/(" + den + ")";
        Expr e = S(t);
        INFO(t);
        Expr a = apart(e, x);
        REQUIRE(a == apart_general(e, x));
        REQUIRE(is_zero(together(sub(a, e))));
        auto [num, d] = fraction(e);
        if (!param && apart_rational_fast(num, d, x)) ++fast;
    }
    CHECK(fast > 100);
}

TEST_CASE("series: the FLINT path agrees with the lazy engine at every order", "[fastpath][series]") {
    Expr x = X();
    for (const char* t : {"exp(sin(x))", "tan(x)", "atan(x)*exp(x)/(1 + x)", "(tan(x) - sin(x))/x^3", "1/(x^3 + x^4)",
                          "sqrt(x^2 + x^3)", "(x^3 + x^4)^(1/3)", "x^30 + 1/x^2", "log(1 + x)/x^5", "1/(1 - x - x^2)",
                          "sin(x)^2 + cos(x)^2 - 1", "x^1000*sin(x)", "1/sin(x)^3"}) {
        Expr e = S(t);
        for (long n : {-3L, 0L, 1L, 2L, 5L, 12L, 20L, 30L}) {
            INFO(t << " order " << n);
            SeriesResult a = series(e, x, C()->zero(), false, Num(n));
            SeriesResult b = series_lazy(e, x, C()->zero(), false, Num(n));
            REQUIRE(same_series(a, b));
        }
    }
    Gen g(7);
    int compared = 0;
    for (int i = 0; i < 400; ++i) {
        std::string t = g.expr(g.r(1, 4));
        Expr e;
        try { e = S(t); } catch (const std::exception&) { continue; }  // e.g. 0^(-1) in the random text
        Expr at = (i % 3 == 0) ? S("1/3") : C()->zero();
        long n = g.r(0, 25);
        INFO(t << " at " << (i % 3 == 0 ? "1/3" : "0") << " order " << n);
        bool fa = false, fb = false;
        SeriesResult a, b;
        try { a = series(e, x, at, false, Num(n)); } catch (const std::exception&) { fa = true; }
        try { b = series_lazy(e, x, at, false, Num(n)); } catch (const std::exception&) { fb = true; }
        if (fb) continue;  // the fast path may succeed where the lazy engine gives up
        REQUIRE(!fa);
        REQUIRE(same_series(a, b));
        ++compared;
    }
    CHECK(compared > 250);
}

TEST_CASE("diff with the flat memo: series of the derivative = derivative of the series", "[fastpath][diff]") {
    Expr x = X();
    Expr at = S("1/3");
    Gen g(99);
    int checked = 0;
    for (int i = 0; i < 300; ++i) {
        std::string t = g.expr(g.r(1, 4));
        Expr e;
        try { e = S(t); } catch (const std::exception&) { continue; }
        INFO(t);
        Expr d = diff(e, x, 1);
        try {
            SeriesResult sd = series_lazy(d, x, at, false, Num(4));
            SeriesResult ds = series_diff(series_lazy(e, x, at, false, Num(5)));
            if (sd.den != 1 || !is_one(sd.prefactor) || !is_one(ds.prefactor)) continue;
            bool exact = true;
            for (long k = 0; k < 4; ++k) {
                Expr gap = together(sub(sd.coefficient(Num(k)), ds.coefficient(Num(k))));
                if (!is_number(gap)) {  // radical coefficients (branches of x^(1/3)): no canonical zero test here
                    exact = false;
                    break;
                }
                REQUIRE(is_zero(gap));
            }
            checked += exact;
        } catch (const std::exception&) {
        }
    }
    CHECK(checked > 150);
    REQUIRE(diff(S("sin(exp(x^2)*log(1 + x^2))^3/(1 + atan(x)^2)"), x, 1) ==
            S("3*cos(exp(x^2)*log(x^2 + 1))*sin(exp(x^2)*log(x^2 + 1))^2*(2*x*exp(x^2)*log(x^2 + 1) + "
              "2*x*exp(x^2)/(x^2 + 1))/(atan(x)^2 + 1) - 2*atan(x)*sin(exp(x^2)*log(x^2 + 1))^3/((x^2 + 1)*(atan(x)^2 + 1)^2)"));
}

TEST_CASE("add and mul: small (linear-scan) and large (hashed) accumulators agree", "[fastpath][builders]") {
    Context* ctx = C();
    Gen g(5);
    for (int round = 0; round < 40; ++round) {
        // 40 terms over 12 distinct monomials: the add index switches to its table after 8 distinct terms
        std::vector<Expr> terms;
        for (int i = 0; i < 40; ++i) terms.push_back(S(std::to_string(g.r(-3, 3)) + "*x^" + std::to_string(g.r(0, 11))));
        Expr all = add(ctx, terms);
        Expr pairwise = ctx->zero();
        for (auto& t : terms) pairwise = add(pairwise, t);
        REQUIRE(all == pairwise);
        // 40 factors over 30 distinct bases: mul switches to its hash index after 24 bases
        std::vector<Expr> fs;
        for (int i = 0; i < 40; ++i) fs.push_back(S("(y" + std::to_string(g.r(0, 29)) + " + 1)^" + std::to_string(g.r(-2, 3))));
        Expr prod = mul(ctx, fs);
        Expr step = ctx->one();
        for (auto& f : fs) step = mul(step, f);
        REQUIRE(prod == step);
    }
}

TEST_CASE("factor of a product: one factor at a time agrees with the expanded product", "[fastpath][factor]") {
    Gen g(31);
    const char* vars[] = {"x", "y", "z"};
    auto poly = [&](int nv, int deg, int terms) {
        std::string s;
        for (int t = 0; t < terms; ++t) {
            int c = g.r(-9, 9);
            if (!c) c = 1;
            s += " + (" + std::to_string(c) + ")";
            int left = deg;
            for (int v = 0; v < nv; ++v) {
                int k = g.r(0, left);
                left -= k;
                s += "*" + std::string(vars[v]) + "^" + std::to_string(k);
            }
        }
        return s.substr(3);
    };
    for (int i = 0; i < 60; ++i) {
        int nv = g.r(1, 3);
        std::string t = std::to_string(g.r(1, 6)) + "/" + std::to_string(g.r(1, 5));
        std::string a = poly(nv, g.r(1, 4), g.r(1, 4)), b = poly(nv, g.r(1, 4), g.r(2, 5));
        t += "*(" + a + ")^" + std::to_string(g.r(1, 3)) + "*(" + b + ")";
        if (i % 3 == 0) t += "*(" + a + ")*(" + poly(nv, 2, 3) + ")^2";  // a repeated factor across the given ones
        if (i % 4 == 0) t += "*(x^2 - y^2)*(x + y)";                       // pieces shared between given factors
        Expr e = S(t);
        INFO(t);
        Expr f = factor(e);
        REQUIRE(f == factor(expand(e)));
        REQUIRE(expand(f) == expand(e));
    }
    // the benchmark shapes
    Expr p = S("(3*x^2*y - 2*z^3 + x*y*z - 7)*(x^3 - y^2*z + 4*x*z + 1)*(x*y + y*z + z*x - 5)");
    REQUIRE(factor(p) == factor(expand(p)));
    REQUIRE(factor(S("(x^2 - 1)^3*(x + 1)")) == S("(x - 1)^3*(x + 1)^4"));
    REQUIRE(factor(S("-2*(y - x)*(x - y)^2")) == factor(expand(S("-2*(y - x)*(x - y)^2"))));
}

TEST_CASE("series linear in many parameters equals the series in the common ring", "[series][fast]") {
    Context* c = Context::default_context();
    ReadOptions o;
    o.ctx = c;
    auto P = [&](const std::string& t) { return parse_text(t, "surface", o); };
    Expr x = symbol(c, "x");
    struct Case { const char *f, *at; long n; };
    const Case cases[] = {
        // an ansatz over one power, as separate terms and over a common factor
        {"c1*(x^2 + 3*x*y - y^2)/(-x-y)^6 + c2*(x^3-7*y)/(-x-y)^6 + c3*x*y/(x+y)^2 + c4*(x-1)^2/y + c5/(1-x)^3", "1", 5},
        {"(c1*x^2 + c2*x*y + c3*y^2 + c4*(x+y)^2 + c5)/(x*(x+y)^3*(x-y))", "0", 4},
        {"(c1*x^2 + c2*x*y + c3*y^2 + c4*(x+y)^2 + c5 + 7)/(x^2 - y^2)^3", "y", 2},
        // quadratic monomials, a parameter in a denominator, i, different denominators that cancel
        {"c1*c2*x/(x+y) + c1^2*(x+i*y)/(x-y) + c3*c4/(1+c5*x) + c2*c3*x^2 + c4/(x+i*y) + 2/3", "0", 4},
        {"(c1 + c2*x)*(c3 + c4*x + c5*x^2)/(x+y)", "0", 4},
        {"c1/(y+1) + c2*x/(2*y+2) + c3/(y^2-1) + c4*x/(3-3*y) + c5*(1/(y+1) - 1/(y-1))", "0", 2},
        // functions, log t, constants, a radical, an atom that contains a parameter, undefined functions
        {"c1*exp(x*y) + c2*sin(x)/x^2 + c3*log(x)*x + c4*log(x+y) + c5*pi/(x-1)", "0", 4},
        {"c1*(1+x)^(1/2) + c2*(x+y)^(1/2) + c3*x + c4*y^(1/2) + c5", "0", 3},
        {"c1*exp(c5*x) + c2*x + c3*x^2 + c4*c5/(1-x) + c6*x/y", "0", 3},
        {"c(1)*x/(x+y) + c(2)*x^2/(x+y) + c(3)/(x+y) + c(4)*c(1)/x + f(y)*c(5)", "0", 3},
        {"c1*x^(1/2) + c2*x + c3/(1+x^(1/3)) + c4 + c5*y*x", "0", 2},
        {"c1 + c2*x + c3*x^2 + c4*x^9 + c5*x^10", "0", 3},
        {"c1*x^5 + c2*x^6 + c3*x^7 + c4*x^8 + c5*x^9", "0", 3},
        {"c1/x + c2/(x+y) + c3*x/(x^2+1) + c4*x^2/(x-3) + c5/(x+y)^2", "oo", 5},
    };
    for (const Case& k : cases) {
        INFO(k.f << " at " << k.at);
        bool inf = std::string(k.at) == "oo";
        Expr e = P(k.f), at = inf ? c->zero() : P(k.at);
        SeriesResult a = series(e, x, at, inf, Num(k.n)), b = series_lazy(e, x, at, inf, Num(k.n));
        REQUIRE(a.start == b.start);
        REQUIRE(a.end == b.end);
        REQUIRE(a.den == b.den);
        REQUIRE(a.prefactor == b.prefactor);
        REQUIRE(a.coeffs.size() == b.coeffs.size());
        for (size_t i = 0; i < a.coeffs.size(); ++i) REQUIRE(a.coeffs[i] == b.coeffs[i]);
    }
    // c(1) is a parameter like c1, also in a denominator
    Expr u = P("1/(c(1) + c(2)*x)"), w = P("1/(c1 + c2*x)");
    ExprMap<Expr> names{{P("c1"), P("c(1)")}, {P("c2"), P("c(2)")}};
    SeriesResult su = series(u, x, c->zero(), false, Num(3)), sw = series(w, x, c->zero(), false, Num(3));
    REQUIRE(su.coeffs.size() == sw.coeffs.size());
    for (size_t i = 0; i < su.coeffs.size(); ++i) REQUIRE(su.coeffs[i] == substitute(sw.coeffs[i], names));
    // 1000 unknowns: far out of reach when they are ring variables
    std::string big;
    for (int i = 1; i <= 1000; ++i)
        big += (i > 1 ? "+" : "") + std::string("k") + std::to_string(i) + "*(x^3 + " + std::to_string(i) + "*x*y^2)/(-x-y)^6";
    ScopedDeadline limit(20);
    SeriesResult s = series(P(big), x, c->one(), false, Num(6));
    REQUIRE(together(sub(coeff(s.coeffs[0], P("k7")), P("(1+7*y^2)/(1+y)^6"))) == c->zero());
}
