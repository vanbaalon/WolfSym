// Series, asymptotics and limits: known expansions (checked against
// Mathematica and standard tables).
#include <catch2/catch_test_macros.hpp>

#include <thread>

#include "core/threads.hpp"

#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "io/series_io.hpp"
#include "poly/poly.hpp"
#include "series/series.hpp"

using namespace wolfsymb;

namespace {

Context* C() { return Context::default_context(); }
Expr S(const std::string& text) {
    ReadOptions o;
    o.ctx = C();
    return parse_text(text, "surface", o);
}
Expr X() { return symbol(C(), "x"); }
SeriesResult ser(const std::string& f, const std::string& at, long n, const std::string& var = "x") {
    return series(S(f), symbol(C(), var), at == "oo" ? C()->zero() : S(at), at == "oo", Num(n));
}
std::string text(const SeriesResult& s) { return print_series(s, "surface"); }
LimitResult lim(const std::string& f, const std::string& at, int dir = 0) {
    if (at == "oo") return limit(S(f), X(), C()->zero(), 1, 0);
    if (at == "-oo") return limit(S(f), X(), C()->zero(), -1, 0);
    return limit(S(f), X(), S(at), 0, dir);
}
bool finite(const LimitResult& r, const std::string& v) {
    return r.kind == LimitKind::Finite && r.value == S(v);
}

}  // namespace

TEST_CASE("Taylor series at a point", "[series]") {
    REQUIRE(text(ser("1/(1 - x)", "0", 3)) == "1 + x + x^2 + x^3 + O(x^4)");
    REQUIRE(text(ser("sin(x)/x", "0", 4)) == "1 - x^2 / 6 + x^4 / 120 + O(x^5)");
    REQUIRE(text(ser("sqrt(x^2 + x)", "oo", 1)) == "x + 1/2 - 1 / (8 * x) + O(1 / x^2)");
    REQUIRE(text(ser("exp(1/x)*x", "0", 2)) == "exp(1 / x) * (x + O(x^3))");
    REQUIRE(ser("exp(x)", "0", 4).truncate() == S("1 + x + x^2/2 + x^3/6 + x^4/24"));
    REQUIRE(ser("log(1 + x)", "0", 3).truncate() == S("x - x^2/2 + x^3/3"));
    REQUIRE(ser("tan(x)", "0", 7).truncate() == S("x + x^3/3 + 2*x^5/15 + 17*x^7/315"));
    REQUIRE(ser("atan(x)", "0", 5).truncate() == S("x - x^3/3 + x^5/5"));
    REQUIRE(ser("asin(x)", "0", 5).truncate() == S("x + x^3/6 + 3*x^5/40"));
    REQUIRE(ser("cosh(x)", "0", 4).truncate() == S("1 + x^2/2 + x^4/24"));
    REQUIRE(ser("exp(x)", "1", 2).truncate() == S("exp(1) + exp(1)*(x - 1) + exp(1)*(x - 1)^2/2"));
    REQUIRE(ser("sin(x)", "pi", 3).truncate() == S("-(x - pi) + (x - pi)^3/6"));
}

TEST_CASE("cancellations are handled lazily", "[series]") {
    REQUIRE(ser("sin(x)/x", "0", 4).truncate() == S("1 - x^2/6 + x^4/120"));
    REQUIRE(ser("(sin(x) - x)/x^3", "0", 2).truncate() == S("-1/6 + x^2/120"));
    REQUIRE(ser("(exp(x) - 1 - x - x^2/2)/x^3", "0", 1).truncate() == S("1/6 + x/24"));
    REQUIRE(ser("1/(sin(x)^2) - 1/x^2", "0", 2).truncate() == S("1/3 + x^2/15"));
}

TEST_CASE("Laurent, Puiseux and logarithmic terms", "[series]") {
    REQUIRE(ser("exp(x)/x^2", "0", 1).truncate() == S("x^-2 + x^-1 + 1/2 + x/6"));
    REQUIRE(ser("sqrt(x + x^2)", "0", 2).truncate() == S("x^(1/2) + x^(3/2)/2"));
    REQUIRE(ser("sqrt(x + x^2)", "0", 3).truncate() == S("x^(1/2) + x^(3/2)/2 - x^(5/2)/8"));
    REQUIRE(ser("x^x", "0", 2).truncate() == S("1 + x*log(x) + x^2*log(x)^2/2"));
    REQUIRE(ser("log(x)", "0", 2).truncate() == S("log(x)"));
    REQUIRE(ser("log(sin(x))", "0", 2).truncate() == S("log(x) - x^2/6"));
    REQUIRE(ser("x^(1 + x)", "0", 2).truncate() == S("x + x^2*log(x)"));
}

TEST_CASE("symbolic coefficients and exponents", "[series]") {
    SeriesResult s = ser("(1 + I/(2*u))^alpha", "oo", 2, "u");
    REQUIRE(expand(s.truncate()) == expand(S("1 + I*alpha/(2*u) - alpha*(alpha - 1)/(8*u^2)")));
    REQUIRE(ser("x^a*exp(x)", "0", 2).truncate() == S("x^a*(1 + x + x^2/2)"));
    REQUIRE(ser("1/(g + x)", "0", 2).truncate() == S("1/g - x/g^2 + x^2/g^3"));
    Expr f = S("f(x)");
    REQUIRE(ser("f(x)", "0", 2).truncate() == S("f(0) + fderiv(f, seq{1}, 0)*x + fderiv(f, seq{2}, 0)*x^2/2"));
}

TEST_CASE("Gamma, polygamma and zeta", "[series]") {
    REQUIRE(ser("Gamma(1 + x)", "0", 2).truncate() ==
            S("1 - EulerGamma*x + (EulerGamma^2/2 + zeta(2)/2)*x^2"));
    REQUIRE(ser("Gamma(x)", "0", 1).truncate() == S("x^-1 - EulerGamma + (EulerGamma^2/2 + zeta(2)/2)*x"));
    REQUIRE(ser("Gamma(x)", "-1", 0).truncate() == S("-(x + 1)^-1 + EulerGamma - 1"));
}

TEST_CASE("asymptotic expansions at infinity", "[series]") {
    REQUIRE(ser("sqrt(x^2 + 1)", "oo", 3).truncate() == S("x + 1/(2*x) - 1/(8*x^3)"));
    REQUIRE(ser("(x^2 + 1)/(x - 1)", "oo", 2).truncate() == S("x + 1 + 2/x + 2/x^2"));
    REQUIRE(ser("log(x + 1)", "oo", 2).truncate() == S("log(x) + 1/x - 1/(2*x^2)"));
    REQUIRE(ser("x*exp(-x)", "oo", 0).prefactor == S("exp(-x)"));
    REQUIRE(ser("exp(1/x)*x", "0", 2).prefactor == S("exp(1/x)"));
}

TEST_CASE("first nonzero terms", "[series]") {
    SeriesResult s = series_terms(S("sin(x)"), X(), C()->zero(), false, 3);
    REQUIRE(s.truncate() == S("x - x^3/6 + x^5/120"));
    REQUIRE(text(s) == "x - x^3 / 6 + x^5 / 120 + O(x^6)");
}

TEST_CASE("series arithmetic and derivative", "[series]") {
    SeriesResult a = ser("exp(x)", "0", 4), b = ser("sin(x)", "0", 4);
    REQUIRE(series_mul(a, b).truncate() == ser("exp(x)*sin(x)", "0", 4).truncate());
    REQUIRE(series_inv(b).truncate() == ser("1/sin(x)", "0", 2).truncate());
    REQUIRE(series_diff(a).truncate() == ser("exp(x)", "0", 3).truncate());
    REQUIRE(expand(series_diff(ser("x^x", "0", 2)).truncate()) == S("1 + log(x) + x*log(x) + x*log(x)^2"));
}

TEST_CASE("an exact factor keeps the relative precision of a series", "[series]") {
    // (1/(1 - x) + O(x^4)) x^-2 x^2 is known through x^3 (Mathematica's SeriesData times an expression)
    SeriesResult a = ser("1/(1 - x)", "0", 3);
    SeriesResult b = series_mul(a, series_from_expr_for_product(S("x^(-2)"), a));
    REQUIRE(b.end == a.end - 2);
    SeriesResult c = series_mul(b, series_from_expr_for_product(S("x^2"), b));
    REQUIRE(c.end == a.end);
    REQUIRE(c.truncate() == a.truncate());
    // a factor whose first terms lie beyond the order: x^10 / (1 + x)
    SeriesResult d = series_mul(a, series_from_expr_for_product(S("x^10/(1 + x)"), a));
    REQUIRE(d.end == a.end + 10);
    REQUIRE(d.truncate() == ser("x^10/(1 - x^2)", "0", 13).truncate());
}

TEST_CASE("Mathematica SeriesData form", "[series]") {
    REQUIRE(print_series(ser("exp(x)/x", "0", 2), "mathematica") == "SeriesData[x, 0, {1, 1, 1/2, 1/6}, -1, 3, 1]");
    REQUIRE(print_series(ser("sqrt(x + x^2)", "0", 1), "mathematica") == "SeriesData[x, 0, {1}, 1, 3, 2]");
}

TEST_CASE("limits", "[limit]") {
    REQUIRE(finite(lim("sin(x)/x", "0"), "1"));
    REQUIRE(finite(lim("(1 + 1/x)^x", "oo"), "exp(1)"));
    REQUIRE(finite(lim("x*log(x)", "0", 1), "0"));
    REQUIRE(finite(lim("sqrt(x^2 + x) - x", "oo"), "1/2"));
    REQUIRE(finite(lim("x^5*exp(-x)", "oo"), "0"));
    REQUIRE(finite(lim("(cos(x) - 1)/x^2", "0"), "-1/2"));
    REQUIRE(finite(lim("x^x", "0", 1), "1"));
    REQUIRE(finite(lim("(x^2 - 1)/(x - 1)", "1"), "2"));
    REQUIRE(lim("1/x", "0").kind == LimitKind::Indeterminate);
    REQUIRE(lim("1/x", "0", 1).kind == LimitKind::PlusInfinity);
    REQUIRE(lim("1/x", "0", -1).kind == LimitKind::MinusInfinity);
    REQUIRE(lim("1/x^2", "0").kind == LimitKind::PlusInfinity);
    REQUIRE(lim("log(x)", "0", 1).kind == LimitKind::MinusInfinity);
    REQUIRE(lim("exp(x)/x^10", "oo").kind == LimitKind::PlusInfinity);
    REQUIRE(lim("x^3 - x", "-oo").kind == LimitKind::MinusInfinity);
    REQUIRE(lim("sin(1/x)", "0").kind == LimitKind::Indeterminate);   // oscillates
    REQUIRE(lim("x^2 + x + cos(sin(x))", "oo").kind == LimitKind::PlusInfinity);  // bounded + oo
    REQUIRE(finite(lim("sin(x)/x", "oo"), "0"));                         // bounded * 0
    REQUIRE(lim("sqrt(cos(x + 3) + 1)", "oo").kind == LimitKind::Indeterminate);
    REQUIRE(lim("sin(x)^2 + cos(x)^2", "oo").kind == LimitKind::Unknown);  // two oscillations: no claim
}

TEST_CASE("series and expansion with FLINT worker threads and concurrent callers", "[threads]") {
    set_threads(4);
    auto work = [](std::string* out) {
        ReadOptions o;
        o.ctx = C();
        std::string acc;
        for (int round = 0; round < 6; ++round) {
            Expr e = parse_text("(1 + x + y + z)^12 * ((1 + x + y + z)^12 + 1)", "surface", o);
            acc += print_text(expand(e), "core").substr(0, 40);
            SeriesResult s = series(parse_text("(6 + I)*pf(5) + exp(sin(x))/(1 - x)", "surface", o),
                                    symbol(C(), "x"), C()->zero(), false, Num(40));
            acc += print_series(s, "core").substr(0, 40);
            LimitResult l = limit(parse_text("(sin(tan(x)) - tan(sin(x)))/x^7", "surface", o), symbol(C(), "x"),
                                  C()->zero(), 0, 0);
            acc += l.kind == LimitKind::Finite ? print_text(l.value, "core") : "?";
        }
        *out = acc;
    };
    std::vector<std::string> results(4);
    std::vector<std::thread> threads;
    for (int i = 0; i < 4; ++i) threads.emplace_back(work, &results[i]);
    for (auto& t : threads) t.join();
    set_threads(1);
    for (auto& r : results) REQUIRE(r == results[0]);
}

TEST_CASE("weighted multivariate truncation", "[series][weighted]") {
    Context* ctx = Context::default_context();
    ReadOptions o;
    o.ctx = ctx;
    auto P = [&](const char* t) { return parse_text(t, "surface", o); };
    // g has weight 1/2 and 1/u weight 1: g^2 counts like 1/u.
    GradedSeries s = series_weighted(P("1/(u - g^2)"), {WeightedVar{P("g"), Expr(), false, Num(1, 2)},
                                                        WeightedVar{P("u"), Expr(), true, Num(1)}}, Num(3));
    // 1/(u - g^2) = 1/u + g^2/u^2 + ...: weights 1 and 1 + 2 = 3.
    REQUIRE(s.parts.size() == 2);
    REQUIRE(s.parts[0].first == Num(1));
    REQUIRE(s.parts[0].second == P("1/u"));
    REQUIRE(s.parts[1].first == Num(3));
    REQUIRE(together(sub(s.parts[1].second, P("g^2/u^2"))) == P("0"));
    // Total degree in two small variables.
    GradedSeries t = series_weighted(P("exp(x + y)"), {WeightedVar{P("x"), Expr(), false, Num(1)},
                                                       WeightedVar{P("y"), Expr(), false, Num(1)}}, Num(2));
    REQUIRE(together(sub(t.truncate(), P("1 + x + y + (x + y)^2/2"))) == P("0"));
}

// ---------------------------------------------------------------- track C6 (rules_c6.cpp, minus_infinity.cpp)

TEST_CASE("polylogarithms at 0, 1 and infinity", "[series][c6]") {
    // Li_2 at 0: no division by zero (the former crash of the generic Taylor rule)
    REQUIRE(expand(ser("polyLog(2, x)", "0", 3).truncate()) == S("x + x^2/4 + x^3/9"));
    // Li_2 at 1, right side convention (log(x - 1)): pi^2/6 + (1 - i pi - log(x-1)) (x-1) + ...
    REQUIRE(expand(sub(ser("polyLog(2, x)", "1", 1).truncate(), S("zeta(2)"))) ==
            expand(S("(1 - I*pi - log(x - 1)) * (x - 1)")));
    // Li_0(z) = z/(1-z) = -1 - 1/(z-1)
    REQUIRE(expand(ser("polyLog(0, x)", "1", 1).truncate()) == S("-1 - 1/(x - 1)"));
    // Li_2 at infinity: pi^2/3 - i pi log x - log(x)^2/2 - 1/x - 1/(4 x^2)
    REQUIRE(expand(ser("polyLog(2, x)", "oo", 2).truncate()) ==
            expand(S("pi^2/3 - I*pi*log(x) - log(x)^2/2 - 1/x - 1/(4*x^2)")));
}

TEST_CASE("log-type asymptotics at infinity", "[series][c6]") {
    REQUIRE(expand(ser("asinh(x)", "oo", 3).truncate()) == expand(S("log(2) + log(x) + 1/(4*x^2)")));
    REQUIRE(expand(ser("acosh(x)", "oo", 3).truncate()) == expand(S("log(2) + log(x) - 1/(4*x^2)")));
    REQUIRE(expand(ser("atanh(x)", "oo", 3).truncate()) == expand(S("-I*pi/2 + 1/x + 1/(3*x^3)")));
    REQUIRE(expand(ser("LogGamma(x)", "oo", 3).truncate()) ==
            expand(S("x*(log(x) - 1) + (log(2*pi) - log(x))/2 + 1/(12*x) - 1/(360*x^3)")));
}

TEST_CASE("series at minus infinity", "[series][c6]") {
    auto parts = series_parts_minus_infinity(S("asinh(x)"), X(), Num(3));
    REQUIRE(parts.size() == 1);
    REQUIRE(expand(parts[0].truncate()) == expand(S("-log(2) - log(-x) - 1/(4*x^2)")));
    parts = series_parts_minus_infinity(S("exp(1/x)"), X(), Num(2));
    REQUIRE(expand(parts[0].truncate()) == S("1 + 1/x + 1/(2*x^2)"));
}

TEST_CASE("limits with logarithmic ratios", "[limit][c6]") {
    REQUIRE(finite(lim("(x*log(x) - x)/(x*log(x))", "oo"), "1"));
    REQUIRE(finite(lim("asinh(x)/log(x)", "oo"), "1"));
    REQUIRE(finite(lim("log(x)/log(2*x)", "oo"), "1"));
    REQUIRE(finite(lim("log(x)/x", "oo"), "0"));
    REQUIRE(lim("x/log(x)", "oo").kind == LimitKind::PlusInfinity);
    REQUIRE(lim("log(x)^2/log(x)", "0").kind == LimitKind::MinusInfinity);
    REQUIRE(finite(lim("asinh(x) - log(x)", "oo"), "log(2)"));
}
