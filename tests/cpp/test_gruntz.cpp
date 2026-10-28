// The C++ Gruntz driver (cpp/series/gruntz, W10-4): classic limits of Gruntz's thesis, the sequence rewrites of
// limitprep, and the oscillation soundness rule (a factor that depends on an oscillation and may vanish).
// The Python hooks are replaced by conservative stand-ins (zero test undecided).
#include <catch2/catch_test_macros.hpp>

#include "expr/expr.hpp"
#include "io/lower.hpp"
#include "series/gruntz.hpp"

using namespace wolfsymb;

namespace {

Context* C() { return Context::default_context(); }
Expr S(const std::string& text) {
    ReadOptions o;
    o.ctx = C();
    return parse_text(text, "surface", o);
}
Expr X() { return symbol(C(), "x"); }

void stand_in_hooks() {
    gruntz::Hooks h;
    h.zero_test = [](const Expr&) -> std::optional<bool> { return std::nullopt; };
    h.is_zero = [](const Expr&) { return false; };
    h.equivalent = [](const Expr& a, const Expr& b) -> std::optional<bool> {
        if (a == b) return true;
        return std::nullopt;
    };
    h.complex_limit = [](const Expr&, const Expr&) -> LimitResult { throw gruntz::GruntzFail("no complex path"); };
    h.full_limit = [](const Expr&, const Expr&) -> LimitResult { return LimitResult{}; };
    gruntz::set_hooks(h);
}

LimitResult lim(const std::string& f) {
    stand_in_hooks();
    return gruntz::limit_at_infinity(S(f), X());
}

bool finite_is(const LimitResult& r, const std::string& v) { return r.kind == LimitKind::Finite && r.value == S(v); }

}  // namespace

TEST_CASE("Gruntz: nested exponentials and logarithms", "[gruntz]") {
    CHECK(finite_is(lim("exp(exp(x))/exp(exp(x - exp(-x)))"), "exp(1)"));
    CHECK(finite_is(lim("exp(x + exp(-x)) - exp(x)"), "1"));
    CHECK(lim("exp(exp(x + exp(-x))) - exp(exp(x))").kind == LimitKind::PlusInfinity);
    CHECK(finite_is(lim("log(log(x))/log(x)"), "0"));
    CHECK(finite_is(lim("log(x + log(x))/log(x)"), "1"));
    CHECK(finite_is(lim("x^(1/x)"), "1"));
    CHECK(finite_is(lim("(1 + 1/x)^x"), "exp(1)"));
    CHECK(finite_is(lim("log(x)^(log(log(x))/log(log(log(x))))/x"), "0"));
    CHECK(lim("log(x)^log(x)/x").kind == LimitKind::PlusInfinity);
}

TEST_CASE("Gruntz: oscillating factors", "[gruntz]") {
    CHECK(finite_is(lim("exp(-x)*sin(x)"), "0"));
    CHECK(finite_is(lim("exp(-x)/(sin(x) + 2)"), "0"));
    CHECK(finite_is(lim("x*exp(-x)/(cos(x) + 3)"), "0"));
    // sin(x) - 1/2 vanishes infinitely often: the function is unbounded near those points, there is no limit
    CHECK(lim("exp(-x)/(sin(x) - 1/2)").kind != LimitKind::Finite);
    CHECK(lim("x*exp(-x)/(sin(x) - 1/2)").kind != LimitKind::Finite);
    CHECK(lim("exp(-x)/sin(x)").kind != LimitKind::Finite);
    CHECK(lim("exp(-x)/(cos(x) + sin(x))").kind != LimitKind::Finite);
    CHECK(lim("exp(-x)*log(sin(x) + 1)").kind != LimitKind::Finite);
    CHECK(lim("(2 + sin(x))*x").kind == LimitKind::PlusInfinity);
    CHECK(lim("x*sin(x)").kind != LimitKind::Finite);
}

TEST_CASE("Gruntz: limitprep rewrites", "[gruntz]") {
    CHECK(finite_is(lim("(2^x + 3^x)^(1/x)"), "3"));
    CHECK(finite_is(lim("Gamma(x + 1)^(1/x)/x"), "exp(-1)"));
}

TEST_CASE("Gruntz: asymptotic terms", "[gruntz]") {
    stand_in_hooks();
    auto t = gruntz::asymptotic_terms(S("exp(x)/(1 - 1/x)"), X(), 2);
    REQUIRE(t);
    REQUIRE(t->size() == 2);
    CHECK((*t)[0] == S("exp(x)"));
}
