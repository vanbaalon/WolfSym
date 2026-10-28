// The zero-test / sign-oracle library (cpp/zerotest, core plan wave 10, W10-2). The Python parity fuzz is
// tests/unit/test_cpp_zerotest_parity.py; these are kernel-level checks of the same functions.
#include <catch2/catch_test_macros.hpp>

#include "expr/expr.hpp"
#include "io/lower.hpp"
#include "zerotest/cancel.hpp"
#include "zerotest/facts.hpp"
#include "zerotest/trig_identity.hpp"
#include "zerotest/zerotest.hpp"

using namespace wolfsymb;
using namespace wolfsymb::zt;

namespace {

Context* C() { return Context::default_context(); }
Expr S(const std::string& text) {
    ReadOptions o;
    o.ctx = C();
    return parse_text(text, "surface", o);
}
Tri Z(const std::string& text) { return zero_test(S(text), 20.0).value; }

}  // namespace

TEST_CASE("CPython's random.Random(0x5EED) sequence", "[zerotest]") {
    PyRandom r(0x5EED);
    std::vector<long> got;
    for (int i = 0; i < 5; ++i) got.push_back(r.randint(1, 7));
    got.push_back(r.randint(-20, 20));
    REQUIRE(got == std::vector<long>{2, 7, 5, 4, 2, 17});
}

TEST_CASE("zero test ladder verdicts and rungs", "[zerotest]") {
    REQUIRE(Z("log(2) + log(3) - log(6)") == Tri::True);
    REQUIRE(Z("pi - 355/113") == Tri::False);
    REQUIRE(Z("sqrt(2) + sqrt(3) - sqrt(5 + 2*sqrt(6))") == Tri::True);
    REQUIRE(Z("Gamma(1/2)^2 - pi") == Tri::True);
    REQUIRE(Z("sin(x)^2 + cos(x)^2 - 1") == Tri::True);
    REQUIRE(Z("cos(pi/9)*cos(2*pi/9)*cos(4*pi/9) - 1/8") == Tri::True);
    REQUIRE(Z("cos(pi/5) - (1 + sqrt(5))/4") == Tri::True);
    REQUIRE(Z("x - 1") == Tri::False);
    REQUIRE(Z("sqrt(x^2) - x") == Tri::False);
    REQUIRE(zero_test(S("x - 1"), 20.0).rung == "witness in the assumption domain");
    REQUIRE(zero_test(S("sqrt(2) + sqrt(3) - sqrt(5 + 2*sqrt(6))"), 20.0).rung == "algebraic");
    REQUIRE(proved_zero(S("tan(x) - sin(x)/cos(x)"), 1.0));
    REQUIRE_FALSE(proved_zero(S("tan(x) - sin(x)"), 1.0));
}

TEST_CASE("point tests", "[zerotest]") {
    REQUIRE(point_nonzero(S("x + 1")));
    REQUIRE_FALSE(point_nonzero(S("sin(x)^2 + cos(x)^2 - 1")));
    REQUIRE(point_nonconstant(S("x^2")));
    REQUIRE_FALSE(point_nonconstant(S("sin(x)^2 + cos(x)^2")));
    clear_caches();
}

TEST_CASE("trigonometric identities and constants", "[zerotest]") {
    REQUIRE(trig_identity(S("sin(x + y) - sin(x)*cos(y) - cos(x)*sin(y)")) == Tri::True);
    REQUIRE(trig_identity(S("(sin(pi/7)*sin(2*pi/7)*sin(3*pi/7))^2 - 7/64")) == Tri::True);
    REQUIRE(trig_identity(S("sin(pi/7)*sin(2*pi/7)*sin(3*pi/7) - sqrt(7)/8")) == Tri::None);  // as the reference
    REQUIRE(trig_identity(S("sin(x) - x")) == Tri::None);
    FourierConstant f = fourier_constant(S("sin(x)^2 + cos(x)^2 + 2"));
    REQUIRE(f.kind == 1);
    REQUIRE(f.value == S("3"));
    REQUIRE(fourier_constant(S("sin(x)^2")).kind == 2);
    REQUIRE(constant_value(S("sec(x)^2 - tan(x)^2")) == S("1"));
    REQUIRE(!constant_value(S("sin(x)")));
}

TEST_CASE("sign and interval oracle", "[zerotest]") {
    Facts f;
    Expr v = S("v"), c = S("c");
    f.predicates = {S("0 < v"), S("v < c")};
    f.residual = {S("v < c")};
    Fact fv;
    fv.real = true;
    fv.lo = ExtQ::fin(Num(0));
    f.table[v] = fv;
    Fact fc;
    fc.real = true;
    f.table[c] = fc;
    REQUIRE(f.ask(S("0 < c^2 - v^2")) == Tri::None);   // c + v has no sign without c > 0
    fc.lo = ExtQ::fin(Num(0));
    f.table[c] = fc;
    REQUIRE(f.ask(S("0 < v")) == Tri::True);
    REQUIRE(f.ask(S("v < 0")) == Tri::False);
    REQUIRE(f.ask(S("v < c")) == Tri::True);
    REQUIRE(f.ask(S("0 < c^2 - v^2")) == Tri::True);    // the factored sign rule
    REQUIRE(f.ask(S("0 < c - 2*v")) == Tri::None);
    auto r = f.interval(S("v^2 + 1"));
    REQUIRE(r);
    REQUIRE(r->lo.finite());
    REQUIRE(r->lo.q == Num(1));
    REQUIRE(!r->hi.finite());
    REQUIRE(f.sign(S("-v"), 0) == Sign::Neg);
    REQUIRE(f.real(S("exp(v) + c")));
    REQUIRE(f.holds(S("0 < v + 1")));
    REQUIRE_FALSE(f.holds(S("1 < c")));
}

TEST_CASE("cancellation in sums", "[zerotest]") {
    Facts f;
    CancelHooks hooks;
    ExprMap<int> memo;
    hooks.sign_get = [&](const Expr& t, int& out) {
        auto it = memo.find(t);
        if (it == memo.end()) return false;
        out = it->second;
        return true;
    };
    hooks.sign_set = [&](const Expr& t, int v) { memo[t] = v; };
    hooks.forms = [](const Expr&) { return Expr(); };
    CancelLimits lim;
    Expr e = S("sin(x)^2 + cos(x)^2 + y - 1");
    REQUIRE(cancel_sums(e, f, lim, hooks) == S("y"));
    REQUIRE(cancel_sums(S("x + y"), f, lim, hooks) == S("x + y"));
    clear_caches();
}
