// Nested harmonic sums at complex argument (cpp/polylog/ssum).
#include <catch2/catch_test_macros.hpp>

#include <flint/acb.h>

#include "core/error.hpp"
#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "mzv/reduce.hpp"
#include "numeric/eval.hpp"
#include "poly/poly.hpp"
#include "polylog/ssum.hpp"

using namespace wolfsymb;

namespace {
Expr S(const std::string& text) {
    ReadOptions o;
    o.ctx = Context::default_context();
    return parse_text(text, "surface", o);
}
bool same(const Expr& a, const Expr& b) { return is_zero(expand(zeta_reduce(expand(sub(a, b))))); }
bool near(const Expr& e, double eps) {  // |e| < eps
    acb_t v;
    acb_init(v);
    evaluate_acb(v, e, 30);
    arb_t r, b;
    arb_init(r);
    arb_init(b);
    acb_abs(r, v, 60);
    arb_set_d(b, eps);
    bool ok = arb_lt(r, b);
    arb_clear(r);
    arb_clear(b);
    acb_clear(v);
    return ok;
}
}  // namespace

TEST_CASE("ssum: finite sums and Laurent coefficients", "[ssum]") {
    Context* c = Context::default_context();
    CHECK(same(S("sSum(3,2,1)"), S("341/216")));
    CHECK(same(S("sSum(3,-2,1)"), S("-1 + 1/4*3/2 - 1/9*11/6")));
    CHECK(same(ssum_laurent_coeff(c, {2, 1}, -1, 1, -1), S("-pi^2/6")));
    CHECK(same(ssum_laurent_coeff(c, {2, 1}, -1, 1, 0), S("zeta(3)")));
    CHECK(ssum_leading(c, {1, 1}, -1, 1) == 0);
    CHECK(ssum_leading(c, {2, 1}, -2, 1) == -1);
    CHECK(ssum_leading(c, {1, 2}, -2, 1) == -2);
    // S_-2 from even n at n = -1 + e: 1/e^2 - pi^2/6; from odd n the pole has the opposite sign
    CHECK(same(ssum_laurent_coeff(c, {-2}, -1, 1, 0), S("-pi^2/6")));
    CHECK(same(ssum_laurent_coeff(c, {-2}, -1, -1, -2), S("-1")));
    CHECK_THROWS_AS(ssum_laurent_coeff(c, {-2}, 0, 0, 0), Error);
}

TEST_CASE("ssum: the recurrence, derivative and products at complex argument", "[ssum]") {
    for (const std::string z : {"1/3+2*I", "-7/3+I/5"}) {
        CHECK(near(S("sSum(" + z + ",2,1)-sSum(" + z + "-1,2,1)-(" + z + ")^-2*sSum(" + z + ",1)"), 1e-25));
        CHECK(near(S("sSumEven(" + z + ",-2,1)-sSumOdd(" + z + "-1,-2,1)-(" + z + ")^-2*sSum(" + z + ",1)"), 1e-25));
        Expr p = S("sSumEven(" + z + ",-1)*sSum(" + z + ",2)*sSum(" + z + ",1)");
        CHECK(near(sub(p, ssum_stuffle(p)), 1e-25));
    }
    Expr n = S("n"), d = diff(S("sSumOdd(n,-2,1,-1)"), n);
    auto at = [&](const Expr& e, const std::string& x) { return substitute(e, {{n, S(x)}}); };
    Expr f = S("sSumOdd(n,-2,1,-1)");
    Expr fd = mul(S("10^6/2"), sub(at(f, "1/2+10^-6"), at(f, "1/2-10^-6")));
    CHECK(near(sub(at(d, "1/2"), fd), 1e-10));
    CHECK(near(sub(S("zSum(5/2,2,1)"), at(zsum_to_ssum(S("zSum(n,2,1)")), "5/2")), 1e-20));
}

TEST_CASE("ssum: large argument and the Mellin representation", "[ssum]") {
    Context* c = Context::default_context();
    CHECK(same(ssum_asymptotic_coeff(c, {1}, 1, 0, 1), S("1")));
    CHECK(same(ssum_asymptotic_coeff(c, {1}, 1, 2, 0), S("-1/12")));
    CHECK(same(ssum_asymptotic_coeff(c, {2, 1}, 1, 0, 0), S("2*zeta(3)")));
    auto [p, m] = ssum_mellin({2, 1}, S("x"));
    CHECK(same(p, S("pi^2/6-hpl(x,0,1)")));
    CHECK(is_zero(m));
    CHECK(same(ssum_continue(S("sSum(2*n+1,-1)+sSum(n-1,-1)+sSum(n,1)"), S("n"), "odd"), S("sSumOdd(2*n+1,-1)+sSumEven(n-1,-1)+sSum(n,1)")));
}
