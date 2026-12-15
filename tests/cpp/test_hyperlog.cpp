// Hyperlogarithms in several variables (cpp/hyperlog): integration with the contour deformation, and the analytic
// regularisation of parametric integrals.
#include <catch2/catch_test_macros.hpp>

#include "core/error.hpp"
#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "hyperlog/dimreg.hpp"
#include "hyperlog/hyperlog.hpp"
#include "io/lower.hpp"
#include "mzv/reduce.hpp"
#include "poly/poly.hpp"

using namespace wolfsymb;

namespace {
Expr S(const std::string& text) {
    ReadOptions o;
    o.ctx = Context::default_context();
    return parse_text(text, "surface", o);
}
bool same(const Expr& a, const Expr& b) {
    Expr d = expand(sub(a, b));
    return is_zero(d) || is_zero(cancel(together(zeta_reduce(d))));
}
}  // namespace

TEST_CASE("hyperlog: integrals, constants and spurious positive letters", "[hyperlog]") {
    Expr x = S("x"), y = S("y");
    CHECK(same(hyperlog::integrate(S("log(1+x)/(x*(1+x))"), {x}), S("zeta(2)")));
    CHECK(same(hyperlog::integrate(S("1/((1+x)*(x+y))"), {x}, {y}), S("log(y)/(y-1)")));
    CHECK(same(hyperlog::integrate(S("log(x)/((x-1)*(x+2))"), {x}), S("pi^2/6 + log(2)^2/6")));
    CHECK(same(hyperlog::integrate(S("log(x)/(x^2-1)"), {x}), S("pi^2/4")));
    CHECK_THROWS_AS(hyperlog::integrate(S("1/(x-1)"), {x}), Error);
    CHECK_THROWS_AS(hyperlog::integrate(S("1/(1+x)"), {x}), Error);
}

TEST_CASE("hyperlog: dimreg removes the divergent scalings", "[hyperlog]") {
    Expr x = S("x"), y = S("y"), eps = S("eps");
    Expr f = S("x^(eps-1)*y^(2*eps-1)*(1+x+y)^(-1-4*eps)");
    auto d = hyperlog::find_divergences(f, {x, y}, eps);
    REQUIRE(d.size() == 3);  // x -> 0, y -> 0, both
    for (auto& [pref, g] : hyperlog::dimreg(f, {x, y}, eps)) CHECK(hyperlog::find_divergences(g, {x, y}, eps).empty());
    auto terms = hyperlog::dimreg(S("x^(eps-1)*(1+x)^(-1-2*eps)"), {x}, eps);
    REQUIRE(terms.size() == 1);
    CHECK(same(terms[0].first, S("1/eps")));
    auto c = hyperlog::eps_expand(terms[0].second, {x}, eps, 1);
    CHECK(same(hyperlog::integrate(c[0], {x}), S("1")));
    CHECK(same(hyperlog::integrate(c[1], {x}), S("0")));
}
