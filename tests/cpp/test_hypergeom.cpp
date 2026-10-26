// The hypergeometric heads (HG-01): L0, the variadic pFq layout, d/dz, Arb values and parameter poles.
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <string>

#include "core/error.hpp"
#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "numeric/eval.hpp"

using namespace wolfsymb;

namespace {

Context* C() { return Context::default_context(); }
Expr S(const std::string& text) {
    ReadOptions o;
    o.ctx = C();
    return parse_text(text, "surface", o);
}

}  // namespace

TEST_CASE("hypergeometric heads: L0 and the pFq layout", "[hypergeom]") {
    CHECK(S("hypergeometric2F1(a, b, c, 0)") == C()->one());
    CHECK(S("hypergeometric2F1Regularized(a, b, -2, 0)") == C()->zero());
    CHECK(S("hypergeometricU(0, b, z)") == C()->one());
    CHECK(S("hypergeometricPFQ(2, 1, a, b, c, z)") == S("hypergeometric2F1(a, b, c, z)"));
    CHECK(S("hypergeometricPFQ(0, 1, b, z)") == S("hypergeometric0F1(b, z)"));
    CHECK(to_mathematica(S("hypergeometricPFQ(3, 2, 1, 2, 3, 4, 5, z)")) == "HypergeometricPFQ[{1, 2, 3}, {4, 5}, z]");
    CHECK_THROWS_AS(S("hypergeometricPFQ(2, 1, a, z)"), ArityError);
    CHECK(diff(S("hypergeometricU(a, b, z)"), symbol(C(), "z")) == S("-a hypergeometricU(a + 1, b + 1, z)"));
}

TEST_CASE("hypergeometric heads: Arb values and poles", "[hypergeom]") {
    BallResult b = evaluate_arb(S("hypergeometric2F1(1/3, 1/2, 1/5, 3)"), 30);
    CHECK(b.real.rfind("-0.73275796813053285948800209151", 0) == 0);    // Mathematica: continuous from below
    CHECK(b.imag.rfind("-0.67516669032238510231906146221", 0) == 0);
    CHECK(std::abs(evaluate_arb(S("hypergeometric2F1(-2, 1/3, -5, 3/2)"), 20).real_d - 1.25) < 1e-15);
    CHECK_THROWS_AS(evaluate_arb(S("hypergeometric2F1(-6, 1/3, -5, 1/2)"), 20), ParameterPole);
    CHECK_THROWS_AS(evaluate_arb(S("hypergeometricPFQ(3, 2, 1, 2, 3, 4, 5, 2)"), 20), NoCertifiedMethod);
    CHECK(std::abs(evaluate_arb(S("hypergeometric2F1(1/2, 1/2, 2, 1)"), 20).real_d - 4 / M_PI) < 1e-15);
}
