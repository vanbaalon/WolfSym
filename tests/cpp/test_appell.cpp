// The Appell heads (hypergeometric engine integration): L0, d/dx and d/dy, printing, values inside the region of
// the double series (certified horn_sum) and the refusal outside it when no numeric hook is installed.
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <string>

#include "core/error.hpp"
#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "hypergeom/appell.hpp"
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

TEST_CASE("Appell heads: L0, derivatives and printing", "[hypergeom][appell]") {
    CHECK(S("appellF1(a, b1, b2, c, 0, 0)") == C()->one());
    CHECK(S("appellF2(0, b1, b2, c1, c2, x, y)") == C()->one());
    CHECK(S("appellF4(a, 0, c1, c2, x, y)") == C()->one());
    CHECK(diff(S("appellF1(a, b1, b2, c, x, y)"), symbol(C(), "x")) ==
          S("a b1 / c appellF1(a + 1, b1 + 1, b2, c + 1, x, y)"));
    CHECK(diff(S("appellF3(a1, a2, b1, b2, c, x, y)"), symbol(C(), "y")) ==
          S("a2 b2 / c appellF3(a1, a2 + 1, b1, b2 + 1, c + 1, x, y)"));
    CHECK(diff(S("appellF4(a, b, c1, c2, x, y)"), symbol(C(), "y")) == S("a b / c2 appellF4(a + 1, b + 1, c1, c2 + 1, x, y)"));
    CHECK(to_mathematica(S("appellF2(a, b1, b2, c1, c2, x, y)")) == "AppellF2[a, b1, b2, c1, c2, x, y]");
    CHECK_THROWS_AS(S("appellF1(a, b, c, x, y)"), ArityError);
}

TEST_CASE("Appell heads: values in the series region", "[hypergeom][appell]") {
    // F1(1/3; 1/2, 2/7; 5/4; 1/10, 1/20): Mathematica 15 and the HG5 Pfaffian layer agree on 1.0179703828645983396677946177
    BallResult b = evaluate_arb(S("appellF1(1/3, 1/2, 2/7, 5/4, 1/10, 1/20)"), 30);
    CHECK(b.real.rfind("1.017970382864598339667794617", 0) == 0);
    CHECK_THROWS_AS(evaluate_arb(S("appellF1(1/3, 1/2, 2/7, -1, 1/10, 1/20)"), 20), ParameterPole);
    if (!hypergeom::has_appell_hook())   // the C++ tests run without the Python package
        CHECK_THROWS_AS(evaluate_arb(S("appellF1(1/3, 1/2, 2/7, 5/4, -2, -3/2)"), 20), NoCertifiedMethod);
}
