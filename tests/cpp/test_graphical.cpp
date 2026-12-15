// Graphical functions in D = 4 and phi^4 periods (cpp/feynman/graphical).
#include <catch2/catch_test_macros.hpp>

#include "core/error.hpp"
#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "feynman/graphical.hpp"
#include "io/lower.hpp"
#include "mzv/reduce.hpp"
#include "poly/poly.hpp"
#include "polylog/svhpl.hpp"

using namespace wolfsymb;
using namespace wolfsymb::feynman;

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
std::vector<std::pair<int, int>> wheel(int n) {
    std::vector<std::pair<int, int>> e;
    for (int i = 1; i <= n; ++i) {
        e.push_back({0, i});
        e.push_back({i, i % n + 1});
    }
    return e;
}
}  // namespace

TEST_CASE("graphical: the star is the one-loop triangle", "[graphical]") {
    Expr f = graphical_function({{"v", "0"}, {"v", "1"}, {"v", "z"}}, S("z"), S("zb"));
    CHECK(same(f, S("(svmpl(z,1,0) - svmpl(z,0,1))/(z - zb)")));
}

TEST_CASE("graphical: wheels have the periods binomial(2n-2, n-1) zeta(2n-3)", "[graphical]") {
    CHECK(same(phi4_period(wheel(3)), S("6*zeta(3)")));
    CHECK(same(phi4_period(wheel(4)), S("20*zeta(5)")));
    CHECK(same(phi4_period(wheel(5)), S("70*zeta(7)")));  // the hub has five edges
}

TEST_CASE("graphical: errors", "[graphical]") {
    CHECK_THROWS_AS(graphical_function({{"v", "0"}, {"v", "0"}, {"v", "z"}}, S("z"), S("zb")), Error);
    CHECK_THROWS_AS(phi4_period({{1, 2}, {2, 3}, {3, 4}}), Error);
}

TEST_CASE("graphical: zigzag periods from completed graphs", "[graphical]") {
    auto circulant = [](int n) {
        std::vector<std::pair<int, int>> e;
        for (int i = 0; i < n; ++i) {
            e.push_back({i, (i + 1) % n});
            e.push_back({i, (i + 2) % n});
        }
        return e;
    };
    CHECK(same(phi4_period(circulant(5)), S("6*zeta(3)")));
    CHECK(same(phi4_period(circulant(7)), S("441*zeta(7)/8")));
    CHECK(same(phi4_period(circulant(8)), S("168*zeta(9)")));
}
