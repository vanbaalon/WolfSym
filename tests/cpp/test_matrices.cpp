#include <catch2/catch_test_macros.hpp>
#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "linear/solve.hpp"
#include "numeric/relation.hpp"
#include "poly/poly.hpp"

using namespace wolfsymb;
namespace {
Expr S(const std::string& text) {
    ReadOptions o;
    o.ctx = Context::default_context();
    return parse_text(text, "surface", o);
}
}

TEST_CASE("matrix generic pivots survive homogeneous cancellation", "[matrices][linear]") {
    auto r = solve_linear({S("a*x"), S("y")}, {S("x"), S("y")}, "elimination");
    REQUIRE(r.rank == 2);
    REQUIRE(r.values[0] == S("0"));
    bool found = false;
    for (const auto& p : r.nonzero_pivots) if (p == S("a")) found = true;
    REQUIRE(found);
    auto special = solve_linear({S("0"), S("y")}, {S("x"), S("y")}, "elimination");
    REQUIRE(special.rank == 1);
}

TEST_CASE("integer lattice reduction exact transformation and bounds", "[matrices][lll]") {
    std::vector<std::vector<Expr>> A{{S("1"), S("1"), S("1")},
                                    {S("-1"), S("0"), S("2")},
                                    {S("3"), S("5"), S("6")}};
    auto result = lattice_reduce(A);
    const auto& B = result[0];
    const auto& U = result[1];
    for (size_t i = 0; i < A.size(); ++i)
        for (size_t j = 0; j < A[0].size(); ++j) {
            Expr sum = S("0");
            for (size_t k = 0; k < A.size(); ++k) sum = add(sum, mul(U[i][k], A[k][j]));
            REQUIRE(sum == B[i][j]);
        }
    // textbook LLL (delta 3/4): Mathematica's LatticeReduce basis
    auto mma = lattice_reduce({{S("1"), S("0"), S("3")}, {S("0"), S("1"), S("5")}}, true)[0];
    REQUIRE(mma[0] == std::vector<Expr>{S("-2"), S("1"), S("-1")});
    REQUIRE(mma[1] == std::vector<Expr>{S("-1"), S("1"), S("2")});
    REQUIRE_THROWS_AS(lattice_reduce({{S("1/2")}}), UnsupportedDomainError);
    REQUIRE_THROWS_AS(lattice_reduce({{S("1")}, {S("1"), S("2")}}), UnsupportedDomainError);
    REQUIRE_THROWS_AS(lattice_reduce({}), UnsupportedDomainError);
}
