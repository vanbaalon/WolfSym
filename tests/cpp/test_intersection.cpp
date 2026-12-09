// Intersection numbers (cpp/intersection): the Beta-function twist (values checked against IBP and closed forms),
// the two-loop maximal-cut example of Mastrolia–Mizera (arXiv:1810.03818), decomposition and connection matrices.
#include <catch2/catch_test_macros.hpp>

#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "intersection/intersection.hpp"
#include "io/lower.hpp"
#include "poly/poly.hpp"

using namespace wolfsymb;

namespace {
Context* C() { return Context::default_context(); }
Expr S(const std::string& text) {
    ReadOptions o;
    o.ctx = C();
    return parse_text(text, "surface", o);
}
bool same(const Expr& a, const Expr& b) { return is_zero(together(sub(a, b))); }
Expr Z() { return S("z"); }
}  // namespace

TEST_CASE("intersection: Beta-function twist u = z^a (z - 1)^b", "[intersection]") {
    Expr w = intersection::dlog_twist(S("z^a * (z - 1)^b"), Z());
    CHECK(same(w, S("a/z + b/(z - 1)")));
    CHECK(same(intersection::intersection_number(w, S("1/z"), S("1/z"), Z()), S("b/(a*(a + b))")));
    CHECK(same(intersection::intersection_number(w, S("1/z"), S("1/(z - 1)"), Z()), S("-1/(a + b)")));
    CHECK(same(intersection::intersection_number(w, S("1/(z - 1)"), S("1/(z - 1)"), Z()), S("a/(b*(a + b))")));
    CHECK(same(intersection::intersection_number(w, S("1/z - 1/(z - 1)"), S("1/z - 1/(z - 1)"), Z()), S("1/a + 1/b")));
    CHECK(same(intersection::intersection_number(w, S("1/z^2"), S("1/z"), Z()), S("b/(a*(a - 1))")));
    CHECK(intersection::critical_points(w, Z()) == 1);
    // decomposition: dz/(z-1) = -(a/b) dz/z and dz/z^2 = (a+b)/(a-1) dz/z in cohomology
    CHECK(same(intersection::decompose(w, S("1/(z - 1)"), {S("1/z")}, {S("1/z")}, Z())[0], S("-a/b")));
    CHECK(same(intersection::decompose(w, S("1/z^2"), {S("1/z")}, {S("1/z")}, Z())[0], S("(a + b)/(a - 1)")));
}

TEST_CASE("intersection: Mastrolia–Mizera two-loop maximal cut", "[intersection]") {
    // ω = (D - 5) z (2 z^2 - s^2 - r^2)/((z^2 - s^2)(z^2 - r^2)), d log basis, C = 2/(D - 5) [[2,-1,0],[-1,2,-1],[0,-1,2]]
    Expr w = S("(D - 5)*z*(2*z^2 - s^2 - r^2)/((z^2 - s^2)*(z^2 - r^2))");
    std::vector<Expr> phi{S("1/(z + r) - 1/(z + s)"), S("1/(z + s) - 1/(z - s)"), S("1/(z - s) - 1/(z - r)")};
    auto Cm = intersection::intersection_matrix(w, phi, phi, Z());
    const int expect[3][3] = {{2, -1, 0}, {-1, 2, -1}, {0, -1, 2}};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            CHECK(same(Cm[(size_t)i][(size_t)j], mul(integer(C(), 2 * expect[i][j]), S("1/(D - 5)"))));
    CHECK(intersection::critical_points(w, Z()) == 3);
}

TEST_CASE("intersection: connection matrix of the Beta family", "[intersection]") {
    // u = z^a (z - 1)^b (z - x)^c: I(x) = ∫ u dz/z; its x-derivative in a 2-dimensional basis
    Expr u = S("z^a * (z - 1)^b * (z - x)^c");
    std::vector<Expr> e{S("1/z"), S("1/(z - 1)")};
    auto Om = intersection::connection_matrix(u, e, e, Z(), S("x"));
    REQUIRE(Om.size() == 2);
    // a consistency check: the matrix has rational entries in x with poles only at x = 0, 1
    for (auto& row : Om)
        for (auto& v : row) {
            auto [n, d] = fraction(together(v));
            CHECK(degree(d, S("x")) <= 2);
        }
}

TEST_CASE("intersection: algebraic poles (sum over the roots as a trace)", "[intersection]") {
    // u = z^a (z^2 - x)^b: poles at ±sqrt(x). Compare with x = y^2, where z^2 - y^2 splits into rational poles.
    Expr wa = intersection::dlog_twist(S("z^a * (z^2 - x)^b"), S("z"));
    Expr wr = intersection::dlog_twist(S("z^a * (z^2 - y^2)^b"), S("z"));
    ExprMap<Expr> xy{{S("x"), S("y^2")}};
    for (auto [l, r] : std::vector<std::pair<const char*, const char*>>{{"1/z", "1/z"}, {"1/(z^2 - x)", "1/z"},
                                                                        {"z/(z^2 - x)", "1/(z^2 - x)"}, {"1/(z^2 - x)", "z/(z^2 - x)"}}) {
        INFO(l << " | " << r);
        Expr A = intersection::intersection_number(wa, S(l), S(r), S("z"));
        Expr B = intersection::intersection_number(wr, substitute(S(l), xy), substitute(S(r), xy), S("z"));
        CHECK(same(substitute(A, xy), B));
        CHECK(!depends_on(A, S("y")));
    }
    // a cubic: z^3 - x = (z - y)(z^2 + y z + y^2) at x = y^3 (one rational pole and an algebraic pair)
    Expr wc = intersection::dlog_twist(S("z^a * (z^3 - x)^b"), S("z"));
    Expr wc2 = intersection::dlog_twist(S("z^a * (z^3 - y^3)^b"), S("z"));
    ExprMap<Expr> xy3{{S("x"), S("y^3")}};
    Expr A = intersection::intersection_number(wc, S("z/(z^3 - x)"), S("1/z"), S("z"));
    Expr B = intersection::intersection_number(wc2, S("z/(z^3 - y^3)"), S("1/z"), S("z"));
    CHECK(same(substitute(A, xy3), B));
}

TEST_CASE("intersection: two variables by fibration", "[intersection]") {
    // product twist: the intersection numbers factorise
    Expr u = S("z1^a * (1 - z1)^b * z2^c * (1 - z2)^d");
    Expr x = intersection::intersection_number_2(u, S("1/(z1*z2)"), S("1/(z1*z2)"), S("z1"), S("z2"), {S("1/z2")}, {S("1/z2")});
    CHECK(same(x, S("b/(a*(a + b)) * d/(c*(c + d))")));
    Expr y = intersection::intersection_number_2(u, S("1/(z1*(z2 - 1))"), S("1/((z1 - 1)*z2)"), S("z1"), S("z2"),
                                                 {S("1/(z2 - 1)")}, {S("1/z2")});
    CHECK(same(y, S("(-1/(a + b)) * (-1/(c + d))")));
    // a genuinely two-variable twist with two inner masters (poles of the z2-twist at 0, 1, z1)
    Expr v = S("z1^a * (1 - z1)^b * z2^c * (1 - z2)^d * (z2 - z1)^e");
    auto I = [&](const char* l, const char* r, std::vector<Expr> el, std::vector<Expr> hr) {
        return intersection::intersection_number_2(v, S(l), S(r), S("z1"), S("z2"), el, hr);
    };
    Expr A = I("1/(z1*z2)", "1/(z1*z2)", {S("1/z2"), S("1/(z2 - 1)")}, {S("1/z2"), S("1/(z2 - 1)")});
    Expr B = I("1/(z1*z2)", "1/(z1*z2)", {S("1/(z2 - z1)"), S("1/z2 + 1/(z2 - 1)")}, {S("1/(z2 - 1)"), S("1/(z2 - z1)")});
    CHECK(same(A, B));  // independent of the inner bases
    // and of the fibration order
    Expr C = intersection::intersection_number_2(v, S("1/(z1*z2)"), S("1/(z1*z2)"), S("z2"), S("z1"),
                                                 {S("1/z1"), S("1/(z1 - 1)")}, {S("1/z1"), S("1/(z1 - 1)")});
    CHECK(same(A, C));
    Expr D = I("1/((z2 - z1)*(z1 - 1))", "1/(z1*(z2 - 1))", {S("1/z2"), S("1/(z2 - 1)")}, {S("1/z2"), S("1/(z2 - 1)")});
    Expr E = intersection::intersection_number_2(v, S("1/((z2 - z1)*(z1 - 1))"), S("1/(z1*(z2 - 1))"), S("z2"), S("z1"),
                                                 {S("1/z1"), S("1/(z1 - z2)")}, {S("1/(z1 - 1)"), S("1/z1")});
    CHECK(same(D, E));
}

TEST_CASE("intersection: two-variable decomposition", "[intersection]") {
    Expr v = S("z1^a * (1 - z1)^b * z2^c * (1 - z2)^d * (z2 - z1)^e");
    std::vector<Expr> L{S("1/(z1*z2)"), S("1/(z1*(z2 - 1))")}, R{S("1/(z1*z2)"), S("1/((z1 - 1)*(z2 - z1))")};
    auto c = intersection::decompose_2(v, S("2/(z1*z2) - 3/(z1*(z2 - 1))"), L, R, S("z1"), S("z2"),
                                       {S("1/z2"), S("1/(z2 - 1)")}, {S("1/z2"), S("1/(z2 - 1)")});
    REQUIRE(c.size() == 2);
    CHECK(same(c[0], S("2")));
    CHECK(same(c[1], S("-3")));
}
