// IBP reduction (cpp/ibp): one-loop reductions with closed forms (checked against Gamma-function results),
// zero sectors, and master counts.
#include <catch2/catch_test_macros.hpp>

#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "ibp/ibp.hpp"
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
Expr D() { return symbol(C(), "d"); }
bool same(const Expr& a, const Expr& b) { return is_zero(together(sub(a, b))); }

ibp::FamilySpec bubble(const std::string& s) {  // D1 = k^2, D2 = (k + p)^2, p^2 = s
    ibp::FamilySpec f;
    f.loop = {S("k")};
    f.external = {S("p")};
    f.propagators = {S("k^2"), S("(k + p)^2")};
    f.kinematics = {{0, 0, S(s)}};
    return f;
}
}  // namespace

TEST_CASE("ibp: massless bubble", "[ibp]") {
    auto R = ibp::reduce(bubble("3"), {{1, 2}, {2, 1}, {2, 2}, {1, 1}, {0, 2}, {1, -1}}, D());
    REQUIRE(R.masters.size() == 1);
    CHECK(R.masters[0] == ibp::Index{1, 1});
    CHECK(same(R.coefficients[0][0], S("-(d - 3)/3")));
    CHECK(same(R.coefficients[1][0], S("-(d - 3)/3")));
    CHECK(same(R.coefficients[2][0], S("(d - 3)*(d - 6)/9")));
    CHECK(same(R.coefficients[3][0], S("1")));
    CHECK(is_zero(R.coefficients[4][0]));  // scaleless tadpole
    CHECK(is_zero(R.coefficients[5][0]));  // ∫ (k+p)^2/k^2... scaleless numerator
}

TEST_CASE("ibp: massive tadpole recursion", "[ibp]") {
    ibp::FamilySpec f;  // D = k^2 - m^2, m^2 = 2: T(n+1) = (d - 2n)/(2 n m^2) T(n)
    f.loop = {S("k")};
    f.propagators = {S("k^2 - 2")};
    auto R = ibp::reduce(f, {{2}, {3}}, D());
    REQUIRE(R.masters.size() == 1);
    CHECK(same(R.coefficients[0][0], S("(d - 2)/4")));
    CHECK(same(R.coefficients[1][0], S("(d - 2)*(d - 4)/32")));
}

TEST_CASE("ibp: triangle with one off-shell leg", "[ibp]") {
    // D1 = k^2, D2 = (k + p1)^2, D3 = (k + p1 + p2)^2, p1^2 = p2^2 = 0, (p1 + p2)^2 = s = 5 (p1.p2 = 5/2)
    ibp::FamilySpec f;
    f.loop = {S("k")};
    f.external = {S("p1"), S("p2")};
    f.propagators = {S("k^2"), S("(k + p1)^2"), S("(k + p1 + p2)^2")};
    f.kinematics = {{0, 0, S("0")}, {1, 1, S("0")}, {0, 1, S("5/2")}};
    auto R = ibp::reduce(f, {{1, 1, 1}}, D());
    REQUIRE(R.masters.size() == 1);
    CHECK(R.masters[0] == ibp::Index{1, 0, 1});
    CHECK(same(R.coefficients[0][0], S("-2*(d - 3)/((d - 4)*5)")));
    CHECK(ibp::sector_is_zero(f, 0b011));  // bubble in p1^2 = 0
    CHECK_FALSE(ibp::sector_is_zero(f, 0b101));
}

TEST_CASE("ibp: one-loop massless box masters (no symmetries: two s- and two t-bubbles)", "[ibp]") {
    ibp::FamilySpec f;  // s = 3, t = 2 (p_i^2 = 0)
    f.loop = {S("k")};
    f.external = {S("p1"), S("p2"), S("p3")};
    f.propagators = {S("k^2"), S("(k + p1)^2"), S("(k + p1 + p2)^2"), S("(k + p1 + p2 + p3)^2")};
    // s = 2 p1.p2 = 3, t = 2 p2.p3 = 2, u = 2 p1.p3 = -5
    f.kinematics = {{0, 0, S("0")}, {1, 1, S("0")}, {2, 2, S("0")}, {0, 1, S("3/2")}, {1, 2, S("1")}, {0, 2, S("-5/2")}};
    // masters are reported as far as the targets need them: box, s-bubble (1,0,1,0), t-bubble (0,1,0,1)
    auto R = ibp::reduce(f, {{1, 1, 1, 1}, {1, 1, 1, 2}, {1, 1, 1, 0}, {0, 1, 0, 1}}, D());
    CHECK(R.masters.size() == 3);
    // the triangle in s = 3: -2 (d - 3) / ((d - 4) s) times the s-bubble
    size_t sb = 0;
    for (size_t m = 0; m < R.masters.size(); ++m)
        if (R.masters[m] == ibp::Index{1, 0, 1, 0}) sb = m;
    CHECK(same(R.coefficients[2][sb], S("-2*(d - 3)/(3*(d - 4))")));
}


TEST_CASE("ibp: two-loop equal-mass sunrise", "[ibp]") {
    // D1 = k1^2 - 1, D2 = k2^2 - 1, D3 = (k1 + k2 + p)^2 - 1, numerators D4 = k1.p (as (k1 + p)^2), D5 = (k2 + p)^2;
    // p^2 = 3. With sector symmetries: 2 sunrise masters + the double tadpole; without them the three tadpole
    // sectors are separate.
    ibp::FamilySpec f;
    f.loop = {S("k1"), S("k2")};
    f.external = {S("p")};
    f.propagators = {S("k1^2 - 1"), S("k2^2 - 1"), S("(k1 + k2 + p)^2 - 1"), S("(k1 + p)^2"), S("(k2 + p)^2")};
    f.kinematics = {{0, 0, S("3")}};
    auto R = ibp::reduce(f, {{1, 1, 1, 0, 0}, {2, 1, 1, 0, 0}, {1, 1, 1, -1, 0}, {1, 1, 2, 0, 0}}, D());
    int sunrise = 0, tadpoles = 0;
    for (auto& m : R.masters) (m[0] > 0 && m[1] > 0 && m[2] > 0 ? sunrise : tadpoles)++;
    CHECK(sunrise == 2);
    CHECK(tadpoles == 1);  // the three double-tadpole sectors are one by symmetry
    CHECK(R.symmetry_relations > 0);
}

TEST_CASE("ibp: two-loop massless planar double box", "[ibp][slow]") {
    // k1, k2; p1, p2, p4 incoming massless, s = (p1+p2)^2 = 3, t = (p1+p4)^2 ... here t = (p2 + p3)^2 via p3 = -p1-p2-p4
    ibp::FamilySpec f;
    f.loop = {S("k1"), S("k2")};
    f.external = {S("p1"), S("p2"), S("p4")};
    f.propagators = {S("k1^2"), S("(k1 + p1)^2"), S("(k1 + p1 + p2)^2"), S("(k1 + k2)^2"), S("k2^2"),
                     S("(k2 - p1 - p2)^2"), S("(k2 + p4)^2"), S("(k1 - p4)^2"), S("(k2 + p1)^2")};
    // p_i^2 = 0, s = 2 p1.p2 = 3, t = 2 p1.p4 = 2 (u = -s - t = 2 p2.p4)
    f.kinematics = {{0, 0, S("0")}, {1, 1, S("0")}, {2, 2, S("0")}, {0, 1, S("3/2")}, {0, 2, S("1")}, {1, 2, S("-5/2")}};
    std::vector<ibp::Index> targets{{1, 1, 1, 1, 1, 1, 1, 0, 0}, {1, 1, 1, 1, 1, 1, 1, -1, 0}, {1, 1, 1, 1, 1, 1, 1, 0, -1},
                                    {2, 1, 1, 1, 1, 1, 1, 0, 0}};
    ibp::Options o;
    auto R = ibp::reduce(f, targets, D(), o);
    WARN("double box: masters " << R.masters.size() << ", equations " << R.equations << ", selected " << R.selected
         << ", integrals " << R.integrals << ", symmetry relations " << R.symmetry_relations);
    CHECK(R.masters.size() <= 8);
}

TEST_CASE("ibp: symbolic kinematics", "[ibp]") {
    // massless bubble with p^2 = s symbolic: I(1,2) = -(d - 3)/s I(1,1)
    ibp::FamilySpec b;
    b.loop = {S("k")};
    b.external = {S("p")};
    b.propagators = {S("k^2"), S("(k + p)^2")};
    b.kinematics = {{0, 0, S("s")}};
    auto R = ibp::reduce(b, {{1, 2}, {2, 2}}, D());
    REQUIRE(R.masters.size() == 1);
    CHECK(same(R.coefficients[0][0], S("-(d - 3)/s")));
    CHECK(same(R.coefficients[1][0], S("(d - 3)*(d - 6)/s^2")));
    // massive tadpole with m^2 = msq: T(3) = (d - 2)(d - 4)/(8 msq^2) T(1)
    ibp::FamilySpec t;
    t.loop = {S("k")};
    t.propagators = {S("k^2 - msq")};
    auto T = ibp::reduce(t, {{3}}, D());
    CHECK(same(T.coefficients[0][0], S("(d - 2)*(d - 4)/(8*msq^2)")));
    // one-mass triangle, s symbolic: -2 (d - 3)/((d - 4) s) times the bubble
    ibp::FamilySpec f;
    f.loop = {S("k")};
    f.external = {S("p1"), S("p2")};
    f.propagators = {S("k^2"), S("(k + p1)^2"), S("(k + p1 + p2)^2")};
    f.kinematics = {{0, 0, S("0")}, {1, 1, S("0")}, {0, 1, S("s/2")}};
    auto Tr = ibp::reduce(f, {{1, 1, 1}}, D());
    CHECK(same(Tr.coefficients[0][0], S("-2*(d - 3)/((d - 4)*s)")));
}

TEST_CASE("ibp: one-loop box with symbolic s, t", "[ibp]") {
    ibp::FamilySpec f;
    f.loop = {S("k")};
    f.external = {S("p1"), S("p2"), S("p3")};
    f.propagators = {S("k^2"), S("(k + p1)^2"), S("(k + p1 + p2)^2"), S("(k + p1 + p2 + p3)^2")};
    f.kinematics = {{0, 0, S("0")}, {1, 1, S("0")}, {2, 2, S("0")}, {0, 1, S("s/2")}, {1, 2, S("t/2")}, {0, 2, S("-(s + t)/2")}};
    auto R = ibp::reduce(f, {{1, 1, 1, 2}, {1, 1, 1, 0}}, D());
    size_t box = R.masters.size(), sb = R.masters.size();
    for (size_t m = 0; m < R.masters.size(); ++m) {
        if (R.masters[m] == ibp::Index{1, 1, 1, 1}) box = m;
        if (R.masters[m] == ibp::Index{1, 0, 1, 0}) sb = m;
    }
    REQUIRE(box < R.masters.size());
    REQUIRE(sb < R.masters.size());
    CHECK(same(R.coefficients[0][box], S("-(d - 5)/t")));
    CHECK(same(R.coefficients[1][sb], S("-2*(d - 3)/((d - 4)*s)")));
    WARN("box s,t: samples " << R.samples << ", primes " << R.primes);
}

TEST_CASE("ibp: sector symmetries with numerators (loop-momentum maps)", "[ibp]") {
    // equal-mass sunrise: the automorphisms of the sunrise sector move the numerators D4, D5 into each other
    ibp::FamilySpec f;
    f.loop = {S("k1"), S("k2")};
    f.external = {S("p")};
    f.propagators = {S("k1^2 - 1"), S("k2^2 - 1"), S("(k1 + k2 + p)^2 - 1"), S("(k1 + p)^2"), S("(k2 + p)^2")};
    f.kinematics = {{0, 0, S("3")}};
    std::vector<ibp::Index> targets{{1, 1, 1, -1, 0}, {1, 1, 1, 0, -1}, {1, 1, 1, -2, 0}, {1, 1, 1, -1, -1}, {2, 1, 1, 0, -1}};
    for (int dots : {0, 1}) {
        ibp::Options o1, o2;
        o1.symmetries = 1;
        o2.symmetries = 2;
        o1.max_dots = o2.max_dots = dots;
        auto R1 = ibp::reduce(f, targets, D(), o1);
        auto R2 = ibp::reduce(f, targets, D(), o2);
        WARN("dots " << dots << ": masters " << R1.masters.size() << " -> " << R2.masters.size() << ", symmetry relations "
             << R1.symmetry_relations << " -> " << R2.symmetry_relations);
        CHECK(R2.symmetry_relations > R1.symmetry_relations);
        CHECK(R2.masters.size() <= R1.masters.size());
        if (R1.masters == R2.masters)
            for (size_t t = 0; t < targets.size(); ++t)
                for (size_t m = 0; m < R1.masters.size(); ++m) CHECK(same(R1.coefficients[t][m], R2.coefficients[t][m]));
    }
}

TEST_CASE("ibp: dot-free relations from Baikov syzygies", "[ibp]") {
    // one-loop massless box (s = 3, t = 2): targets with numerators only
    ibp::FamilySpec f;
    f.loop = {S("k")};
    f.external = {S("p1"), S("p2"), S("p3")};
    f.propagators = {S("k^2"), S("(k + p1)^2"), S("(k + p1 + p2)^2"), S("(k + p1 + p2 + p3)^2")};
    f.kinematics = {{0, 0, S("0")}, {1, 1, S("0")}, {2, 2, S("0")}, {0, 1, S("3/2")}, {1, 2, S("1")}, {0, 2, S("-5/2")}};
    std::vector<ibp::Index> targets{{1, 1, 1, 1}, {1, 1, 1, 0}, {1, 1, 1, -1}, {1, 1, 0, 1}, {1, 1, 1, -2}};
    ibp::Options lap;
    auto R0 = ibp::reduce(f, targets, D(), lap);
    ibp::Options syz;
    syz.syzygy_degree = 2;
    syz.laporta = false;
    syz.max_numerator = 2;
    auto R1 = ibp::reduce(f, targets, D(), syz);
    WARN("box: Laporta " << R0.masters.size() << " masters, " << R0.equations << " equations; syzygies "
         << R1.masters.size() << " masters, " << R1.equations << " equations (" << R1.syzygy_relations << " syzygy)");
    CHECK(R1.syzygy_relations > 0);
    REQUIRE(R1.masters == R0.masters);
    for (size_t t = 0; t < targets.size(); ++t)
        for (size_t m = 0; m < R0.masters.size(); ++m) CHECK(same(R0.coefficients[t][m], R1.coefficients[t][m]));
}
