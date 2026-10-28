// The fast polynomial -> Expr back-conversion (Space::to_expr_fast) writes L0 nodes directly, so it must
// produce exactly the canonical build of mul/add for every order of the Space's generators (W9-8: a Space
// with generators in user order used to give products such as x*b that are not equal to the parsed b*x).
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <random>
#include <string>
#include <vector>

#include "core/error.hpp"
#include "expr/expr.hpp"
#include "io/lower.hpp"
#include "poly/poly.hpp"
#include "poly/polytools.hpp"
#include "poly/rational.hpp"

using namespace wolfsymb;
using namespace wolfsymb::poly_detail;

namespace {

Context* C() { return Context::default_context(); }
Expr S(const std::string& text) {
    ReadOptions o;
    o.ctx = C();
    return parse_text(text, "surface", o);
}
std::string P(const Expr& e) { return print_text(e, "surface"); }

// The self-check switched off for the scope (the tests compare the two builds themselves).
struct NoVerify {
    bool was = verify_fast_build();
    NoVerify() { set_verify_fast_build(false); }
    ~NoVerify() { set_verify_fast_build(was); }
};

// A random polynomial in the atoms with small integer or Gaussian coefficients.
Expr random_poly(std::mt19937& rng, const std::vector<Expr>& atoms, bool gaussian) {
    std::uniform_int_distribution<int> nterms(1, 6), coef(-5, 5), deg(0, 3), pick(0, 3);
    std::vector<Expr> terms;
    int n = nterms(rng);
    for (int t = 0; t < n; ++t) {
        std::vector<Expr> f{integer(C(), coef(rng))};
        if (gaussian && pick(rng) == 0) f.push_back(mul(imaginary_unit(C()), integer(C(), coef(rng) | 1)));
        for (const Expr& a : atoms)
            if (int k = deg(rng); k && pick(rng)) f.push_back(pow_si(a, k));
        terms.push_back(mul(C(), f));
    }
    return add(C(), terms);
}

}  // namespace

TEST_CASE("Space::to_expr builds canonical products for generators in any order", "[poly][fastbuild]") {
    NoVerify guard;
    Expr x = S("x"), y = S("y"), a = S("a"), b = S("b");
    Space s(C(), std::vector<Expr>{x, y, a, b});  // user order: generators first, then parameters
    RationalConverter conv(s);
    Expr e = S("x*a*y - 1 + y^2*b + x^3*b*a");
    RF r = conv.canonicalize(conv.convert(e));
    Expr fast = s.to_expr(r.n);
    CHECK(fast == s.to_expr_general(r.n));
    CHECK(fast == S(P(fast)));
    CHECK(fast == expand(e));
}

TEST_CASE("fast back-conversion equals the canonical build (randomised)", "[poly][fastbuild]") {
    NoVerify guard;
    std::mt19937 rng(98);
    const std::vector<Expr> pool{S("x"), S("y"), S("z"), S("a"), S("b"), S("t1"), S("Pi"), S("f(x)"), S("sin(y)"),
                                 S("g(a, b)")};
    long cases = 0, gaussian_cases = 0;
    for (int round = 0; round < 2500; ++round) {
        std::vector<Expr> gens = pool;
        std::shuffle(gens.begin(), gens.end(), rng);
        gens.resize(1 + rng() % 6);
        Space s(C(), gens);
        RationalConverter conv(s);
        for (int k = 0; k < 9; ++k) {
            bool gaussian = k % 3 == 0;
            Expr e = random_poly(rng, gens, gaussian);
            RF r = conv.canonicalize(conv.convert(e));
            REQUIRE(r.d.is_one());
            Expr fast = s.to_expr(r.n);
            INFO(P(e) << " -> " << P(fast));
            REQUIRE(fast == s.to_expr_general(r.n));
            REQUIRE(fast == S(P(fast)));
            REQUIRE(fast == expand(e));
            // Laurent shifts: dividing by a monomial gives negative exponents.
            std::vector<slong> shift(s.nv(), 0);
            shift[rng() % gens.size()] = 1 + rng() % 2;
            Expr shifted = s.to_expr(r.n, &shift);
            REQUIRE(shifted == s.to_expr_general(r.n, &shift));
            ++cases;
            gaussian_cases += gaussian;
        }
    }
    CHECK(cases == 22500);
    CHECK(gaussian_cases > 0);
}

TEST_CASE("the self-check raises nothing on canonical builds", "[poly][fastbuild]") {
    bool was = verify_fast_build();
    set_verify_fast_build(true);
    Expr x = S("x"), y = S("y"), b = S("b");
    Space s(C(), std::vector<Expr>{y, x, b});
    RationalConverter conv(s);
    RF r = conv.canonicalize(conv.convert(S("(x + y*b)^3 - I*x*b")));
    CHECK_NOTHROW(s.to_expr(r.n));
    CHECK(expand(S("(b + x + y)^4 * (1 + I*x)")) == expand(S("(x + y + b)^4 * (1 + I*x)")));
    set_verify_fast_build(was);
}

TEST_CASE("polynomial_reduce in a non-canonical generator order gives canonical expressions", "[poly][fastbuild]") {
    Expr x = S("x"), y = S("y");
    auto [qs, r] = polynomial_reduce(S("x*y^2 + y*x^3 + x*y"), {S("y - x^2")}, {y, x}, "lex");
    REQUIRE(qs.size() == 1);
    CHECK(qs[0] == S(P(qs[0])));
    CHECK(r == S(P(r)));
    CHECK(P(qs[0]) == "2 * x^3 + x * y + x");
    CHECK(expand(sub(add(mul(qs[0], S("y - x^2")), r), S("x*y^2 + y*x^3 + x*y"))) == C()->zero());
}
