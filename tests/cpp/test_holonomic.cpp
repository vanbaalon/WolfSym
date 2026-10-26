// HG3 holonomic continuation kernel (cpp/holonomic): Taylor transport with majorant tail bounds, canonical
// Frobenius bases with logarithms, connection and monodromy matrices.
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <string>
#include <vector>

#include <flint/acb.h>
#include <flint/acb_hypgeom.h>

#include "core/error.hpp"
#include "holonomic/holonomic.hpp"

using namespace wolfsymb;
using namespace wolfsymb::holo;

namespace {

Source cplx(long re_num, long re_den, long im_num, long im_den) {
    return [=](acb_t out, slong prec) {
        arb_set_si(acb_realref(out), re_num);
        arb_div_si(acb_realref(out), acb_realref(out), re_den, prec);
        arb_set_si(acb_imagref(out), im_num);
        arb_div_si(acb_imagref(out), acb_imagref(out), im_den, prec);
    };
}

struct Ball {
    acb_t v;
    Ball() { acb_init(v); }
    explicit Ball(const std::string& dump) {
        acb_init(v);
        ball_load(v, dump);
    }
    ~Ball() { acb_clear(v); }
};

// |entry - ref| <= 10^-digits |ref| and the ball contains ref (ref computed by Arb at a higher precision).
bool agrees(const std::string& dump, const acb_t ref, long digits) {
    Ball b(dump);
    if (!acb_overlaps(b.v, ref)) return false;
    Ball d;
    acb_sub(d.v, b.v, ref, 512);
    arb_t a, r;
    arb_init(a);
    arb_init(r);
    acb_abs(a, d.v, 512);
    acb_abs(r, ref, 512);
    arb_mul_2exp_si(r, r, 0);
    arb_t tol;
    arb_init(tol);
    arb_set_ui(tol, 10);
    arb_pow_ui(tol, tol, digits, 512);
    arb_div(r, r, tol, 512);
    bool ok = arb_le(a, r) || arb_is_zero(r);
    arb_clear(a);
    arb_clear(r);
    arb_clear(tol);
    return ok;
}

// The Gauss equation z(1-z) y'' + (c - (a+b+1) z) y' - a b y = 0 for 2F1(1, 1; 2; z) and its basis at 0.
Ode gauss_112() {
    Ode g;
    g.p = {{exact_source(-1)}, {exact_source(2), exact_source(-3)}, {exact_source(0), exact_source(1), exact_source(-1)}};
    return g;
}
LocalBasis basis0_112() {
    LocalBasis b;
    b.Q = {{exact_source(0), exact_source(1), exact_source(1)}, {exact_source(-1), exact_source(-2), exact_source(-1)}};
    b.groups = {FrobGroup{exact_source(-1), {0, 1}, {1, 1}}};  // exponents -1 and 0
    b.point = exact_source(0);
    b.sigma = exact_source(1);
    return b;
}

}  // namespace

TEST_CASE("Taylor transport of y'' + y = 0 is certified", "[holonomic]") {
    Ode o;
    o.p = {{exact_source(1)}, {}, {exact_source(1)}};
    ConnectOptions opt;
    opt.digits = 60;
    BallMatrix T = connect(o, {exact_source(0), exact_source(3), cplx(3, 1, 2, 1), exact_source(5)}, nullptr, nullptr,
                           nullptr, opt);
    REQUIRE(T.rows == 2);
    Ball c, s, ref;
    arb_set_ui(acb_realref(ref.v), 5);
    acb_cos(c.v, ref.v, 600);
    acb_sin(s.v, ref.v, 600);
    REQUIRE(agrees(T.dump[0], c.v, 58));
    REQUIRE(agrees(T.dump[1], s.v, 58));
    acb_neg(s.v, s.v);
    REQUIRE(agrees(T.dump[2], s.v, 58));
    REQUIRE(agrees(T.dump[3], c.v, 58));
}

TEST_CASE("Frobenius basis with an integer exponent gap and the monodromy golden test", "[holonomic]") {
    Ode g = gauss_112();
    LocalBasis b0 = basis0_112();
    ConnectOptions opt;
    opt.digits = 90;
    // Phi_0(1/2): element 1 = 1/z, element 2 = 2F1(1,1;2;z) = -log(1-z)/z
    BallMatrix P = connect(g, {exact_source(1, 2)}, &b0, nullptr, nullptr, opt);
    Ball two, l2;
    acb_set_ui(two.v, 2);
    REQUIRE(agrees(P.dump[0], two.v, 88));
    acb_log(l2.v, two.v, 600);
    acb_mul_2exp_si(l2.v, l2.v, 1);
    REQUIRE(agrees(P.dump[1], l2.v, 88));
    // ccw loop around z = 1 through 1/2 (octagon): F -> F - 2 pi i (1/z), so the jet value changes by -4 pi i
    std::vector<Source> loop = {exact_source(1, 2), cplx(3, 4, -2, 5), cplx(1, 1, -1, 2), cplx(5, 4, -2, 5),
                                exact_source(3, 2), cplx(5, 4, 2, 5), cplx(1, 1, 1, 2), cplx(3, 4, 2, 5),
                                exact_source(1, 2)};
    BallMatrix M = connect(g, loop, &b0, &b0, nullptr, opt);
    Ball one, zero, m2pii;
    acb_one(one.v);
    acb_const_pi(m2pii.v, 600);
    acb_mul_2exp_si(m2pii.v, m2pii.v, 1);
    acb_mul_onei(m2pii.v, m2pii.v);
    acb_neg(m2pii.v, m2pii.v);
    REQUIRE(agrees(M.dump[0], one.v, 88));
    REQUIRE(agrees(M.dump[1], m2pii.v, 88));
    REQUIRE(acb_contains_zero(Ball(M.dump[2]).v));
    REQUIRE(agrees(M.dump[3], one.v, 88));
}

TEST_CASE("2F1 by transport agrees with acb_hypgeom_2f1 far from the origin", "[holonomic]") {
    // a = 1/3, b = -2/7, c = 5/4
    Ode g;
    // p2 = z - z^2, p1 = c - (a+b+1) z, p0 = -a b
    g.p = {{exact_source(2, 21)}, {exact_source(5, 4), exact_source(-22, 21)}, {exact_source(0), exact_source(1), exact_source(-1)}};
    LocalBasis b0;
    // theta-form at 0: Q0 = theta (theta + c - 1), Q1 = -(theta + a)(theta + b)
    b0.Q = {{exact_source(0), exact_source(1, 4), exact_source(1)}, {exact_source(2, 21), exact_source(-1, 21), exact_source(-1)}};
    b0.groups = {FrobGroup{exact_source(-1, 4), {0}, {1}}, FrobGroup{exact_source(0), {0}, {1}}};
    b0.point = exact_source(0);
    b0.sigma = exact_source(1);
    ConnectOptions opt;
    opt.digits = 80;
    std::vector<std::vector<Source>> e2 = {{exact_source(0)}, {exact_source(1)}};  // the series (exponent 0)
    BallMatrix J = connect(g, {exact_source(1, 2), cplx(0, 1, 10, 1)}, &b0, nullptr, &e2, opt);
    Ball a, b, c, z, ref;
    acb_set_si(a.v, 1);
    acb_div_si(a.v, a.v, 3, 600);
    acb_set_si(b.v, -2);
    acb_div_si(b.v, b.v, 7, 600);
    acb_set_si(c.v, 5);
    acb_div_si(c.v, c.v, 4, 600);
    arb_set_ui(acb_imagref(z.v), 10);
    acb_hypgeom_2f1(ref.v, a.v, b.v, c.v, z.v, 0, 600);
    REQUIRE(agrees(J.dump[0], ref.v, 80));
}

TEST_CASE("a path through a singular point is refused, not looped on", "[holonomic]") {
    Ode g = gauss_112();
    ConnectOptions opt;
    REQUIRE_THROWS_AS(connect(g, {exact_source(1, 2), exact_source(2)}, nullptr, nullptr, nullptr, opt),
                      UnsupportedDomainError);
}

TEST_CASE("singular disks, Frobenius radius and coefficients", "[holonomic]") {
    Ode g = gauss_112();
    auto disks = singular_disks(g, 30);
    REQUIRE(disks.size() == 2);
    for (auto& d : disks) REQUIRE(d.second < 1e-20);
    LocalBasis b0 = basis0_112();
    REQUIRE(std::abs(frobenius_radius(b0) - 1.0) < 1e-12);
    auto co = frobenius_coefficients(b0, 4, 20);
    REQUIRE(co.size() == 2);
    // element 2 = 2F1(1,1;2;z) = sum z^n/(n+1): coefficient of t^(lambda+n) = t^(n-1) is 1/n for n >= 1
    Ball third(co[1][3][0]), ref;
    acb_set_si(ref.v, 1);
    acb_div_si(ref.v, ref.v, 3, 200);
    REQUIRE(acb_overlaps(third.v, ref.v));
    auto rem = frobenius_remainder(b0, 20, 0.5, 1.0, 30);
    REQUIRE(rem.size() == 2);
    REQUIRE(rem[1] < 1e-5);
    REQUIRE(rem[1] > 0);
}

TEST_CASE("ball dumps round-trip exactly", "[holonomic]") {
    Ball x;
    acb_const_pi(x.v, 300);
    acb_mul_onei(x.v, x.v);
    arb_set_si(acb_realref(x.v), -3);
    std::string d = ball_dump(x.v);
    Ball y(d);
    REQUIRE(acb_equal(x.v, y.v));
}
