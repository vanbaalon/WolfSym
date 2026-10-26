// HG5 Pfaffian-system transport and Horn sums (cpp/holonomic/pfaffian.hpp): matrix Taylor steps with majorant tail
// bounds along polygons in C^d, refusal of paths through the singular locus, certified multiple series.
#include <catch2/catch_test_macros.hpp>

#include <string>
#include <vector>

#include <flint/acb.h>
#include <flint/acb_hypgeom.h>

#include "core/error.hpp"
#include "holonomic/pfaffian.hpp"

using namespace wolfsymb;
using namespace wolfsymb::holo;

namespace {

Source q(long num, long den = 1) { return exact_source(num, den); }

Source cq(long re_num, long re_den, long im_num, long im_den) {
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

// the ball contains ref and |mid - ref| <= 10^-digits |ref|
bool agrees(const std::string& dump, const acb_t ref, long digits) {
    Ball b(dump);
    if (!acb_overlaps(b.v, ref)) return false;
    Ball d;
    acb_sub(d.v, b.v, ref, 800);
    arb_t a, r, tol;
    arb_init(a);
    arb_init(r);
    arb_init(tol);
    acb_abs(a, d.v, 800);
    acb_abs(r, ref, 800);
    arb_set_ui(tol, 10);
    arb_pow_ui(tol, tol, digits, 800);
    arb_div(r, r, tol, 800);
    bool ok = arb_le(a, r);
    arb_clear(a);
    arb_clear(r);
    arb_clear(tol);
    return ok;
}

MPoly mono(std::vector<std::vector<int>> e, std::vector<Source> c) { return MPoly{std::move(e), std::move(c)}; }

// Y = (1-x)^al (1-y)^be (1-x-y)^ga, al = 1/3, be = -2/5, ga = 3/7 (rank 1, two variables):
// A_x = -al/(1-x) - ga/(1-x-y), A_y = -be/(1-y) - ga/(1-x-y), D = (1-x)(1-y)(1-x-y).
PfaffianSystem product_system() {
    PfaffianSystem s;
    s.nvars = 2;
    s.rank = 1;
    // D = 1 - 2x - 2y + x^2 + 3xy + y^2 - x^2 y - x y^2
    s.den = mono({{0, 0}, {1, 0}, {0, 1}, {2, 0}, {1, 1}, {0, 2}, {2, 1}, {1, 2}},
                 {q(1), q(-2), q(-2), q(1), q(3), q(1), q(-1), q(-1)});
    // N_x = -al (1-y)(1-x-y) - ga (1-x)(1-y)
    //     = -(al+ga) + (al+ga) x + (2al+ga) y - (al+ga) x y - al y^2   [al + ga = 16/21, 2 al + ga = 23/21]
    s.num.push_back({mono({{0, 0}, {1, 0}, {0, 1}, {1, 1}, {0, 2}}, {q(-16, 21), q(16, 21), q(23, 21), q(-16, 21), q(-1, 3)})});
    // N_y = -be (1-x)(1-x-y) - ga (1-x)(1-y)
    //     = -(be+ga) + (2be+ga) x + (be+ga) y - be x^2 - (be+ga) x y   [be + ga = 1/35, 2 be + ga = -13/35]
    s.num.push_back({mono({{0, 0}, {1, 0}, {0, 1}, {2, 0}, {1, 1}}, {q(-1, 35), q(-13, 35), q(1, 35), q(2, 5), q(-1, 35)})});
    return s;
}

void product_value(acb_t out, const acb_t x, const acb_t y, slong prec) {
    acb_t t, e;
    acb_init(t);
    acb_init(e);
    acb_one(out);
    acb_sub_ui(t, x, 1, prec);
    acb_neg(t, t);
    acb_set_si(e, 1);
    acb_div_si(e, e, 3, prec);
    acb_pow(t, t, e, prec);
    acb_mul(out, out, t, prec);
    acb_sub_ui(t, y, 1, prec);
    acb_neg(t, t);
    acb_set_si(e, -2);
    acb_div_si(e, e, 5, prec);
    acb_pow(t, t, e, prec);
    acb_mul(out, out, t, prec);
    acb_add(t, x, y, prec);
    acb_sub_ui(t, t, 1, prec);
    acb_neg(t, t);
    acb_set_si(e, 3);
    acb_div_si(e, e, 7, prec);
    acb_pow(t, t, e, prec);
    acb_mul(out, out, t, prec);
    acb_clear(t);
    acb_clear(e);
}

}  // namespace

TEST_CASE("Pfaffian transport of a rank-one product in two variables is certified", "[pfaffian]") {
    PfaffianSystem s = product_system();
    ConnectOptions opt;
    opt.digits = 60;
    // (0, 0) -> (1/2, -3) -> (-2, 1/2 + i/3)  (principal branches: the path stays where all bases have Re > 0)
    std::vector<std::vector<Source>> path = {{q(0), q(0)}, {q(1, 2), q(-3)}, {q(-2), cq(1, 2, 1, 3)}};
    TransportResult R = pfaffian_transport(s, path, nullptr, opt);
    REQUIRE(R.matrix.rows == 1);
    REQUIRE(R.min_distance.size() == 2);
    Ball x, y, ref;
    acb_set_si(x.v, -2);
    arb_set_si(acb_realref(y.v), 1);
    arb_div_si(acb_realref(y.v), acb_realref(y.v), 2, 800);
    arb_set_si(acb_imagref(y.v), 1);
    arb_div_si(acb_imagref(y.v), acb_imagref(y.v), 3, 800);
    product_value(ref.v, x.v, y.v, 800);
    REQUIRE(agrees(R.matrix.dump[0], ref.v, 58));
}

TEST_CASE("a loop around the component x + y = 1 gives the monodromy exp(2 pi i gamma)", "[pfaffian]") {
    PfaffianSystem s = product_system();
    ConnectOptions opt;
    opt.digits = 40;
    // in the y-plane at x = 1/4: a counterclockwise diamond of radius 1/8 around y = 3/4 (x + y = 1); y = 1 outside
    std::vector<std::vector<Source>> loop = {{q(1, 4), q(5, 8)}, {q(1, 4), cq(3, 4, -1, 8)}, {q(1, 4), q(7, 8)},
                                             {q(1, 4), cq(3, 4, 1, 8)}, {q(1, 4), q(5, 8)}};
    TransportResult R = pfaffian_transport(s, loop, nullptr, opt);
    Ball ref, t;
    acb_const_pi(t.v, 800);
    acb_mul_si(t.v, t.v, 6, 800);
    acb_div_si(t.v, t.v, 7, 800);  // 2 pi * 3/7
    acb_mul_onei(t.v, t.v);
    acb_exp(ref.v, t.v, 800);
    REQUIRE(agrees(R.matrix.dump[0], ref.v, 38));
}

TEST_CASE("a matrix system (the 2F1 jet in one variable) transports to acb_hypgeom_2f1", "[pfaffian]") {
    // Y = (F, F'), F = 2F1(a, b; c; x), a = 1/3, b = -2/7, c = 5/4: D = x - x^2,
    // N = [[0, x - x^2], [a b, (a + b + 1) x - c]], a b = -2/21, a + b + 1 = 22/21.
    PfaffianSystem s;
    s.nvars = 1;
    s.rank = 2;
    s.den = mono({{1}, {2}}, {q(1), q(-1)});
    s.num.push_back({mono({}, {}), mono({{1}, {2}}, {q(1), q(-1)}), mono({{0}}, {q(-2, 21)}),
                     mono({{0}, {1}}, {q(-5, 4), q(22, 21)})});
    Ball a, b, c, x0, x1, f[2], ref;
    acb_set_si(a.v, 1);
    acb_div_si(a.v, a.v, 3, 800);
    acb_set_si(b.v, -2);
    acb_div_si(b.v, b.v, 7, 800);
    acb_set_si(c.v, 5);
    acb_div_si(c.v, c.v, 4, 800);
    acb_set_si(x0.v, 1);
    acb_div_si(x0.v, x0.v, 4, 800);
    acb_hypgeom_2f1(f[0].v, a.v, b.v, c.v, x0.v, 0, 800);
    // F' = (a b / c) 2F1(a+1, b+1; c+1; x)
    Ball a1, b1, c1;
    acb_add_ui(a1.v, a.v, 1, 800);
    acb_add_ui(b1.v, b.v, 1, 800);
    acb_add_ui(c1.v, c.v, 1, 800);
    acb_hypgeom_2f1(f[1].v, a1.v, b1.v, c1.v, x0.v, 0, 800);
    acb_mul(f[1].v, f[1].v, a.v, 800);
    acb_mul(f[1].v, f[1].v, b.v, 800);
    acb_div(f[1].v, f[1].v, c.v, 800);
    std::vector<std::vector<Source>> right = {{ball_source(ball_dump(f[0].v))}, {ball_source(ball_dump(f[1].v))}};
    ConnectOptions opt;
    opt.digits = 50;
    TransportResult R = pfaffian_transport(s, {{q(1, 4)}, {cq(0, 1, 1, 2)}, {q(-3)}, {cq(-1, 1, 5, 1)}}, &right, opt);
    arb_set_si(acb_realref(x1.v), -1);
    arb_set_si(acb_imagref(x1.v), 5);
    acb_hypgeom_2f1(ref.v, a.v, b.v, c.v, x1.v, 0, 800);
    REQUIRE(agrees(R.matrix.dump[0], ref.v, 48));
}

TEST_CASE("a segment through the singular locus is refused", "[pfaffian]") {
    PfaffianSystem s = product_system();
    ConnectOptions opt;
    opt.digits = 20;
    // (1/4, 1/4) -> (1/4, 3/2) crosses x + y = 1 at y = 3/4 and y = 1
    REQUIRE_THROWS_AS(pfaffian_transport(s, {{q(1, 4), q(1, 4)}, {q(1, 4), q(3, 2)}}, nullptr, opt),
                      UnsupportedDomainError);
    // a segment inside the locus (along y = 1)
    REQUIRE_THROWS_AS(pfaffian_transport(s, {{q(-1), q(1)}, {q(-2), q(1)}}, nullptr, opt), UnsupportedDomainError);
    auto roots = pfaffian_segment_singularities(s, {q(1, 4), q(1, 4)}, {q(1, 4), q(3, 2)}, 20);
    REQUIRE(roots.size() == 2);  // D(t) = (3/4)(1 - y)(3/4 - y), y = 1/4 + 5t/4: t = 2/5 and t = 3/5
}

TEST_CASE("Horn sums: certified 2F1 and Appell F1 with b2 = 0", "[pfaffian]") {
    Ball a, b, c, z, ref, t;
    acb_set_si(a.v, 1);
    acb_div_si(a.v, a.v, 3, 800);
    acb_set_si(b.v, -2);
    acb_div_si(b.v, b.v, 7, 800);
    acb_set_si(c.v, 5);
    acb_div_si(c.v, c.v, 4, 800);
    acb_set_si(z.v, 1);
    acb_div_si(z.v, z.v, 10, 800);
    acb_hypgeom_2f1(ref.v, a.v, b.v, c.v, z.v, 0, 800);
    HornSum h1;
    h1.nvars = 1;
    h1.num = {HornFactor{q(1, 3), {1}}, HornFactor{q(-2, 7), {1}}};
    h1.den = {HornFactor{q(5, 4), {1}}, HornFactor{q(1), {1}}};
    h1.scale = q(1);
    HornSumResult r1 = horn_sum(h1, {q(1, 10)}, {{0}, {1}}, 70);
    REQUIRE(agrees(r1.dump[0], ref.v, 68));
    // theta F = z F' = z (a b / c) 2F1(a+1, b+1; c+1; z)
    Ball a1, b1, c1;
    acb_add_ui(a1.v, a.v, 1, 800);
    acb_add_ui(b1.v, b.v, 1, 800);
    acb_add_ui(c1.v, c.v, 1, 800);
    acb_hypgeom_2f1(t.v, a1.v, b1.v, c1.v, z.v, 0, 800);
    acb_mul(t.v, t.v, a.v, 800);
    acb_mul(t.v, t.v, b.v, 800);
    acb_div(t.v, t.v, c.v, 800);
    acb_mul(t.v, t.v, z.v, 800);
    REQUIRE(agrees(r1.dump[1], t.v, 66));
    // F1(a; b1, 0; c; x, y) = 2F1(a, b1; c; x) for every y
    HornSum h2;
    h2.nvars = 2;
    h2.num = {HornFactor{q(1, 3), {1, 1}}, HornFactor{q(-2, 7), {1, 0}}, HornFactor{q(0), {0, 1}}};
    h2.den = {HornFactor{q(5, 4), {1, 1}}, HornFactor{q(1), {1, 0}}, HornFactor{q(1), {0, 1}}};
    h2.scale = q(1);
    HornSumResult r2 = horn_sum(h2, {q(1, 10), cq(1, 20, 1, 30)}, {{0, 0}}, 60);
    REQUIRE(agrees(r2.dump[0], ref.v, 58));
    REQUIRE(r2.tail > 0);
}

TEST_CASE("Horn sums refuse what the tail lemma does not cover", "[pfaffian]") {
    HornSum h;
    h.nvars = 2;  // Appell F4: G = (4, 4), so |z_i| >= 1/4 is outside the bound
    h.num = {HornFactor{q(1, 3), {1, 1}}, HornFactor{q(1, 2), {1, 1}}};
    h.den = {HornFactor{q(3, 4), {1, 0}}, HornFactor{q(2, 3), {0, 1}}, HornFactor{q(1), {1, 0}}, HornFactor{q(1), {0, 1}}};
    h.scale = q(1);
    REQUIRE_THROWS_AS(horn_sum(h, {q(1, 3), q(1, 100)}, {{0, 0}}, 30), NoCertifiedMethod);
    REQUIRE_NOTHROW(horn_sum(h, {q(1, 16), q(1, 32)}, {{0, 0}}, 30));
    HornSum p = h;  // a lower parameter at a pole
    p.den[0].shift = q(-2);
    REQUIRE_THROWS_AS(horn_sum(p, {q(1, 16), q(1, 32)}, {{0, 0}}, 30), ParameterPole);
    HornSum w = h;  // an index vector outside {0, 1}
    w.num[0].ell = {2, 1};
    REQUIRE_THROWS_AS(horn_sum(w, {q(1, 16), q(1, 32)}, {{0, 0}}, 30), NoCertifiedMethod);
}
