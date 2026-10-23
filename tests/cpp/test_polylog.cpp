// Polylogarithm kernels (cpp/polylog): MZVs and Euler sums, HPLs, Goncharov
// G, and the expression heads mzv, hpl, mpl.
#include <catch2/catch_test_macros.hpp>

#include <flint/acb_poly.h>

#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "numeric/eval.hpp"
#include "polylog/polylog.hpp"

using namespace wolfsymb;

namespace {

Context* C() { return Context::default_context(); }
Expr S(const std::string& text) {
    ReadOptions o;
    o.ctx = C();
    return parse_text(text, "surface", o);
}
std::string surf(const Expr& e) { return print_text(e, "surface"); }

struct Arb {
    arb_t v;
    Arb() { arb_init(v); }
    ~Arb() { arb_clear(v); }
};
struct Cb {
    acb_t v;
    Cb() { acb_init(v); }
    ~Cb() { acb_clear(v); }
};

// |a - b| < 2^-bits (max(1, |b|))
bool near(const acb_t a, const acb_t b, slong bits) {
    Cb d;
    acb_sub(d.v, a, b, 2 * bits);
    mag_t m, s;
    mag_init(m);
    mag_init(s);
    acb_get_mag(m, d.v);
    acb_get_mag(s, b);
    if (mag_cmp_2exp_si(s, 0) < 0) mag_one(s);
    mag_mul_2exp_si(s, s, -bits);
    bool ok = mag_cmp(m, s) <= 0;
    mag_clear(m);
    mag_clear(s);
    return ok;
}
bool near(const arb_t a, const arb_t b, slong bits) {
    Cb x, y;
    acb_set_arb(x.v, a);
    acb_set_arb(y.v, b);
    return near(x.v, y.v, bits);
}

void zeta_of(arb_t out, const polylog::SignedWord& s, slong prec) { polylog::mzv(out, s, prec); }

}  // namespace

TEST_CASE("MZVs: known values to 600 bits", "[polylog]") {
    const slong p = 600;
    Arb z, r, t;
    zeta_of(z.v, {2, 1}, p);
    arb_zeta_ui(r.v, 3, p + 20);
    CHECK(near(z.v, r.v, p - 4));
    zeta_of(z.v, {3, 1}, p);  // pi^4 / 360
    arb_const_pi(r.v, p + 20);
    arb_pow_ui(r.v, r.v, 4, p + 20);
    arb_div_ui(r.v, r.v, 360, p + 20);
    CHECK(near(z.v, r.v, p - 4));
    zeta_of(z.v, {2, 2, 2}, p);  // pi^6 / 7!
    arb_const_pi(r.v, p + 20);
    arb_pow_ui(r.v, r.v, 6, p + 20);
    arb_div_ui(r.v, r.v, 5040, p + 20);
    CHECK(near(z.v, r.v, p - 4));
    zeta_of(z.v, {-1}, p);  // -log 2
    arb_const_log2(r.v, p + 20);
    arb_neg(r.v, r.v);
    CHECK(near(z.v, r.v, p - 4));
    zeta_of(z.v, {2, -1}, p);  // zeta(3) - pi^2 log 2 / 4
    arb_const_pi(r.v, p + 20);
    arb_sqr(r.v, r.v, p + 20);
    arb_const_log2(t.v, p + 20);
    arb_mul(r.v, r.v, t.v, p + 20);
    arb_mul_2exp_si(r.v, r.v, -2);
    arb_zeta_ui(t.v, 3, p + 20);
    arb_sub(r.v, t.v, r.v, p + 20);
    CHECK(near(z.v, r.v, p - 4));
    CHECK(arb_rel_accuracy_bits(z.v) >= p);
}

TEST_CASE("MZVs: duality and the stuffle product", "[polylog]") {
    const slong p = 300;
    Arb a, b;
    for (polylog::SignedWord w : std::vector<polylog::SignedWord>{{3, 1, 2}, {2, 2, 1, 1}, {5, 3}, {4, 1, 1, 2}}) {
        zeta_of(a.v, w, p);
        zeta_of(b.v, polylog::mzv_dual(w), p);
        CHECK(near(a.v, b.v, p - 4));
    }
    // zeta(-2) zeta(3, -1) = zeta(-2, 3, -1) + zeta(3, -2, -1) + zeta(3, -1, -2) + zeta(-5, -1) + zeta(3, 3)
    Arb x, y, s, t;
    zeta_of(x.v, {-2}, p);
    zeta_of(y.v, {3, -1}, p);
    arb_mul(x.v, x.v, y.v, p + 20);
    arb_zero(s.v);
    for (polylog::SignedWord w : std::vector<polylog::SignedWord>{{-2, 3, -1}, {3, -2, -1}, {3, -1, -2}, {-5, -1}, {3, 3}}) {
        zeta_of(t.v, w, p);
        arb_add(s.v, s.v, t.v, p + 20);
    }
    CHECK(near(x.v, s.v, p - 8));
}

TEST_CASE("MZVs: batch evaluation agrees with single words", "[polylog]") {
    std::vector<polylog::SignedWord> words{{2, 1}, {2, 1, 1}, {3, -1, 1}, {-2, 2}, {2, 3, 4}};
    arb_ptr v = _arb_vec_init((slong)words.size());
    polylog::clear_cache();
    polylog::mzv_batch(v, words, 200);
    Arb one;
    for (size_t i = 0; i < words.size(); ++i) {
        polylog::clear_cache();
        zeta_of(one.v, words[i], 200);
        CHECK(near(v + i, one.v, 196));
    }
    _arb_vec_clear(v, (slong)words.size());
}

TEST_CASE("Euler sums: the path engine agrees with the fixed-point kernel", "[polylog]") {
    // G(2a; 2) = G(a; 1) goes through the Taylor path engine.
    const slong p = 200;
    for (polylog::SignedWord s : std::vector<polylog::SignedWord>{{2, -1}, {-3, -1, 2}, {3, 1, -1}}) {
        std::vector<int> a = polylog::mzv_to_letters(s);
        acb_ptr lt = _acb_vec_init(3);
        acb_zero(lt);
        acb_set_si(lt + 1, 2);
        acb_set_si(lt + 2, -2);
        std::vector<int> w;
        for (int c : a) w.push_back(c == 0 ? 0 : c == 1 ? 1 : 2);
        Cb g, y, z;
        acb_set_si(y.v, 2);
        polylog::mpl_batch(g.v, {w}, lt, 3, y.v, 1, p);
        if (s.size() % 2) acb_neg(g.v, g.v);
        Arb r;
        zeta_of(r.v, s, p);
        acb_set_arb(z.v, r.v);
        CHECK(near(g.v, z.v, p - 4));
        _acb_vec_clear(lt, 3);
    }
}

TEST_CASE("HPLs agree with classical polylogarithms in the plane", "[polylog]") {
    const slong p = 200;
    double pts[][2] = {{0.3, 0}, {-0.7, 0}, {0.3, 0.8}, {-2, 1}, {0.5, -1.5}, {3, 2}, {-3.5, 0}};
    for (auto& q : pts) {
        Cb x, h, li, s;
        acb_set_d_d(x.v, q[0], q[1]);
        for (int n = 2; n <= 4; ++n) {
            std::vector<int> w(n - 1, 0);
            w.push_back(1);
            polylog::hpl(h.v, w, x.v, p);
            acb_set_si(s.v, n);
            acb_polylog(li.v, s.v, x.v, p + 20);
            CHECK(near(h.v, li.v, p - 8));
        }
    }
}

TEST_CASE("HPLs on the cut are read at x + i0", "[polylog]") {
    Cb x, h, r;
    acb_set_si(x.v, 3);
    polylog::hpl(h.v, {1}, x.v, 128);  // -log(x - 1) + i pi
    acb_set_si(r.v, 2);
    acb_log(r.v, r.v, 160);
    acb_neg(r.v, r.v);
    arb_const_pi(acb_imagref(r.v), 160);
    CHECK(near(h.v, r.v, 120));
    polylog::hpl(h.v, {1}, x.v, 128, -1);
    acb_conj(r.v, r.v);
    CHECK(near(h.v, r.v, 120));
}

TEST_CASE("HPL words: notation, shuffle and trailing zeros", "[polylog]") {
    CHECK(polylog::hpl_a_notation({2, -1}) == std::vector<int>{0, 1, -1});
    CHECK(polylog::hpl_a_notation({0, 1, -1}) == std::vector<int>{0, 1, -1});
    CHECK_THROWS_AS(polylog::hpl_a_notation({2, 0}), UnsupportedDomainError);
    auto sh = polylog::shuffle({1, 2}, {3});
    CHECK(sh.size() == 3);
    // G(a, 0) = log(y) G(a) - G(0, a)
    auto ex = polylog::remove_trailing_zeros({5, 0});
    REQUIRE(ex.size() == 2);
    CHECK(ex[1].size() == 1);
    CHECK(ex[1][0].first == std::vector<int>{5});
    CHECK(ex[0][0].first == std::vector<int>{0, 5});
    CHECK(ex[0][0].second == -1);
    // shuffle identity numerically at a complex point
    Cb x, a, b, s, t;
    acb_set_d_d(x.v, -1.3, 0.4);
    std::vector<int> u{0, 1}, v{-1, 0};
    polylog::hpl(a.v, u, x.v, 200);
    polylog::hpl(b.v, v, x.v, 200);
    acb_mul(a.v, a.v, b.v, 220);
    acb_zero(s.v);
    for (auto& [w, n] : polylog::shuffle(u, v)) {
        polylog::hpl(t.v, w, x.v, 200);
        acb_mul_si(t.v, t.v, n, 220);
        acb_add(s.v, s.v, t.v, 220);
    }
    CHECK(near(a.v, s.v, 190));
}

TEST_CASE("Expression heads: L0 rules, printing and derivatives", "[polylog]") {
    CHECK(surf(S("hpl(x)")) == "1");
    CHECK(surf(S("hpl(x, 0)")) == "log(x)");
    CHECK(surf(S("hpl(x, -1)")) == "log(x + 1)");
    CHECK(S("hpl(x, 1)") == S("-log(1 - x)"));
    CHECK(S("hpl(x, 2, 1)") == S("hpl(x, 0, 1, 1)"));
    CHECK(S("hpl(1, 0, 1)") == S("zeta(2)"));
    CHECK(S("hpl(1, 0, 1, 1)") == S("zeta(2, 1)"));
    CHECK(S("hpl(1, -1)") == S("log(2)"));
    CHECK(S("mpl(y, 0, 1)") == S("-hpl(y, 0, 1)"));
    CHECK(surf(S("zeta(-2, 1)")) == "zeta(-2, 1)");
    CHECK(print_text(S("hpl(x, 0, 1) + mpl(y, a, 2)"), "mathematica") == "HPL[{0, 1}, x] + G[{a, 2}, y]");
    ReadOptions o;
    o.ctx = C();
    CHECK(parse_text("HPL[{0, 1}, x] + G[{a, 2}, y]", "mathematica", o) == S("hpl(x, 0, 1) + mpl(y, a, 2)"));
    Expr x = symbol(C(), "x"), y = symbol(C(), "y");
    CHECK(diff(S("hpl(x, 1, 0, -1)"), x) == S("hpl(x, 0, -1) / (1 - x)"));
    CHECK(diff(S("hpl(x, 0, 1)"), x) == S("-log(1 - x) / x"));
    CHECK(diff(S("mpl(y, a, 2)"), y) == S("mpl(y, 2) / (y - a)"));
}

TEST_CASE("evaluate: mzv with signed indices, hpl and mpl", "[polylog]") {
    BallResult r = evaluate_arb(S("zeta(2, 1) - zeta(3)"), 30);
    CHECK(r.radius < 1e-30);
    CHECK(std::abs(r.real_d) < 1e-30);
    r = evaluate_arb(S("zeta(-1, -1)"), 40);  // (log^2 2 - zeta 2) / 2
    CHECK(r.real.rfind("-0.58224052646501250590265632015968010874", 0) == 0);
    r = evaluate_arb(S("hpl(1/2, 0, 1) - (pi^2/12 - log(2)^2/2)"), 40);  // Li2(1/2)
    CHECK(std::abs(r.real_d) < 1e-38);
    r = evaluate_arb(S("mpl(2, 1, 0) + hpl(2, 1, 0)"), 30);  // G(1, 0; x) = -H(1, 0; x)
    CHECK(std::abs(r.real_d) + std::abs(r.imag_d) < 1e-28);
}

TEST_CASE("MZVs: Akhilesh's double tails agree with the Hölder convolution", "[polylog]") {
    std::vector<polylog::SignedWord> words{{2, 1}, {3, 5, 3}, {2, 1, 1, 2}, {4, 2, 2}, {2, 2, 2, 2, 2}, {7, 1}};
    for (slong prec : {64, 400, 2000}) {
        arb_ptr a = _arb_vec_init((slong)words.size()), h = _arb_vec_init((slong)words.size());
        polylog::mzv_batch(a, words, prec, polylog::MzvMethod::Akhilesh);
        polylog::mzv_batch(h, words, prec, polylog::MzvMethod::Holder);
        for (size_t i = 0; i < words.size(); ++i) {
            CHECK(arb_overlaps(a + i, h + i));
            CHECK(arb_rel_accuracy_bits(a + i) >= prec);
        }
        _arb_vec_clear(a, (slong)words.size());
        _arb_vec_clear(h, (slong)words.size());
    }
    CHECK(polylog::mzv_choose({{3, 5, 3}}, 330) == polylog::MzvMethod::Akhilesh);
    CHECK(polylog::mzv_choose({{3, 5, 3}}, 10000) == polylog::MzvMethod::Holder);
    CHECK(polylog::mzv_choose({{2, -1}}, 330) == polylog::MzvMethod::Holder);
    Arb z;
    CHECK_THROWS_AS(polylog::mzv(z.v, {2, -1}, 100, polylog::MzvMethod::Akhilesh), UnsupportedDomainError);
}

TEST_CASE("Divergent endpoints raise; certified flags", "[polylog]") {
    Cb x, r;
    acb_one(x.v);
    CHECK_THROWS_AS(polylog::hpl(r.v, {1}, x.v, 64), UnsupportedDomainError);
    polylog::hpl(r.v, {0, 1}, x.v, 64);  // zeta(2): finite
    CHECK(acb_is_finite(r.v));
    CHECK_THROWS_AS(evaluate_arb(S("hpl(1, 1)"), 20), UnsupportedDomainError);
    CHECK(evaluate_arb(S("zeta(3, 1) + hpl(1/3, 0, 1)"), 20).certified);
    CHECK_FALSE(evaluate_arb(S("eta(1 + 2*I, 2, 3)"), 20).certified);
}
