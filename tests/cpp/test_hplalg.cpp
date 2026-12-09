// HPL algebra (cpp/polylog/hplalg): shuffle products, regularised values at 1, argument transformations, series,
// and Brown's single-valued HPLs (values from Dixon-Duhr-Pennington, arXiv:1207.0186, and direct numerics).
#include <cmath>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "mzv/reduce.hpp"
#include "numeric/eval.hpp"
#include "polylog/hplalg.hpp"
#include "poly/poly.hpp"

using namespace wolfsymb;
using Catch::Approx;

namespace {
Context* C() { return Context::default_context(); }
Expr S(const std::string& text) {
    ReadOptions o;
    o.ctx = C();
    return parse_text(text, "surface", o);
}
bool same(const Expr& a, const Expr& b) { return is_zero(expand(zeta_reduce(sub(a, b)))); }
BallDoubles num(const Expr& e) { return evaluate_arb_doubles(e, 20); }
Expr at(const Expr& e, const std::string& z) { return replace(e, S("z"), S(z)); }
}  // namespace

TEST_CASE("hplalg: shuffle expansion", "[hplalg]") {
    CHECK(same(hpl_shuffle_expand(S("hpl(x, 0)*hpl(x, 0, 1)")), S("2*hpl(x, 0, 0, 1) + hpl(x, 0, 1, 0)")));
    CHECK(same(hpl_shuffle_expand(S("hpl(x, 1, 0)^2")), S("4*hpl(x, 1, 1, 0, 0) + 2*hpl(x, 1, 0, 1, 0)")));
    CHECK(same(hpl_shuffle_expand(S("3*hpl(x, 0)*hpl(y, 1)")), S("3*hpl(x, 0)*hpl(y, 1)")));
}

TEST_CASE("hplalg: regularised values at 1", "[hplalg]") {
    CHECK(same(hpl_at_one({1, 0}), S("-zeta(2)")));
    CHECK(same(hpl_at_one({0, 1, 0}), S("-2*zeta(3)")));
    CHECK(same(hpl_at_one({0, 0, 1}), S("zeta(3)")));
    CHECK(same(hpl_at_one({0, 1, 1}), S("zeta(3)")));
    CHECK(same(hpl_at_one({1, 0, 0}), S("zeta(3)")));
    CHECK(same(hpl_at_one({1, 1, 0}), S("zeta(3)")));
    CHECK(same(hpl_at_one({1}), S("0")));
    CHECK(same(hpl_at_one({0, -1}), S("zeta(2)/2")));  // H(0,-1;x) = -Li2(-x)
}

TEST_CASE("hplalg: argument transformations", "[hplalg]") {
    Expr x = S("x");
    CHECK(same(hpl_transform({1, 0}, x, "1-x"), S("hpl(x, 0, 1) - zeta(2)")));
    CHECK(same(hpl_transform({0, 1}, x, "-x"), S("-hpl(x, 0, -1)")));
    CHECK(same(hpl_transform({0}, x, "(1-x)/(1+x)"), S("-hpl(x, 1) - hpl(x, -1)")));
    // numerically, at x = 3/10, for a weight-3 word with all three letters
    for (auto& w : std::vector<std::vector<int>>{{0, 1, 1}, {1, 0, 1}, {0, 0, 1}}) {
        Expr lhs = call(C()->function("hpl", -1), {S("2/3"), integer(C(), w[0]), integer(C(), w[1]), integer(C(), w[2])}, C());
        auto a = num(lhs), b = num(replace(hpl_transform(w, x, "1-x"), x, S("1/3")));
        CHECK(a.real_d == Approx(b.real_d).epsilon(1e-12));
    }
    // (1 - x)/(1 + x): leading 1s need the tangential base point (1 - y ~ 2x, H(1; 1) -> -log 2)
    for (auto& w : std::vector<std::vector<int>>{{-1, 0, 1}, {1}, {1, 1}, {1, 0, -1}, {1, -1, 1, 0}, {0, 1, -1, 1}}) {
        std::vector<Expr> args{S("7/13")};
        for (int l : w) args.push_back(integer(C(), l));
        auto a = num(call(C()->function("hpl", -1), args, C()));
        auto b = num(replace(hpl_transform(w, x, "(1-x)/(1+x)"), x, S("3/10")));
        CHECK(a.real_d == Approx(b.real_d).epsilon(1e-12));
    }
}

TEST_CASE("hplalg: series at 0", "[hplalg]") {
    Expr x = S("x");
    // H(0,1;x) = Li2(x)
    CHECK(same(hpl_series({0, 1}, x, 4), S("x + x^2/4 + x^3/9 + x^4/16")));
    // H(1,0;x) = log x log(1/(1-x))... check numerically against the head at x = 1/10
    Expr s = hpl_series({1, 0}, x, 30);
    auto a = num(S("hpl(1/10, 1, 0)")), b = num(replace(s, x, S("1/10")));
    CHECK(a.real_d == Approx(b.real_d).epsilon(1e-15));
}

TEST_CASE("hplalg: single-valued HPLs", "[hplalg][svhpl]") {
    Expr z = S("z");
    // DDP (2.31)-style low weights
    CHECK(same(svhpl({1}, z), S("hpl(z, 1) + hpl(conjugate(z), 1)")));
    CHECK(same(svhpl({0, 1}, z), S("hpl(z, 0, 1) + hpl(conjugate(z), 1, 0) + hpl(z, 0)*hpl(conjugate(z), 1)")));
    CHECK(same(svhpl({0, 0, 1, 1}, z),
               S("hpl(z,0,0,1,1) + hpl(conjugate(z),1,1,0,0) + hpl(z,0,0,1)*hpl(conjugate(z),1) + "
                 "hpl(z,0)*hpl(conjugate(z),1,1,0) + hpl(z,0,0)*hpl(conjugate(z),1,1) - 2*zeta(3)*hpl(conjugate(z),1)")));
    // numerical values at z = 1/3 + i/2
    std::string p = "1/3 + I/2";
    struct V { std::vector<int> w; double re, im; };
    for (auto& v : std::vector<V>{{{0}, -1.0185695809945734, 0},
                                  {{1}, 0.36464311358790924, 0},
                                  {{0, 1}, -0.1857071917098966, 1.8138761303316304},
                                  {{0, 0, 1}, 0.9850499298125867, -0.9237795250239733},
                                  {{0, 1, 0}, -1.7809441631775451, 0},
                                  {{0, 0, 1, 1}, -0.6770802367891631, 0.960753611313896}}) {
        auto r = num(at(svhpl(v.w, z), p));
        CHECK(r.real_d == Approx(v.re).margin(1e-12));
        CHECK(r.imag_d == Approx(v.im).margin(1e-12));
    }
    // Bloch-Wigner: L01 - L10 = 4 i D(z)
    auto d = num(at(sub(svhpl({0, 1}, z), svhpl({1, 0}, z)), p));
    CHECK(d.real_d == Approx(0).margin(1e-12));
    CHECK(d.imag_d == Approx(4 * 0.906938065165815).epsilon(1e-12));
    // values at 1: L001(1) = 2 ζ3, L010(1) = -4 ζ3
    CHECK(same(at(svhpl({0, 0, 1}, z), "1"), S("2*zeta(3)")));
    CHECK(same(at(svhpl({0, 1, 0}, z), "1"), S("-4*zeta(3)")));
    // weight 6 (the ζ5 terms of y1 enter):
    // single-valuedness: continuous across the cuts z > 1 and z < 0, where each H jumps
    for (auto& w : std::vector<std::vector<int>>{{0, 1, 0, 0, 1, 1}, {1, 0, 1, 1, 0}})
        for (auto pt : {std::string("2"), std::string("-2")}) {
            Expr L = svhpl(w, z);
            auto up = num(at(L, pt + " + I/10^10")), dn = num(at(L, pt + " - I/10^10"));
            CHECK(up.real_d == Approx(dn.real_d).margin(1e-7));
            CHECK(up.imag_d == Approx(dn.imag_d).margin(1e-7));
        }
}
