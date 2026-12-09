// η-series packets (cpp/eta/packet.hpp): eta expansions at u = 0 against Arb evaluation of
// eta itself, Laurent expansions of products/quotients/exp/log, the depth plan, the weight
// filter, the Zhukovsky composition and regularised MZV reduction.
#include <catch2/catch_test_macros.hpp>

#include <cmath>

#include "eta/packet.hpp"
#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "mzv/reduce.hpp"
#include "numeric/eval.hpp"
#include "poly/poly.hpp"

using namespace wolfsymb;

namespace {

// A test never starts a table build (weights above the cached ones fail fast with E_ETA_TABLES).
struct NoBuilds {
    NoBuilds() { set_zeta_table_builds(false); }
    ~NoBuilds() { set_zeta_table_builds(true); }
};

Context* C() { return Context::default_context(); }
Expr S(const std::string& text) {
    ReadOptions o;
    o.ctx = C();
    return parse_text(text, "surface", o);
}
Expr U() { return symbol(C(), "u"); }
Expr T() { return symbol(C(), "T"); }

double absval(const BallDoubles& b) { return std::hypot(b.real_d, b.imag_d); }

// |sum_k c_k u0^k - f(u0)| / max(1, |f(u0)|)
double mismatch(ZetaRing& R, const ZSeries& s, const Expr& f, const Expr& u0) {
    std::vector<Expr> terms;
    for (long k = s.val; k < s.end(); ++k) terms.push_back(mul(R.to_expr(s.at(k)), pow_si(u0, k)));
    Expr approx = add(C(), terms);
    ExprMap<Expr> at{{U(), u0}};
    Expr exact = substitute(f, at);  // u is a symbol
    BallDoubles d = evaluate_arb_doubles(sub(approx, exact), 30);
    BallDoubles v = evaluate_arb_doubles(exact, 30);
    return absval(d) / std::max(1.0, absval(v));
}

}  // namespace

TEST_CASE("eta packets: eta(u + i m) at u = 0 against Arb", "[eta][packet]") {
    NoBuilds guard;
    ZetaRing R(C());
    Expr u0 = S("1/40 + I/97");
    struct Case { EtaWord w; long m; };
    for (Case c : {Case{{2}, 1}, Case{{3, 2}, 1}, Case{{2, 3}, 2}, Case{{1, 2}, 1}, Case{{2}, 0}, Case{{3, 2}, 0},
                   Case{{2, 2}, -1}, Case{{2, 1, 2}, -2}, Case{{1, 3}, 0}, Case{{2, -2}, 1}}) {
        ZSeries s = eta_series(R, c.w, c.m, 12);
        CHECK(s.end() == 13);
        CHECK(zseries::strip(s).val == eta_valuation(c.w, c.m));
        Expr f = eta_call(add(U(), mul(imaginary_unit(C()), integer(C(), c.m))), c.w);
        INFO(print_text(f, "surface"));
        CHECK(mismatch(R, s, f, u0) < 1e-15);
        bool alternating = false;
        for (int x : c.w) alternating |= x < 0;
        if (!alternating) CHECK(mismatch(R, zseries::reduce(R, s), f, u0) < 1e-15);
    }
}

TEST_CASE("eta packets: Laurent expansion of products, quotients, exp and log", "[eta][packet]") {
    NoBuilds guard;
    ZetaRing R(C());
    Expr u0 = S("1/50 - I/83");
    for (const char* text : {"eta(u, 2) * eta(u + I, 3) / u^2", "eta(u - I, 2, 1) * (u + I)^-2 + eta(u + 2*I, 3)",
                             "1 / (1 + u * eta(u + I, 2))", "exp(u * eta(u + I, 3))", "log(1 + u^2 * eta(u, 2))",
                             "(eta(u, 3) * u^3)^-2 * eta(u + I, 1, 2)"}) {
        Expr f = S(text);
        INFO(text);
        ZSeries s = eta_laurent(R, f, U(), 14, -1, false);  // unreduced: Arb evaluates the MZVs directly
        CHECK(s.end() == 15);
        CHECK(mismatch(R, s, f, u0) < 1e-18);  // the truncation error is about |u0|^15 ~ 1e-25
    }
}

TEST_CASE("eta packets: the depth plan asks each factor for what its co-factors' poles need", "[eta][packet]") {
    // [u^2] of eta(u, 2) eta(u + i, 3): eta(u, 2) ~ u^-2 needs u^2, eta(u + i, 3) needs u^4.
    EtaPlan p = eta_depth_plan(S("eta(u, 2) * eta(u + I, 3)"), U(), 2);
    REQUIRE(p.entries.size() == 2);
    CHECK(p.exact);
    CHECK(p.entries[0].word == EtaWord{2});
    CHECK(p.entries[0].shift == 0);
    CHECK(p.entries[0].order == 2);
    CHECK(p.entries[1].word == EtaWord{3});
    CHECK(p.entries[1].order == 4);
    CHECK(p.max_weight_needed == 7);
    // the weight cap: [u^n] of eta(u + i, 3) has weight 3 + n
    EtaPlan q = eta_depth_plan(S("eta(u, 2) * eta(u + I, 3)"), U(), 2, 5);
    CHECK(q.entries[1].order == 2);
    CHECK(q.entries[1].weight_capped);
    // a negative power of a sum containing eta: planned with the estimate, flagged
    CHECK_FALSE(eta_depth_plan(S("1 / (eta(u, 2) + eta(u + I, 2))"), U(), 1).exact);
    // an unknown function of u is an error, never silently ignored
    CHECK_THROWS(eta_depth_plan(S("f(u) * eta(u, 2)"), U(), 1));
    CHECK_THROWS(eta_depth_plan(S("sqrt(u)"), U(), 1));
}

TEST_CASE("eta packets: the weight filter commutes with the products", "[eta][packet]") {
    NoBuilds guard;
    ZetaRing R(C());
    Expr f = S("eta(u, 2) * eta(u + I, 3) * exp(u * eta(u + I, 2))");
    ZSeries full = eta_laurent(R, f, U(), 4);
    ZSeries capped = eta_laurent(R, f, U(), 4, 9);
    ZSeries filtered = zseries::weight_filter(R, full, 9);
    REQUIRE(capped.end() == filtered.end());
    for (long k = filtered.val; k < filtered.end(); ++k) CHECK(capped.at(k) == filtered.at(k));
}

TEST_CASE("eta packets: Zhukovsky composition", "[eta][packet]") {
    ZetaRing R(C());
    // f_0(w) = w^2, f_1 = f_2 = 0: (w + h/w)^2 = w^2 + 2 h + h^2 w^-2
    std::vector<ZSeries> f{zseries::monomial(Num(1), 2, 6), zseries::constant({}, 6), zseries::constant({}, 6)};
    auto g = zseries::zhukovsky(R, f, 2);
    REQUIRE(g.size() == 3);
    CHECK(R.to_expr(g[1].at(0)) == S("2"));
    CHECK(g[1].at(2).empty());
    CHECK(R.to_expr(g[2].at(-2)) == S("1"));
    // f_0(w) = 1/w: (w + h/w)^-1 = 1/w - h/w^3 + h^2/w^5
    std::vector<ZSeries> f2{zseries::monomial(Num(1), -1, 6), zseries::constant({}, 6)};
    auto g2 = zseries::zhukovsky(R, f2, 1);
    CHECK(R.to_expr(g2[1].at(-3)) == S("-1"));
}

TEST_CASE("MZV reduction: stuffle and shuffle regularisation", "[eta][mzv]") {
    CHECK(is_zero(expand(sub(zeta_reduce_regularized(S("mzv(1, 2)"), "stuffle", T()), S("T*pi^2/6 - 2*zeta(3)")))));
    CHECK(is_zero(expand(sub(zeta_reduce_regularized(S("mzv(1, 2)"), "shuffle", T()), S("T*pi^2/6 - 2*zeta(3)")))));
    CHECK(is_zero(expand(sub(zeta_reduce_regularized(S("mzv(1, 1)"), "stuffle", T()), S("T^2/2 - pi^2/12")))));
    CHECK(is_zero(expand(sub(zeta_reduce_regularized(S("mzv(1, 1)"), "shuffle", T()), S("T^2/2")))));
    // the eta convention: stuffle with T = EulerGamma is eta(i, 1, 2) * i^3
    ZetaRing R(C());
    ZSeries s = eta_series(R, {1, 2}, 1, 0);
    Expr viaeta = mul(R.to_expr(zseries::reduce(R, s).at(0)), S("I^3"));
    Expr viareg = zeta_reduce_regularized(S("mzv(1, 2)"), "stuffle", constant(C(), ConstantId::EulerGamma));
    CHECK(is_zero(expand(sub(viaeta, viareg))));
}

TEST_CASE("MZV layer: runtime weight cap and table policy", "[eta][mzv]") {
    int cap = zeta_max_weight();
    CHECK(cap == kMaxZetaWeight);
    set_zeta_max_weight(7);
    bool refused = false;
    try {
        zeta_reduce_word({5, 3});
    } catch (const Error& e) {
        refused = e.code() == "E_ETA_WEIGHT";
    }
    CHECK(refused);
    set_zeta_max_weight(cap);
    CHECK(zeta_tables_cached(9));
    bool found = false;
    for (auto& [k, v] : zeta_stats())
        if (k == "max_weight") found = v == cap;
    CHECK(found);
}

TEST_CASE("eta packets: the self-checks", "[eta][packet]") {
    NoBuilds guard;
    ZetaRing R(C());
    for (auto [w, m] : {std::pair<EtaWord, long>{{3, 2}, 1}, {{2, 1, 2}, 0}, {{1, 2}, 2}, {{2, 3}, -1}}) {
        ZSeries s = zseries::reduce(R, eta_series(R, w, m, 6));
        CHECK(eta_series_check(R, s, w, m, 30) < 1e-25);
        // a wrong coefficient is caught
        ZSeries bad = s;
        ZetaRing::add_to(bad.c.back(), ZetaRing::Poly{{ZetaRing::Mono{}, Num(1, 1000000)}}, Num(1));
        CHECK(eta_series_check(R, bad, w, m, 30) > 1e-12);  // relative to |c_k|
    }
    CHECK(zeta_reduce_check({{5, 3}, {3, 5}, {2, 2, 2, 2}, {4, 3, 3}}, 40) < 1e-35);
}

TEST_CASE("eta packets: non-rational leading coefficients (Bethe-root poles)", "[eta][packet]") {
    NoBuilds guard;
    ZetaRing R(C());
    Expr u0 = S("1/40 + I/97");
    for (const char* text : {"eta(u + I, 2) / (u - sqrt(3))", "eta(u + I, 2, 1) / (u - sqrt(3))^2 / (u + sqrt(2)/3)",
                             "eta(u, 3) / (u * (1 + sqrt(3)) - 2)", "eta(u + I, 2) / (u - g)", "log(sqrt(3) + u * eta(u + I, 2))",
                             "exp(sqrt(2) + u * eta(u + I, 3))", "eta(u + I, 2) / (u - 2^(1/3))"}) {
        INFO(text);
        Expr f = S(text);
        // order 16: the nearest pole (-sqrt(2)/3) is at |u| = 0.47, so the truncation error is ~(0.027/0.47)^17
        ZSeries s = eta_laurent(R, f, U(), 16, -1, false);
        CHECK(s.end() == 17);
        if (std::string(text).find('g') == std::string::npos) CHECK(mismatch(R, s, f, u0) < 1e-18);
    }
    // the exact inverse cancels: (u - sqrt(3)) / (u - sqrt(3)) = 1
    ZSeries one = eta_laurent(R, S("(u - sqrt(3)) / (u - sqrt(3)) * (u + g) / (u + g)"), U(), 4);
    CHECK(R.to_expr(one.at(0)) == S("1"));
    for (long k = 1; k < one.end(); ++k) CHECK(one.at(k).empty());
}
