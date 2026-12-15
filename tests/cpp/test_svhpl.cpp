// Single-valued HPLs as first-class heads (cpp/polylog/svhpl): expansion, reduction, the S3 maps and conjugation,
// values at 1, expansions at 0, Koba-Nielsen shifts, nested sums and the regularised zeta(n + 2 eps, b).
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "mzv/reduce.hpp"
#include "numeric/eval.hpp"
#include "poly/poly.hpp"
#include "polylog/svhpl.hpp"

using namespace wolfsymb;
using Catch::Approx;

namespace {
Context* C() { return Context::default_context(); }
Expr S(const std::string& text) {
    ReadOptions o;
    o.ctx = C();
    return parse_text(text, "surface", o);
}
bool same(const Expr& a, const Expr& b) {
    Expr d = expand(sub(a, b));
    if (is_zero(d)) return true;
    return is_zero(cancel(together(zeta_reduce(d))));
}
std::vector<SVWord> words(size_t n) {
    std::vector<SVWord> out;
    for (size_t k = 1; k <= n; ++k)
        for (size_t m = 0; m < (1u << k); ++m) {
            SVWord w;
            for (size_t i = 0; i < k; ++i) w.push_back((int)((m >> (k - 1 - i)) & 1));
            out.push_back(w);
        }
    return out;
}
SVLin compose(const SVLin& a, const std::string& kind) {
    SVLin out;
    for (auto& [v, c] : a)
        for (auto& [u, d] : sv_transform_table(v, kind)) {
            auto it = out.find(u);
            Expr t = mul(c, d);
            if (it == out.end()) out.emplace(u, t);
            else it->second = add(it->second, t);
        }
    for (auto it = out.begin(); it != out.end();) it = same(it->second, C()->zero()) ? out.erase(it) : std::next(it);
    return out;
}
bool is_identity(const SVLin& f, const SVWord& w) { return f.size() == 1 && f.count(w) && same(f.at(w), C()->one()); }
BallDoubles num(const Expr& e) { return evaluate_arb_doubles(e, 20); }
}  // namespace

TEST_CASE("svhpl: heads, values and numerics", "[svhpl]") {
    CHECK(is_one(S("svhpl(z)")));
    CHECK(is_zero(S("svhpl(0, 0, 1)")));
    CHECK(same(S("svhpl(1, 0, 0, 1)"), S("2*zeta(3)")));
    CHECK(same(S("svhpl(1, 0, 1, 0)"), S("-4*zeta(3)")));
    CHECK(same(S("svmpl(1, 0, 0, 1)"), S("-2*zeta(3)")));
    CHECK(same(sv_at_one({0, 1, 1}), S("2*zeta(3)")));
    CHECK(same(sv_at_one({0, 0, 1, 1}), C()->zero()));  // weight 4 vanishes
    // Dixon-Duhr-Pennington, z = 1/3 + i/2
    auto v = num(S("svhpl(1/3 + I/2, 0, 0, 1, 1)"));
    CHECK(v.real_d == Approx(-0.6770802367891631).epsilon(1e-14));
    CHECK(v.imag_d == Approx(0.960753611313896).epsilon(1e-14));
    auto g = num(S("svmpl(1/3 + I/2, 0, 1, 0, 1)"));
    CHECK(g.real_d == Approx(-0.2736692539887103).epsilon(1e-14));
    CHECK(g.imag_d == Approx(-2.258357064901294).epsilon(1e-14));
}

TEST_CASE("svhpl: reduction to the L basis", "[svhpl]") {
    Expr z = S("z"), zb = S("conjugate(z)");
    for (auto& w : words(5)) {
        auto f = sv_coefficients(sv_expanded(w, z), z);
        REQUIRE(f.size() == 1);
        CHECK(is_identity(f, w));
    }
    CHECK(same(sv_reduce(S("svhpl(z, 0, 1)*svhpl(z, 1)"), z), S("2*svhpl(z, 0, 1, 1) + svhpl(z, 1, 0, 1)")));
    CHECK(same(sv_reduce(S("svmpl(z, 0, 1)*svmpl(z, 1)"), z, Expr(), "G"), S("2*svmpl(z, 0, 1, 1) + svmpl(z, 1, 0, 1)")));
    CHECK(sv_is_single_valued(S("log(z) + log(conjugate(z))"), z));
    CHECK(!sv_is_single_valued(S("hpl(z, 0, 1)"), z));
    CHECK(!sv_is_single_valued(S("hpl(z, 0, 1) + hpl(conjugate(z), 1, 0)"), z));
    CHECK_THROWS(sv_reduce(S("hpl(z, 0, 1)*sin(z)"), z));
}

TEST_CASE("svhpl: S3 group relations and conjugation", "[svhpl]") {
    for (auto& w : words(6)) {
        CHECK(is_identity(compose(sv_transform_table(w, "conj"), "conj"), w));
        CHECK(is_identity(compose(sv_transform_table(w, "1-z"), "1-z"), w));
        CHECK(is_identity(compose(sv_transform_table(w, "1/z"), "1/z"), w));
        CHECK(is_identity(compose(sv_transform_table(w, "z/(z-1)"), "z/(z-1)"), w));
        CHECK(is_identity(compose(sv_transform_table(w, "1-1/z"), "1/(1-z)"), w));
    }
    // to weight 3 conjugation is word reversal; zeta corrections from weight 4
    CHECK(is_identity(sv_transform_table({0, 0, 1}, "conj"), {1, 0, 0}));
    auto c = sv_transform_table({0, 0, 1, 1}, "conj");
    CHECK(same(c.at({1, 1, 0, 0}), C()->one()));
    CHECK(same(c.at({1}), S("-2*zeta(3)")));
}

TEST_CASE("svhpl: maps agree numerically", "[svhpl]") {
    Expr z = S("z"), pt = S("31/100 + 47/100*I");
    std::vector<std::pair<std::string, std::string>> maps{{"1-z", "1 - z"}, {"1/z", "1/z"}, {"z/(z-1)", "z/(z - 1)"},
                                                          {"1-1/z", "1 - 1/z"}, {"1/(1-z)", "1/(1 - z)"},
                                                          {"conj", "conjugate(z)"}};
    for (auto w : std::vector<SVWord>{{0, 1, 1, 0, 1}, {1, 0, 0, 1, 1, 0}, {0, 0, 1, 0, 1, 1, 1}}) {
        std::string ws;
        for (int l : w) ws += ", " + std::to_string(l);
        for (auto& [k, f] : maps) {
            auto a = num(replace(S("svhpl(" + f + ws + ")"), z, pt));
            auto b = num(replace(sv_transform(w, z, k), z, pt));
            CHECK(a.real_d == Approx(b.real_d).margin(1e-14));
            CHECK(a.imag_d == Approx(b.imag_d).margin(1e-14));
        }
    }
    // rewrite of heads of the six maps and conjugates
    CHECK(same(sv_rewrite(S("svmpl(1/z, 1)"), z), S("svmpl(z, 1) - svmpl(z, 0)")));
    CHECK(same(sv_rewrite(S("svhpl(1 - conjugate(z), 0, 1)"), z), S("svhpl(z, 0, 1)")));
}

TEST_CASE("svhpl: expansions at 0, diagonal, derivatives", "[svhpl]") {
    Expr z = S("z"), L = S("L"), n = S("n");
    CHECK(same(sv_series({0, 1}, z, "0", L), S("hpl(z, 0, 1) - hpl(conjugate(z), 0, 1) - L*log(1 - conjugate(z))")));
    Expr zz = S("1/50 + 3/100*I");
    for (auto w : std::vector<SVWord>{{0, 1, 1, 0}, {1, 0, 0, 1, 0}, {0, 0, 1, 1, 0, 1}}) {
        Expr ser = replace(replace(sv_series(w, z, "0", L), L, S("log(z*conjugate(z))")), z, zz);
        std::string ws;
        for (int l : w) ws += ", " + std::to_string(l);
        auto a = num(ser), b = num(S("svhpl(1/50 + 3/100*I" + ws + ")"));
        CHECK(a.real_d == Approx(b.real_d).margin(1e-14));
        CHECK(a.imag_d == Approx(b.imag_d).margin(1e-14));
    }
    CHECK(same(sv_diagonal({0, 0, 1, 1}, n, L, "G"), S("1/n^4")));
    CHECK(same(sv_dz(S("svhpl(z, 0, 1, 1)"), z), S("svhpl(z, 1, 1)/z")));
    CHECK(same(sv_dzbar(S("svhpl(z, 0, 0, 1, 1)"), z), S("(svhpl(z, 0, 0, 1) - 2*zeta(3))/(1 - conjugate(z))")));
}

TEST_CASE("svhpl: Koba-Nielsen integration by parts", "[svhpl]") {
    Expr z = S("z"), s = S("s"), t = S("t");
    CHECK(same(kn_shift(S("1"), z, s, t, "z"), S("s^2/(s + t)^2")));
    CHECK(same(kn_shift(S("svhpl(z, 0)"), z, s, t, "z"), S("s^2/(s + t)^2*svhpl(z, 0) + 2*s*t/(s + t)^3")));
    CHECK(same(kn_shift(S("svhpl(z, 1)"), z, s, t, "1-z"), S("t^2/(s + t)^2*svhpl(z, 1) - 2*s*t/(s + t)^3")));
    CHECK(same(kn_crossing(S("svhpl(z, 0)"), z, s, t, "su"), S("-s^2/(s + t)^2*svhpl(z, 0) - 2*s*t/(s + t)^3")));
    CHECK(same(kn_symmetrize(S("svhpl(z, 0, 1)"), z), S("(svhpl(z, 0, 1) + svhpl(z, 1, 0))/2")));
}

TEST_CASE("svhpl: nested sums and regularised zeta values", "[svhpl]") {
    Expr n = S("n"), eps = S("eps");
    CHECK(same(S("zSum(5, 1, 2)"), S("37/24")));
    CHECK(is_zero(S("zSum(0, 3)")));
    CHECK(same(hpl_coefficient({0, 1, 1}, n), S("zSum(n - 1, 1)/n^2")));
    CHECK(same(zsum_stuffle(S("zSum(n, 1)*zSum(n, 2)")), S("zSum(n, 1, 2) + zSum(n, 2, 1) + zSum(n, 3)")));
    CHECK(same(zeta_reg(1, {2}, eps), S("pi^2/(12*eps) + pi^2*EulerGamma/6 - 2*zeta(3)")));
    CHECK(same(zeta_reg(0, {2}, eps), S("-1/(2*eps) - 1 - EulerGamma - pi^2/12")));
    CHECK(same(zeta_reg(-1, {1}, eps), S("-1/(24*eps) + 3/8 - EulerGamma/12")));
    CHECK(same(zeta_reg(1, {1, 2}, eps), S("pi^2/(24*eps^2) + (pi^2*EulerGamma/12 - zeta(3))/eps - 2*EulerGamma*zeta(3) + "
                                           "pi^2*EulerGamma^2/12 + 7*pi^4/360")));
    CHECK(sv_canonical_word({1, 1, 0}) == SVWord{0, 0, 1});
}

TEST_CASE("svhpl: Mathematica forms", "[svhpl]") {
    ReadOptions o;
    o.ctx = C();
    CHECK(to_mathematica(S("svhpl(z, 0, 1)")) == "SVHPL[{0, 1}, z]");
    CHECK(to_mathematica(S("svmpl(z, 1)")) == "SVG[{1}, z]");
    CHECK(from_mathematica("SVHPL[{0, 1}, z] + ZSum[{1, 2}, n]", o) == S("svhpl(z, 0, 1) + zSum(n, 1, 2)"));
    CHECK(from_mathematica("a \\[TensorProduct] b", o) == from_mathematica("TensorProduct[a, b]", o));
    CHECK(from_mathematica("c*a \xEF\x8F\x9A b", o) == from_mathematica("c*TensorProduct[a, b]", o));
}
