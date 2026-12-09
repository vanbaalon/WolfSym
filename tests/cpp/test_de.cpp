// Differential equations for Feynman integrals (cpp/de): gauge transformations, singular points, ε-factorisation by
// a constant gauge, and canonical solutions in Goncharov polylogarithms (examples of Henn, arXiv:1304.1806, 1412.2296).
#include <catch2/catch_test_macros.hpp>

#include "de/de.hpp"
#include "expr/expr.hpp"
#include "expr/ops.hpp"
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
de::Mat M(std::vector<std::vector<std::string>> rows) {
    de::Mat m;
    for (auto& r : rows) {
        std::vector<Expr> v;
        for (auto& e : r) v.push_back(S(e));
        m.push_back(v);
    }
    return m;
}
Expr X() { return S("x"); }
Expr E() { return S("eps"); }
// the one-loop massless box in ε-form: ∂_x g = ε (a/x + b/(1 + x)) g
de::Mat box() {
    return M({{"-eps/x", "0", "0"}, {"0", "0", "0"}, {"-2*eps/x + 2*eps/(1 + x)", "2*eps/(1 + x)", "-eps/x + eps/(1 + x)"}});
}
}  // namespace

TEST_CASE("de: gauge transformation removes a spurious pole", "[de]") {
    // Henn's lectures / Fuchsia henn_324
    auto A = M({{"eps/x", "0"}, {"-1/x^2", "eps/(x + 1)"}});
    auto T = M({{"1", "0"}, {"1/((1 - eps)*x)", "1/(1 - eps)"}});
    auto B = de::gauge_transform(A, T, X());
    auto expect = M({{"eps/x", "0"}, {"eps/x - eps/(x + 1)", "eps/(x + 1)"}});
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) CHECK(same(B[i][j], expect[i][j]));
    CHECK_FALSE(de::is_fuchsian(A, X()));
    CHECK(de::is_fuchsian(B, X()));
    CHECK(de::is_epsilon_form(B, E()));
}

TEST_CASE("de: singular points of the one-loop box", "[de]") {
    auto sps = de::singular_points(box(), X());
    REQUIRE(sps.size() == 3);  // 0, -1, infinity
    for (auto& sp : sps) CHECK(sp.rank == 0);
    CHECK(de::is_epsilon_form(box(), E()));
}

TEST_CASE("de: ε-factorisation by a constant gauge", "[de]") {
    // A = T S T^-1 with the box S and a constant T(ε)
    auto T = M({{"1", "eps", "0"}, {"0", "1 + eps", "0"}, {"1", "0", "2"}});
    auto Tinv = de::gauge_transform(box(), T, X());  // T^-1 S T (T constant)
    REQUIRE_FALSE(de::is_epsilon_form(Tinv, E()));
    auto Xg = de::epsilon_factor(Tinv, X(), E());
    auto back = de::gauge_transform(Tinv, Xg, X());
    CHECK(de::is_epsilon_form(back, E()));
}

TEST_CASE("de: canonical solutions in G-functions", "[de]") {
    // ∂_x I = ε/(x - 1) I, I(0) = 1: I = (1 - x)^ε = Σ ε^k log^k(1 - x)/k! = Σ ε^k G(1, ..., 1; x)
    auto sol = de::solve_canonical(M({{"eps/(x - 1)"}}), X(), E(), M({{"1"}, {"0"}, {"0"}}), 2);
    CHECK(same(sol[0], S("1 + eps*mpl(x, 1) + eps^2*mpl(x, 1, 1)")));
    // the box: the solution satisfies the differential equation order by order
    auto A = box();
    auto I = de::solve_canonical(A, X(), E(), M({{"1", "1", "1"}, {"0", "2", "0"}, {"1", "0", "0"}, {"0", "0", "3"}}), 3);
    for (int r = 0; r < 3; ++r) {
        std::vector<Expr> parts{diff(I[(size_t)r], X())};
        for (int c = 0; c < 3; ++c) parts.push_back(neg(mul(A[(size_t)r][(size_t)c], I[(size_t)c])));
        Expr res = expand(add(C(), parts));
        // only the truncation remainder at ε^4 is left: orders 0..3 cancel exactly
        long lowest = 99;
        for (auto& [ex, co] : coefficients(res, {E()}))
            if (!is_zero(together(co))) lowest = std::min(lowest, ex[0]);
        CHECK(lowest >= 4);  // (99: the component is constant and its residual vanishes)
    }
}


namespace {
bool same_mat(const de::Mat& a, const de::Mat& b) {
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < a.size(); ++j)
            if (!same(a[i][j], b[i][j])) return false;
    return true;
}
}  // namespace

TEST_CASE("de: balances make a system Fuchsian and normalised", "[de][balance]") {
    // Henn's spurious-pole example: rank 1 at x = 0
    auto A = M({{"eps/x", "0"}, {"-1/x^2", "eps/(x + 1)"}});
    auto [F, T] = de::fuchsify(A, X());
    CHECK(de::is_fuchsian(F, X()));
    CHECK(same_mat(de::gauge_transform(A, T, X()), F));
    auto [E2, T2] = de::epsilon_form(A, X(), E());
    CHECK(de::is_epsilon_form(E2, E()));
    CHECK(same_mat(de::gauge_transform(A, T2, X()), E2));
    // a scalar equation with eigenvalues 1 + eps at 0 and -1 - eps at 1
    auto s = M({{"(1 + eps)/x - (1 + eps)/(x - 1)"}});
    auto [N, Tn] = de::normalize(s, X(), E());
    CHECK(same(N[0][0], S("eps/x - eps/(x - 1)")));
    CHECK(same_mat(de::gauge_transform(s, Tn, X()), N));
    // irregular: exp(-1/x)
    CHECK_THROWS(de::fuchsify(M({{"1/x^2"}}), X()));
}

TEST_CASE("de: epsilon_form recovers the disguised one-loop box", "[de][balance]") {
    auto G = M({{"1", "0", "0"}, {"1/x", "1", "0"}, {"0", "x/(1 + x)", "x"}});
    auto A = de::gauge_transform(box(), G, X());
    CHECK_FALSE(de::is_fuchsian(A, X()));
    auto [E3, T] = de::epsilon_form(A, X(), E());
    CHECK(de::is_epsilon_form(E3, E()));
    CHECK(de::is_fuchsian(E3, X()));
    CHECK(same_mat(de::gauge_transform(A, T, X()), E3));
}

TEST_CASE("de: epsilon_form through double poles and a spurious singular point", "[de][balance]") {
    auto G = M({{"x", "0", "0"}, {"1/(x + 1)^2", "1", "0"}, {"0", "1/x^2", "1/(x - 3)"}});
    auto A = de::gauge_transform(box(), G, X());
    CHECK_FALSE(de::is_fuchsian(A, X()));
    auto [E3, T] = de::epsilon_form(A, X(), E());
    CHECK(de::is_epsilon_form(E3, E()));
    CHECK(de::is_fuchsian(E3, X()));
    CHECK(same_mat(de::gauge_transform(A, T, X()), E3));
}

TEST_CASE("de: block-triangular reduction", "[de][balance]") {
    // components scrambled: 2 depends on 0, 0 on nothing, 1 on 0 and 2
    auto A0 = M({{"eps/x", "0", "0"}, {"1/x^2", "eps/(x - 1)", "1/(x*(x - 1))"}, {"1/x", "0", "2*eps/(x + 1)"}});
    auto [P, sizes] = de::block_triangular(A0);
    CHECK(sizes == std::vector<size_t>{1, 1, 1});
    auto B = de::gauge_transform(A0, P, X());
    CHECK(is_zero(B[0][1]));
    CHECK(is_zero(B[0][2]));
    CHECK(is_zero(B[1][2]));
    // an ε-form system: the box and a coupled 1x1 block, disguised by an x-dependent block-lower gauge (double
    // poles, ε^0 couplings, shifted eigenvalues)
    auto A = M({{"-eps/x", "0", "0", "0"},
                {"0", "0", "0", "0"},
                {"-2*eps/x + 2*eps/(1 + x)", "2*eps/(1 + x)", "-eps/x + eps/(1 + x)", "0"},
                {"eps/(x - 2)", "eps/x - eps/(x - 2)", "3*eps/x", "eps/(x - 2)"}});
    auto G = M({{"1", "0", "0", "0"}, {"0", "x", "0", "0"}, {"1/x", "0", "1", "0"}, {"0", "1/(x + 1)^2", "0", "1/(x - 2)"}});
    auto A2 = de::gauge_transform(A, G, X());
    auto [E4, T] = de::epsilon_form(A2, X(), E());
    CHECK(de::is_epsilon_form(E4, E()));
    CHECK(de::is_fuchsian(E4, X()));
    CHECK(same_mat(de::gauge_transform(A2, T, X()), E4));
}

TEST_CASE("de: certified transport", "[de][transport]") {
    // dI/dx = [[0, 0], [1/x, 0]] I: T(1 -> 3) = [[1, 0], [log 3, 1]]
    auto T = de::transport({M({{"0", "0"}, {"1/x", "0"}})}, {X()}, {{S("1")}, {S("3")}}, {}, 25);
    REQUIRE(T.rows == 2);
    CHECK(T.display[2].rfind("[1.098612288668109691395245", 0) == 0);
    // x^eps with eps = 1/3, around the pole at 0 through the upper half plane: 1 -> I -> -1 gives e^(i pi/3)
    auto U = de::transport({M({{"(1/3)/x"}})}, {X()}, {{S("1")}, {S("I")}, {S("-1")}}, {}, 20);
    CHECK(U.display[0].rfind("[0.5000000000000000000", 0) == 0);
    CHECK(U.display[0].find("0.8660254037844386467") != std::string::npos);
    // two variables: d/dx = a/x, d/dy = b/y (I = x^a y^b), a = 1/2, b = 1
    auto V = de::transport({M({{"(1/2)/x"}}), M({{"1/y"}})}, {X(), S("y")}, {{S("1"), S("1")}, {S("4"), S("3")}},
                           {{S("2")}}, 20);
    CHECK(V.display[0].rfind("[12.000000000000000000", 0) == 0);
    // parameters must be numeric
    CHECK_THROWS(de::transport({M({{"eps/x"}})}, {X()}, {{S("1")}, {S("2")}}, {}, 20));
}
