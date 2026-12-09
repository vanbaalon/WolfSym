// Single-valued MZVs (cpp/mzv/svmzv.hpp) against Brown's values (arXiv:1309.5309; his ζ(a,b) is our zeta(b, a)),
// the ring-homomorphism property, the coaction (direct φ of a word = φ of its reduction), the conversion to
// the single-valued basis, and refusals.
#include <catch2/catch_test_macros.hpp>

#include "core/error.hpp"
#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "mzv/reduce.hpp"
#include "mzv/svmzv.hpp"
#include "poly/poly.hpp"

using namespace wolfsymb;

namespace {
Context* C() { return Context::default_context(); }
Expr S(const std::string& text) {
    ReadOptions o;
    o.ctx = C();
    return parse_text(text, "surface", o);
}
bool same(const Expr& a, const Expr& b) { return is_zero(expand(sub(zeta_reduce(a), zeta_reduce(b)))); }
}  // namespace

TEST_CASE("single-valued MZVs: depth one and Brown's examples", "[mzv][svmzv]") {
    CHECK(same(zeta_sv_value(C(), {3}), S("2 * zeta(3)")));
    CHECK(same(zeta_sv_value(C(), {5}), S("2 * zeta(5)")));
    CHECK(is_zero(zeta_sv_value(C(), {2})));
    CHECK(is_zero(zeta_sv_value(C(), {4})));
    // ζ(3,3) = (ζ(3)^2 - ζ(6))/2: sv = 2 ζ(3)^2 (a ring homomorphism, sv(ζ(2)) = 0)
    CHECK(same(zeta_sv_value(C(), {3, 3}), S("2 * zeta(3)^2")));
    // Brown: ζsv(3,5) = -10 ζ(3) ζ(5)  (our zeta(5, 3))
    CHECK(same(zeta_sv_value(C(), {5, 3}), S("-10 * zeta(3) * zeta(5)")));
    // Brown: ζsv(3,5,3) = 2 ζ(3,5,3) - 2 ζ(3) ζ(3,5) - 10 ζ(3)^2 ζ(5)
    CHECK(same(zeta_sv_value(C(), {3, 5, 3}), S("2 * zeta(3, 5, 3) - 2 * zeta(3) * zeta(5, 3) - 10 * zeta(3)^2 * zeta(5)")));
}

TEST_CASE("single-valued MZVs: the coaction agrees with the reduction", "[mzv][svmzv]") {
    // φ computed from the coaction of the word itself equals φ of its reduction (up to the pure f2 term,
    // a free choice), for words that are not basis elements
    for (ZetaWord w : {ZetaWord{3, 2}, ZetaWord{2, 3}, ZetaWord{4, 3, 2}, ZetaWord{3, 3, 3}, ZetaWord{2, 2, 3, 2},
                       ZetaWord{6, 2, 3}, ZetaWord{3, 5, 2, 1}, ZetaWord{4, 1, 3, 3}}) {
        auto a = zeta_f_alphabet(w, true), b = zeta_f_alphabet(w, false);
        auto strip = [&](std::vector<std::tuple<int, std::vector<int>, Num>> v) {
            std::vector<std::tuple<int, std::vector<int>, Num>> o;
            for (auto& t : v)
                if (!std::get<1>(t).empty()) o.push_back(t);  // drop the pure f2 term
            return o;
        };
        INFO(w.size());
        CHECK(strip(a) == strip(b));
    }
}

TEST_CASE("single-valued MZVs: conversion to and from the single-valued basis", "[mzv][svmzv]") {
    for (const char* text : {"zetaSV(3)", "zetaSV(5, 3)", "zetaSV(3) * zetaSV(5) + 7 * zetaSV(9)", "zetaSV(3, 5, 3) - zetaSV(3)^3 / 2",
                             "zetaSV(3, 3, 5)", "x * zetaSV(7) + zetaSV(3)"}) {
        INFO(text);
        Expr e = S(text);
        Expr expanded = zeta_sv_expand(e);
        Expr back = to_zeta_sv(expanded);
        CHECK(same(zeta_sv_expand(back), expanded));
    }
    CHECK(same(to_zeta_sv(S("2 * zeta(3) * x")), S("x * zetaSV(3)")));
    bool refused = false;
    try { to_zeta_sv(S("zeta(5, 3)")); } catch (const Error& e) { refused = e.code() == "E_NOT_SINGLE_VALUED"; }
    CHECK(refused);
    refused = false;
    try { to_zeta_sv(S("pi^2 * zeta(3)")); } catch (const Error& e) { refused = e.code() == "E_NOT_SINGLE_VALUED"; }
    CHECK(refused);
}


TEST_CASE("motivic MZVs: derivations, coaction, f-alphabet", "[mzv][svmzv]") {
    CHECK(same(zeta_derivative(S("zeta(3) * zeta(5)"), 3), S("zeta(5)")));
    CHECK(same(zeta_derivative(S("zeta(3)^2 * x"), 3), S("2 * x * zeta(3)")));
    CHECK(is_zero(zeta_derivative(S("pi^2 * zeta(3, 3) - zeta(3)^2 * pi^2 / 2"), 5)));
    // Brown: ζ(3,5) (our zeta(5, 3)) has φ = -5 f5 f3 + ...: ∂_5 zeta(5, 3) = -5 zeta(3)
    CHECK(same(zeta_derivative(S("zeta(5, 3)"), 5), S("-5 * zeta(3)")));
    // ∂_r = φ^-1 ∘ (strip a leading f_r) ∘ φ, and φ^-1 φ = id
    for (const char* text : {"zeta(5, 3)", "zeta(3, 5, 3)", "zeta(7, 3) + zeta(3) * zeta(5, 3)", "zeta(4, 3, 2, 2)",
                             "zeta(3, 3, 5)", "y * zeta(9) + zeta(3, 2, 2)"}) {
        INFO(text);
        Expr e = S(text);
        Expr f = zeta_f_alphabet_expr(e);
        CHECK(same(from_f_alphabet(f), e));
        for (int r : {3, 5, 7}) {
            // strip f_r on the left of every word
            std::vector<Expr> parts;
            Expr ef = expand(f);
            std::vector<std::pair<Num, Expr>> terms;
            if (ef.kind() == Kind::Add) {
                auto& a = as<AddNode>(ef);
                for (size_t i = 0; i < a.terms.size(); ++i) terms.push_back({a.coeffs[i], a.terms[i]});
            } else terms.push_back({Num(1), ef});
            for (auto& [c, t] : terms) {
                std::vector<Expr> fs = t.kind() == Kind::Mul ? as<MulNode>(t).factors : std::vector<Expr>{t};
                Num cc = t.kind() == Kind::Mul ? c * as<MulNode>(t).coeff : c;
                std::vector<Expr> keep{number(C(), cc)};
                bool hit = false;
                for (auto& x : fs) {
                    if (x.kind() == Kind::Call && as<CallNode>(x).head->name == "fWord") {
                        auto& args = as<CallNode>(x).args;
                        if (num_of(args[0]).get_si() != r) { hit = false; keep.clear(); break; }
                        std::vector<Expr> rest(args.begin() + 1, args.end());
                        if (!rest.empty()) keep.push_back(call(C()->function("fWord", (int)rest.size()), rest, C()));
                        hit = true;
                    } else keep.push_back(x);
                }
                if (hit) parts.push_back(mul(C(), keep));
            }
            CHECK(same(from_f_alphabet(add(C(), parts)), zeta_derivative(e, r)));
        }
    }
    auto d = zeta_coaction(S("zeta(3) * zeta(5)"), 3);
    REQUIRE(d.size() == 1);
    CHECK(d[0].first == S("zeta(3)"));
    CHECK(same(d[0].second, S("zeta(5)")));
    CHECK(is_single_valued(S("zeta(3)^2 + 4 * zeta(5)")));
    CHECK_FALSE(is_single_valued(S("zeta(5, 3)")));
}
