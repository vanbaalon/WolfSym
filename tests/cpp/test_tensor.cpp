// Canonical forms of tensor monomials (cpp/tensor/canon).
#include <catch2/catch_test_macros.hpp>

#include "tensor/canon.hpp"

using namespace wolfsymb::tensor;

namespace {

// Riemann symmetries: R_abcd = -R_bacd = -R_abdc = R_cdab (the full group of order 8).
int riemann_group() {
    static const int id = register_group({{{0, 1, 2, 3}, 1}, {{1, 0, 2, 3}, -1}, {{0, 1, 3, 2}, -1},
                                          {{1, 0, 3, 2}, 1},  {{2, 3, 0, 1}, 1},  {{3, 2, 0, 1}, -1},
                                          {{2, 3, 1, 0}, -1}, {{3, 2, 1, 0}, 1}});
    return id;
}

// A product of Riemann tensors with the given labels (label l used twice is a dummy, first
// occurrence upper), all in one space with a metric; free labels are ranked by their id.
TermInput riemann_term(const std::vector<std::vector<int>>& labels, bool anonymous = false) {
    TermInput in;
    int nl = 0;
    for (const auto& f : labels)
        for (int l : f) nl = std::max(nl, l + 1);
    std::vector<int> seen(nl, 0);
    for (const auto& f : labels) {
        in.head.push_back(0);
        in.group.push_back(riemann_group());
        in.label.push_back(f);
        std::vector<int> up;
        for (int l : f) up.push_back(seen[l]++ == 0);
        in.up.push_back(up);
        in.space.push_back({0, 0, 0, 0});
    }
    for (int l = 0; l < nl; ++l) {
        in.rank.push_back(l);
        in.flip.push_back(1);
    }
    in.anonymous = anonymous;
    return in;
}

std::vector<std::vector<std::array<int, 3>>> slots(const TermResult& r) {
    std::vector<std::vector<std::array<int, 3>>> out;
    for (const auto& p : r.placed) out.push_back(p.slot);
    return out;
}

}  // namespace

TEST_CASE("tensor canonical form: slot symmetries and signs", "[tensor]") {
    // R_abcd and R_bacd (free indices) are the same monomial with opposite signs.
    TermResult r1 = canonical_term(riemann_term({{0, 1, 2, 3}}));
    TermResult r2 = canonical_term(riemann_term({{1, 0, 2, 3}}));
    REQUIRE(r1.sign == -r2.sign);
    REQUIRE(slots(r1) == slots(r2));
    // R^a_acd vanishes (antisymmetric pair contracted).
    REQUIRE(canonical_term(riemann_term({{0, 0, 1, 2}})).sign == 0);
}

TEST_CASE("tensor canonical form: dummies and factor order", "[tensor]") {
    // R_abcd R^abcd = R_abcd R^cdab = R_cdab R^abcd; all dummies numbered from 0.
    TermResult a = canonical_term(riemann_term({{0, 1, 2, 3}, {0, 1, 2, 3}}));
    TermResult b = canonical_term(riemann_term({{0, 1, 2, 3}, {2, 3, 0, 1}}));
    TermResult c = canonical_term(riemann_term({{4, 5, 6, 7}, {6, 7, 4, 5}}));
    REQUIRE(a.sign == 1);
    REQUIRE(b.sign == 1);
    REQUIRE(slots(a) == slots(b));
    REQUIRE(slots(a) == slots(c));
    for (const auto& f : slots(a))
        for (const auto& s : f) REQUIRE(s[0] == 1);
    // R_abcd R^acbd differs from R_abcd R^abcd.
    REQUIRE(slots(canonical_term(riemann_term({{0, 1, 2, 3}, {0, 2, 1, 3}}))) != slots(a));
}

TEST_CASE("tensor canonical form: anonymous labels infer no zero", "[tensor]") {
    // Two open slots of one antisymmetric pair: with distinct labels R_abcd - R_bacd, but as
    // interchangeable labels of a partial contraction the term must not be declared zero.
    TermInput in = riemann_term({{0, 1, 2, 2}}, true);
    in.rank = {0, 0, 1};
    REQUIRE(canonical_term(in).sign != 0);
    in.anonymous = false;
    REQUIRE(canonical_term(in).sign == 0);
}

TEST_CASE("tensor antisymmetrisation sums equal canonical terms", "[tensor]") {
    // Antisymmetrising the first Riemann pair (an antisymmetric pair) over its two slots gives
    // 2 R_abcd: one coset representative, the same term.
    TermInput in = riemann_term({{0, 1, 2, 3}});
    auto out = antisymmetrize(in, {{0, 0}, {0, 1}}, {});
    REQUIRE(out.size() == 1);
    REQUIRE(out[0].first * out[0].second.sign == 2 * canonical_term(in).sign);
    // Antisymmetrising the slots of b and c in R_abcd gives R_abcd - R_acbd: two distinct terms.
    REQUIRE(antisymmetrize(in, {{0, 1}, {0, 2}}, {}).size() == 2);
}
