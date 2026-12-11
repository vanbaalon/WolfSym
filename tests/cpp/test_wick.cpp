// Fermi-vacuum Wick contractions and canonical relabelling (cpp/manybody/wick, flagship F4).
#include <catch2/catch_test_macros.hpp>

#include "manybody/wick.hpp"

using namespace wolfsymb;
using namespace wolfsymb::manybody;

namespace {

// labels 0 = i, 1 = a (external), 2 = k, 3 = c (pool), 4.. fresh: occupied/virtual alternately
Problem problem(size_t fresh) {
    Problem P;
    P.space = {Space::Occupied, Space::Virtual, Space::Occupied, Space::Virtual};
    P.external = {1, 1, 0, 0};
    for (size_t k = 0; k < fresh; ++k) {
        P.space.push_back(k % 2 ? Space::Virtual : Space::Occupied);
        P.external.push_back(0);
    }
    P.symmetry.resize(1);   // tensor 0: t(a, i), no symmetry
    P.pool[0] = {2};
    P.pool[1] = {3};
    return P;
}

}  // namespace

TEST_CASE("wick: <Φ| i† a  t(c, k) c† k |Φ> = t(a, i)", "[wick]") {
    Problem P = problem(2);   // 4 = k', 5 = c'
    Product pr;
    pr.factors = {{0, {5, 4}}};
    pr.groups = {{{true, 0}, {false, 1}}, {{true, 5}, {false, 4}}};
    Stats st;
    auto terms = vacuum_expectation(P, {pr}, &st);
    REQUIRE(st.contractions == 1);
    REQUIRE(terms.size() == 1);
    CHECK(terms[0].coeff.is_one());
    CHECK(terms[0].factors[0].labels == std::vector<uint32_t>{1, 0});
}

TEST_CASE("wick: no contraction inside a normal-ordered group, and a connectivity condition", "[wick]") {
    Problem P = problem(2);
    Product pr;
    pr.factors = {{0, {5, 4}}};
    pr.groups = {{{true, 5}, {false, 4}}};   // <Φ| {c† k} |Φ> = 0
    CHECK(vacuum_expectation(P, {pr}).empty());
    // <Φ| {i† a} {a† i} |Φ> with a hub that must reach a group that has no operators left: dropped
    Product q;
    q.groups = {{{true, 0}, {false, 1}}, {{true, 5}, {false, 4}}, {}};
    q.hub = 0;
    q.need = {2};
    CHECK(vacuum_expectation(P, {q}).empty());
}

TEST_CASE("wick: renamed summed indices merge; a term equal to minus itself vanishes", "[wick]") {
    Problem P = problem(0);
    P.symmetry = {{}, {{{1, 0}, -1}}};   // tensor 1 antisymmetric
    P.pool[1] = {3, 1};                  // a is now summed too
    P.external = {1, 0, 0, 0};
    std::vector<Term> ts{{Num(1), {{0, {3, 0}}}}, {Num(2), {{0, {1, 0}}}}};
    auto c = canonicalize(P, ts);
    REQUIRE(c.size() == 1);
    CHECK(c[0].coeff == Num(3));
    CHECK(canonicalize(P, {{Num(1), {{1, {3, 3}}}}}).empty());
}
