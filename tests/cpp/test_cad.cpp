// CAD projection and validated-numerics lifting (cpp/cad, core plan C5b). The Python tests (tests/unit/test_cad.py)
// and the Mathematica corpus (tests/differential/cad) check the formatted output; these check the engine itself.
#include <catch2/catch_test_macros.hpp>

#include "cad/lift.hpp"
#include "cad/project.hpp"

using namespace wolfsymb;
using namespace wolfsymb::cad;

namespace {

// A formula that is a single atom: tree = [atom 0].
Engine make(int n, const std::vector<Terms>& atoms, int op, const std::vector<int>& quant,
            const std::vector<int>& ec = {}) {
    Projection pr = project(n, atoms, ec, true);
    AtomInput a;
    a.sign = pr.atoms[0].first;
    a.factors = pr.atoms[0].second;
    a.op = op;
    TreeInput t;
    t.type = 2;
    t.args = {0};
    return Engine(n, pr.polys, pr.res, {a}, {t}, quant);
}

int true_leaves(const Engine& e, int level) {
    int c = 0;
    for (int i = 0; i < e.size(); ++i)
        if (e.node(i).level == level && e.node(i).truth == 1) ++c;
    return c;
}

}  // namespace

TEST_CASE("projection of the unit circle", "[cad]") {
    // x^2 + y^2 - 1: discriminant in y gives 1 - x^2 = -(x - 1)(x + 1)
    Projection pr = project(2, {{{{2, 0}, "1"}, {{0, 2}, "1"}, {{0, 0}, "-1"}}}, {}, true);
    REQUIRE(pr.polys.size() == 3);
    CHECK(pr.polys[0].level == 2);
    CHECK(pr.polys[1].level == 1);
    CHECK(pr.polys[2].level == 1);
    CHECK(pr.polys[0].disc.has_value());
    CHECK(pr.polys[0].disc->size() == 2);
}

TEST_CASE("disc x^2 + y^2 < 1: one true cell (sector over sector)", "[cad]") {
    Engine e = make(2, {{{{2, 0}, "1"}, {{0, 2}, "1"}, {{0, 0}, "-1"}}}, 0, {0, 0});
    e.build(2);
    CHECK(true_leaves(e, 2) == 1);
    CHECK(e.stat_rational == 6);  // the root stack and five stacks over rational samples
}

TEST_CASE("quantifier elimination: exists x, y with x^2 + y^2 = 1 and x y > 1 is false", "[cad]") {
    // x y - 1 > 0 and x^2 + y^2 - 1 == 0 as a conjunction
    std::vector<Terms> atoms = {{{{2, 0}, "1"}, {{0, 2}, "1"}, {{0, 0}, "-1"}}, {{{1, 1}, "1"}, {{0, 0}, "-1"}}};
    Projection pr = project(2, atoms, {0}, true);
    CHECK(pr.ec >= 0);
    std::vector<AtomInput> as(2);
    as[0].sign = pr.atoms[0].first;
    as[0].factors = pr.atoms[0].second;
    as[0].op = 4;
    as[1].sign = pr.atoms[1].first;
    as[1].factors = pr.atoms[1].second;
    as[1].op = 2;
    std::vector<TreeInput> tree(3);
    tree[0].type = 2;
    tree[0].args = {0};
    tree[1].type = 2;
    tree[1].args = {1};
    tree[2].type = 0;
    tree[2].args = {0, 1};
    Engine e(2, pr.polys, pr.res, as, tree, {1, 1});
    CHECK_FALSE(e.decide_root());
}

TEST_CASE("degenerate stacks over Q(alpha) are exact", "[cad]") {
    // x y z > 1 && x^2 + y^2 + z^2 < 4 (corpus cad13): stacks over the x-roots of x^3 - 4x -+ 2 have double roots
    std::vector<Terms> atoms = {{{{1, 1, 1}, "1"}, {{0, 0, 0}, "-1"}},
                                {{{2, 0, 0}, "1"}, {{0, 2, 0}, "1"}, {{0, 0, 2}, "1"}, {{0, 0, 0}, "-4"}}};
    Projection pr = project(3, atoms, {}, true);
    std::vector<AtomInput> as(2);
    for (int i = 0; i < 2; ++i) {
        as[i].sign = pr.atoms[i].first;
        as[i].factors = pr.atoms[i].second;
    }
    as[0].op = 2;
    as[1].op = 0;
    std::vector<TreeInput> tree(3);
    tree[0].type = 2;
    tree[0].args = {0};
    tree[1].type = 2;
    tree[1].args = {1};
    tree[2].type = 0;
    tree[2].args = {0, 1};
    Engine e(3, pr.polys, pr.res, as, tree, {0, 0, 0});
    e.build(3);
    CHECK(e.stat_exact == 0);   // no fallback to the Python exact path
    CHECK(e.stat_nf > 0);
    CHECK(true_leaves(e, 3) == 4);
}
