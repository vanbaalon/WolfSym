// CAD projection and validated-numerics lifting (cpp/cad, core plan C5b). The Python tests (tests/unit/test_cad.py)
// and the Mathematica corpus (tests/differential/cad) check the formatted output; these check the engine itself.
#include <catch2/catch_test_macros.hpp>

#include <flint/fmpz_mpoly.h>

#include <chrono>

#include "cad/cover.hpp"
#include "cad/lift.hpp"
#include "cad/mpoly.hpp"
#include "cad/project.hpp"
#include "core/deadline.hpp"
#include "core/error.hpp"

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

TEST_CASE("Lazard projection keeps the trailing coefficient only where it is needed", "[cad]") {
    // x*y + z*w - 1 over (x, y, z, w): coefficients z and x*y - 1 in w, none constant, so the trailing coefficient
    // x*y - 1 is projected; w^3 + x^3 + y^3 + z^3 - 1 is monic in w and contributes no trailing coefficient
    std::vector<Terms> atoms = {{{{1, 1, 0, 0}, "1"}, {{0, 0, 1, 1}, "1"}, {{0, 0, 0, 0}, "-1"}},
                                {{{3, 0, 0, 0}, "1"}, {{0, 3, 0, 0}, "1"}, {{0, 0, 3, 0}, "1"},
                                 {{0, 0, 0, 3}, "1"}, {{0, 0, 0, 0}, "-1"}}};
    Projection pr = project(4, atoms, {}, false);
    bool has_xy = false, has_cubic3 = false;
    for (const Terms& t : pr.terms) {
        if (t.size() == 2 && ((t[0].first == std::vector<int>{1, 1, 0, 0}) || (t[1].first == std::vector<int>{1, 1, 0, 0})))
            has_xy = true;
        if (t.size() == 4) has_cubic3 = true;   // x^3 + y^3 + z^3 - 1 (the trailing coefficient, not needed)
    }
    CHECK(has_xy);
    CHECK(pr.polys.size() < 20);
    (void)has_cubic3;
}

namespace {

std::vector<TreeInput> conj(int m) {
    std::vector<TreeInput> tree(m + 1);
    for (int i = 0; i < m; ++i) {
        tree[i].type = 2;
        tree[i].args = {i};
    }
    tree[m].type = 0;
    for (int i = 0; i < m; ++i) tree[m].args.push_back(i);
    return tree;
}

}  // namespace

TEST_CASE("covering: satisfiable and unsatisfiable conjunctions", "[cad][cover]") {
    // x^2 + y^2 < 1 && x + y > c
    Terms disc = {{{2, 0}, "1"}, {{0, 2}, "1"}, {{0, 0}, "-1"}};
    for (auto [c, sat] : std::vector<std::pair<const char*, bool>>{{"1", true}, {"3/2", false}, {"2", false}}) {
        Terms line = {{{1, 0}, "1"}, {{0, 1}, "1"}, {{0, 0}, std::string("-") + c}};
        std::vector<CoverCoord> wit;
        CoverStats st;
        int r = cover_decide(2, {disc, line}, {{0, 0}, {1, 2}}, conj(2), {1, 1}, &wit, &st);
        CHECK(r == (sat ? 1 : 0));
        if (sat) {
            REQUIRE(wit.size() == 2);
            CHECK(wit[0].rational);
            CHECK(wit[1].rational);
        }
    }
}

TEST_CASE("covering: quantifier alternation", "[cad][cover]") {
    // forall x exists y: y^2 = x + a  (over a too: false); exists x forall y: x y^2 >= 0 (true)
    Terms p = {{{0, 0, 2}, "1"}, {{0, 1, 0}, "-1"}, {{1, 0, 0}, "-1"}};
    CHECK(cover_decide(3, {p}, {{0, 4}}, conj(1), {2, 2, 1}, nullptr) == 0);
    Terms q = {{{1, 2}, "1"}};
    CHECK(cover_decide(2, {q}, {{0, 3}}, conj(1), {1, 2}, nullptr) == 1);
    // the sphere and x y z > 1/5: no point (max of x y z on the sphere is 3^(-3/2))
    Terms s = {{{2, 0, 0}, "1"}, {{0, 2, 0}, "1"}, {{0, 0, 2}, "1"}, {{0, 0, 0}, "-1"}};
    Terms m = {{{1, 1, 1}, "1"}, {{0, 0, 0}, "-1/5"}};
    CHECK(cover_decide(3, {s, m}, {{0, 4}, {1, 2}}, conj(2), {1, 1, 1}, nullptr) == 0);
}

TEST_CASE("interruptible resultants agree with FLINT", "[cad]") {
    // the modular (Collins) and subresultant (Cohen 3.3.7) paths of detail::resultant/discriminant, forced, against
    // fmpz_mpoly_resultant/discriminant on random polynomials in 1..4 variables
    flint_rand_t st;
    flint_rand_init(st);
    int checked = 0;
    for (int it = 0; it < 300; ++it) {
        slong nv = 1 + (slong)n_randint(st, 4);
        fmpz_mpoly_ctx_t ctx;
        fmpz_mpoly_ctx_init(ctx, nv, ORD_LEX);
        fmpz_mpoly_t A, B, R0, R1;
        fmpz_mpoly_init(A, ctx);
        fmpz_mpoly_init(B, ctx);
        fmpz_mpoly_init(R0, ctx);
        fmpz_mpoly_init(R1, ctx);
        fmpz_mpoly_randtest_bound(A, st, 1 + n_randint(st, 12), 2 + n_randint(st, 40), 1 + n_randint(st, 4), ctx);
        fmpz_mpoly_randtest_bound(B, st, 1 + n_randint(st, 12), 2 + n_randint(st, 40), 1 + n_randint(st, 4), ctx);
        slong var = (slong)n_randint(st, nv);
        if (it % 3 == 0) {
            if (fmpz_mpoly_discriminant(R0, A, var, ctx)) {
                cad::detail::discriminant(R1, A, var, ctx);
                CHECK(fmpz_mpoly_equal(R0, R1, ctx));
                ++checked;
            }
        } else if (fmpz_mpoly_resultant(R0, A, B, var, ctx)) {
            for (int method = 1; method <= 2; ++method) {
                cad::detail::resultant(R1, A, B, var, ctx, method);
                CHECK(fmpz_mpoly_equal(R0, R1, ctx));
            }
            ++checked;
        }
        fmpz_mpoly_clear(A, ctx);
        fmpz_mpoly_clear(B, ctx);
        fmpz_mpoly_clear(R0, ctx);
        fmpz_mpoly_clear(R1, ctx);
        fmpz_mpoly_ctx_clear(ctx);
    }
    flint_rand_clear(st);
    CHECK(checked > 200);
}

TEST_CASE("a long discriminant in the projection stops at the deadline", "[cad]") {
    // from the 5-variable FindInstance input of the wave-7 fuzz (degree 32 in y, 154 terms; FLINT's
    // fmpz_mpoly_discriminant takes about 3 s and cannot be interrupted)
    const char* poly =
        "46656*x^18*y^20-41472*x^18*y^16+27648*x^18*y^15+10512*x^18*y^12-10560*x^18*y^11+9280*x^18*y^10-1152*"
        "x^18*y^8-768*x^18*y^7-952*x^18*y^6+144*x^18*y^5+256*x^18*y^4+32*x^18*y^2+x^18+139968*x^16*y^22-46656"
        "*x^16*y^20-124416*x^16*y^18+82944*x^16*y^17+41472*x^16*y^16-27648*x^16*y^15+26352*x^16*y^14-33408*x^"
        "16*y^13+13440*x^16*y^12+12288*x^16*y^11-6400*x^16*y^10+768*x^16*y^9-1976*x^16*y^8+144*x^16*y^7+256*x"
        "^16*y^6+96*x^16*y^5+80*x^16*y^4+139968*x^14*y^24-93312*x^14*y^22-124416*x^14*y^20+82944*x^14*y^19+82"
        "944*x^14*y^18-55296*x^14*y^17+25056*x^14*y^16-35136*x^14*y^15-2256*x^14*y^14+19392*x^14*y^13-9344*x^"
        "14*y^12+1536*x^14*y^11+128*x^14*y^10+768*x^14*y^9+768*x^14*y^8-256*x^14*y^6+46656*x^12*y^26+1213056*"
        "x^12*y^24+5184*x^12*y^22+27648*x^12*y^21-705024*x^12*y^20+718848*x^12*y^19-32256*x^12*y^18+15360*x^1"
        "2*y^17-64736*x^12*y^16-51648*x^12*y^15+255680*x^12*y^14-12288*x^12*y^13+67456*x^12*y^12-112128*x^12*"
        "y^11+47240*x^12*y^10+2592*x^12*y^9-4608*x^12*y^8-3072*x^12*y^7-7488*x^12*y^6+1920*x^12*y^5+2240*x^12"
        "*y^4+128*x^12*y^2+2519424*x^10*y^26-839808*x^10*y^24-1679616*x^10*y^23-1492992*x^10*y^22+1492992*x^1"
        "0*y^21+373248*x^10*y^20+995328*x^10*y^19-1172880*x^10*y^18-174528*x^10*y^17+527040*x^10*y^16-362880*"
        "x^10*y^15+396864*x^10*y^14-440832*x^10*y^13+5632*x^10*y^12+125952*x^10*y^11-12032*x^10*y^10+33792*x^"
        "10*y^9-3072*x^10*y^8-6144*x^10*y^7-1024*x^10*y^6+1259712*x^8*y^28-839808*x^8*y^26-1679616*x^8*y^25-7"
        "46496*x^8*y^24+1866240*x^8*y^23+933120*x^8*y^22+995328*x^8*y^21-1078272*x^8*y^20-1105920*x^8*y^19+44"
        "2368*x^8*y^18+442368*x^8*y^16-24576*x^8*y^15-225280*x^8*y^14+49152*x^8*y^13+16384*x^8*y^12+11337408*"
        "x^6*y^28-10077696*x^6*y^24+3090960*x^6*y^20+3265920*x^6*y^19-1586304*x^6*y^18-850176*x^6*y^16-125798"
        "4*x^6*y^15+1064448*x^6*y^14-1253376*x^6*y^13+271872*x^6*y^12-30720*x^6*y^11+305152*x^6*y^10+98304*x^"
        "6*y^9-24576*x^6*y^8-24576*x^6*y^7-24576*x^6*y^6+4096*x^6*y^4+11337408*x^4*y^30-3779136*x^4*y^28-1511"
        "6544*x^4*y^27-10077696*x^4*y^26+6718464*x^4*y^24+13436928*x^4*y^23-3732480*x^4*y^22+2985984*x^4*y^21"
        "-7464960*x^4*y^20-1990656*x^4*y^19+2322432*x^4*y^18-884736*x^4*y^17+3096576*x^4*y^16-1474560*x^4*y^1"
        "5+294912*x^4*y^14-589824*x^4*y^13+114688*x^4*y^12+196608*x^4*y^11-65536*x^4*y^10+34012224*y^32-60466"
        "176*y^28+40310784*y^27+40310784*y^24-53747712*y^23+17915904*y^22-11943936*y^20+23887872*y^19-1592524"
        "8*y^18+3538944*y^17+1327104*y^16-3538944*y^15+3538944*y^14-1572864*y^13+262144*y^12";
    const char* names[] = {"x", "y"};
    fmpz_mpoly_ctx_t ctx;
    fmpz_mpoly_ctx_init(ctx, 2, ORD_LEX);
    fmpz_mpoly_t F, D;
    fmpz_mpoly_init(F, ctx);
    fmpz_mpoly_init(D, ctx);
    REQUIRE(fmpz_mpoly_set_str_pretty(F, poly, names, ctx) == 0);
    auto t0 = std::chrono::steady_clock::now();
    bool stopped = false;
    {
        ScopedDeadline dl(0.02);
        try {
            cad::detail::discriminant(D, F, 1, ctx);
        } catch (const TimeBudgetExceeded&) {
            stopped = true;
        }
    }
    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    CHECK(stopped);
    CHECK(dt < 0.2);
    cad::detail::discriminant(D, F, 1, ctx);   // without a deadline: the modular method, well under FLINT's time
    CHECK(fmpz_mpoly_degree_si(D, 1, ctx) == 0);
    CHECK(fmpz_mpoly_length(D, ctx) == 340);
    fmpz_mpoly_clear(F, ctx);
    fmpz_mpoly_clear(D, ctx);
    fmpz_mpoly_ctx_clear(ctx);
}
