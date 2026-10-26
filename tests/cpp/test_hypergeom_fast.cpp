// HG6: the fast double-precision path (hypergeom/fast.hpp): routes, the cut convention, statuses, Arb fallback.
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <complex>
#include <vector>

#include "hypergeom/fast.hpp"

using namespace wolfsymb::hypergeom::fast;

namespace {

struct Run {
    std::vector<cd> v;
    std::vector<double> e;
    std::vector<int8_t> s, m;
};

Run run(Kind k, int p, int q, std::vector<cd> par, std::vector<cd> z, Options opt = {}) {
    Run r;
    size_t n = z.size();
    r.v.resize(n);
    r.e.resize(n);
    r.s.resize(n);
    r.m.resize(n);
    eval_batch(k, p, q, par.data(), 1, z.data(), n, opt, r.v.data(), r.e.data(), r.s.data(), r.m.data());
    return r;
}

double rel(cd a, cd b) { return std::abs(a - b) / std::abs(b); }

}  // namespace

TEST_CASE("hypergeometric fast path: 2F1(1,1;2;z) = -log(1-z)/z on every route", "[hypergeom][fast]") {
    std::vector<cd> zs = {cd(0.3, 0.2), cd(-0.8, 0.1), cd(0.95, 0.01), cd(2.0, -0.1), cd(3, 4), cd(0.5, 0.866),
                          cd(-50, 0), cd(1e4, 3)};
    Run r = run(k2F1, 2, 1, {1.0, 1.0, 2.0}, zs);
    for (size_t i = 0; i < zs.size(); ++i) {
        cd exact = -std::log(1.0 - zs[i]) / zs[i];
        CHECK(r.s[i] <= kArb);
        CHECK(rel(r.v[i], exact) < 1e-12);
    }
}

TEST_CASE("hypergeometric fast path: the cut z > 1 is continuous from below", "[hypergeom][fast]") {
    Run r = run(k2F1, 2, 1, {1.0, 1.0, 2.0}, {cd(2.0, 0.0), cd(2.0, -0.0), cd(2.0, -1e-12)});
    cd below = -std::log(cd(-1.0, 1e-300)) / 2.0;  // log(1 - z) with 1 - z = -1 + i0
    CHECK(rel(r.v[0], below) < 1e-13);
    CHECK(rel(r.v[1], below) < 1e-13);
    CHECK(rel(r.v[2], below) < 1e-10);
}

TEST_CASE("hypergeometric fast path: statuses and the Arb fallback", "[hypergeom][fast]") {
    Run pole = run(k2F1, 2, 1, {1.0, 2.0, -2.0}, {cd(0.5), cd(0.0)});
    CHECK(pole.s[0] == kNonfinite);
    CHECK(pole.s[1] == kNonfinite);
    Run gauss = run(k2F1, 2, 1, {0.25, 0.5, 2.0}, {cd(1.0)});
    CHECK(gauss.s[0] == kArb);  // Gauss's sum by Arb
    double g = std::tgamma(2.0) * std::tgamma(1.25) / (std::tgamma(1.75) * std::tgamma(1.5));
    CHECK(rel(gauss.v[0], g) < 1e-12);
    Options flag;
    flag.fallback = 0;
    Run f = run(k2F1, 2, 1, {0.25, 0.5, 2.0}, {cd(1.0)}, flag);
    CHECK(f.s[0] == kInexact);
    Run div = run(kPFQ, 3, 1, {0.5, 0.25, 1.0 / 3, 1.5}, {cd(0.1)});
    CHECK(div.s[0] == kUnsupported);
    Run term = run(kPFQ, 3, 1, {-3.0, 0.25, 1.0 / 3, 1.5}, {cd(7.0)});
    CHECK(term.s[0] == kFast);
    CHECK(term.m[0] == mTerminating);
}

TEST_CASE("hypergeometric fast path: 1F1, U, 0F1 against closed forms", "[hypergeom][fast]") {
    // 1F1(1; 2; z) = (e^z - 1)/z;  U(1/2, 1/2, z) = sqrt(pi) e^z erfc(sqrt z) (real z > 0);  0F1(;1/2; z) = cosh 2 sqrt z
    Run m = run(k1F1, 1, 1, {1.0, 2.0}, {cd(0.5), cd(-30), cd(40, 3), cd(-2, 5)});
    std::vector<cd> zm = {cd(0.5), cd(-30), cd(40, 3), cd(-2, 5)};
    for (size_t i = 0; i < zm.size(); ++i) CHECK(rel(m.v[i], (std::exp(zm[i]) - 1.0) / zm[i]) < 1e-12);
    Run u = run(kU, 1, 1, {0.5, 0.5}, {cd(0.7), cd(30.0)});
    CHECK(rel(u.v[0], std::sqrt(M_PI) * std::exp(0.7) * std::erfc(std::sqrt(0.7))) < 1e-12);
    CHECK(rel(u.v[1], std::sqrt(M_PI) * std::exp(30.0) * std::erfc(std::sqrt(30.0))) < 1e-11);
    Run c = run(k0F1, 0, 1, {0.5}, {cd(2.0), cd(-200.0), cd(150, 40)});
    std::vector<cd> zc = {cd(2.0), cd(-200.0), cd(150, 40)};
    for (size_t i = 0; i < zc.size(); ++i) CHECK(rel(c.v[i], std::cosh(2.0 * std::sqrt(zc[i]))) < 1e-12);
}
