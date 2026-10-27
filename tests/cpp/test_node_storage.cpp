// Interning without candidate nodes, pooled node storage and the size guard of exact powers (core plan W7-4).
#include <catch2/catch_test_macros.hpp>

#include <atomic>
#include <thread>
#include <vector>

#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "expr/small_vector.hpp"

using namespace wolfsymb;

namespace {
Context* fresh(const char* tag) {
    ContextSettings s;
    s.conventions["node-storage"] = tag;
    return Context::get(s);
}
}  // namespace

TEST_CASE("make_* agree with interning a candidate node", "[ir][storage]") {
    Context* ctx = fresh("identity");
    size_t before = ctx->live_nodes();
    {
        Expr x = symbol(ctx, "x"), y = symbol(ctx, "y");
        const Head* sin = ctx->builtin(Builtin::Sin);
        const Head* f = ctx->function("f", 2);
        REQUIRE(ctx->make_symbol("x", 0) == x);
        REQUIRE(ctx->make_symbol("x", 0) == ctx->intern(std::make_unique<SymbolNode>("x", 0)));
        REQUIRE(ctx->make_pow(x, y) == ctx->intern(std::make_unique<PowNode>(x, y)));
        std::vector<Expr> args{x, y};
        Expr c1 = ctx->make_call(f, args);
        REQUIRE(args.size() == 2);  // the const overload copies
        REQUIRE(c1 == ctx->intern(std::make_unique<CallNode>(f, std::vector<Expr>{x, y})));
        REQUIRE(ctx->make_call(f, std::vector<Expr>{x, y}) == c1);
        REQUIRE(ctx->make_call(sin, std::vector<Expr>{x}) == call(sin, {x}, ctx));
        Expr m = mul(ctx, {integer(ctx, 3), x, y});
        REQUIRE(ctx->make_mul(Num(3), std::vector<Expr>{x, y}) == m);
        REQUIRE(ctx->make_mul(Num(3), as<MulNode>(m).factors) == m);
        Expr a = add(ctx, {integer(ctx, 2), x, mul(integer(ctx, 5), y)});
        auto& an = as<AddNode>(a);
        REQUIRE(ctx->make_add(Num(an.constant), std::vector<Num>(an.coeffs), std::vector<Expr>(an.terms)) == a);
        REQUIRE(ctx->make_constant(ConstantId::Pi) == constant(ctx, ConstantId::Pi));
        REQUIRE(ctx->make_constant(ConstantId::E) == ctx->e_base());
        // the hash of a node built from a key equals the hash of the node built from a candidate
        REQUIRE(ctx->make_pow(y, x).hash() == ctx->intern(std::make_unique<PowNode>(y, x)).hash());
        // braced lists and vectors build the same sums and products
        REQUIRE(add(ctx, {x, y, x}) == add(ctx, std::vector<Expr>{x, y, x}));
        REQUIRE(mul(ctx, {x, y, x}) == mul(ctx, std::vector<Expr>{x, y, x}));
    }
    REQUIRE(ctx->live_nodes() == before);
}

TEST_CASE("node storage is reused and released", "[ir][storage]") {
    Context* ctx = fresh("reuse");
    size_t before = ctx->live_nodes();
    Expr x = symbol(ctx, "x");
    for (int round = 0; round < 3; ++round) {
        std::vector<Expr> keep;
        for (long i = 0; i < 2000; ++i) keep.push_back(pow(add(x, integer(ctx, i)), integer(ctx, i % 7 + 2)));
        for (long i = 0; i < 2000; ++i) REQUIRE(pow(add(x, integer(ctx, i)), integer(ctx, i % 7 + 2)) == keep[i]);
    }
    x = Expr();
    REQUIRE(ctx->live_nodes() == before);
    // deep chains are destroyed iteratively (no stack overflow), and their blocks go back to the pools
    {
        Expr y = symbol(ctx, "y"), e = y;
        const Head* g = ctx->function("g", 1);
        for (int i = 0; i < 200000; ++i) e = call(g, {e}, ctx);
    }
    REQUIRE(ctx->live_nodes() == before);
}

TEST_CASE("interning races safely with destruction across threads", "[ir][storage][threads]") {
    Context* ctx = fresh("threads");
    size_t before = ctx->live_nodes();
    std::atomic<bool> ok = true;
    {
        Expr x = symbol(ctx, "x");
        const Head* sin = ctx->builtin(Builtin::Sin);
        std::vector<std::thread> threads;
        for (int t = 0; t < 8; ++t)
            threads.emplace_back([&, t] {
                for (int j = 0; j < 4000; ++j) {
                    long k = (j * 7 + t) % 61;
                    Expr a = mul(call(sin, {add(x, integer(ctx, k))}, ctx), pow(x, integer(ctx, k % 5 + 2)));
                    Expr b = mul(pow(x, integer(ctx, k % 5 + 2)), call(sin, {add(integer(ctx, k), x)}, ctx));
                    if (a != b) ok = false;
                    Expr d = diff(a, x);
                    if (d.ctx() != ctx) ok = false;
                }
            });
        for (auto& th : threads) th.join();
    }
    REQUIRE(ok.load());
    REQUIRE(ctx->live_nodes() == before);
}

TEST_CASE("small vectors keep order and grow past their inline storage", "[ir][storage]") {
    SmallVector<Expr, 4> v;
    Context* ctx = fresh("smallvec");
    for (long i = 0; i < 20; ++i) v.push_back(integer(ctx, i));
    REQUIRE(v.size() == 20);
    for (long i = 0; i < 20; ++i) REQUIRE(num_of(v[i]).get_si() == i);
    v.pop_back();
    REQUIRE(num_of(v.back()).get_si() == 18);
    long sum = 0;
    for (const Expr& e : v) sum += num_of(e).get_si();
    REQUIRE(sum == 171);
}

TEST_CASE("exact powers too large for memory raise a budget error", "[ir][storage][number]") {
    Context* ctx = fresh("huge-power");
    Expr n6 = integer(ctx, 1000000);
    Expr base = add(pow(integer(ctx, 2), n6), pow(integer(ctx, 3), n6));  // 2^n + 3^n, about 1.6 million bits
    REQUIRE_THROWS_AS(pow(base, n6), ExpansionBudgetExceeded);
    REQUIRE_THROWS_AS(pow(integer(ctx, 2), number(ctx, Num::from_string("1000000000000"))), ExpansionBudgetExceeded);
    REQUIRE_THROWS_AS(pow(number(ctx, Num(3, 7)), number(ctx, Num::from_string("100000000000"))),
                      ExpansionBudgetExceeded);
    REQUIRE_THROWS_AS(pow(number(ctx, Num(1) + Num::imaginary_unit()), number(ctx, Num::from_string("10000000000"))),
                      ExpansionBudgetExceeded);
    // powers of 0, 1, -1 and I stay exact at any size; moderate powers are computed
    Expr big = number(ctx, Num::from_string("1000000000000"));
    REQUIRE(pow(integer(ctx, -1), big) == ctx->one());
    REQUIRE(pow(imaginary_unit(ctx), big) == ctx->one());
    REQUIRE(pow(ctx->one(), big) == ctx->one());
    REQUIRE(pow(ctx->zero(), big) == ctx->zero());
    REQUIRE(fmpz_bits(fmpq_numref(num_of(pow(integer(ctx, 3), integer(ctx, 100000))).re())) == 158497);
}
