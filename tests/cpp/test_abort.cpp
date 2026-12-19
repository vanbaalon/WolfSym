#include <catch2/catch_test_macros.hpp>
#include <atomic>
#include <thread>
#include "core/abort.hpp"
#include "core/deadline.hpp"
#include "core/error.hpp"
#include "core/pool.hpp"

using namespace wolfsymb;

TEST_CASE("abort is one-shot, scoped, and does not poison subsequent calls", "[abort]") {
    AbortController controller;
    REQUIRE_FALSE(abort_current());
    {
        AbortScope scope(controller);
        REQUIRE_NOTHROW(check_deadline());
        REQUIRE(controller.abort());
        REQUIRE_FALSE(controller.abort());
        REQUIRE_THROWS_AS(check_deadline(), OperationAborted);
        REQUIRE_THROWS_AS(InterruptScope{}, OperationAborted);
    }
    REQUIRE_NOTHROW(check_deadline());
    REQUIRE_NOTHROW(InterruptScope{});
}

TEST_CASE("nested abort scopes preserve the outer token", "[abort]") {
    AbortController outer, inner;
    AbortScope a(outer);
    {
        AbortScope b(inner);
        inner.abort();
        REQUIRE_THROWS_AS(check_abort(), OperationAborted);
    }
    REQUIRE_NOTHROW(check_abort());
    outer.abort();
    REQUIRE_THROWS_AS(check_abort(), OperationAborted);
}

TEST_CASE("abort reaches parallel workers and pool state is restored", "[abort]") {
    AbortController controller;
    std::atomic<int> arrived{0}, stopped{0};
    std::thread control([&] {
        while (arrived.load() < 3) std::this_thread::yield();
        controller.abort();
    });
    {
        AbortScope scope(controller);
        REQUIRE_THROWS_AS(parallel_for(3, [&](int) {
            ++arrived;
            try {
                for (;;) { check_deadline(); std::this_thread::yield(); }
            } catch (const OperationAborted&) { ++stopped; throw; }
        }), OperationAborted);
    }
    control.join();
    REQUIRE(stopped.load() == 3);
    std::atomic<int> reused{0};
    REQUIRE_NOTHROW(parallel_for(3, [&](int) { check_deadline(); ++reused; }));
    REQUIRE(reused.load() == 3);
}

TEST_CASE("targeted abort does not affect an unrelated operation thread", "[abort]") {
    AbortController a, b;
    std::atomic<int> ready{0};
    std::atomic<bool> release{false}, unaffected{false}, aborted{false};
    std::thread one([&] {
        AbortScope scope(a); ++ready;
        while (!release.load()) std::this_thread::yield();
        try { check_abort(); } catch (const OperationAborted&) { aborted = true; }
    });
    std::thread two([&] {
        AbortScope scope(b); ++ready;
        while (!release.load()) std::this_thread::yield();
        try { check_abort(); unaffected = true; } catch (...) {}
    });
    while (ready.load() < 2) std::this_thread::yield();
    a.abort(); release = true;
    one.join(); two.join();
    REQUIRE(aborted.load()); REQUIRE(unaffected.load());
}

TEST_CASE("a host that only answers questions can abort through AbortPollScope", "[abort]") {
    int asked = 0;
    bool stop = false;
    struct Host { int* asked; bool* stop; } host{&asked, &stop};
    {
        AbortPollScope poll([](void* d) { auto* h = static_cast<Host*>(d); ++*h->asked; return *h->stop; }, &host);
        REQUIRE_NOTHROW(check_deadline());
        REQUIRE(asked == 1);
        for (int i = 0; i < 1000; ++i) check_deadline();
        REQUIRE(asked < 1000);  // throttled
        stop = true;
        auto spin = [] { for (;;) check_deadline(); };
        REQUIRE_THROWS_AS(spin(), OperationAborted);
        REQUIRE_THROWS_AS(check_deadline(), OperationAborted);  // at once again after a handler swallowed it
    }
    REQUIRE_NOTHROW(check_deadline());
}
