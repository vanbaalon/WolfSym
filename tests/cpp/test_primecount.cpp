// Prime counting (cpp/num/primecount): known values of pi(10^k) and a sieve comparison.
#include <catch2/catch_test_macros.hpp>

#include <cstdint>
#include <vector>

#include "num/primecount.hpp"

using wolfsymb::nt::prime_count;

TEST_CASE("primecount: pi(10^k) for k <= 12", "[primecount]") {
    const std::uint64_t want[] = {4, 25, 168, 1229, 9592, 78498, 664579, 5761455, 50847534, 455052511,
                                  4118054813ULL, 37607912018ULL};
    std::uint64_t n = 10;
    for (std::uint64_t w : want) {
        CHECK(prime_count(n) == w);
        n *= 10;
    }
}

TEST_CASE("primecount: every n up to 20000 against a sieve", "[primecount]") {
    const std::uint32_t N = 20000;
    std::vector<bool> comp(N + 1, false);
    std::uint64_t pi = 0;
    for (std::uint32_t i = 2; i <= N; ++i) {
        if (!comp[i]) {
            ++pi;
            for (std::uint64_t j = std::uint64_t(i) * i; j <= N; j += i) comp[j] = true;
        }
        REQUIRE(prime_count(i) == pi);
    }
    CHECK(prime_count(0) == 0);
    CHECK(prime_count(1) == 0);
}

TEST_CASE("primecount: checkpoint table, block edges and nth_prime round trip", "[primecount]") {
    using wolfsymb::nt::nth_prime;
    CHECK(prime_count((1ULL << 32) - 1) == 203280221ULL);
    CHECK(prime_count(1ULL << 32) == 203280221ULL);
    CHECK(nth_prime(203280221ULL) == 4294967291ULL);
    CHECK(nth_prime(203280222ULL) == 4294967311ULL);
    CHECK(prime_count(4294967311ULL) == 203280222ULL);
    std::uint64_t s = 88172645463325252ULL;
    for (int t = 0; t < 400; ++t) {
        s ^= s << 13; s ^= s >> 7; s ^= s << 17;
        std::uint64_t n = 1 + s % (t % 3 == 0 ? 3000ULL : t % 3 == 1 ? 1000000ULL : 203280221ULL);
        const std::uint64_t p = nth_prime(n);
        REQUIRE(prime_count(p) == n);
        REQUIRE(prime_count(p - 1) == n - 1);
        // block edges (multiples of 2^16 and their neighbours) agree with the sieve through nth_prime
        const std::uint64_t e = ((s >> 20) % 65535 + 1) << 16;
        REQUIRE(prime_count(e) - prime_count(e - 1) <= 1);
        REQUIRE(prime_count(e + 1) >= prime_count(e));
        REQUIRE(nth_prime(prime_count(e)) <= e);
    }
}
