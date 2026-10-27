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
