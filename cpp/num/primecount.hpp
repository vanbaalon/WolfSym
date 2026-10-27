// Prime counting pi(n) by the Lucy_Hedgehog sieve over the values floor(n/k): O(n^(3/4)) time, O(sqrt n) memory.
#pragma once
#include <cstdint>

namespace wolfsymb::nt {

// Number of primes <= n. Exact for every n < 2^63 (the run time is about n^(3/4)).
std::uint64_t prime_count(std::uint64_t n);

// The n-th prime (n >= 1): an estimate, pi(estimate) by prime_count, then a segmented sieve to the exact prime.
// Fine up to n about 3*10^11 (p about 10^13).
std::uint64_t nth_prime(std::uint64_t n);

}  // namespace wolfsymb::nt
