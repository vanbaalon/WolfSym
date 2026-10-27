#include "num/primecount.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace wolfsymb::nt {

namespace {

std::uint64_t isqrt(std::uint64_t n) {
    std::uint64_t r = static_cast<std::uint64_t>(std::sqrt(static_cast<double>(n)));
    while (r * r > n) --r;
    while ((r + 1) * (r + 1) <= n) ++r;
    return r;
}

// lo[i] = count of integers in [2, i] not yet sieved; hi[i] = the same for floor(n/i).
template <class T>
std::uint64_t lucy(std::uint64_t n) {
    const T r = static_cast<T>(isqrt(n));
    std::vector<T> lo(r + 2), hi(r + 2);
    for (T i = 1; i <= r; ++i) {
        lo[i] = i - 1;
        hi[i] = static_cast<T>(n / i - 1);
    }
    const T nn = static_cast<T>(n);
    for (T p = 2; p <= r; ++p) {
        if (lo[p] == lo[p - 1]) continue;
        const T pc = lo[p - 1];
        const std::uint64_t p2 = static_cast<std::uint64_t>(p) * p;
        const T end = static_cast<T>(std::min<std::uint64_t>(r, n / p2));
        const T lim = std::min<T>(end, r / p);  // i*p <= r
        T i = 1;
        for (; i <= lim; ++i) hi[i] -= hi[i * p] - pc;
        for (; i <= end; ++i) hi[i] -= lo[static_cast<T>(nn / (static_cast<std::uint64_t>(i) * p))] - pc;
        for (T j = r; j >= p2 && j >= p; --j) lo[j] -= lo[j / p] - pc;
    }
    return hi[1];
}

}  // namespace

std::uint64_t prime_count(std::uint64_t n) {
    if (n < 2) return 0;
    if (n < (1ULL << 32) - 1) return lucy<std::uint32_t>(n);
    return lucy<std::uint64_t>(n);
}

namespace {

std::vector<std::uint32_t> small_primes(std::uint64_t limit) {
    std::vector<bool> comp(limit + 1, false);
    std::vector<std::uint32_t> out;
    for (std::uint64_t i = 2; i <= limit; ++i) {
        if (comp[i]) continue;
        out.push_back(static_cast<std::uint32_t>(i));
        for (std::uint64_t j = i * i; j <= limit; j += i) comp[j] = true;
    }
    return out;
}

// Sieve [lo, hi]: flags[i] is true when lo + i is prime (lo >= 2).
void sieve_segment(std::uint64_t lo, std::uint64_t hi, const std::vector<std::uint32_t>& base, std::vector<char>& flags) {
    flags.assign(hi - lo + 1, 1);
    for (std::uint32_t p : base) {
        const std::uint64_t pp = static_cast<std::uint64_t>(p) * p;
        if (pp > hi) break;
        std::uint64_t start = std::max(pp, (lo + p - 1) / p * p);
        for (std::uint64_t j = start; j <= hi; j += p) flags[j - lo] = 0;
    }
}

}  // namespace

std::uint64_t nth_prime(std::uint64_t n) {
    static const std::uint32_t tiny[] = {0, 2, 3, 5, 7, 11, 13};
    if (n <= 6) return tiny[n];
    const double ln = std::log(static_cast<double>(n)), lln = std::log(ln);
    std::uint64_t x = static_cast<std::uint64_t>(static_cast<double>(n) * (ln + lln - 1.0 + (lln - 2.0) / ln));
    const std::uint64_t c = prime_count(x);  // primes <= x
    const std::uint64_t window = 1ULL << 18;
    const std::vector<std::uint32_t> base = small_primes(isqrt(2 * x + 4 * window) + 2);
    std::vector<char> flags;
    if (c >= n) {  // the (c - n + 1)-th prime counting down from x
        std::uint64_t need = c - n + 1, hi = x;
        while (true) {
            const std::uint64_t lo = hi > window + 2 ? hi - window : 2;
            sieve_segment(lo, hi, base, flags);
            for (std::uint64_t i = hi - lo + 1; i-- > 0;)
                if (flags[i] && --need == 0) return lo + i;
            hi = lo - 1;
        }
    }
    std::uint64_t need = n - c, lo = x + 1;
    while (true) {
        const std::uint64_t hi = lo + window;
        sieve_segment(lo, hi, base, flags);
        for (std::uint64_t i = 0; i <= hi - lo; ++i)
            if (flags[i] && --need == 0) return lo + i;
        lo = hi + 1;
    }
}

}  // namespace wolfsymb::nt
