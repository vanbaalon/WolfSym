// Python bindings for integer number theory (python/wolfsymb/numbertheory.py): factorisation,
// primality (BPSW, optional proof), next prime, prime counting. Integers cross the boundary as decimal
// strings so that arbitrary sizes work.
#include <flint/fmpz.h>
#include <flint/fmpz_factor.h>
#include <flint/ulong_extras.h>
#include <flint/fmpz_mod.h>

#include <algorithm>
#include <unordered_map>

#include <nanobind/nanobind.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include "core/error.hpp"
#include "num/primecount.hpp"

namespace nb = nanobind;
using namespace wolfsymb;

namespace {

struct Z {
    fmpz_t v;
    explicit Z(const std::string& s) {
        fmpz_init(v);
        if (fmpz_set_str(v, s.c_str(), 10) != 0) {
            fmpz_clear(v);
            throw UnsupportedDomainError("numbertheory: invalid integer");
        }
    }
    Z() { fmpz_init(v); }
    ~Z() { fmpz_clear(v); }
    Z(const Z&) = delete;
    Z& operator=(const Z&) = delete;
    std::string str() const {
        char* c = fmpz_get_str(nullptr, 10, v);
        std::string s(c);
        flint_free(c);
        return s;
    }
};

}  // namespace

void bind_numbertheory(nb::module_& m) {
    // Prime factorisation of n >= 2: (prime, exponent) pairs in increasing prime order.
    m.def("nt_factor", [](const std::string& s) {
        Z n(s);
        if (fmpz_cmp_ui(n.v, 2) < 0) throw UnsupportedDomainError("nt_factor: n must be at least 2");
        std::vector<std::pair<std::string, unsigned long>> out;
        {
            nb::gil_scoped_release rel;
            fmpz_factor_t f;
            fmpz_factor_init(f);
            fmpz_factor(f, n.v);
            for (slong i = 0; i < f->num; i++) {
                Z p;
                fmpz_set(p.v, f->p + i);
                out.emplace_back(p.str(), f->exp[i]);
            }
            fmpz_factor_clear(f);
        }
        return out;
    });
    // (is_prime, proved): below 2^64 the test is deterministic; above, BPSW (no counterexample is known),
    // or with proof=True a proof by FLINT's fmpz_is_prime (n-1 / n+1 / APR-CL style certificates).
    m.def("nt_is_prime", [](const std::string& s, bool proof) {
        Z n(s);
        if (fmpz_cmp_ui(n.v, 2) < 0) return std::make_pair(false, true);
        if (fmpz_abs_fits_ui(n.v)) return std::make_pair((bool)n_is_prime(fmpz_get_ui(n.v)), true);
        nb::gil_scoped_release rel;
        {   // a cheap pre-filter: gcd with the product of the primes below 3000 (n > 2^64 here)
            static const fmpz* primorial = [] {
                static fmpz_t P;
                fmpz_init(P);
                fmpz_one(P);
                for (ulong p = 2; p < 3000; p = n_nextprime(p, 0)) fmpz_mul_ui(P, P, p);
                return (const fmpz*)P;
            }();
            fmpz_t g;
            fmpz_init(g);
            fmpz_gcd(g, n.v, primorial);
            bool has_factor = !fmpz_is_one(g);
            fmpz_clear(g);
            if (has_factor) return std::make_pair(false, true);
        }
        if (!fmpz_is_probabprime_BPSW(n.v)) return std::make_pair(false, true);
        if (proof) return std::make_pair((bool)fmpz_is_prime(n.v), true);
        return std::make_pair(true, false);
    }, nb::arg("n"), nb::arg("proof") = false);
    // a^b mod m for b >= 0, m >= 1, result in 0..m-1.
    m.def("nt_power_mod", [](const std::string& a, const std::string& b, const std::string& mm) {
        Z A(a), B(b), M(mm), r;
        nb::gil_scoped_release rel;
        fmpz_mod_ctx_t ctx;
        fmpz_mod_ctx_init(ctx, M.v);
        fmpz_mod_set_fmpz(A.v, A.v, ctx);
        fmpz_mod_pow_fmpz(r.v, A.v, B.v, ctx);
        fmpz_mod_ctx_clear(ctx);
        return r.str();
    });
    // Sorted divisors of n < 2^63 from its prime factorisation.
    m.def("nt_divisors", [](const std::vector<std::pair<unsigned long, unsigned long>>& f) {
        std::vector<unsigned long> out{1};
        {
            nb::gil_scoped_release rel;
            for (auto& [p, e] : f) {
                size_t sz = out.size();
                unsigned long pk = 1;
                for (unsigned long i = 1; i <= e; ++i) {
                    pk *= p;
                    for (size_t j = 0; j < sz; ++j) out.push_back(out[j] * pk);
                }
            }
            std::sort(out.begin(), out.end());
        }
        return out;
    });
    // Continued fraction of (P + sqrt(N)) / Q for integers with |P|, |Q| < 2^62 and N < 2^100, N - P^2 divisible by Q:
    // (terms, start of the period or -1 when `limit` terms were produced first).
    m.def("nt_cf_quadratic", [](long P0, long Q0, const std::string& Ns, long limit) {
        Z Nz(Ns);
        if (fmpz_bits(Nz.v) > 100) throw UnsupportedDomainError("continued fraction: radicand too large for the fast path");
        __int128 N = 0;
        {
            Z hi, lo;
            fmpz_tdiv_q_2exp(hi.v, Nz.v, 64);
            fmpz_tdiv_r_2exp(lo.v, Nz.v, 64);
            N = ((__int128)fmpz_get_ui(hi.v) << 64) | (__int128)fmpz_get_ui(lo.v);
        }
        __int128 P = P0, Q = Q0;
        // r = floor(sqrt(N))
        __int128 r = (__int128)std::sqrt((long double)N);
        while (r * r > N) --r;
        while ((r + 1) * (r + 1) <= N) ++r;
        struct H { size_t operator()(const std::pair<long, long>& k) const { return std::hash<long>()(k.first) * 1000003u ^ std::hash<long>()(k.second); } };
        std::unordered_map<std::pair<long, long>, long, H> seen;
        std::vector<long> terms;
        long start = -1;
        nb::gil_scoped_release rel;
        while (true) {
            auto key = std::make_pair((long)P, (long)Q);
            auto it = seen.find(key);
            if (it != seen.end()) { start = it->second; break; }
            seen.emplace(key, (long)terms.size());
            // a = floor((P + r) / Q) for Q > 0, floor((-P - r - 1) / (-Q)) for Q < 0 (Python's // on both)
            __int128 num = Q > 0 ? P + r : -P - r - 1, den = Q > 0 ? Q : -Q;
            __int128 a = num / den;
            if (num % den != 0 && num < 0) --a;
            terms.push_back((long)a);
            P = a * Q - P;
            Q = (N - P * P) / Q;
            if (limit >= 0 && (long)terms.size() >= limit) break;
        }
        return std::make_pair(terms, start);
    }, nb::arg("P"), nb::arg("Q"), nb::arg("N"), nb::arg("limit"));
    m.def("nt_next_prime", [](const std::string& s, bool proof) {
        Z n(s), r;
        fmpz_nextprime(r.v, n.v, proof ? 1 : 0);
        return r.str();
    }, nb::arg("n"), nb::arg("proof") = false);
    m.def("nt_prime_pi", [](unsigned long n) {
        if (n > 100000000000000UL) throw UnsupportedDomainError("prime_pi: argument above 10^14 is not supported");
        nb::gil_scoped_release rel;
        return static_cast<unsigned long>(nt::prime_count(n));
    });
    m.def("nt_nth_prime", [](unsigned long n) {
        if (n < 1 || n > 300000000000UL) throw UnsupportedDomainError("prime: index must be in 1..3*10^11");
        nb::gil_scoped_release rel;
        return static_cast<unsigned long>(nt::nth_prime(n));
    });
    nt::prime_count(1 << 20);  // builds the checkpoint table and sieve wheel now (about 0.2 ms) instead of in the first call
}
