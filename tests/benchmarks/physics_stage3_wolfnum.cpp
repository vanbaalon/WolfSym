// Optional WolfNum consumer probe, built against its public headers/archive.
// stdin: n, n*n integer A entries, n*n integer B entries. No Python bindings.
#include "limbforge/linalg.hpp"
#ifdef WOLFSYMB_PROBE_FLINT
#include <flint/fmpz_mat.h>
#include <flint/fmpz.h>
#endif
#include <algorithm>
#include <chrono>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace limbforge;
using Clock = std::chrono::steady_clock;
Float<64> encode(long long x) {
    auto magnitude = static_cast<unsigned long long>(x < 0 ? -x : x);
    word words[2] = {word(magnitude), word(magnitude >> 32)};
    return pack<2>(words, 0, x < 0 ? -1 : 1, ok);
}
long long decode(const Float<64>& x) {
    if (x.status) throw std::runtime_error("GPU arithmetic status");
    if (!x.sign) return 0;
    if (x.exponent < 0 || x.exponent > 62) throw std::runtime_error("nonintegral or oversized result");
    auto bits = (static_cast<unsigned long long>(x.limb[1]) << 32) | x.limb[0];
    unsigned shift = 63-x.exponent;
    if (bits & ((1ULL << shift)-1)) throw std::runtime_error("nonintegral result");
    return x.sign * static_cast<long long>(bits >> shift);
}
int main() { try {
    size_t n; if (!(std::cin >> n) || !n || n > 1024) throw std::runtime_error("size outside probe bound");
    std::vector<long long> a(n*n), b(n*n), expected(n*n), actual(n*n);
    for (auto* v : {&a, &b}) for (auto& x : *v) {
        if (!(std::cin >> x) || x < -1000000 || x > 1000000) throw std::runtime_error("input outside exact bound");
    }
    // n * 10^12 < 2^50: every input and exact dot fits a 64-bit significand.
    for (size_t i=0;i<n;++i) for(size_t j=0;j<n;++j) for(size_t k=0;k<n;++k) expected[i*n+j]+=a[i*n+k]*b[k*n+j];
    auto start=Clock::now(); Linalg la;
    double initialization=std::chrono::duration<double>(Clock::now()-start).count();
    auto run=[&] {
        auto t=Clock::now();
        std::vector<Float<64>> A(n*n),B(n*n),C(n*n);
        for(size_t i=0;i<n*n;++i){ A[i]=encode(a[i]);B[i]=encode(b[i]); }
        la.gemm_gpu(64,false,A.data(),B.data(),n,n,n,C.data());
        for(size_t i=0;i<n*n;++i) actual[i]=decode(C[i]);
        return std::chrono::duration<double>(Clock::now()-t).count();
    };
    double first=run();std::vector<double> samples;
    for(int i=0;i<9;++i)samples.push_back(run());
    const auto& r=la.report();
    if(actual!=expected || r.fallback_outputs || r.gpu_outputs+r.trivial_outputs!=n*n) throw std::runtime_error("exactness/placement validation failed");
    auto sorted=samples;std::sort(sorted.begin(),sorted.end());
    std::cout << "{\"device\":\"" << la.device_name() << "\",\"bits\":64,\"n\":" << n
              << ",\"initialization_seconds\":" << initialization << ",\"first_seconds\":" << first
              << ",\"median_seconds\":" << sorted[4] << ",\"gpu_outputs\":" << r.gpu_outputs
              << ",\"fallback_outputs\":" << r.fallback_outputs << ",\"valid\":true,\"samples_seconds\":[";
    for(size_t i=0;i<samples.size();++i)std::cout << (i?",":"") << samples[i];
    std::cout << "]";
#ifdef WOLFSYMB_PROBE_FLINT
    flint_set_num_threads(4);
    auto cpu_run = [&] {
        auto t=Clock::now();
        fmpz_mat_t A,B,C; fmpz_mat_init(A,n,n);fmpz_mat_init(B,n,n);fmpz_mat_init(C,n,n);
        for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j){
            fmpz_set_si(fmpz_mat_entry(A,i,j),a[i*n+j]);fmpz_set_si(fmpz_mat_entry(B,i,j),b[i*n+j]);
        }
        fmpz_mat_mul(C,A,B);
        for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j)actual[i*n+j]=fmpz_get_si(fmpz_mat_entry(C,i,j));
        fmpz_mat_clear(A);fmpz_mat_clear(B);fmpz_mat_clear(C);
        return std::chrono::duration<double>(Clock::now()-t).count();
    };
    cpu_run();std::vector<double> cpu_samples;
    for(int i=0;i<9;++i)cpu_samples.push_back(cpu_run());
    if(actual!=expected)throw std::runtime_error("CPU exactness validation failed");
    auto cpu_sorted=cpu_samples;std::sort(cpu_sorted.begin(),cpu_sorted.end());
    std::cout << ",\"flint_threads\":4,\"flint_median_seconds\":" << cpu_sorted[4] << ",\"flint_samples_seconds\":[";
    for(size_t i=0;i<cpu_samples.size();++i)std::cout << (i?",":"") << cpu_samples[i];
    std::cout << "]";
#endif
    std::cout << "}\n";
    return 0;
} catch(const std::exception& e) { std::cerr << e.what() << '\n';return 1; } }
