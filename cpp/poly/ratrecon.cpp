#include "poly/ratrecon.hpp"

#include <flint/ulong_extras.h>

namespace wolfsymb {

bool rational_reconstruct(nmod_poly_t num, nmod_poly_t den, const std::vector<ulong>& xs, const std::vector<ulong>& ys,
                          ulong p) {
    slong N = (slong)xs.size();
    nmod_poly_t P, Mx, r0, r1, t0, t1, q, tmp;
    for (auto* x : {P, Mx, r0, r1, t0, t1, q, tmp}) nmod_poly_init(x, p);
    nmod_poly_interpolate_nmod_vec(P, xs.data(), ys.data(), N);
    nmod_poly_product_roots_nmod_vec(Mx, xs.data(), N);
    // Extended Euclid on (Mx, P): stop when deg r < N/2.
    nmod_poly_set(r0, Mx);
    nmod_poly_set(r1, P);
    nmod_poly_zero(t0);
    nmod_poly_one(t1);
    bool ok = false;
    slong half = N / 2;
    while (true) {
        if (nmod_poly_degree(r1) < half + (N % 2)) {
            ok = true;
            break;
        }
        if (nmod_poly_is_zero(r1)) break;
        nmod_poly_divrem(q, tmp, r0, r1);
        nmod_poly_swap(r0, r1);
        nmod_poly_swap(r1, tmp);
        nmod_poly_mul(tmp, q, t1);
        nmod_poly_sub(tmp, t0, tmp);
        nmod_poly_swap(t0, t1);
        nmod_poly_swap(t1, tmp);
    }
    if (ok && !nmod_poly_is_zero(t1) && nmod_poly_degree(r1) + nmod_poly_degree(t1) < N) {
        // num/den = r1/t1, made coprime and monic in the denominator.
        nmod_poly_gcd(tmp, r1, t1);
        nmod_poly_div(num, r1, tmp);
        nmod_poly_div(den, t1, tmp);
        ulong lc = nmod_poly_lead(den)[0];
        ulong inv = n_invmod(lc, p);
        nmod_poly_scalar_mul_nmod(num, num, inv);
        nmod_poly_scalar_mul_nmod(den, den, inv);
    } else {
        ok = false;
    }
    for (auto* x : {P, Mx, r0, r1, t0, t1, q, tmp}) nmod_poly_clear(x);
    return ok;
}

}  // namespace wolfsymb
