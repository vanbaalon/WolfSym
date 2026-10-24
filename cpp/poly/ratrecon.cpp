#include "poly/ratrecon.hpp"

#include <flint/nmod.h>
#include <flint/nmod_vec.h>
#include <flint/ulong_extras.h>

namespace wolfsymb {

namespace {

// Extended Euclid on (Mx, P), stopped at deg r < N/2: num/den = r/t, coprime, den monic.
bool euclid_reconstruct(nmod_poly_t num, nmod_poly_t den, const nmod_poly_t Mx, const nmod_poly_t P, slong N, ulong p);

}  // namespace

InterpPoints::InterpPoints(const ulong* xs, slong n, ulong p) : n_(n), xs_(xs, xs + n), w_(n), qt_((size_t)n * n) {
    nmod_init(&mod_, p);
    nmod_poly_init(M_, p);
    nmod_poly_product_roots_nmod_vec(M_, xs, n);
    // Q_i = M / (x - x_i) by synthetic division; w_i = 1 / Q_i(x_i).
    std::vector<ulong> q(n);
    for (slong i = 0; i < n; ++i) {
        ulong carry = 0;
        for (slong k = n; k >= 1; --k) {  // M = sum m_k x^k, deg M = n
            carry = nmod_add(M_->coeffs[k], nmod_mul(carry, xs[i], mod_), mod_);
            q[k - 1] = carry;
        }
        ulong v = 0;
        for (slong k = n - 1; k >= 0; --k) v = nmod_add(nmod_mul(v, xs[i], mod_), q[k], mod_);
        w_[i] = n_invmod(v, p);
        for (slong k = 0; k < n; ++k) qt_[(size_t)k * n + i] = q[k];
    }
}

InterpPoints::~InterpPoints() { nmod_poly_clear(M_); }

void InterpPoints::interpolate(nmod_poly_t out, const ulong* ys) const {
    std::vector<ulong> yw(n_);
    for (slong i = 0; i < n_; ++i) yw[i] = nmod_mul(ys[i], w_[i], mod_);
    dot_params_t params = _nmod_vec_dot_params(n_, mod_);
    nmod_poly_fit_length(out, n_);
    for (slong k = 0; k < n_; ++k) out->coeffs[k] = _nmod_vec_dot(qt_.data() + (size_t)k * n_, yw.data(), n_, mod_, params);
    out->length = n_;
    _nmod_poly_normalise(out);
}

bool rational_reconstruct(nmod_poly_t num, nmod_poly_t den, const InterpPoints& pts, const ulong* ys) {
    nmod_poly_t P;
    nmod_poly_init(P, pts.modulus());
    pts.interpolate(P, ys);
    bool ok = euclid_reconstruct(num, den, pts.product(), P, pts.size(), pts.modulus());
    nmod_poly_clear(P);
    return ok;
}

bool rational_reconstruct(nmod_poly_t num, nmod_poly_t den, const std::vector<ulong>& xs, const std::vector<ulong>& ys,
                          ulong p) {
    slong N = (slong)xs.size();
    nmod_poly_t P, Mx;
    nmod_poly_init(P, p);
    nmod_poly_init(Mx, p);
    nmod_poly_interpolate_nmod_vec(P, xs.data(), ys.data(), N);
    nmod_poly_product_roots_nmod_vec(Mx, xs.data(), N);
    bool ok = euclid_reconstruct(num, den, Mx, P, N, p);
    nmod_poly_clear(P);
    nmod_poly_clear(Mx);
    return ok;
}

namespace {

bool euclid_reconstruct(nmod_poly_t num, nmod_poly_t den, const nmod_poly_t Mx, const nmod_poly_t P, slong N, ulong p) {
    nmod_poly_t r0, r1, t0, t1, q, tmp;
    for (auto* x : {r0, r1, t0, t1, q, tmp}) nmod_poly_init(x, p);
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
    for (auto* x : {r0, r1, t0, t1, q, tmp}) nmod_poly_clear(x);
    return ok;
}

}  // namespace

}  // namespace wolfsymb
