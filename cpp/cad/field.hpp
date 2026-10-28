// Exact polynomial arithmetic over Q(alpha) (FLINT nf) for the CAD lifting (lift.cpp) and the coverings
// (cover.cpp): Euclid, Yun's squarefree decomposition (D. Y. Y. Yun, 1976). Internal header.
#pragma once

#include <flint/arb.h>
#include <flint/arb_fmpz_poly.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_vec.h>
#include <flint/nf.h>
#include <flint/nf_elem.h>

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>
#include <vector>

#include "core/deadline.hpp"
#include "core/error.hpp"

namespace wolfsymb::cad::detail {

// Q(alpha) for an algebraic alpha with its (irreducible) minimal polynomial: a field (FLINT nf).
struct F1 {
    nf_t nf;
    struct E {
        nf_elem_t v;
        const nf_struct* K;
        explicit E(const nf_struct* k) : K(k) { nf_elem_init(v, K); }
        E(const E& o) : K(o.K) { nf_elem_init(v, K); nf_elem_set(v, o.v, K); }
        E& operator=(const E& o) { nf_elem_set(v, o.v, K); return *this; }
        ~E() { nf_elem_clear(v, K); }
    };
    explicit F1(const fmpz_poly_t m) {
        fmpq_poly_t q;
        fmpq_poly_init(q);
        fmpq_poly_set_fmpz_poly(q, m);
        nf_init(nf, q);
        fmpq_poly_clear(q);
    }
    ~F1() { nf_clear(nf); }
    F1(const F1&) = delete;
    F1& operator=(const F1&) = delete;
    E zero() const { E r(nf); return r; }
    E one() const { E r(nf); nf_elem_one(r.v, nf); return r; }
    E from_poly(const fmpq_poly_t p) const { E r(nf); nf_elem_set_fmpq_poly(r.v, p, nf); return r; }
    void add(E& r, const E& a, const E& b) const { nf_elem_add(r.v, a.v, b.v, nf); }
    void sub(E& r, const E& a, const E& b) const { nf_elem_sub(r.v, a.v, b.v, nf); }
    void mul(E& r, const E& a, const E& b) const { nf_elem_mul(r.v, a.v, b.v, nf); }
    void mul_si(E& r, const E& a, slong c) const { nf_elem_scalar_mul_si(r.v, a.v, c, nf); }
    void inv(E& r, const E& a) const {
        budget(a);
        nf_elem_inv(r.v, a.v, nf);
    }
    // An inverse (a modular extended gcd) cannot be interrupted: with a deadline set, one whose estimated time
    // (an envelope of measured nf_elem_inv times, 1.5e-11 d^3 bits^1.7 s) exceeds the time left fails at once.
    void budget(const E& a) const {
        check_deadline();
        slong d = fmpq_poly_degree(nf->pol);
        double left = deadline_remaining();
        if (left < 0 || d <= 4) return;
        fmpq_poly_t q;
        fmpq_poly_init(q);
        nf_elem_get_fmpq_poly(q, a.v, nf);
        double bits = (double)FLINT_ABS(_fmpz_vec_max_bits(q->coeffs, q->length)) + (double)fmpz_bits(q->den);
        fmpq_poly_clear(q);
        if (1.5e-11 * (double)d * d * d * std::pow(bits + 64, 1.7) > left)
            throw TimeBudgetExceeded("time budget exceeded (cad: an inverse in a number field of degree " +
                                     std::to_string(d) + ")");
    }
    bool is_zero(const E& a) const { return nf_elem_is_zero(a.v, nf); }
    void ball(arb_t out, const E& a, const arb_t alpha, slong prec) const {
        fmpq_poly_t q;
        fmpq_poly_init(q);
        nf_elem_get_fmpq_poly(q, a.v, nf);
        _arb_fmpz_poly_evaluate_arb(out, q->coeffs, q->length, alpha, prec);
        arb_div_fmpz(out, out, q->den, prec);
        fmpq_poly_clear(q);
    }
};

template <class F> using Pol = std::vector<typename F::E>;

template <class F> int pdeg(const Pol<F>& p) { return (int)p.size() - 1; }

template <class F> void ptrim(const F& K, Pol<F>& p) {
    while (!p.empty() && K.is_zero(p.back())) p.pop_back();
}

// A = Q B + R (the inverse of lc(B) may throw Split in a ring with zero divisors)
template <class F> void pdivrem(const F& K, Pol<F>& Q, Pol<F>& R, const Pol<F>& A, const Pol<F>& B) {
    R = A;
    Q.assign(std::max(0, pdeg<F>(A) - pdeg<F>(B) + 1), K.zero());
    auto inv = K.zero(), c = K.zero(), t = K.zero();
    K.inv(inv, B.back());
    while (pdeg<F>(R) >= pdeg<F>(B)) {
        int sh = pdeg<F>(R) - pdeg<F>(B);
        K.mul(c, R.back(), inv);
        Q[sh] = c;
        for (int i = 0; i + 1 < (int)B.size(); ++i) {
            K.mul(t, c, B[i]);
            K.sub(R[sh + i], R[sh + i], t);
        }
        R.pop_back();
        ptrim(K, R);
    }
}

template <class F> Pol<F> pgcd(const F& K, Pol<F> A, Pol<F> B) {
    Pol<F> Q, R;
    ptrim(K, A);
    ptrim(K, B);
    while (!B.empty()) {
        pdivrem(K, Q, R, A, B);
        A = std::move(B);
        B = std::move(R);
        check_deadline();
    }
    if (!A.empty()) {
        auto inv = K.zero();
        K.inv(inv, A.back());
        for (auto& c : A) K.mul(c, c, inv);
    }
    return A;
}

template <class F> Pol<F> pdiv(const F& K, const Pol<F>& A, const Pol<F>& B) {
    Pol<F> Q, R;
    pdivrem(K, Q, R, A, B);
    return Q;
}

template <class F> Pol<F> pderiv(const F& K, const Pol<F>& f) {
    Pol<F> d;
    for (int i = 1; i < (int)f.size(); ++i) {
        d.push_back(K.zero());
        K.mul_si(d.back(), f[i], i);
    }
    ptrim(K, d);
    return d;
}

// Yun: f = prod g_i^i, g_i squarefree and pairwise coprime (characteristic 0).
template <class F> std::vector<std::pair<Pol<F>, int>> psquarefree(const F& K, const Pol<F>& f) {
    std::vector<std::pair<Pol<F>, int>> out;
    Pol<F> c = pgcd(K, f, pderiv(K, f));
    Pol<F> w = pdiv(K, f, c);
    for (int i = 1; pdeg<F>(w) > 0; ++i) {
        Pol<F> y = pgcd(K, w, c);
        Pol<F> z = pdiv(K, w, y);
        if (pdeg<F>(z) > 0) out.push_back({z, i});
        w = std::move(y);
        c = pdiv(K, c, w);
    }
    return out;
}

}  // namespace wolfsymb::cad::detail
