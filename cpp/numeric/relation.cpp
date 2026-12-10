#include "numeric/relation.hpp"
#include "core/scope_exit.hpp"
#include "core/deadline.hpp"

#include <cmath>

#include <flint/acb.h>
#include <flint/fmpz.h>
#include <flint/fmpz_lll.h>
#include <flint/fmpq.h>
#include <flint/fmpz_mat.h>
#include <flint/nmod_mat.h>
#include <flint/ulong_extras.h>

#include <vector>

#include "numeric/eval.hpp"

namespace wolfsymb {

namespace {

struct Balls {
    std::vector<acb_struct> v;
    explicit Balls(size_t n) : v(n) {
        for (auto& x : v) acb_init(&x);
    }
    ~Balls() {
        for (auto& x : v) acb_clear(&x);
    }
};

// round(2^bits * x) for the midpoint of x.
void scaled_round(fmpz_t out, const arb_t x, slong bits) {
    arf_t t;
    arf_init(t);
    arf_mul_2exp_si(t, arb_midref(x), bits);
    arf_get_fmpz(out, t, ARF_RND_NEAR);
    arf_clear(t);
}

}  // namespace

IntegerRelation find_integer_relation(const std::vector<Expr>& values, long digits, const Expr& max_coeff) {
    const size_t n = values.size();
    if (n < 2) throw UnsupportedDomainError("find_integer_relation: needs at least two values");
    if (!is_integer_number(max_coeff) || !num_of(max_coeff).is_positive_real())
        throw UnsupportedDomainError("find_integer_relation: max_coeff must be a positive integer");
    const fmpz* bound = fmpq_numref(num_of(max_coeff).re());
    IntegerRelation out;
    out.digits = digits;
    out.check_digits = digits + std::max(30L, digits / 2);
    Balls x(n);
    bool complex = false;
    for (size_t i = 0; i < n; ++i) {
        evaluate_acb(&x.v[i], values[i], digits + 10);
        if (!arb_contains_zero(acb_imagref(&x.v[i]))) complex = true;
    }
    // Lattice rows (e_i | round(2^bits Re x_i) [| round(2^bits Im x_i)]).
    const slong bits = (slong)std::floor(digits * 3.3219280948873623);
    const slong cols = (slong)n + (complex ? 2 : 1);
    fmpz_mat_t B;
    fmpz_mat_init(B, (slong)n, cols);
    auto clear_b = scope_exit([&] { fmpz_mat_clear(B); });
    for (size_t i = 0; i < n; ++i) {
        fmpz_one(fmpz_mat_entry(B, i, i));
        scaled_round(fmpz_mat_entry(B, i, n), acb_realref(&x.v[i]), bits);
        if (complex) scaled_round(fmpz_mat_entry(B, i, n + 1), acb_imagref(&x.v[i]), bits);
    }
    fmpz_lll_t fl;
    fmpz_lll_context_init_default(fl);
    fmpz_lll(B, NULL, fl);
    // Candidates in order: small coefficients, then a re-check at higher precision.
    Balls y(n);
    bool evaluated_high = false;
    for (slong r = 0; r < (slong)n && out.status.empty(); ++r) {
        bool small = true, nonzero = false;
        for (size_t i = 0; i < n; ++i) {
            const fmpz* a = fmpz_mat_entry(B, r, i);
            if (fmpz_cmpabs(a, bound) > 0) small = false;
            if (!fmpz_is_zero(a)) nonzero = true;
        }
        if (!small || !nonzero) continue;
        if (!evaluated_high) {
            for (size_t i = 0; i < n; ++i) evaluate_acb(&y.v[i], values[i], out.check_digits + 10);
            evaluated_high = true;
        }
        slong prec = (slong)(out.check_digits * 3.33) + 64;
        acb_t s, t;
        acb_init(s);
        acb_init(t);
        for (size_t i = 0; i < n; ++i) {
            acb_mul_fmpz(t, &y.v[i], fmpz_mat_entry(B, r, i), prec);
            acb_add(s, s, t, prec);
        }
        mag_t m;
        mag_init(m);
        acb_get_mag(m, s);
        double lg = mag_is_zero(m) ? -1e9 : mag_get_d_log2_approx(m) * 0.30102999566398120;
        bool zero_ok = acb_contains_zero(s) && lg < -(double)out.check_digits + 15;
        mag_clear(m);
        acb_clear(s);
        acb_clear(t);
        if (!zero_ok) continue;  // a near-relation that does not survive more digits
        out.status = "candidate";
        out.residual_log10 = lg;
        Context* ctx = values[0].ctx();
        // Normalise the sign: first nonzero coefficient positive.
        int sign = 0;
        for (size_t i = 0; i < n && !sign; ++i) sign = fmpz_sgn(fmpz_mat_entry(B, r, i));
        for (size_t i = 0; i < n; ++i) {
            Num a(fmpz_mat_entry(B, r, i));
            out.coefficients.push_back(number(ctx, sign < 0 ? -a : a));
        }
    }
    if (out.status.empty()) {
        double dmax = (double)fmpz_sizeinbase(bound, 10);
        out.status = digits < (long)(n * dmax) ? "insufficient_precision" : "not_found";
    }
    return out;
}

namespace {

// Exact LLL with delta = 3/4 on linearly independent rows b (Cohen, A Course in Computational Algebraic Number
// Theory, Algorithm 2.6.7: integral LLL, after de Weger); u collects the row operations. Every quantity is an
// integer: d[i+1] = det Gram(b_0..b_i) (d[0] = 1) and lambda_kl = d[l+1] mu_kl, so the decisions are those of the
// rational Algorithm 2.6.3 (|mu| > 1/2 reduces, rounding ties to even like Mathematica's Round; swap when
// B_k < (3/4 - mu^2) B_{k-1}) and the basis is the same, without a gcd per operation. All divisions are exact.
void textbook_lll(fmpz_mat_t b, fmpz_mat_t u) {
    const slong m = b->r, n = b->c;
    std::vector<fmpz> dv(m + 1), lv(m * m);
    for (auto& x : dv) fmpz_init(&x);
    for (auto& x : lv) fmpz_init(&x);
    auto D = [&](slong i) { return &dv[i]; };
    auto L = [&](slong k, slong l) { return &lv[k * m + l]; };
    fmpz_t t, q, w, tw, lam, bb;
    fmpz_init(t); fmpz_init(q); fmpz_init(w); fmpz_init(tw); fmpz_init(lam); fmpz_init(bb);
    auto cleanup = scope_exit([&] {
        for (auto& x : dv) fmpz_clear(&x);
        for (auto& x : lv) fmpz_clear(&x);
        fmpz_clear(t); fmpz_clear(q); fmpz_clear(w); fmpz_clear(tw); fmpz_clear(lam); fmpz_clear(bb);
    });
    // integral Gram-Schmidt
    fmpz_one(D(0));
    for (slong i = 0; i < m; ++i) {
        if ((i & 7) == 0) check_deadline();
        for (slong j = 0; j <= i; ++j) {
            fmpz_zero(t);
            for (slong c = 0; c < n; ++c) fmpz_addmul(t, fmpz_mat_entry(b, i, c), fmpz_mat_entry(b, j, c));
            for (slong l = 0; l < j; ++l) {
                fmpz_mul(t, t, D(l + 1));
                fmpz_submul(t, L(i, l), L(j, l));
                fmpz_divexact(t, t, D(l));
            }
            fmpz_set(j < i ? L(i, j) : D(i + 1), t);
        }
    }
    // b_k -= round(mu_kl) b_l when |mu_kl| > 1/2, i.e. |2 lambda_kl| > d[l+1]
    auto reduce = [&](slong k, slong l) {
        const fmpz* d = D(l + 1);
        fmpz_mul_2exp(tw, L(k, l), 1);
        fmpz_abs(t, tw);
        if (fmpz_cmp(t, d) <= 0) return;
        fmpz_add(t, tw, d);                              // round(lambda/d) = floor((2 lambda + d) / 2d)
        fmpz_mul_2exp(w, d, 1);
        fmpz_fdiv_qr(q, t, t, w);
        if (fmpz_is_zero(t) && fmpz_is_odd(q)) fmpz_sub_ui(q, q, 1);   // a tie: to even
        for (slong c = 0; c < n; ++c) fmpz_submul(fmpz_mat_entry(b, k, c), q, fmpz_mat_entry(b, l, c));
        for (slong c = 0; c < m; ++c) fmpz_submul(fmpz_mat_entry(u, k, c), q, fmpz_mat_entry(u, l, c));
        fmpz_submul(L(k, l), q, d);
        for (slong i = 0; i < l; ++i) fmpz_submul(L(k, i), q, L(l, i));
    };
    auto swap = [&](slong k) {
        fmpz_mat_swap_rows(b, NULL, k, k - 1);
        fmpz_mat_swap_rows(u, NULL, k, k - 1);
        for (slong j = 0; j < k - 1; ++j) fmpz_swap(L(k, j), L(k - 1, j));
        fmpz_set(lam, L(k, k - 1));
        fmpz_mul(bb, D(k - 1), D(k + 1));
        fmpz_addmul(bb, lam, lam);
        fmpz_divexact(bb, bb, D(k));                     // new d[k] = (d[k-1] d[k+1] + lambda^2) / d[k]
        for (slong i = k + 1; i < m; ++i) {
            fmpz_set(t, L(i, k));
            fmpz_mul(w, D(k + 1), L(i, k - 1));
            fmpz_submul(w, lam, t);
            fmpz_divexact(L(i, k), w, D(k));             // lambda_ik = (d[k+1] lambda_i,k-1 - lambda t) / d[k]
            fmpz_mul(w, bb, t);
            fmpz_addmul(w, lam, L(i, k));
            fmpz_divexact(L(i, k - 1), w, D(k + 1));     // lambda_i,k-1 = (B t + lambda lambda_ik) / d[k+1]
        }
        fmpz_swap(D(k), bb);
    };
    slong k = 1;
    while (k < m) {
        check_deadline();
        reduce(k, k - 1);
        // Lovasz: swap when 4 d[k+1] d[k-1] < 3 d[k]^2 - 4 lambda^2
        fmpz_mul(t, D(k + 1), D(k - 1));
        fmpz_mul_2exp(t, t, 2);
        fmpz_mul(w, D(k), D(k));
        fmpz_mul_ui(w, w, 3);
        fmpz_mul(tw, L(k, k - 1), L(k, k - 1));
        fmpz_submul_ui(w, tw, 4);
        if (fmpz_cmp(t, w) < 0) {
            swap(k);
            k = k > 1 ? k - 1 : 1;
        } else {
            for (slong l = k - 2; l >= 0; --l) reduce(k, l);
            ++k;
        }
    }
}

}  // namespace

std::vector<std::vector<std::vector<Expr>>> lattice_reduce(const std::vector<std::vector<Expr>>& rows, bool textbook) {
    const slong m = rows.size(), n = m ? rows[0].size() : 0;
    // Bootstrap lattices reach ~10^2 rows; the bound only stops accidental huge inputs (LLL is ~m^4 n log B).
    if (!m || !n || m > 1024 || n > 4096)
        throw UnsupportedDomainError("lattice_reduce: requires 1..1024 rows and 1..4096 columns");
    Context* ctx = rows[0][0].ctx();
    for (const auto& row : rows) {
        if ((slong)row.size() != n) throw UnsupportedDomainError("lattice_reduce: ragged matrix");
        for (const auto& x : row) {
            if (!is_integer_number(x) || x.ctx()->settings().characteristic != 0)
                throw UnsupportedDomainError("lattice_reduce: entries must be characteristic-zero integers");
            if (fmpz_bits(fmpq_numref(num_of(x).re())) > 65536)
                throw UnsupportedDomainError("lattice_reduce: entry exceeds 65536 bits");
        }
    }
    check_deadline();
    fmpz_mat_t A, B, U, product;
    fmpz_mat_init(A, m, n); fmpz_mat_init(B, m, n);
    fmpz_mat_init(U, m, m); fmpz_mat_init(product, m, n);
    auto cleanup = scope_exit([&] {
        fmpz_mat_clear(A); fmpz_mat_clear(B); fmpz_mat_clear(U); fmpz_mat_clear(product);
    });
    for (slong i = 0; i < m; ++i)
        for (slong j = 0; j < n; ++j) fmpz_set(fmpz_mat_entry(A, i, j), fmpq_numref(num_of(rows[i][j]).re()));
    fmpz_mat_set(B, A); fmpz_mat_one(U);
    if (textbook && fmpz_mat_rank(A) == m) {
        textbook_lll(B, U);   // Lenstra-Lenstra-Lovasz with delta = 3/4: the basis Mathematica's LatticeReduce gives
    } else {
        fmpz_lll_t fl;        // dependent rows: FLINT's LLL (zero rows end up first)
        fmpz_lll_context_init_default(fl);
        fmpz_lll(B, U, fl);
    }
    check_deadline();
    fmpz_mat_mul(product, U, A);
    fmpz_t determinant;
    fmpz_init(determinant);
    auto clear_det = scope_exit([&] { fmpz_clear(determinant); });
    fmpz_mat_det(determinant, U);
    if (!fmpz_mat_equal(product, B) || !fmpz_is_pm1(determinant))
        throw UnsupportedDomainError("lattice_reduce: exact lattice certificate failed");
    std::vector<std::vector<std::vector<Expr>>> out(2);
    for (int k = 0; k < 2; ++k) {
        const auto* M = k == 0 ? B : U;
        for (slong i = 0; i < m; ++i) {
            std::vector<Expr> row;
            for (slong j = 0; j < (k == 0 ? n : m); ++j) row.push_back(number(ctx, Num(fmpz_mat_entry(M, i, j))));
            out[k].push_back(std::move(row));
        }
    }
    return out;
}

namespace {

// U.A == H modulo a 62-bit prime (FLINT's transform is exact; this guards the assembly at matrix-product cost / 64)
bool product_matches_mod(const fmpz_mat_t U, const fmpz_mat_t A, const fmpz_mat_t H, ulong p) {
    nmod_mat_t u, a, h, uh;
    nmod_mat_init(u, U->r, U->c, p); nmod_mat_init(a, A->r, A->c, p);
    nmod_mat_init(h, H->r, H->c, p); nmod_mat_init(uh, H->r, H->c, p);
    auto clear = scope_exit([&] { nmod_mat_clear(u); nmod_mat_clear(a); nmod_mat_clear(h); nmod_mat_clear(uh); });
    fmpz_mat_get_nmod_mat(u, U); fmpz_mat_get_nmod_mat(a, A); fmpz_mat_get_nmod_mat(h, H);
    nmod_mat_mul(uh, u, a);
    return nmod_mat_equal(uh, h);
}

std::vector<std::vector<Expr>> to_rows(const fmpz_mat_t M, Context* ctx) {
    std::vector<std::vector<Expr>> out(M->r);
    for (slong i = 0; i < M->r; ++i) {
        out[i].reserve(M->c);
        for (slong j = 0; j < M->c; ++j) out[i].push_back(number(ctx, Num(fmpz_mat_entry(M, i, j))));
    }
    return out;
}

}  // namespace

std::vector<std::vector<std::vector<Expr>>> hermite_decomposition(const std::vector<std::vector<Expr>>& rows,
                                                                   bool transform) {
    const slong m = rows.size(), n = m ? rows[0].size() : 0;
    if (!m || !n || m > 20000 || n > 20000 || (transform && m > 8000))
        throw UnsupportedDomainError("HermiteDecomposition: requires 1..20000 rows and columns (8000 rows with U)");
    Context* ctx = rows[0][0].ctx();
    fmpz_mat_t A, H;
    fmpz_mat_init(A, m, n); fmpz_mat_init(H, m, n);
    auto cleanup = scope_exit([&] { fmpz_mat_clear(A); fmpz_mat_clear(H); });
    for (slong i = 0; i < m; ++i) {
        if ((slong)rows[i].size() != n) throw UnsupportedDomainError("HermiteDecomposition: ragged matrix");
        for (slong j = 0; j < n; ++j) {
            const Expr& x = rows[i][j];
            if (!is_integer_number(x) || x.ctx()->settings().characteristic != 0)
                throw UnsupportedDomainError("HermiteDecomposition: entries must be characteristic-zero integers");
            fmpz_set(fmpz_mat_entry(A, i, j), fmpq_numref(num_of(x).re()));
        }
    }
    check_deadline();
    fmpz_mat_hnf(H, A);
    check_deadline();
    if (!transform) return {to_rows(H, ctx)};
    // pivot columns of H; A = A_C Y over Q, so any unimodular U with U A_C = HNF(A_C) = H[:, C] gives U A = H
    std::vector<slong> pivots;
    for (slong i = 0, j = 0; i < m && j < n; ++i) {
        while (j < n && fmpz_is_zero(fmpz_mat_entry(H, i, j))) ++j;
        if (j < n) pivots.push_back(j++);
    }
    const slong r = pivots.size();
    fmpz_mat_t U;
    fmpz_mat_init(U, m, m);
    auto clear_u = scope_exit([&] { fmpz_mat_clear(U); });
    if (r == 0) {
        fmpz_mat_one(U);
    } else {
        fmpz_mat_t M, HM;
        fmpz_mat_init(M, m, r); fmpz_mat_init(HM, m, r);
        auto clear_m = scope_exit([&] { fmpz_mat_clear(M); fmpz_mat_clear(HM); });
        for (slong i = 0; i < m; ++i)
            for (slong c = 0; c < r; ++c) fmpz_set(fmpz_mat_entry(M, i, c), fmpz_mat_entry(A, i, pivots[c]));
        fmpz_mat_hnf_transform(HM, U, M);
        check_deadline();
        for (slong i = 0; i < m; ++i)
            for (slong c = 0; c < r; ++c)
                if (!fmpz_equal(fmpz_mat_entry(HM, i, c), fmpz_mat_entry(H, i, pivots[c])))
                    throw UnsupportedDomainError("HermiteDecomposition: internal check failed (pivot block)");
    }
    if (!product_matches_mod(U, A, H, n_nextprime(UWORD(1) << 62, 1)) ||
        !product_matches_mod(U, A, H, n_nextprime((UWORD(1) << 62) + 1000000, 1)))
        throw UnsupportedDomainError("HermiteDecomposition: internal check failed (U.A != H)");
    return {to_rows(U, ctx), to_rows(H, ctx)};
}

}  // namespace wolfsymb
