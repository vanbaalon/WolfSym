#include "numeric/relation.hpp"
#include "core/scope_exit.hpp"
#include "core/deadline.hpp"

#include <cmath>

#include <flint/acb.h>
#include <flint/fmpz.h>
#include <flint/fmpz_lll.h>
#include <flint/fmpq.h>
#include <flint/fmpz_mat.h>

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

// x rounded to the nearest integer, ties to even (Mathematica's Round)
void round_half_even(fmpz_t q, const fmpq_t x) {
    fmpq_t h;
    fmpq_init(h);
    fmpq_set_si(h, 1, 2);
    fmpq_add(h, h, x);
    fmpz_fdiv_q(q, fmpq_numref(h), fmpq_denref(h));
    if (fmpz_is_one(fmpq_denref(h)) && fmpz_is_odd(q)) fmpz_sub_ui(q, q, 1);   // x + 1/2 an integer: a tie
    fmpq_clear(h);
}

// Exact LLL (Cohen, A Course in Computational Algebraic Number Theory, Algorithm 2.6.3) with delta = 3/4 on
// linearly independent rows b; u collects the row operations. Rational Gram-Schmidt data, updated in place.
void textbook_lll(fmpz_mat_t b, fmpz_mat_t u) {
    const slong m = b->r, n = b->c;
    std::vector<fmpq> bnv(m), muv(m * m);
    for (auto& x : bnv) fmpq_init(&x);
    for (auto& x : muv) fmpq_init(&x);
    auto BN = [&](slong i) { return &bnv[i]; };
    auto MU = [&](slong i, slong j) { return &muv[i * m + j]; };
    fmpq_t t, s, half, q34;
    fmpz_t qz, acc;
    fmpq_init(t); fmpq_init(s); fmpq_init(half); fmpq_init(q34); fmpz_init(qz); fmpz_init(acc);
    fmpq_set_si(half, 1, 2);
    fmpq_set_si(q34, 3, 4);
    auto cleanup = scope_exit([&] {
        for (auto& x : bnv) fmpq_clear(&x);
        for (auto& x : muv) fmpq_clear(&x);
        fmpq_clear(t); fmpq_clear(s); fmpq_clear(half); fmpq_clear(q34); fmpz_clear(qz); fmpz_clear(acc);
    });
    // Gram-Schmidt: mu_ij = (<b_i, b_j> - sum_{k<j} mu_jk mu_ik B_k) / B_j, B_i = |b_i*|^2
    for (slong i = 0; i < m; ++i) {
        for (slong j = 0; j <= i; ++j) {
            fmpz_zero(acc);
            for (slong c = 0; c < n; ++c) fmpz_addmul(acc, fmpz_mat_entry(b, i, c), fmpz_mat_entry(b, j, c));
            fmpq_set_fmpz(s, acc);
            for (slong k = 0; k < j; ++k) {
                fmpq_mul(t, MU(j, k), MU(i, k));
                fmpq_submul(s, t, BN(k));
            }
            if (j < i) fmpq_div(MU(i, j), s, BN(j));
            else fmpq_set(BN(i), s);
        }
    }
    auto reduce = [&](slong k, slong l) {
        fmpq_abs(t, MU(k, l));
        if (fmpq_cmp(t, half) <= 0) return;
        round_half_even(qz, MU(k, l));
        for (slong c = 0; c < n; ++c) fmpz_submul(fmpz_mat_entry(b, k, c), qz, fmpz_mat_entry(b, l, c));
        for (slong c = 0; c < m; ++c) fmpz_submul(fmpz_mat_entry(u, k, c), qz, fmpz_mat_entry(u, l, c));
        fmpq_set_fmpz(s, qz);
        fmpq_sub(MU(k, l), MU(k, l), s);
        for (slong i = 0; i < l; ++i) fmpq_submul(MU(k, i), s, MU(l, i));
    };
    auto swap = [&](slong k) {
        fmpz_mat_swap_rows(b, NULL, k, k - 1);
        fmpz_mat_swap_rows(u, NULL, k, k - 1);
        for (slong j = 0; j < k - 1; ++j) fmpq_swap(MU(k, j), MU(k - 1, j));
        fmpq_t mk, bb;
        fmpq_init(mk); fmpq_init(bb);
        fmpq_set(mk, MU(k, k - 1));
        fmpq_mul(bb, mk, mk);
        fmpq_mul(bb, bb, BN(k - 1));
        fmpq_add(bb, bb, BN(k));                         // B = B_k + mu^2 B_{k-1}
        fmpq_mul(MU(k, k - 1), mk, BN(k - 1));
        fmpq_div(MU(k, k - 1), MU(k, k - 1), bb);
        fmpq_mul(BN(k), BN(k - 1), BN(k));
        fmpq_div(BN(k), BN(k), bb);
        fmpq_set(BN(k - 1), bb);
        for (slong i = k + 1; i < m; ++i) {
            fmpq_set(t, MU(i, k));
            fmpq_set(MU(i, k), MU(i, k - 1));
            fmpq_submul(MU(i, k), mk, t);                // mu_ik = mu_i,k-1 - mu t
            fmpq_set(MU(i, k - 1), t);
            fmpq_addmul(MU(i, k - 1), MU(k, k - 1), MU(i, k));
        }
        fmpq_clear(mk); fmpq_clear(bb);
    };
    slong k = 1;
    while (k < m) {
        check_deadline();
        reduce(k, k - 1);
        fmpq_mul(t, MU(k, k - 1), MU(k, k - 1));
        fmpq_sub(t, q34, t);
        fmpq_mul(t, t, BN(k - 1));                       // (3/4 - mu^2) B_{k-1}
        if (fmpq_cmp(BN(k), t) < 0) {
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

}  // namespace wolfsymb
