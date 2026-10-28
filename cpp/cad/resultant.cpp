// Resultants and discriminants for the CAD projection that honour the kernel deadline (see mpoly.hpp).
//
// A single FLINT fmpz_mpoly_resultant cannot be interrupted, and in the last projection steps it can run for
// minutes (a bivariate discriminant of degree 42 with 241 terms: 12 s). Small inputs still go to FLINT; larger ones
// use one of two interruptible methods:
//
// * the modular method of G. E. Collins ("The calculation of multivariate polynomial resultants", J. ACM 18, 1971):
//   modulo word-size primes, the resultant is evaluated on a grid of the other variables (the Sylvester determinant
//   with the formal degrees, so a vanishing leading coefficient at a point is allowed), interpolated dense, and the
//   images are combined by the Chinese remainder theorem until the product of the primes exceeds twice the
//   Goldstein-Graham bound (Hadamard's bound for the matrix of the 1-norms of the Sylvester entries; A. J.
//   Goldstein and R. L. Graham, "A Hadamard-type bound on the coefficients of a determinant of polynomials", SIAM
//   Rev. 16, 1974). With one other variable (the last projection step) this is also 10x faster than FLINT.
// * the subresultant chain of Collins and Brown-Traub (H. Cohen, "A Course in Computational Algebraic Number
//   Theory", Algorithm 3.3.7) on the coefficient polynomials, for grids too large to be dense (with two or more
//   other variables the resultant is often sparse in its degree box; the chain is then 2-3 times slower than
//   FLINT's Ducos algorithm but can stop between coefficient operations).
//
// Both check the deadline between primes, grid points and coefficient operations.
#include "cad/mpoly.hpp"

#include <flint/fmpz_poly.h>
#include <flint/nmod.h>
#include <flint/nmod_poly.h>
#include <flint/ulong_extras.h>

#include <cmath>
#include <string>
#include <vector>

namespace wolfsymb::cad::detail {

namespace {

// ---------------------------------------------------------------------------------------------- subresultant chain

using UP = std::vector<MP>;  // dense in the main variable, UP[i] the coefficient of x^i, no trailing zeros

void split(UP& out, const fmpz_mpoly_t f, slong var, const fmpz_mpoly_ctx_t ctx) {
    out.clear();
    slong d = fmpz_mpoly_degree_si(f, var, ctx);
    if (d < 0) return;
    fmpz_mpoly_univar_t U;
    fmpz_mpoly_univar_init(U, ctx);
    fmpz_mpoly_to_univar(U, f, var, ctx);
    out.assign(d + 1, MP(ctx));
    for (slong i = 0; i < U->length; ++i) fmpz_mpoly_swap(out[fmpz_get_si(U->exps + i)].v, U->coeffs + i, ctx);
    fmpz_mpoly_univar_clear(U, ctx);
}

void trim(UP& a, const fmpz_mpoly_ctx_t ctx) {
    while (!a.empty() && fmpz_mpoly_is_zero(a.back().v, ctx)) a.pop_back();
}

// One coefficient operation cannot be interrupted: with a deadline set, one whose estimated time (term products
// times the coefficient size) exceeds the time left fails at once.
void op_budget(const fmpz_mpoly_t a, const fmpz_mpoly_t b, const fmpz_mpoly_ctx_t ctx) {
    check_deadline();
    double left = deadline_remaining();
    if (left < 0) return;
    double la = (double)fmpz_mpoly_length(a, ctx), lb = (double)fmpz_mpoly_length(b, ctx);
    if (la * lb < 1e5) return;
    double bits = (double)(FLINT_ABS(fmpz_mpoly_max_bits(a)) + FLINT_ABS(fmpz_mpoly_max_bits(b)));
    if (2e-9 * la * lb * (1 + bits / 64) > left)
        throw TimeBudgetExceeded("time budget exceeded (cad: a resultant step with " + std::to_string((long)la) +
                                 " x " + std::to_string((long)lb) + " terms)");
}

void mul(fmpz_mpoly_t r, const fmpz_mpoly_t a, const fmpz_mpoly_t b, const fmpz_mpoly_ctx_t ctx) {
    op_budget(a, b, ctx);
    fmpz_mpoly_mul(r, a, b, ctx);
}

void divexact(fmpz_mpoly_t r, const fmpz_mpoly_t a, const fmpz_mpoly_t b, const fmpz_mpoly_ctx_t ctx) {
    op_budget(a, b, ctx);
    if (fmpz_mpoly_is_fmpz(b, ctx)) {
        Fz c;
        fmpz_mpoly_get_fmpz(c.v, b, ctx);
        fmpz_mpoly_scalar_divexact_fmpz(r, a, c.v, ctx);
        return;
    }
    if (!fmpz_mpoly_divides(r, a, b, ctx)) throw UnsupportedDomainError("cad: inexact division in a resultant");
}

void power(fmpz_mpoly_t r, const fmpz_mpoly_t a, ulong e, const fmpz_mpoly_ctx_t ctx) {
    MP b(ctx);
    fmpz_mpoly_set(b.v, a, ctx);
    fmpz_mpoly_one(r, ctx);
    while (e) {
        if (e & 1) mul(r, r, b.v, ctx);
        e >>= 1;
        if (e) mul(b.v, b.v, b.v, ctx);
    }
}

// lc(B)^(deg A - deg B + 1) A mod B, in place
void prem(UP& A, const UP& B, const fmpz_mpoly_ctx_t ctx) {
    slong n = (slong)B.size() - 1, e = (slong)A.size() - n;
    const fmpz_mpoly_struct* lb = B.back().v;
    MP t(ctx);
    while (!A.empty() && (slong)A.size() - 1 >= n) {
        slong k = (slong)A.size() - 1 - n;
        MP c = A.back();
        A.pop_back();
        for (auto& a : A) mul(a.v, a.v, lb, ctx);
        for (slong j = 0; j < n; ++j) {
            mul(t.v, c.v, B[j].v, ctx);
            fmpz_mpoly_sub(A[j + k].v, A[j + k].v, t.v, ctx);
        }
        trim(A, ctx);
        --e;
    }
    if (e > 0 && !A.empty()) {
        MP p(ctx);
        power(p.v, lb, (ulong)e, ctx);
        for (auto& a : A) mul(a.v, a.v, p.v, ctx);
    }
}

// deg A, deg B >= 1
void resultant_subres(fmpz_mpoly_t r, UP A, UP B, const fmpz_mpoly_ctx_t ctx) {
    int s = 1;
    if (A.size() < B.size()) {
        std::swap(A, B);
        if (((A.size() - 1) & 1) && ((B.size() - 1) & 1)) s = -s;
    }
    MP g(ctx), h(ctx), t(ctx), u(ctx);
    fmpz_mpoly_one(g.v, ctx);
    fmpz_mpoly_one(h.v, ctx);
    for (;;) {
        slong da = (slong)A.size() - 1, db = (slong)B.size() - 1, delta = da - db;
        if ((da & 1) && (db & 1)) s = -s;
        prem(A, B, ctx);
        std::swap(A, B);
        power(t.v, h.v, (ulong)delta, ctx);
        mul(t.v, t.v, g.v, ctx);
        for (auto& c : B) divexact(c.v, c.v, t.v, ctx);
        fmpz_mpoly_set(g.v, A.back().v, ctx);
        if (delta == 1) {
            fmpz_mpoly_set(h.v, g.v, ctx);
        } else if (delta > 1) {
            power(t.v, g.v, (ulong)delta, ctx);
            power(u.v, h.v, (ulong)(delta - 1), ctx);
            divexact(h.v, t.v, u.v, ctx);
        }
        if (B.empty()) {
            fmpz_mpoly_zero(r, ctx);
            return;
        }
        if (B.size() == 1) break;
    }
    slong da = (slong)A.size() - 1;
    power(t.v, B[0].v, (ulong)da, ctx);
    if (da > 1) {
        power(u.v, h.v, (ulong)(da - 1), ctx);
        divexact(r, t.v, u.v, ctx);
    } else {
        fmpz_mpoly_set(r, t.v, ctx);
    }
    if (s < 0) fmpz_mpoly_neg(r, r, ctx);
}

// ---------------------------------------------------------------------------------------------- modular method

struct Term {
    slong j;                  // exponent of the main variable
    std::vector<ulong> e;     // exponents of the active variables
    Fz c;
};

std::vector<Term> terms_of(const fmpz_mpoly_t f, slong var, const std::vector<slong>& act, const fmpz_mpoly_ctx_t ctx) {
    std::vector<Term> out(fmpz_mpoly_length(f, ctx));
    std::vector<ulong> ex(ctx->minfo->nvars);
    for (slong t = 0; t < (slong)out.size(); ++t) {
        fmpz_mpoly_get_term_exp_ui(ex.data(), f, t, ctx);
        out[t].j = (slong)ex[var];
        for (slong v : act) out[t].e.push_back(ex[v]);
        fmpz_mpoly_get_term_coeff_fmpz(out[t].c.v, f, t, ctx);
    }
    return out;
}

// log2 of the 2-norm of the vector of 1-norms of the coefficients in the main variable (a row of the Sylvester
// matrix), rounded up
double row_bits(const std::vector<Term>& ts, slong deg) {
    std::vector<Fz> n1(deg + 1);
    Fz a;
    for (const Term& t : ts) {
        fmpz_abs(a.v, t.c.v);
        fmpz_add(n1[t.j].v, n1[t.j].v, a.v);
    }
    Fz s;
    for (auto& v : n1) fmpz_addmul(s.v, v.v, v.v);
    return 0.5 * (double)fmpz_bits(s.v) + 1;
}

// Res_{m,n}(a, b) mod p with the formal degrees m, n >= 1 (the Sylvester determinant), a and b of lengths m+1, n+1
ulong formal_res(std::vector<ulong>& a, slong m, std::vector<ulong>& b, slong n, nmod_t mod) {
    slong ma = m, nb = n;
    while (ma >= 0 && a[ma] == 0) --ma;
    while (nb >= 0 && b[nb] == 0) --nb;
    if (ma < 0 || nb < 0) return 0;
    if (ma < m && nb < n) return 0;
    ulong f = 1;
    if (ma < m) {  // Res_{m,n} = (-1)^((m - ma) n) b_n^(m - ma) Res_{ma,n}
        f = nmod_pow_ui(b[n], (ulong)(m - ma), mod);
        if (((m - ma) * n) & 1) f = nmod_neg(f, mod);
    } else if (nb < n) {  // Res_{m,n} = a_m^(n - nb) Res_{m,nb}
        f = nmod_pow_ui(a[m], (ulong)(n - nb), mod);
    }
    ulong r;
    if (ma == 0) r = nmod_pow_ui(a[0], (ulong)nb, mod);
    else if (nb == 0) r = nmod_pow_ui(b[0], (ulong)ma, mod);
    else if (ma >= nb) r = _nmod_poly_resultant(a.data(), ma + 1, b.data(), nb + 1, mod);
    else {  // FLINT wants the longer polynomial first; Res(A, B) = (-1)^(deg A deg B) Res(B, A)
        r = _nmod_poly_resultant(b.data(), nb + 1, a.data(), ma + 1, mod);
        if ((ma * nb) & 1) r = nmod_neg(r, mod);
    }
    return nmod_mul(f, r, mod);
}

constexpr double kGridMax = 1 << 22;        // grid points per prime
constexpr double kModularOps = 4e9;          // estimated word operations over all primes (about 1-2 ns each)
constexpr double kModularOpsDense = 2e8;     // the same with two or more other variables

// The modular method; false when the dense grid would be too large
bool resultant_modular(fmpz_mpoly_t R, const fmpz_mpoly_t A, const fmpz_mpoly_t B, slong var,
                       const fmpz_mpoly_ctx_t ctx, bool force) {
    slong nv = ctx->minfo->nvars;
    slong m = fmpz_mpoly_degree_si(A, var, ctx), n = fmpz_mpoly_degree_si(B, var, ctx);
    std::vector<slong> act, N;
    double G = 1, sumN = 0;
    for (slong v = 0; v < nv; ++v) {
        if (v == var) continue;
        slong da = fmpz_mpoly_degree_si(A, v, ctx), db = fmpz_mpoly_degree_si(B, v, ctx);
        if (da <= 0 && db <= 0) continue;
        slong bound = n * std::max<slong>(da, 0) + m * std::max<slong>(db, 0);
        act.push_back(v);
        N.push_back(bound + 1);
        G *= (double)(bound + 1);
        sumN += (double)(bound + 1);
    }
    std::vector<Term> ta = terms_of(A, var, act, ctx), tb = terms_of(B, var, act, ctx);
    double bits = n * row_bits(ta, m) + m * row_bits(tb, n) + 2;
    double primes = std::ceil(bits / 61.0) + 1;
    slong r = (slong)act.size();
    double ops = primes * G * ((double)(ta.size() + tb.size()) * (r + 1) + (double)(m + n) * (m + n) + sumN);
    // one other variable: the grid is small and every point cheap, always much faster than the subresultant
    // chain; several: the dense grid can be far larger than the (sparse) resultant, so only when it is cheap
    if (G > kGridMax || (!force && ops > (act.size() == 1 ? kModularOps : kModularOpsDense))) return false;
    slong g = (slong)G;
    // power tables pw[i][x * (maxdeg_i + 1) + e] = x^e at the grid coordinate x = 0..N_i - 1
    std::vector<slong> md(r, 0);
    for (const auto* ts : {&ta, &tb})
        for (const Term& t : *ts)
            for (slong i = 0; i < r; ++i) md[i] = std::max<slong>(md[i], (slong)t.e[i]);
    std::vector<Fz> acc(g);
    Fz M, tmp;
    fmpz_one(M.v);
    std::vector<ulong> vals(g), a(m + 1), b(n + 1), ca(ta.size()), cb(tb.size()), idx(r), xs, ys, cs;
    std::vector<std::vector<ulong>> pw(r);
    ulong p = UWORD(1) << 62;
    bool first = true;
    while ((double)fmpz_bits(M.v) < bits + 1) {
        check_deadline();
        p = n_nextprime(p, 1);
        nmod_t mod;
        nmod_init(&mod, p);
        for (size_t t = 0; t < ta.size(); ++t) ca[t] = fmpz_get_nmod(ta[t].c.v, mod);
        for (size_t t = 0; t < tb.size(); ++t) cb[t] = fmpz_get_nmod(tb[t].c.v, mod);
        for (slong i = 0; i < r; ++i) {
            pw[i].assign(N[i] * (md[i] + 1), 0);
            for (slong x = 0; x < N[i]; ++x) {
                ulong v = 1;
                for (slong e = 0; e <= md[i]; ++e) {
                    pw[i][x * (md[i] + 1) + e] = v;
                    v = nmod_mul(v, (ulong)x, mod);
                }
            }
        }
        // the values on the grid (index 0 fastest)
        std::fill(idx.begin(), idx.end(), 0);
        for (slong k = 0; k < g; ++k) {
            if ((k & 1023) == 1023) check_deadline();
            std::fill(a.begin(), a.end(), 0);
            std::fill(b.begin(), b.end(), 0);
            for (size_t t = 0; t < ta.size(); ++t) {
                ulong v = ca[t];
                for (slong i = 0; i < r && v; ++i) v = nmod_mul(v, pw[i][idx[i] * (md[i] + 1) + ta[t].e[i]], mod);
                a[ta[t].j] = nmod_add(a[ta[t].j], v, mod);
            }
            for (size_t t = 0; t < tb.size(); ++t) {
                ulong v = cb[t];
                for (slong i = 0; i < r && v; ++i) v = nmod_mul(v, pw[i][idx[i] * (md[i] + 1) + tb[t].e[i]], mod);
                b[tb[t].j] = nmod_add(b[tb[t].j], v, mod);
            }
            vals[k] = formal_res(a, m, b, n, mod);
            for (slong i = 0; i < r; ++i) {
                if (++idx[i] < (ulong)N[i]) break;
                idx[i] = 0;
            }
        }
        // dense interpolation, one axis at a time
        slong stride = 1;
        for (slong i = 0; i < r; ++i) {
            slong Ni = N[i];
            xs.resize(Ni);
            ys.resize(Ni);
            cs.assign(Ni, 0);
            for (slong x = 0; x < Ni; ++x) xs[x] = (ulong)x;
            for (slong base = 0; base < g; ++base) {
                if ((base / stride) % Ni != 0) continue;  // the first point of a line along axis i
                check_deadline();
                for (slong x = 0; x < Ni; ++x) ys[x] = vals[base + x * stride];
                std::fill(cs.begin(), cs.end(), 0);
                _nmod_poly_interpolate_nmod_vec(cs.data(), xs.data(), ys.data(), Ni, mod);
                for (slong x = 0; x < Ni; ++x) vals[base + x * stride] = cs[x];
            }
            stride *= Ni;
        }
        // Chinese remaindering (symmetric residues)
        for (slong k = 0; k < g; ++k) {
            if (first) {
                ulong v = vals[k];
                if (v > p / 2) fmpz_set_si(acc[k].v, -(slong)(p - v));
                else fmpz_set_ui(acc[k].v, v);
            } else {
                fmpz_CRT_ui(tmp.v, acc[k].v, M.v, vals[k], p, 1);
                fmpz_swap(acc[k].v, tmp.v);
            }
        }
        fmpz_mul_ui(M.v, M.v, p);
        first = false;
    }
    // the dense coefficients as a polynomial
    fmpz_mpoly_zero(R, ctx);
    std::vector<ulong> ex(nv, 0);
    std::fill(idx.begin(), idx.end(), 0);
    for (slong k = 0; k < g; ++k) {
        if (!fmpz_is_zero(acc[k].v)) {
            for (slong i = 0; i < r; ++i) ex[act[i]] = idx[i];
            fmpz_mpoly_push_term_fmpz_ui(R, acc[k].v, ex.data(), ctx);
        }
        for (slong i = 0; i < r; ++i) {
            if (++idx[i] < (ulong)N[i]) break;
            idx[i] = 0;
        }
    }
    fmpz_mpoly_sort_terms(R, ctx);
    fmpz_mpoly_combine_like_terms(R, ctx);
    return true;
}

// FLINT is fast and uninterruptible: only below this many term products times degree
constexpr double kFlintWork = 3000;

}  // namespace

void resultant(fmpz_mpoly_t R, const fmpz_mpoly_t A, const fmpz_mpoly_t B, slong var, const fmpz_mpoly_ctx_t ctx,
               int method) {
    check_deadline();
    slong m = fmpz_mpoly_degree_si(A, var, ctx), n = fmpz_mpoly_degree_si(B, var, ctx);
    double work = (double)fmpz_mpoly_length(A, ctx) * (double)fmpz_mpoly_length(B, ctx) * (double)(m + n);
    if (m <= 0 || n <= 0 || (method == 0 && work < kFlintWork)) {
        if (!fmpz_mpoly_resultant(R, A, B, var, ctx)) throw UnsupportedDomainError("cad: resultant failed");
        return;
    }
    if (method != 2 && resultant_modular(R, A, B, var, ctx, method == 1)) return;
    UP a, b;
    split(a, A, var, ctx);
    split(b, B, var, ctx);
    resultant_subres(R, std::move(a), std::move(b), ctx);
}

void discriminant(fmpz_mpoly_t D, const fmpz_mpoly_t F, slong var, const fmpz_mpoly_ctx_t ctx) {
    check_deadline();
    slong d = fmpz_mpoly_degree_si(F, var, ctx);
    double work = (double)fmpz_mpoly_length(F, ctx) * (double)fmpz_mpoly_length(F, ctx) * (double)(2 * d);
    if (d < 2 || work < kFlintWork) {
        if (!fmpz_mpoly_discriminant(D, F, var, ctx)) throw UnsupportedDomainError("cad: discriminant failed");
        return;
    }
    // disc F = (-1)^(d (d - 1) / 2) Res(F, F') / lc(F)
    MP dF(ctx), Rs(ctx), L(ctx);
    fmpz_mpoly_derivative(dF.v, F, var, ctx);
    resultant(Rs.v, F, dF.v, var, ctx);
    ulong e = (ulong)d;
    fmpz_mpoly_get_coeff_vars_ui(L.v, F, &var, &e, 1, ctx);
    divexact(D, Rs.v, L.v, ctx);
    if (((d * (d - 1)) / 2) & 1) fmpz_mpoly_neg(D, D, ctx);
}

}  // namespace wolfsymb::cad::detail
