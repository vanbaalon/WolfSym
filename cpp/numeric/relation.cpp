#include "numeric/relation.hpp"
#include "core/scope_exit.hpp"

#include <cmath>

#include <flint/acb.h>
#include <flint/fmpz.h>
#include <flint/fmpz_lll.h>
#include <flint/fmpz_mat.h>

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

}  // namespace wolfsymb
