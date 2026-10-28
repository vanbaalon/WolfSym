// Irreducible-factor pools of FLINT multivariate polynomials for the CAD projection (project.cpp) and the
// cylindrical algebraic covering (cover.cpp). Internal header.
#pragma once

#include <flint/fmpq.h>
#include <flint/fmpz_mpoly.h>
#include <flint/fmpz_mpoly_factor.h>
#include <flint/fmpz_poly.h>

#include <algorithm>
#include <string>
#include <unordered_map>
#include <vector>

#include "cad/lift.hpp"
#include "core/deadline.hpp"
#include "core/error.hpp"

namespace wolfsymb::cad::detail {

// A factorisation or root isolation of a univariate polynomial cannot be interrupted either: with a deadline set,
// one whose estimated time (an upper envelope of measured arb_fmpz_poly_complex_roots / fmpz_poly_factor times,
// 1e-8 d^2 (d + bits) s) exceeds the time left fails at once.
inline void univariate_budget(const fmpz_poly_t f) {
    check_deadline();
    double left = deadline_remaining();
    slong d = fmpz_poly_degree(f);
    if (left < 0 || d < 16) return;
    double est = 1e-8 * (double)d * (double)d * ((double)d + (double)FLINT_ABS(fmpz_poly_max_bits(f)));
    if (est > left)
        throw TimeBudgetExceeded("time budget exceeded (cad: isolating the roots of a polynomial of degree " +
                                 std::to_string(d) + ")");
}

// Res_{x_var}(A, B) and the discriminant in x_var (FLINT's conventions) that honour check_deadline(): small inputs go
// to FLINT, larger ones to an interruptible modular or subresultant computation (resultant.cpp).
// method (tests): 0 automatic, 1 modular when the grid is small enough, 2 the subresultant chain.
void resultant(fmpz_mpoly_t R, const fmpz_mpoly_t A, const fmpz_mpoly_t B, slong var, const fmpz_mpoly_ctx_t ctx,
               int method = 0);
void discriminant(fmpz_mpoly_t D, const fmpz_mpoly_t F, slong var, const fmpz_mpoly_ctx_t ctx);

struct MP {
    fmpz_mpoly_t v;
    const fmpz_mpoly_ctx_struct* ctx;
    explicit MP(const fmpz_mpoly_ctx_t c) : ctx(c) { fmpz_mpoly_init(v, ctx); }
    MP(const MP& o) : ctx(o.ctx) { fmpz_mpoly_init(v, ctx); fmpz_mpoly_set(v, o.v, ctx); }
    MP& operator=(const MP& o) { fmpz_mpoly_set(v, o.v, ctx); return *this; }
    ~MP() { fmpz_mpoly_clear(v, ctx); }
};

class Projector {
public:
    Projector(int n) : n_(n) { fmpz_mpoly_ctx_init(ctx_, n, ORD_LEX); }
    ~Projector() {
        polys_.clear();
        fmpz_mpoly_ctx_clear(ctx_);
    }

    int level(const fmpz_mpoly_t f) const {
        for (int k = n_; k >= 1; --k)
            if (fmpz_mpoly_degree_si(f, k - 1, ctx_) > 0) return k;
        return 0;
    }

    // The id of the irreducible f (sign normalised: positive leading coefficient), added if new; -1 for a
    // constant. *flip is set when f was negated.
    int add(fmpz_mpoly_t f, bool* flip = nullptr) {
        if (flip) *flip = false;
        if (fmpz_mpoly_is_fmpz(f, ctx_)) return -1;
        fmpz_t c;
        fmpz_init(c);
        fmpz_mpoly_get_term_coeff_fmpz(c, f, 0, ctx_);
        if (fmpz_sgn(c) < 0) {
            fmpz_mpoly_neg(f, f, ctx_);
            if (flip) *flip = true;
        }
        fmpz_clear(c);
        for (size_t i = 0; i < polys_.size(); ++i)
            if (fmpz_mpoly_equal(polys_[i].v, f, ctx_)) return (int)i;
        polys_.emplace_back(ctx_);
        fmpz_mpoly_set(polys_.back().v, f, ctx_);
        levels_.push_back(level(f));
        return (int)polys_.size() - 1;
    }

    // Factor e and add its irreducible factors; returns their ids. sign/exps optional (atoms).
    std::vector<int> add_factors(const fmpz_mpoly_t e, int* sign = nullptr, std::vector<int>* exps = nullptr) {
        std::vector<int> out;
        if (sign) *sign = fmpz_mpoly_is_zero(e, ctx_) ? 0 : 1;
        if (fmpz_mpoly_is_zero(e, ctx_)) return out;
        if (fmpz_mpoly_is_fmpz(e, ctx_)) {
            if (sign) {
                fmpz_t c;
                fmpz_init(c);
                fmpz_mpoly_get_fmpz(c, e, ctx_);
                *sign = fmpz_sgn(c);
                fmpz_clear(c);
            }
            return out;
        }
        check_deadline();
        factor_budget(e);
        fmpz_mpoly_factor_t fac;
        fmpz_mpoly_factor_init(fac, ctx_);
        if (!fmpz_mpoly_factor(fac, e, ctx_)) {
            fmpz_mpoly_factor_clear(fac, ctx_);
            throw UnsupportedDomainError("cad: factorisation failed");
        }
        int s = fmpz_sgn(fac->constant);
        for (slong i = 0; i < fac->num; ++i) {
            bool flip = false;
            int id = add(fac->poly + i, &flip);
            long ex = fmpz_get_si(fac->exp + i);
            if (id < 0) continue;
            if (flip && (ex & 1)) s = -s;
            if (std::find(out.begin(), out.end(), id) == out.end() || exps) {
                out.push_back(id);
                if (exps) exps->push_back((int)ex);
            }
        }
        if (sign) *sign = s;
        fmpz_mpoly_factor_clear(fac, ctx_);
        return out;
    }

    // A FLINT factorisation cannot be interrupted either. Above kMaxTerms terms the projection gives up with the
    // coded budget error; with a deadline set, a factorisation whose estimated time exceeds the time left fails now
    // instead of after the deadline (the estimate is an upper envelope of measured fmpz_mpoly_factor times).
    void factor_budget(const fmpz_mpoly_t e) const {
        slong len = fmpz_mpoly_length(e, ctx_);
        if (len > kMaxTerms)
            throw ExpansionBudgetExceeded("cad: a projection polynomial has " + std::to_string(len) +
                                          " terms, above the budget of " + std::to_string(kMaxTerms));
        double left = deadline_remaining();
        if (left < 0 || len < 64) return;
        double est = factor_seconds(e);
        if (est > left) throw TimeBudgetExceeded("time budget exceeded (cad: factoring a polynomial with " +
                                                 std::to_string(len) + " terms)");
    }

    double factor_seconds(const fmpz_mpoly_t e) const {
        int nv = 0;
        double td = (double)fmpz_mpoly_total_degree_si(e, ctx_), len = (double)fmpz_mpoly_length(e, ctx_);
        for (int k = 0; k < n_; ++k) nv += fmpz_mpoly_degree_si(e, k, ctx_) > 0;
        double bits = std::max<double>(1.0, (double)FLINT_ABS(fmpz_mpoly_max_bits(e)));
        if (nv <= 1) return 2e-10 * td * td * (bits + td);
        return 1.5e-8 * len * td * td;
    }

    static constexpr slong kMaxTerms = 400000;

    int n_;
    fmpz_mpoly_ctx_t ctx_;
    std::vector<MP> polys_;
    std::vector<int> levels_;
};


// sum c_i x^e_i with rational coefficients "p/q", scaled to a primitive-free integer polynomial (denominators
// cleared; the sign and content are kept up to a positive factor).
inline void terms_to_mpoly(fmpz_mpoly_t out, const std::vector<std::pair<std::vector<int>, std::string>>& t, int n,
                           const fmpz_mpoly_ctx_t ctx) {
    fmpz_mpoly_zero(out, ctx);
    std::vector<fmpq> cs(t.size());
    fmpz_t L, c;
    fmpz_init(L);
    fmpz_init(c);
    fmpz_one(L);
    for (size_t i = 0; i < t.size(); ++i) {
        fmpq_init(&cs[i]);
        if (fmpq_set_str(&cs[i], t[i].second.c_str(), 10) != 0) {
            for (size_t j = 0; j <= i; ++j) fmpq_clear(&cs[j]);
            fmpz_clear(L);
            fmpz_clear(c);
            throw UnsupportedDomainError("cad: invalid rational coefficient");
        }
        fmpq_canonicalise(&cs[i]);
        fmpz_lcm(L, L, fmpq_denref(&cs[i]));
    }
    std::vector<ulong> ex(n);
    fmpz_mpoly_t term;
    fmpz_mpoly_init(term, ctx);
    for (size_t i = 0; i < t.size(); ++i) {
        if ((int)t[i].first.size() != n) {
            for (auto& q : cs) fmpq_clear(&q);
            fmpz_mpoly_clear(term, ctx);
            fmpz_clear(L);
            fmpz_clear(c);
            throw UnsupportedDomainError("cad: bad exponent vector");
        }
        for (int v = 0; v < n; ++v) ex[v] = (ulong)t[i].first[v];
        fmpz_divexact(c, L, fmpq_denref(&cs[i]));
        fmpz_mul(c, c, fmpq_numref(&cs[i]));
        fmpz_mpoly_zero(term, ctx);
        fmpz_mpoly_set_coeff_fmpz_ui(term, c, ex.data(), ctx);
        fmpz_mpoly_add(out, out, term, ctx);
    }
    fmpz_mpoly_clear(term, ctx);
    for (auto& q : cs) fmpq_clear(&q);
    fmpz_clear(L);
    fmpz_clear(c);
}

}  // namespace wolfsymb::cad::detail
