// Irreducible-factor pools of FLINT multivariate polynomials for the CAD projection (project.cpp) and the
// cylindrical algebraic covering (cover.cpp). Internal header.
#pragma once

#include <flint/fmpq.h>
#include <flint/fmpz_mpoly.h>
#include <flint/fmpz_mpoly_factor.h>

#include <algorithm>
#include <string>
#include <unordered_map>
#include <vector>

#include "core/deadline.hpp"
#include "core/error.hpp"

namespace wolfsymb::cad::detail {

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
