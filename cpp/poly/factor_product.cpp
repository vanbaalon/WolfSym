// Factorisation of a product given as a product (see factor_product.hpp).
//
// factor() works on the canonical rational form, which multiplies a product out before FLINT factors it: for
// (f1)(f2)(f3) with three 8-term polynomials in 3 variables that is a 140-term polynomial and ~450 us in
// fmpz_mpoly_factor, against ~15 us per given factor. Factorisation over Q is unique once each irreducible
// factor is normalised (content 1, positive leading coefficient in the space's term order), so factoring the
// given factors separately, in the same space, and multiplying the pieces (mul merges equal bases) gives the
// same result as factoring the expanded product.
#include "poly/factor_product.hpp"

#include <flint/fmpq_mpoly.h>
#include <flint/fmpq_mpoly_factor.h>

#include <vector>

#include "core/deadline.hpp"
#include "expr/ops.hpp"
#include "poly/mpoly.hpp"
#include "poly/rational.hpp"
#include "poly/univariate.hpp"

namespace wolfsymb {

using namespace poly_detail;

std::optional<Expr> factor_product_fast(const Expr& e) {
    Context* ctx = e.ctx();
    std::vector<std::pair<Expr, long>> given;  // (base, exponent)
    Num coeff(1);
    long pieces = 0;
    auto take = [&](const Expr& f) {
        if (f.kind() == Kind::Pow) {
            auto& p = as<PowNode>(f);
            if (!is_number(p.exp) || !num_of(p.exp).fits_si() || num_of(p.exp).get_si() < 1) return false;
            given.push_back({p.base, num_of(p.exp).get_si()});
            pieces += num_of(p.exp).get_si();
        } else {
            given.push_back({f, 1});
            ++pieces;
        }
        return true;
    };
    if (e.kind() == Kind::Mul) {
        auto& m = as<MulNode>(e);
        coeff = m.coeff;
        for (const Expr& f : m.factors)
            if (!take(f)) return std::nullopt;
    } else if (e.kind() == Kind::Pow) {
        if (!take(e)) return std::nullopt;
    } else {
        return std::nullopt;
    }
    if (pieces < 2 || !coeff.is_real()) return std::nullopt;
    check_exponents_fit(e);
    ExprSet gens;
    collect_gens(e, Mode::Rational, gens);
    Space s(ctx, gens);
    RationalConverter conv(s);
    std::vector<MP> polys;
    polys.reserve(given.size());
    for (auto& [b, k] : given) {
        MP p(s.ctx());
        if (!to_poly_q(s, conv, b, p)) return std::nullopt;  // a denominator, I, or zero
        polys.push_back(std::move(p));
    }
    std::vector<Expr> parts{number(ctx, coeff)};
    for (size_t j = 0; j < given.size(); ++j) {
        check_deadline();
        long kj = given[j].second;
        fmpq_mpoly_factor_t f;
        fmpq_mpoly_factor_init(f, s.ctx());
        if (!fmpq_mpoly_factor(f, polys[j].get(), s.ctx())) {
            fmpq_mpoly_factor_clear(f, s.ctx());
            return std::nullopt;
        }
        fmpq_mpoly_factor_make_integral(f, s.ctx());
        Num constant(f->constant, Num(0).im());
        for (slong i = 0; i < f->num; ++i) {
            MP base(s.ctx());
            fmpq_mpoly_set(base.get(), f->poly + i, s.ctx());
            // Normalise each factor as factor() does: positive leading coefficient, content 1.
            fmpq_t cnt, lc;
            fmpq_init(cnt);
            fmpq_init(lc);
            fmpq_mpoly_content(cnt, base.get(), s.ctx());
            fmpq_mpoly_get_term_coeff_fmpq(lc, base.get(), 0, s.ctx());
            if (fmpq_sgn(lc) < 0) fmpq_neg(cnt, cnt);
            fmpq_mpoly_scalar_div_fmpq(base.get(), base.get(), cnt, s.ctx());
            long k = fmpz_get_si(f->exp + i);
            constant = constant * Num(cnt, Num(0).im()).pow_si(k);
            fmpq_clear(cnt);
            fmpq_clear(lc);
            parts.push_back(pow(s.to_expr(base), integer(ctx, k * kj)));
        }
        fmpq_mpoly_factor_clear(f, s.ctx());
        parts.push_back(number(ctx, constant.pow_si(kj)));
    }
    return mul(ctx, parts);
}

}  // namespace wolfsymb
