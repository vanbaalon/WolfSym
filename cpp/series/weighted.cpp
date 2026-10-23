// Weighted multivariate truncation through a grading variable: substitute
// x -> a + t^w (x - a) (or x -> x t^-w at infinity), expand in t at 0 and
// read the coefficient of t^k as the part of weight k.
#include <numeric>

#include "core/error.hpp"
#include "expr/ops.hpp"
#include "series/series.hpp"

namespace wolfsymb {

Expr GradedSeries::truncate() const {
    std::vector<Expr> t;
    for (const auto& [w, e] : parts) t.push_back(e);
    return add(ctx, t);
}

GradedSeries series_weighted(const Expr& e, const std::vector<WeightedVar>& vars, const Num& order) {
    if (vars.empty()) throw UnsupportedDomainError("series_weighted: no variables");
    Context* ctx = e.ctx();
    Expr t;
    for (int k = 1;; ++k) {
        t = symbol(ctx, "wsGrade" + std::to_string(k));
        bool used = depends_on(e, t);
        for (const auto& v : vars) used = used || (v.point && depends_on(v.point, t));
        if (!used) break;
    }
    // Integer exponents throughout: with D the lcm of the weight denominators,
    // expand in s = t^(1/D), so x -> s^(D w) x and the order becomes D * order.
    long D = 1;
    for (const auto& v : vars) {
        if (!v.weight.is_positive_real()) throw UnsupportedDomainError("series_weighted: weights must be positive rationals");
        if (!fmpz_fits_si(fmpq_denref(v.weight.re()))) throw UnsupportedDomainError("series_weighted: weight denominator too large");
        D = std::lcm(D, fmpz_get_si(fmpq_denref(v.weight.re())));
    }
    ExprMap<Expr> subs;
    for (const auto& v : vars) {
        if (v.var.kind() != Kind::Symbol) throw UnsupportedDomainError("series_weighted: variables must be symbols");
        Expr tw = pow(t, number(ctx, v.weight * Num(D)));
        if (v.at_infinity) subs.emplace(v.var, div(v.var, tw));
        else if (!v.point || is_zero(v.point)) subs.emplace(v.var, mul(tw, v.var));
        else subs.emplace(v.var, add(v.point, mul(tw, sub(v.var, v.point))));
    }
    SeriesResult s = series(substitute(e, subs), t, ctx->zero(), false, order * Num(D));
    // A prefactor t^alpha shifts the weights; anything else is not graded.
    Num shift(0);
    if (!is_one(s.prefactor)) {
        auto [b, x] = split_power(s.prefactor);
        if (b != t || !is_number(x) || !num_of(x).is_real())
            throw UnsupportedDomainError("series_weighted: the expansion has a non-power prefactor");
        shift = num_of(x);
    }
    GradedSeries g;
    g.order = order;
    g.ctx = ctx;
    for (size_t i = 0; i < s.coeffs.size(); ++i) {
        if (is_zero(s.coeffs[i])) continue;
        Num w = (Num(s.start + (long)i, (unsigned long)s.den) + shift) / Num(D);
        if (w.compare(order) > 0) continue;
        g.parts.emplace_back(w, s.coeffs[i]);
    }
    return g;
}

}  // namespace wolfsymb
