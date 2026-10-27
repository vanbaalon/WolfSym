// Expansions at x -> -infinity: the series of f(-y) at y -> +infinity, mapped back to x = -y.
// Coefficients keep the form sum c_k x^-k (integer exponents only; a fractional power of a
// negative variable is branch dependent) with logarithms written log(-x).
#include "core/error.hpp"
#include "expr/ops.hpp"
#include "series/internal.hpp"
#include "series/series.hpp"

namespace wolfsymb {

std::vector<SeriesResult> series_parts_minus_infinity(const Expr& e, const Expr& var, const Num& order) {
    Context* ctx = var.ctx();
    series_detail::check_args(e, var, ctx->zero(), true);
    Expr y = series_detail::fresh_symbol(ctx, e, "serminf");
    Expr g = substitute(e, ExprMap<Expr>{{var, neg(y)}});
    std::vector<SeriesResult> parts = series_parts(g, y, ctx->zero(), true, order);
    ExprMap<Expr> back{{y, neg(var)}};
    for (SeriesResult& s : parts) {
        if (s.den != 1)
            throw UnsupportedDomainError("series at -infinity: a fractional power of 1/x is branch dependent; expand f(-y) at +infinity");
        s.var = var;
        s.prefactor = substitute(s.prefactor, back);
        for (size_t i = 0; i < s.coeffs.size(); ++i) {
            long k = s.start + (long)i;
            Expr c = substitute(s.coeffs[i], back);
            s.coeffs[i] = k % 2 != 0 ? neg(c) : c;
        }
    }
    return parts;
}

}  // namespace wolfsymb
