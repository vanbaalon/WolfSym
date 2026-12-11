// Arithmetic on truncated series (SeriesResult): sums, products, inverses, powers and
// derivatives of already computed expansions.
#include "core/deadline.hpp"
#include "core/error.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "numeric/zero_test.hpp"
#include "poly/poly.hpp"
#include "series/series.hpp"

#include <algorithm>
#include <functional>
#include <map>
#include <optional>
#include <numeric>
#include <vector>

namespace wolfsymb {

// ---------------------------------------------------------------- arithmetic on truncated series

namespace {

void check_compatible(const SeriesResult& a, const SeriesResult& b) {
    if (a.var != b.var || a.at_infinity != b.at_infinity || (!a.at_infinity && a.point != b.point))
        throw UnsupportedDomainError("series: operands are expansions at different points or in different variables");
}

// Re-index to a finer denominator.
SeriesResult refine(const SeriesResult& a, long den) {
    if (den == a.den) return a;
    long f = den / a.den;
    SeriesResult r = a;
    r.den = den;
    r.start = a.start * f;
    r.end = a.end * f;
    r.coeffs.assign((size_t)std::max<long>(0, (long)a.coeffs.size() * f - (f - 1)), a.var.ctx()->zero());
    for (size_t i = 0; i < a.coeffs.size(); ++i) r.coeffs[i * f] = a.coeffs[i];
    return r;
}

Expr coeff_at(const SeriesResult& a, long k) {
    if (k < a.start || k - a.start >= (long)a.coeffs.size()) return a.var.ctx()->zero();
    return a.coeffs[k - a.start];
}

SeriesResult with_coeffs(const SeriesResult& like, long start, long end, std::vector<Expr> cs, Expr pre) {
    SeriesResult r = like;
    r.prefactor = std::move(pre);
    r.end = end;
    // Drop leading zeros.
    size_t i = 0;
    while (i < cs.size() && is_zero(cs[i])) ++i;
    r.start = i < cs.size() ? start + (long)i : end;
    r.coeffs.assign(cs.begin() + (long)i, cs.end());
    return r;
}

}  // namespace

SeriesResult series_add(const SeriesResult& a0, const SeriesResult& b0) {
    check_compatible(a0, b0);
    long den = std::lcm(a0.den, b0.den);
    SeriesResult a = refine(a0, den), b = refine(b0, den);
    bool az = a.valuation() >= a.end, bz = b.valuation() >= b.end;
    if (a.prefactor != b.prefactor && !az && !bz)
        throw UnsupportedDomainError("series: sum of series with different non-analytic factors");
    Expr pre = az ? b.prefactor : a.prefactor;
    long start = std::min(a.start, b.start), end = std::min(a.end, b.end);
    std::vector<Expr> cs;
    for (long k = start; k < end; ++k) cs.push_back(together(add(coeff_at(a, k), coeff_at(b, k))));
    return with_coeffs(a, start, end, std::move(cs), pre);
}

SeriesResult series_neg(const SeriesResult& a) {
    SeriesResult r = a;
    for (auto& c : r.coeffs) c = neg(c);
    return r;
}

SeriesResult series_mul(const SeriesResult& a0, const SeriesResult& b0) {
    check_compatible(a0, b0);
    long den = std::lcm(a0.den, b0.den);
    SeriesResult a = refine(a0, den), b = refine(b0, den);
    long va = a.valuation(), vb = b.valuation();
    long end = std::min(a.end + vb, b.end + va);
    long start = va + vb;
    Context* ctx = a.var.ctx();
    std::vector<Expr> cs;
    for (long k = start; k < end; ++k) {
        std::vector<Expr> parts;
        for (long i = va; i <= k - vb; ++i) {
            Expr x = coeff_at(a, i), y = coeff_at(b, k - i);
            if (!is_zero(x) && !is_zero(y)) parts.push_back(mul(x, y));
        }
        cs.push_back(together(add(ctx, parts)));
    }
    return with_coeffs(a, start, end, std::move(cs), mul(a.prefactor, b.prefactor));
}

SeriesResult series_inv(const SeriesResult& a) {
    long va = a.valuation();
    if (va >= a.end) throw DivisionByZeroError("series: division by a series with no known nonzero term");
    Context* ctx = a.var.ctx();
    Expr a0 = coeff_at(a, va);
    Expr inv0 = together(pow(a0, ctx->minus_one()));
    long n_terms = a.end - va;  // relative precision
    std::vector<Expr> q{inv0};
    for (long n = 1; n < n_terms; ++n) {
        std::vector<Expr> parts;
        for (long i = 1; i <= n; ++i) {
            Expr x = coeff_at(a, va + i);
            if (!is_zero(x)) parts.push_back(mul(x, q[n - i]));
        }
        q.push_back(together(neg(mul(inv0, add(ctx, parts)))));
    }
    return with_coeffs(a, -va, -va + n_terms, std::move(q), pow(a.prefactor, ctx->minus_one()));
}

SeriesResult series_pow(const SeriesResult& a, long k) {
    if (k < 0) return series_inv(series_pow(a, -k));
    SeriesResult result = a;
    Context* ctx = a.var.ctx();
    result.prefactor = ctx->one();
    result.start = 0;
    result.coeffs = {ctx->one()};
    result.end = a.end - a.valuation();  // 1 is known to the relative precision of a
    result.den = a.den;
    SeriesResult base = a;
    bool first = true;
    while (k) {
        if (k & 1) {
            result = first ? base : series_mul(result, base);
            first = false;
        }
        k >>= 1;
        if (k) base = series_mul(base, base);
    }
    return result;
}

SeriesResult series_diff(const SeriesResult& a) {
    Context* ctx = a.var.ctx();
    if (a.prefactor != ctx->one()) {
        // d(P S) = P (S' + (P'/P) S)
        Expr g = together(div(diff(a.prefactor, a.var), a.prefactor));
        SeriesResult s = a;
        s.prefactor = ctx->one();
        SeriesResult gs = series_from_expr_like(g, s);
        SeriesResult r = series_add(series_diff(s), series_mul(gs, s));
        r.prefactor = a.prefactor;
        return r;
    }
    std::vector<Expr> cs;
    long shift = a.at_infinity ? a.den : -a.den;
    Expr t = a.t_expr();
    for (size_t i = 0; i < a.coeffs.size(); ++i) {
        long k = a.start + (long)i;
        Num q(k, (unsigned long)a.den);
        Expr dc = diff(a.coeffs[i], a.var);
        Expr v = a.at_infinity ? sub(mul(dc, a.var), scale(q, a.coeffs[i])) : add(mul(dc, t), scale(q, a.coeffs[i]));
        cs.push_back(together(v));
    }
    return with_coeffs(a, a.start + shift, a.end + shift, std::move(cs), ctx->one());
}

SeriesResult series_from_expr_like(const Expr& e, const SeriesResult& like) {
    Num order = Num(like.end - 1, (unsigned long)like.den);
    SeriesResult s = series(e, like.var, like.at_infinity ? like.var.ctx()->zero() : like.point, like.at_infinity,
                            order);
    return s;
}

namespace {

// e as a Laurent polynomial in var whose terms are already monomials in var (an expanded sum, as
// Expand gives): power -> the terms of its coefficient; nullopt when a term has var inside another factor.
std::optional<std::map<long, std::vector<Expr>>> laurent_terms(const Expr& e, const Expr& var) {
    Context* ctx = e.ctx();
    std::map<long, std::vector<Expr>> out;
    auto take = [&](const Num& c0, const Expr& t0) -> bool {
        auto [k0, t] = split_coeff(t0);              // a product carries its numeric factor outside its factors
        long p = 0;
        std::vector<Expr> rest{number(ctx, c0 * k0)};
        std::vector<Expr> fs = t.kind() == Kind::Mul ? as<MulNode>(t).factors : std::vector<Expr>{t};
        for (auto& x : fs) {
            if (x == var) { p += 1; continue; }
            if (x.kind() == Kind::Pow && as<PowNode>(x).base == var) {
                const Expr& k = as<PowNode>(x).exp;
                if (!is_integer_number(k) || !num_of(k).fits_si()) return false;
                p += num_of(k).get_si();
                continue;
            }
            if (depends_on(x, var)) return false;
            rest.push_back(x);
        }
        out[p].push_back(mul(ctx, rest));
        return true;
    };
    if (e.kind() == Kind::Add) {
        auto& a = as<AddNode>(e);
        for (size_t i = 0; i < a.terms.size(); ++i) {
            check_deadline();
            if (!take(a.coeffs[i], a.terms[i])) return std::nullopt;
        }
        if (!a.constant.is_zero()) out[0].push_back(number(ctx, a.constant));
    } else if (is_number(e)) {
        if (!is_zero(e)) out[0].push_back(e);
    } else if (!take(Num(1), e)) {
        return std::nullopt;
    }
    return out;
}

}  // namespace

SeriesResult series_from_expr_for_product(const Expr& e, const SeriesResult& like) {
    if (!like.at_infinity && is_zero(like.point) && like.var.kind() == Kind::Symbol && like.prefactor == like.var.ctx()->one()
        && !is_zero(e)) {
        // An expanded Laurent polynomial in the variable (Series[...] * Expand[...]): its coefficients are read off and
        // only those the product keeps are formed; the general expansion would build every term, often far past the
        // truncation order (a Mack-polynomial kernel: powers up to 100 for a series known to order 6).
        if (auto terms = laurent_terms(e, like.var); terms && !terms->empty()) {
            Context* ctx = like.var.ctx();
            long va = std::min(like.valuation(), like.end);
            long span = like.end - va;
            long den = like.den;
            long start = terms->begin()->first * den, end = start + span;
            std::vector<Expr> cs((size_t)std::max<long>(span, 0), ctx->zero());
            for (auto& [p, parts] : *terms) {
                long k = p * den;
                if (k >= end) break;
                check_deadline();
                cs[(size_t)(k - start)] = together(add(ctx, parts));
            }
            SeriesResult s;
            s.var = like.var;
            s.point = like.point;
            s.at_infinity = false;
            s.den = den;
            s.prefactor = ctx->one();
            return with_coeffs(s, start, end, std::move(cs), ctx->one());
        }
    }
    SeriesResult s = series_from_expr_like(e, like);
    if (is_zero(e)) return s;
    long va = std::min(like.valuation(), like.end);
    long span = like.end - va;  // the relative precision to keep
    Expr point = like.at_infinity ? like.var.ctx()->zero() : like.point;
    // a factor whose expansion so far has no known term: look deeper (bounded)
    for (int k = 0; k < 6 && s.valuation() >= s.end; ++k) {
        long deeper = s.end + (span + 1) * (2L << k);
        s = series(e, like.var, point, like.at_infinity, Num(deeper - 1, (unsigned long)s.den));
    }
    if (s.valuation() >= s.end) return s;
    long den = std::lcm(like.den, s.den);
    long need = span * (den / like.den) + s.valuation() * (den / s.den);   // the end needed, in units 1/den
    if (s.end * (den / s.den) < need)
        s = series(e, like.var, point, like.at_infinity, Num(need - 1, (unsigned long)den));
    return s;
}

}  // namespace wolfsymb
