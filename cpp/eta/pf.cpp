#include "eta/pf.hpp"

#include <flint/fmpz.h>

#include "expr/ops.hpp"
#include "poly/poly.hpp"
#include "series/series.hpp"

namespace wolfsymb {

namespace {

Num binom(long n, long k) {
    if (k < 0 || k > n) return Num(0);
    fmpz_t r;
    fmpz_init(r);
    fmpz_bin_uiui(r, (ulong)n, (ulong)k);
    Num v(r);
    fmpz_clear(r);
    return v;
}

Expr scaled(const Num& c, const Expr& e) {
    if (c.is_zero() || wolfsymb::is_zero(e)) return e.ctx()->zero();
    if (is_number(e)) return number(e.ctx(), c * num_of(e));
    return together(scale(c, e));
}

void put(std::vector<Expr>& v, size_t i, const Expr& c, Context* ctx) {
    if (wolfsymb::is_zero(c)) return;
    if (v.size() <= i) v.resize(i + 1, ctx->zero());
    v[i] = pf_add(v[i], c);
}

// Taylor shift: q(t) = p(t + d), coefficients low to high.
std::vector<Expr> taylor_shift(const std::vector<Expr>& p, const Num& d, Context* ctx) {
    if (d.is_zero()) return p;
    std::vector<Expr> q(p.size(), ctx->zero());
    for (size_t k = 0; k < p.size(); ++k) {
        if (wolfsymb::is_zero(p[k])) continue;
        Num dp(1);
        for (size_t l = k + 1; l-- > 0;) {  // l = k .. 0, d^(k-l)
            q[l] = pf_add(q[l], scaled(binom((long)k, (long)l) * dp, p[k]));
            dp = dp * d;
        }
    }
    return q;
}

}  // namespace

Expr pf_add(const Expr& a, const Expr& b) {
    if (wolfsymb::is_zero(a)) return b;
    if (wolfsymb::is_zero(b)) return a;
    if (is_number(a) && is_number(b)) return number(a.ctx(), num_of(a) + num_of(b));
    return together(add(a, b));
}

Expr pf_mul(const Expr& a, const Expr& b) {
    if (wolfsymb::is_zero(a) || wolfsymb::is_zero(b)) return a.ctx()->zero();
    if (is_number(a) && is_number(b)) return number(a.ctx(), num_of(a) * num_of(b));
    if (is_number(a)) return scaled(num_of(a), b);
    if (is_number(b)) return scaled(num_of(b), a);
    return together(mul(a, b));
}

void PF::trim() {
    while (!poly_.empty() && wolfsymb::is_zero(poly_.back())) poly_.pop_back();
    for (auto it = poles_.begin(); it != poles_.end();) {
        auto& v = it->second;
        while (!v.empty() && wolfsymb::is_zero(v.back())) v.pop_back();
        it = v.empty() ? poles_.erase(it) : std::next(it);
    }
}

PF PF::constant(const Expr& c) {
    PF r;
    r.ctx_ = c.ctx();
    if (!wolfsymb::is_zero(c)) r.poly_.push_back(is_number(c) ? c : together(c));
    return r;
}

PF PF::monomial(const Expr& c, long k, Context* ctx) {
    if (k < 0) return pole(c, Num(0), -k, ctx);
    PF r;
    r.ctx_ = ctx;
    if (!wolfsymb::is_zero(c)) {
        r.poly_.assign((size_t)k + 1, ctx->zero());
        r.poly_[k] = c;
    }
    return r;
}

PF PF::pole(const Expr& c, const Num& a, long j, Context* ctx) {
    PF r;
    r.ctx_ = ctx;
    if (!wolfsymb::is_zero(c)) {
        auto& v = r.poles_[a];
        v.assign((size_t)j, ctx->zero());
        v[j - 1] = c;
    }
    return r;
}

Expr PF::constant_term() const { return poly_.empty() ? ctx_->zero() : poly_[0]; }

PF PF::operator+(const PF& o) const {
    if (is_zero()) return o;
    if (o.is_zero()) return *this;
    PF r = *this;
    for (size_t k = 0; k < o.poly_.size(); ++k) put(r.poly_, k, o.poly_[k], ctx_);
    for (auto& [a, v] : o.poles_)
        for (size_t j = 0; j < v.size(); ++j) put(r.poles_[a], j, v[j], ctx_);
    r.trim();
    return r;
}

PF& PF::operator+=(const PF& o) {
    if (o.is_zero()) return *this;
    if (!ctx_) ctx_ = o.ctx_;
    for (size_t k = 0; k < o.poly_.size(); ++k) put(poly_, k, o.poly_[k], ctx_);
    for (auto& [a, v] : o.poles_) {
        auto& mine = poles_[a];
        for (size_t j = 0; j < v.size(); ++j) put(mine, j, v[j], ctx_);
    }
    return *this;
}

PF PF::operator-() const { return is_zero() ? *this : scale(ctx_->minus_one()); }

PF PF::scale(const Expr& c) const {
    if (is_zero() || wolfsymb::is_zero(c)) { PF z; z.ctx_ = ctx_ ? ctx_ : c.ctx(); return z; }
    PF r = *this;
    for (auto& p : r.poly_) p = pf_mul(p, c);
    for (auto& [a, v] : r.poles_)
        for (auto& x : v) x = pf_mul(x, c);
    r.trim();
    return r;
}

PF PF::operator*(const PF& o) const {
    if (is_zero() || o.is_zero()) { PF z; z.ctx_ = ctx_ ? ctx_ : o.ctx_; return z; }
    Context* ctx = ctx_;
    PF r;
    r.ctx_ = ctx;
    // polynomial x polynomial
    for (size_t i = 0; i < poly_.size(); ++i) {
        if (wolfsymb::is_zero(poly_[i])) continue;
        for (size_t j = 0; j < o.poly_.size(); ++j)
            if (!wolfsymb::is_zero(o.poly_[j])) put(r.poly_, i + j, pf_mul(poly_[i], o.poly_[j]), ctx);
    }
    // polynomial x poles at a: in t = u - a, (sum q_i t^i)(sum c_j t^-j); t^n with n >= 0 back to u.
    auto poly_times_poles = [&](const std::vector<Expr>& P, const Num& a, const std::vector<Expr>& c) {
        if (P.empty()) return;
        std::vector<Expr> q = taylor_shift(P, a, ctx);
        std::vector<Expr> pos;
        for (size_t i = 0; i < q.size(); ++i) {
            if (wolfsymb::is_zero(q[i])) continue;
            for (size_t j = 0; j < c.size(); ++j) {
                if (wolfsymb::is_zero(c[j])) continue;
                long n = (long)i - (long)(j + 1);
                Expr t = pf_mul(q[i], c[j]);
                if (n < 0) put(r.poles_[a], (size_t)(-n - 1), t, ctx);
                else put(pos, (size_t)n, t, ctx);
            }
        }
        std::vector<Expr> back = taylor_shift(pos, -a, ctx);
        for (size_t k = 0; k < back.size(); ++k) put(r.poly_, k, back[k], ctx);
    };
    for (auto& [a, c] : o.poles_) poly_times_poles(poly_, a, c);
    for (auto& [a, c] : poles_) poly_times_poles(o.poly_, a, c);
    // poles x poles
    for (auto& [a, c] : poles_)
        for (auto& [b, e] : o.poles_)
            for (size_t j0 = 0; j0 < c.size(); ++j0) {
                if (wolfsymb::is_zero(c[j0])) continue;
                for (size_t l0 = 0; l0 < e.size(); ++l0) {
                    if (wolfsymb::is_zero(e[l0])) continue;
                    Expr t = pf_mul(c[j0], e[l0]);
                    long j = (long)j0 + 1, l = (long)l0 + 1;
                    if (a == b) {
                        put(r.poles_[a], (size_t)(j + l - 1), t, ctx);
                        continue;
                    }
                    // 1/((u-a)^j (u-b)^l) = sum_r A_r (u-a)^-r + sum_r B_r (u-b)^-r, d = a - b:
                    //   A_r = (-1)^(j-r) C(j+l-r-1, l-1) d^-(j+l-r),  B_r = (-1)^(l-r) C(j+l-r-1, j-1) (-d)^-(j+l-r)
                    Num d = a - b, md = -d;
                    for (long rr = 1; rr <= j; ++rr) {
                        Num A = binom(j + l - rr - 1, l - 1) * d.pow_si(-(j + l - rr));
                        if ((j - rr) % 2) A = -A;
                        put(r.poles_[a], (size_t)(rr - 1), scaled(A, t), ctx);
                    }
                    for (long rr = 1; rr <= l; ++rr) {
                        Num B = binom(j + l - rr - 1, j - 1) * md.pow_si(-(j + l - rr));
                        if ((l - rr) % 2) B = -B;
                        put(r.poles_[b], (size_t)(rr - 1), scaled(B, t), ctx);
                    }
                }
            }
    r.trim();
    return r;
}

PF PF::shift(const Num& d) const {
    if (d.is_zero() || is_zero()) return *this;
    PF r;
    r.ctx_ = ctx_;
    r.poly_ = taylor_shift(poly_, d, ctx_);
    for (auto& [a, v] : poles_) r.poles_[a - d] = v;  // (u + d - a) = (u - (a - d))
    r.trim();
    return r;
}

PF PF::diff() const {
    PF r;
    r.ctx_ = ctx_;
    for (size_t k = 1; k < poly_.size(); ++k) put(r.poly_, k - 1, scaled(Num((long)k), poly_[k]), ctx_);
    for (auto& [a, v] : poles_)
        for (size_t j = 0; j < v.size(); ++j) put(r.poles_[a], j + 1, scaled(Num(-(long)(j + 1)), v[j]), ctx_);
    r.trim();
    return r;
}

bool PF::operator==(const PF& o) const {
    if (poly_.size() != o.poly_.size() || poles_.size() != o.poles_.size()) return false;
    for (size_t k = 0; k < poly_.size(); ++k)
        if (poly_[k] != o.poly_[k]) return false;
    auto it = o.poles_.begin();
    for (auto& [a, v] : poles_) {
        if (a != it->first || v.size() != it->second.size()) return false;
        for (size_t j = 0; j < v.size(); ++j)
            if (v[j] != it->second[j]) return false;
        ++it;
    }
    return true;
}

Expr PF::to_expr(const Expr& u) const {
    Context* ctx = u.ctx();
    std::vector<Expr> terms;
    for (size_t k = 0; k < poly_.size(); ++k)
        if (!wolfsymb::is_zero(poly_[k])) terms.push_back(mul(poly_[k], pow_si(u, (long)k)));
    for (auto& [a, v] : poles_) {
        Expr base = a.is_zero() ? u : sub(u, number(ctx, a));
        for (size_t j = 0; j < v.size(); ++j)
            if (!wolfsymb::is_zero(v[j])) terms.push_back(mul(v[j], pow_si(base, -(long)(j + 1))));
    }
    return add(ctx, terms);
}

PF PF::from_expr(const Expr& r, const Expr& u) {
    Context* ctx = u.ctx();
    if (!depends_on(r, u)) return constant(r);
    // Structural conversion (sums, products, integer powers, linear denominators); a general
    // denominator falls back to factorisation over Q(i) and Laurent coefficients at each root.
    std::function<PF(const Expr&)> conv = [&](const Expr& e) -> PF {
        if (!depends_on(e, u)) return constant(e);
        if (e == u) return monomial(ctx->one(), 1, ctx);
        switch (e.kind()) {
            case Kind::Add: {
                auto& s = as<AddNode>(e);
                PF acc = constant(number(ctx, s.constant));
                for (size_t i = 0; i < s.terms.size(); ++i) acc = acc + conv(s.terms[i]).scale(number(ctx, s.coeffs[i]));
                return acc;
            }
            case Kind::Mul: {
                auto& m = as<MulNode>(e);
                PF acc = constant(number(ctx, m.coeff));
                std::vector<Expr> plain;
                for (auto& f : m.factors) {
                    if (!depends_on(f, u)) { plain.push_back(f); continue; }
                    acc = acc * conv(f);
                }
                return plain.empty() ? acc : acc.scale(wolfsymb::mul(ctx, plain));
            }
            case Kind::Pow: {
                auto& p = as<PowNode>(e);
                if (!is_integer_number(p.exp) || !num_of(p.exp).fits_si()) break;
                long n = num_of(p.exp).get_si();
                if (n >= 0) {
                    PF b = conv(p.base), acc = constant(ctx->one());
                    for (long i = 0; i < n; ++i) acc = acc * b;
                    return acc;
                }
                if (degree(p.base, u) == 1) {  // (alpha u + beta)^n = alpha^n (u - a)^n
                    Expr ex = expand(p.base);
                    Expr alpha = coeff(ex, u), beta = substitute(ex, ExprMap<Expr>{{u, ctx->zero()}});
                    Expr a = together(neg(div(beta, alpha)));
                    if (is_number(a) && is_number(together(alpha)))
                        return pole(number(ctx, num_of(together(alpha)).pow_si(n)), num_of(a), -n, ctx);
                }
                break;
            }
            default:
                break;
        }
        // General case.
        Expr t = together(e);
        auto [num, den] = fraction(t);
        Expr fac = factor(den, true);
        std::vector<Expr> factors = fac.kind() == Kind::Mul ? as<MulNode>(fac).factors : std::vector<Expr>{fac};
        PF out;
        out.ctx_ = ctx;
        std::vector<Expr> pole_parts;
        for (const Expr& f : factors) {
            auto [b, k] = split_power(f);
            if (!depends_on(b, u)) continue;
            if (degree(b, u) != 1) throw UnsupportedDomainError("eta: rational coefficients must have poles at Gaussian rational points");
            Expr alpha = coeff(b, u), beta = substitute(expand(b), ExprMap<Expr>{{u, ctx->zero()}});
            Expr a = together(neg(div(beta, alpha)));
            if (!is_number(a)) throw UnsupportedDomainError("eta: rational coefficients must have poles at Gaussian rational points");
            long mult = num_of(k).get_si();
            SeriesResult s = series(t, u, a, false, Num(-1));
            for (long j = 1; j <= mult; ++j) {
                Expr c = together(s.coefficient(Num(-j)));
                out = out + pole(c, num_of(a), j, ctx);
                pole_parts.push_back(wolfsymb::mul(c, pow_si(sub(u, a), -j)));
            }
        }
        Expr poly = together(sub(t, wolfsymb::add(ctx, pole_parts)));
        if (depends_on(fraction(poly).second, u)) throw Error("InternalError", "E_INTERNAL", "eta: partial fractions failed");
        Expr ex = expand(poly);
        long dg = degree(ex, u);
        for (long k = 0; k <= dg; ++k) {
            Expr c = k == 0 ? substitute(ex, ExprMap<Expr>{{u, ctx->zero()}}) : coeff(ex, pow_si(u, k));
            if (k > 0) c = substitute(c, ExprMap<Expr>{{u, ctx->zero()}});  // (coeff keeps the other u-free factors only)
            out = out + monomial(together(c), k, ctx);
        }
        return out;
    };
    return conv(r);
}

}  // namespace wolfsymb
