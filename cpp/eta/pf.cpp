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

void put(std::vector<PFCoef>& v, size_t i, const PFCoef& c) {
    if (c.is_zero()) return;
    if (v.size() <= i) v.resize(i + 1);
    v[i] = v[i] + c;
}

// Taylor shift: q(t) = p(t + d), coefficients low to high.
std::vector<PFCoef> taylor_shift(const std::vector<PFCoef>& p, const Num& d) {
    if (d.is_zero()) return p;
    std::vector<PFCoef> q(p.size());
    for (size_t k = 0; k < p.size(); ++k) {
        if (p[k].is_zero()) continue;
        Num dp(1);
        for (size_t l = k + 1; l-- > 0;) {  // l = k .. 0, d^(k-l)
            q[l] = q[l] + p[k].scaled(binom((long)k, (long)l) * dp);
            dp = dp * d;
        }
    }
    return q;
}

}  // namespace

PFCoef PFCoef::of(const Expr& e) {
    if (is_number(e)) return PFCoef(num_of(e));
    Expr t = together(e);
    if (is_number(t)) return PFCoef(num_of(t));
    PFCoef c;
    c.e_ = t;
    return c;
}

PFCoef PFCoef::operator+(const PFCoef& o) const {
    if (is_zero()) return o;
    if (o.is_zero()) return *this;
    if (is_num() && o.is_num()) return PFCoef(n_ + o.n_);
    Context* ctx = e_ ? e_.ctx() : o.e_.ctx();
    return of(add(expr(ctx), o.expr(ctx)));
}

PFCoef PFCoef::operator*(const PFCoef& o) const {
    if (is_zero() || o.is_zero()) return PFCoef();
    if (is_num() && o.is_num()) return PFCoef(n_ * o.n_);
    if (is_num()) return o.scaled(n_);
    if (o.is_num()) return scaled(o.n_);
    return of(mul(e_, o.e_));
}

PFCoef PFCoef::scaled(const Num& c) const {
    if (c.is_zero() || is_zero()) return PFCoef();
    if (is_num()) return PFCoef(n_ * c);
    return of(scale(c, e_));
}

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
    while (!poly_.empty() && poly_.back().is_zero()) poly_.pop_back();
    for (auto it = poles_.begin(); it != poles_.end();) {
        auto& v = it->second;
        while (!v.empty() && v.back().is_zero()) v.pop_back();
        it = v.empty() ? poles_.erase(it) : std::next(it);
    }
}

PF PF::constant(const Expr& c) {
    PF r;
    r.ctx_ = c.ctx();
    PFCoef k = PFCoef::of(c);
    if (!k.is_zero()) r.poly_.push_back(k);
    return r;
}

PF PF::monomial(const Expr& c, long k, Context* ctx) {
    if (k < 0) return pole(c, Num(0), -k, ctx);
    PF r;
    r.ctx_ = ctx;
    PFCoef cc = PFCoef::of(c);
    if (!cc.is_zero()) {
        r.poly_.assign((size_t)k + 1, PFCoef());
        r.poly_[k] = cc;
    }
    return r;
}

PF PF::pole(const Expr& c, const Num& a, long j, Context* ctx) {
    PF r;
    r.ctx_ = ctx;
    PFCoef cc = PFCoef::of(c);
    if (!cc.is_zero()) {
        auto& v = r.poles_[a];
        v.assign((size_t)j, PFCoef());
        v[j - 1] = cc;
    }
    return r;
}

Expr PF::constant_term() const { return poly_.empty() ? ctx_->zero() : poly_[0].expr(ctx_); }

std::vector<Expr> PF::poly() const {
    std::vector<Expr> out;
    for (auto& c : poly_) out.push_back(c.expr(ctx_));
    return out;
}

std::map<Num, std::vector<Expr>, NumLess> PF::poles() const {
    std::map<Num, std::vector<Expr>, NumLess> out;
    for (auto& [a, v] : poles_) {
        auto& o = out[a];
        for (auto& c : v) o.push_back(c.expr(ctx_));
    }
    return out;
}

PF PF::operator+(const PF& o) const {
    if (is_zero()) return o;
    if (o.is_zero()) return *this;
    PF r = *this;
    for (size_t k = 0; k < o.poly_.size(); ++k) put(r.poly_, k, o.poly_[k]);
    for (auto& [a, v] : o.poles_)
        for (size_t j = 0; j < v.size(); ++j) put(r.poles_[a], j, v[j]);
    r.trim();
    return r;
}

PF& PF::operator+=(const PF& o) {
    if (o.is_zero()) return *this;
    if (!ctx_) ctx_ = o.ctx_;
    for (size_t k = 0; k < o.poly_.size(); ++k) put(poly_, k, o.poly_[k]);
    for (auto& [a, v] : o.poles_) {
        auto& mine = poles_[a];
        for (size_t j = 0; j < v.size(); ++j) put(mine, j, v[j]);
    }
    return *this;
}

PF PF::operator-() const { return is_zero() ? *this : scale_c(PFCoef(Num(-1))); }

PF PF::scale(const Expr& c) const {
    if (is_zero() || wolfsymb::is_zero(c)) { PF z; z.ctx_ = ctx_ ? ctx_ : c.ctx(); return z; }
    return scale_c(PFCoef::of(c));
}

PF PF::scale_c(const PFCoef& c) const {
    PF r = *this;
    for (auto& p : r.poly_) p = p * c;
    for (auto& [a, v] : r.poles_)
        for (auto& x : v) x = x * c;
    r.trim();
    return r;
}

PF PF::operator*(const PF& o) const {
    if (is_zero() || o.is_zero()) { PF z; z.ctx_ = ctx_ ? ctx_ : o.ctx_; return z; }
    PF r;
    r.ctx_ = ctx_ ? ctx_ : o.ctx_;
    // polynomial x polynomial
    for (size_t i = 0; i < poly_.size(); ++i) {
        if (poly_[i].is_zero()) continue;
        for (size_t j = 0; j < o.poly_.size(); ++j)
            if (!o.poly_[j].is_zero()) put(r.poly_, i + j, poly_[i] * o.poly_[j]);
    }
    // polynomial x poles at a: in t = u - a, (sum q_i t^i)(sum c_j t^-j); t^n with n >= 0 back to u.
    auto poly_times_poles = [&](const std::vector<PFCoef>& P, const Num& a, const std::vector<PFCoef>& c) {
        if (P.empty()) return;
        std::vector<PFCoef> q = taylor_shift(P, a);
        std::vector<PFCoef> pos;
        for (size_t i = 0; i < q.size(); ++i) {
            if (q[i].is_zero()) continue;
            for (size_t j = 0; j < c.size(); ++j) {
                if (c[j].is_zero()) continue;
                long n = (long)i - (long)(j + 1);
                PFCoef t = q[i] * c[j];
                if (n < 0) put(r.poles_[a], (size_t)(-n - 1), t);
                else put(pos, (size_t)n, t);
            }
        }
        std::vector<PFCoef> back = taylor_shift(pos, -a);
        for (size_t k = 0; k < back.size(); ++k) put(r.poly_, k, back[k]);
    };
    for (auto& [a, c] : o.poles_) poly_times_poles(poly_, a, c);
    for (auto& [a, c] : poles_) poly_times_poles(o.poly_, a, c);
    // poles x poles. Same point: the orders add. Different points a != b: the principal part at a of
    // (sum_j c_j t^-j) (sum_l e_l (t + d)^-l), t = u - a, d = a - b, from the Taylor coefficients at t = 0 of
    // the second factor, g_k = sum_l e_l C(-l, k) d^(-l-k) (k < J): coefficient of t^-r is sum_j c_j g_(j-r).
    // O(J L + J^2) per pair of points instead of O(J L (J + L)) for the termwise formula.
    auto principal = [&](std::vector<PFCoef>& dst, const std::vector<PFCoef>& c, const std::vector<PFCoef>& e,
                         const Num& d) {
        size_t J = c.size(), L = e.size();
        if (!J || !L) return;
        Num dinv = Num(1) / d;
        std::vector<Num> dp(J + L + 1);  // dinv^m
        dp[0] = Num(1);
        for (size_t m = 1; m < dp.size(); ++m) dp[m] = dp[m - 1] * dinv;
        std::vector<PFCoef> g(J);
        for (size_t l0 = 0; l0 < L; ++l0) {
            if (e[l0].is_zero()) continue;
            long l = (long)l0 + 1;
            Num binom_lk(1);  // C(l + k - 1, k), C(-l, k) = (-1)^k C(l + k - 1, k)
            for (size_t k = 0; k < J; ++k) {
                if (k) binom_lk = binom_lk * Num(l + (long)k - 1) / Num((long)k);
                Num f = binom_lk * dp[(size_t)l + k];
                if (k % 2) f = -f;
                g[k] = g[k] + e[l0].scaled(f);
            }
        }
        if (dst.size() < J) dst.resize(J);
        for (size_t r0 = 0; r0 < J; ++r0) {  // t^-(r0+1)
            PFCoef acc;
            for (size_t j0 = r0; j0 < J; ++j0)
                if (!c[j0].is_zero() && !g[j0 - r0].is_zero()) acc = acc + c[j0] * g[j0 - r0];
            if (!acc.is_zero()) dst[r0] = dst[r0] + acc;
        }
    };
    for (auto& [a, c] : poles_)
        for (auto& [b, e] : o.poles_) {
            if (a == b) {
                for (size_t j0 = 0; j0 < c.size(); ++j0) {
                    if (c[j0].is_zero()) continue;
                    for (size_t l0 = 0; l0 < e.size(); ++l0)
                        if (!e[l0].is_zero()) put(r.poles_[a], j0 + l0 + 1, c[j0] * e[l0]);
                }
                continue;
            }
            principal(r.poles_[a], c, e, a - b);
            principal(r.poles_[b], e, c, b - a);
        }
    r.trim();
    return r;
}

PF PF::shift(const Num& d) const {
    if (d.is_zero() || is_zero()) return *this;
    PF r;
    r.ctx_ = ctx_;
    r.poly_ = taylor_shift(poly_, d);
    for (auto& [a, v] : poles_) r.poles_[a - d] = v;  // (u + d - a) = (u - (a - d))
    r.trim();
    return r;
}

PF PF::diff() const {
    PF r;
    r.ctx_ = ctx_;
    for (size_t k = 1; k < poly_.size(); ++k) put(r.poly_, k - 1, poly_[k].scaled(Num((long)k)));
    for (auto& [a, v] : poles_)
        for (size_t j = 0; j < v.size(); ++j) put(r.poles_[a], j + 1, v[j].scaled(Num(-(long)(j + 1))));
    r.trim();
    return r;
}

std::pair<PF, PF> PF::split_by_im(const Num& line_im) const {
    if (!line_im.is_real()) throw UnsupportedDomainError("eta: splitting line height must be real");
    PF plus, minus;
    plus.ctx_ = ctx_;
    minus.ctx_ = ctx_;
    plus.poly_ = poly_;
    for (auto& [a, v] : poles_) {
        int cmp = fmpq_cmp(a.im(), line_im.re());
        if (cmp <= 0) plus.poles_[a] = v;
        else minus.poles_[a] = v;
    }
    plus.trim();
    minus.trim();
    return {plus, minus};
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
        if (!poly_[k].is_zero()) terms.push_back(mul(poly_[k].expr(ctx), pow_si(u, (long)k)));
    for (auto& [a, v] : poles_) {
        Expr base = a.is_zero() ? u : sub(u, number(ctx, a));
        for (size_t j = 0; j < v.size(); ++j)
            if (!v[j].is_zero()) terms.push_back(mul(v[j].expr(ctx), pow_si(base, -(long)(j + 1))));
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
