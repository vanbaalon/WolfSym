#include "intersection/intersection.hpp"

#include <algorithm>
#include <map>

#include "core/deadline.hpp"
#include "core/error.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "linear/symbolic_matrix.hpp"
#include "poly/poly.hpp"

namespace wolfsymb {
namespace intersection {

namespace {

// A Laurent series Σ_{k >= val} c[k - val] t^k with coefficients rational in the parameters.
struct Laurent {
    long val = 0;
    std::vector<Expr> c;
    Expr at(Context* ctx, long k) const {
        if (k < val || k >= val + (long)c.size()) return ctx->zero();
        return c[(size_t)(k - val)];
    }
};

// Coefficients of a polynomial in t (low to high) and its valuation.
std::vector<Expr> poly_coeffs(const Expr& p, const Expr& t, long& low) {
    std::map<long, Expr> by;
    for (auto& [ex, co] : coefficients(expand(p), {t})) by[ex[0]] = co;
    low = by.empty() ? 0 : by.begin()->first;
    std::vector<Expr> out;
    if (by.empty()) return out;
    long high = by.rbegin()->first;
    for (long k = low; k <= high; ++k) out.push_back(by.count(k) ? by[k] : t.ctx()->zero());
    return out;
}

// The Laurent expansion at t = 0 of a rational function r(t), through t^last (inclusive).
Laurent expand_at_zero(const Expr& r, const Expr& t, long last) {
    Context* ctx = t.ctx();
    auto [num, den] = fraction(together(r));
    long ln = 0, ld = 0;
    std::vector<Expr> n = poly_coeffs(num, t, ln), d = poly_coeffs(den, t, ld);
    Laurent L;
    if (n.empty()) { L.val = last + 1; return L; }
    if (d.empty()) throw DivisionByZeroError("intersection: division by zero");
    L.val = ln - ld;
    long count = last - L.val + 1;
    if (count <= 0) return L;
    // q = n / d as power series: q_k = (n_k - Σ_{j=1..k} d_j q_{k-j}) / d_0
    for (long k = 0; k < count; ++k) {
        check_deadline();
        std::vector<Expr> s{k < (long)n.size() ? n[(size_t)k] : ctx->zero()};
        for (long j = 1; j <= k && j < (long)d.size(); ++j) s.push_back(neg(mul(d[(size_t)j], L.c[(size_t)(k - j)])));
        L.c.push_back(together(div(add(ctx, s), d[0])));
    }
    return L;
}

// The poles of ω̂ (finite, as expressions) from the linear factors of its denominator; irreducible factors of higher
// degree in z (algebraic poles) go to `algebraic` when given.
std::vector<Expr> finite_poles(const Expr& omega, const Expr& z, std::vector<Expr>* algebraic = nullptr) {
    auto [num, den] = fraction(together(omega));
    std::vector<Expr> out;
    Expr f = factor(den);
    std::vector<Expr> factors;
    std::function<void(const Expr&)> walk = [&](const Expr& x) {
        if (x.kind() == Kind::Mul) { for (auto& g : as<MulNode>(x).factors) walk(g); return; }
        if (x.kind() == Kind::Pow && is_integer_number(as<PowNode>(x).exp)) { walk(as<PowNode>(x).base); return; }
        factors.push_back(x);
    };
    walk(f);
    for (auto& g : factors) {
        long deg = degree(g, z);
        if (deg <= 0) continue;
        if (deg > 1) {
            if (!algebraic)
                throw UnsupportedDomainError("intersection: the pole factor " + print_text(g, "surface") +
                                             " is not linear in " + print_text(z, "surface"));
            algebraic->push_back(g);
            continue;
        }
        long low = 0;
        auto cs = poly_coeffs(g, z, low);
        Expr a0 = low == 0 ? cs[0] : z.ctx()->zero(), a1 = low == 0 ? cs[1] : cs[0];
        out.push_back(together(neg(div(a0, a1))));
    }
    return out;
}

// Res_{t=0}(ψ φ̂_R) with ∂_t ψ + ω̂ ψ = φ̂_L, all in the local coordinate t.
Expr local_contribution(const Expr& w, const Expr& fl, const Expr& fr, const Expr& t) {
    Context* ctx = t.ctx();
    // orders: φ̂_L from mL, φ̂_R from mR; ψ from mL + 1; need c_k up to -1 - mR
    Laurent probeL = expand_at_zero(fl, t, -1000000), probeR = expand_at_zero(fr, t, -1000000);
    long mL = probeL.val, mR = probeR.val;
    if (mL > 0 && mR > 0) return ctx->zero();
    long kmax = -1 - mR, kmin = mL + 1;
    if (kmin > kmax) return ctx->zero();
    Laurent W = expand_at_zero(w, t, kmax - kmin);
    if (W.val < -1) throw UnsupportedDomainError("intersection: ω has a pole of order > 1 (only d log twists)");
    Laurent FL = expand_at_zero(fl, t, kmax - 1), FR = expand_at_zero(fr, t, -1 - kmin);
    Expr alpha = W.at(ctx, -1);
    std::map<long, Expr> c;
    for (long k = kmin; k <= kmax; ++k) {
        check_deadline();
        std::vector<Expr> rhs{FL.at(ctx, k - 1)};
        for (long j = 0; k - 1 - j >= kmin; ++j) {
            Expr wj = W.at(ctx, j);
            if (is_zero(wj)) continue;
            rhs.push_back(neg(mul(wj, c[k - 1 - j])));
        }
        Expr den = add(integer(ctx, k), alpha);
        if (is_zero(together(den)))
            throw UnsupportedDomainError("intersection: an integer exponent at a pole (regulate the twist)");
        c[k] = together(div(add(ctx, rhs), den));
    }
    std::vector<Expr> res;
    for (auto& [k, ck] : c) {
        Expr r = FR.at(ctx, -1 - k);
        if (!is_zero(r)) res.push_back(mul(ck, r));
    }
    return together(add(ctx, res));
}

// ---------------------------------------------------------------- algebraic poles: arithmetic in K[α]/(q(α))

// The field K(params)[α]/(q), q irreducible of degree n, made monic: α^n = -Σ_(k<n) qk α^k.
struct Ext {
    Context* ctx;
    Expr a;                 // the symbol α
    size_t n;
    std::vector<Expr> q;    // q_0..q_(n-1) of the monic polynomial
    std::vector<Expr> ps;   // power sums of the roots, p_0..p_(n-1)
    using V = std::vector<Expr>;

    Ext(const Expr& poly, const Expr& z, const Expr& alpha) : ctx(z.ctx()), a(alpha) {
        long low = 0;
        auto cs = poly_coeffs(expand(poly), z, low);
        std::vector<Expr> full((size_t)low, ctx->zero());
        full.insert(full.end(), cs.begin(), cs.end());
        n = full.size() - 1;
        for (size_t k = 0; k < n; ++k) q.push_back(together(div(full[k], full[n])));
        // Newton: p_k = -(Σ_(j=1..k-1) c_(n-j) p_(k-j) + k c_(n-k)) for k <= n (c_i = q_i)
        ps.push_back(integer(ctx, (long)n));
        for (size_t k = 1; k < n; ++k) {
            std::vector<Expr> s{mul(integer(ctx, (long)k), q[n - k])};
            for (size_t j = 1; j < k; ++j) s.push_back(mul(q[n - j], ps[k - j]));
            ps.push_back(together(neg(add(ctx, s))));
        }
    }
    V zero() const { return V(n, ctx->zero()); }
    V constant(const Expr& c) const { V v = zero(); v[0] = c; return v; }
    V reduce(std::vector<Expr> c) const {
        for (size_t d = c.size(); d-- > n;) {
            Expr top = c[d];
            if (is_zero(top)) continue;
            for (size_t k = 0; k < n; ++k) c[d - n + k] = sub(c[d - n + k], mul(top, q[k]));
        }
        c.resize(std::max(c.size(), n), ctx->zero());
        c.resize(n);
        for (auto& x : c) x = together(x);
        return c;
    }
    V of_poly(const Expr& p) const {  // p polynomial in α
        long low = 0;
        auto cs = poly_coeffs(expand(p), a, low);
        if (cs.empty()) return zero();
        std::vector<Expr> full((size_t)low, ctx->zero());
        full.insert(full.end(), cs.begin(), cs.end());
        return reduce(full);
    }
    bool zero_q(const V& v) const {
        for (auto& x : v)
            if (!is_zero(together(x))) return false;
        return true;
    }
    V add_(const V& x, const V& y) const {
        V r(n);
        for (size_t i = 0; i < n; ++i) r[i] = together(add(x[i], y[i]));
        return r;
    }
    V mul_(const V& x, const V& y) const {
        std::vector<Expr> c(2 * n, ctx->zero());
        for (size_t i = 0; i < n; ++i) {
            if (is_zero(x[i])) continue;
            for (size_t j = 0; j < n; ++j)
                if (!is_zero(y[j])) c[i + j] = add(c[i + j], mul(x[i], y[j]));
        }
        return reduce(c);
    }
    V inv(const V& x) const {
        if (zero_q(x)) throw DivisionByZeroError("intersection: division by zero in the algebraic extension");
        // M x' = e_0 with M the matrix of multiplication by x
        std::vector<Expr> M(n * n);
        V col = x, alpha_v = zero();
        if (n > 1) alpha_v[1] = ctx->one();
        else alpha_v[0] = neg(q[0]);
        for (size_t i = 0; i < n; ++i) {
            for (size_t r = 0; r < n; ++r) M[r * n + i] = col[r];
            col = mul_(col, alpha_v);
        }
        auto I = symbolic_inverse(M, n);
        if (!I) throw UnsupportedDomainError("intersection: cannot invert in the algebraic extension");
        V out(n);
        for (size_t r = 0; r < n; ++r) out[r] = together(I->values[r * n]);
        return out;
    }
    V of_expr(const Expr& e) const {
        auto [num, den] = fraction(together(e));
        return mul_(of_poly(num), inv(of_poly(den)));
    }
    Expr trace(const V& x) const {
        std::vector<Expr> s;
        for (size_t j = 0; j < n; ++j)
            if (!is_zero(x[j])) s.push_back(mul(x[j], ps[j]));
        return together(add(ctx, s));
    }
};

struct ALaurent {
    long val = 0;
    std::vector<Ext::V> c;
};

ALaurent expand_alg(const Ext& K, const Expr& r, const Expr& t, long last) {
    auto [num, den] = fraction(together(r));
    long ln = 0, ld = 0;
    std::vector<Expr> n0 = poly_coeffs(num, t, ln), d0 = poly_coeffs(den, t, ld);
    std::vector<Ext::V> n, d;
    for (auto& x : n0) n.push_back(K.of_poly(x));
    for (auto& x : d0) d.push_back(K.of_poly(x));
    while (!n.empty() && K.zero_q(n.front())) { n.erase(n.begin()); ++ln; }
    while (!d.empty() && K.zero_q(d.front())) { d.erase(d.begin()); ++ld; }
    ALaurent L;
    if (n.empty()) { L.val = last + 1; return L; }
    if (d.empty()) throw DivisionByZeroError("intersection: division by zero");
    L.val = ln - ld;
    long count = last - L.val + 1;
    if (count <= 0) return L;
    Ext::V d0inv = K.inv(d[0]);
    for (long k = 0; k < count; ++k) {
        check_deadline();
        Ext::V s = k < (long)n.size() ? n[(size_t)k] : K.zero();
        for (long j = 1; j <= k && j < (long)d.size(); ++j) {
            Ext::V m = K.mul_(d[(size_t)j], L.c[(size_t)(k - j)]);
            for (auto& x : m) x = neg(x);
            s = K.add_(s, m);
        }
        L.c.push_back(K.mul_(s, d0inv));
    }
    return L;
}

// Σ over the roots α of q of Res_(t=0)(ψ φ̂_R), as the trace of the contribution computed in K[α]/(q).
Expr algebraic_contribution(const Ext& K, const Expr& w, const Expr& fl, const Expr& fr, const Expr& t) {
    auto at = [&](const ALaurent& L, long k) { return k < L.val || k >= L.val + (long)L.c.size() ? K.zero() : L.c[(size_t)(k - L.val)]; };
    ALaurent probeL = expand_alg(K, fl, t, -1000000), probeR = expand_alg(K, fr, t, -1000000);
    long mL = probeL.val, mR = probeR.val;
    if (mL > 0 && mR > 0) return K.ctx->zero();
    long kmax = -1 - mR, kmin = mL + 1;
    if (kmin > kmax) return K.ctx->zero();
    ALaurent W = expand_alg(K, w, t, kmax - kmin);
    if (W.val < -1) throw UnsupportedDomainError("intersection: ω has a pole of order > 1 (only d log twists)");
    ALaurent FL = expand_alg(K, fl, t, kmax - 1), FR = expand_alg(K, fr, t, -1 - kmin);
    Ext::V alpha = at(W, -1);
    std::map<long, Ext::V> c;
    for (long k = kmin; k <= kmax; ++k) {
        check_deadline();
        Ext::V rhs = at(FL, k - 1);
        for (long j = 0; k - 1 - j >= kmin; ++j) {
            Ext::V wj = at(W, j);
            if (K.zero_q(wj)) continue;
            Ext::V m = K.mul_(wj, c[k - 1 - j]);
            for (auto& x : m) x = neg(x);
            rhs = K.add_(rhs, m);
        }
        Ext::V den = K.add_(K.constant(integer(K.ctx, k)), alpha);
        if (K.zero_q(den)) throw UnsupportedDomainError("intersection: an integer exponent at a pole (regulate the twist)");
        c[k] = K.mul_(rhs, K.inv(den));
    }
    Ext::V res = K.zero();
    for (auto& [k, ck] : c) {
        Ext::V r = at(FR, -1 - k);
        if (!K.zero_q(r)) res = K.add_(res, K.mul_(ck, r));
    }
    return K.trace(res);
}

Expr local_symbol(Context* ctx) { return symbol(ctx, "intersectionLocalT"); }

}  // namespace

Expr dlog_twist(const Expr& u, const Expr& z) {
    return together(diff(call(u.ctx()->builtin(Builtin::Log), {u}, u.ctx()), z));
}

Expr intersection_number(const Expr& omega, const Expr& fl, const Expr& fr, const Expr& z) {
    Context* ctx = z.ctx();
    if (is_zero(together(fl)) || is_zero(together(fr))) return ctx->zero();
    Expr t = local_symbol(ctx);
    std::vector<Expr> parts;
    // finite poles of ω; poles of the forms must be among them
    std::vector<Expr> algebraic;
    std::vector<Expr> poles = finite_poles(omega, z, &algebraic);
    for (const Expr& form : {fl, fr}) {
        std::vector<Expr> falg;
        for (const Expr& p : finite_poles(form, z, &falg)) {
            bool known = false;
            for (auto& q : poles) known |= is_zero(together(sub(p, q)));
            if (!known)
                throw UnsupportedDomainError("intersection: a form has a pole at " + print_text(p, "surface") +
                                             " where ω is regular (add it to the twist with a regulator)");
        }
        for (const Expr& g : falg) {
            bool known = false;
            for (auto& q : algebraic) known |= !depends_on(together(div(g, q)), z);
            if (!known)
                throw UnsupportedDomainError("intersection: a form has poles at the roots of " + print_text(g, "surface") +
                                             " where ω is regular (add it to the twist with a regulator)");
        }
    }
    // algebraic poles: the sum over the roots of each irreducible factor, as a trace
    for (const Expr& g : algebraic) {
        Expr alpha = symbol(ctx, "intersectionRootA");
        Ext K(g, z, alpha);
        ExprMap<Expr> at{{z, add(alpha, t)}};
        parts.push_back(algebraic_contribution(K, substitute(omega, at), substitute(fl, at), substitute(fr, at), t));
    }
    for (const Expr& p : poles) {
        ExprMap<Expr> at{{z, add(p, t)}};
        parts.push_back(local_contribution(substitute(omega, at), substitute(fl, at), substitute(fr, at), t));
    }
    // infinity: z = 1/t, dz = -dt/t^2
    {
        ExprMap<Expr> at{{z, pow_si(t, -1)}};
        Expr j = neg(pow_si(t, -2));
        parts.push_back(local_contribution(mul(j, substitute(omega, at)), mul(j, substitute(fl, at)),
                                           mul(j, substitute(fr, at)), t));
    }
    return factor(together(add(ctx, parts)));
}

std::vector<std::vector<Expr>> intersection_matrix(const Expr& omega, const std::vector<Expr>& left,
                                                   const std::vector<Expr>& right, const Expr& z) {
    std::vector<std::vector<Expr>> C(left.size(), std::vector<Expr>(right.size()));
    for (size_t i = 0; i < left.size(); ++i)
        for (size_t j = 0; j < right.size(); ++j) C[i][j] = intersection_number(omega, left[i], right[j], z);
    return C;
}

namespace {
std::vector<Expr> inverse_of(const std::vector<std::vector<Expr>>& C) {
    size_t n = C.size();
    std::vector<Expr> flat;
    for (auto& row : C) flat.insert(flat.end(), row.begin(), row.end());
    auto inv = symbolic_inverse(flat, n);
    if (!inv) throw UnsupportedDomainError("intersection: the intersection matrix is outside Q(parameters)");
    return inv->values;
}
}  // namespace

std::vector<Expr> decompose(const Expr& omega, const Expr& phi, const std::vector<Expr>& left,
                            const std::vector<Expr>& right, const Expr& z) {
    if (left.size() != right.size() || left.empty()) throw UnsupportedDomainError("decompose: square bases needed");
    size_t n = left.size();
    auto Ci = inverse_of(intersection_matrix(omega, left, right, z));
    std::vector<Expr> proj;
    for (auto& h : right) proj.push_back(intersection_number(omega, phi, h, z));
    std::vector<Expr> c(n);
    for (size_t i = 0; i < n; ++i) {
        std::vector<Expr> parts;
        for (size_t j = 0; j < n; ++j) parts.push_back(mul(proj[j], Ci[j * n + i]));
        c[i] = factor(together(add(z.ctx(), parts)));
    }
    return c;
}

std::vector<std::vector<Expr>> connection_matrix(const Expr& u, const std::vector<Expr>& left,
                                                 const std::vector<Expr>& right, const Expr& z, const Expr& x) {
    size_t n = left.size();
    if (right.size() != n || n == 0) throw UnsupportedDomainError("connection_matrix: square bases needed");
    Expr omega = dlog_twist(u, z), omega_x = dlog_twist(u, x);
    auto Ci = inverse_of(intersection_matrix(omega, left, right, z));
    std::vector<std::vector<Expr>> Om(n, std::vector<Expr>(n));
    for (size_t i = 0; i < n; ++i) {
        Expr de = together(add(diff(left[i], x), mul(omega_x, left[i])));
        std::vector<Expr> proj;
        for (auto& h : right) proj.push_back(intersection_number(omega, de, h, z));
        for (size_t j = 0; j < n; ++j) {
            std::vector<Expr> parts;
            for (size_t k = 0; k < n; ++k) parts.push_back(mul(proj[k], Ci[k * n + j]));
            Om[i][j] = factor(together(add(z.ctx(), parts)));
        }
    }
    return Om;
}

long critical_points(const Expr& omega, const Expr& z) {
    auto [num, den] = fraction(together(omega));
    return std::max(0L, degree(num, z));
}

}  // namespace intersection
}  // namespace wolfsymb
