// Parameter derivatives of the hypergeometric functions (HG4): the reserved head hypergeometricPFQDerivative, its
// L0 and derivative rules, and certified numerics by power series in the parameters (see derivative.hpp).
#include "hypergeom/derivative.hpp"

#include <flint/acb_hypgeom.h>
#include <flint/acb_poly.h>

#include <cmath>
#include <string>

#include "core/error.hpp"
#include "expr/ops.hpp"
#include "expr/traits.hpp"

namespace wolfsymb::hypergeom {

namespace {

bool nonpositive_integer(const Expr& e, long& m) {  // e = -m, m >= 0
    if (!is_integer_number(e) || !num_of(e).fits_si() || num_of(e).get_si() > 0) return false;
    m = -num_of(e).get_si();
    return true;
}

long small_count(const std::string& name, const Expr& e, const char* what, long hi) {
    if (!is_integer_number(e) || !num_of(e).fits_si() || num_of(e).get_si() < 0 || num_of(e).get_si() > hi)
        throw ArityError("'" + name + "': " + what + " must be a non-negative integer (layout p, q, m1..mp, n1..nq, "
                         "a1..ap, b1..bq, z)");
    return num_of(e).get_si();
}

// p, q and the orders of a hypergeometricPFQDerivative call (validated).
void deriv_shape(const std::string& name, const std::vector<Expr>& args, long& p, long& q, std::vector<int>& mu,
                 std::vector<int>& nu) {
    if (args.size() < 3) throw ArityError("'" + name + "' needs p, q, m1..mp, n1..nq, a1..ap, b1..bq, z");
    p = small_count(name, args[0], "p", 1000);
    q = small_count(name, args[1], "q", 1000);
    if ((long)args.size() != 2 * p + 2 * q + 3)
        throw ArityError("'" + name + "' with p = " + std::to_string(p) + ", q = " + std::to_string(q) + " takes " +
                         std::to_string(2 * p + 2 * q + 3) + " arguments (p, q, m1..mp, n1..nq, a1..ap, b1..bq, z), got " +
                         std::to_string(args.size()));
    mu.assign(p, 0);
    nu.assign(q, 0);
    for (long i = 0; i < p; ++i) mu[i] = (int)small_count(name, args[2 + i], "derivative orders", 1000);
    for (long j = 0; j < q; ++j) nu[j] = (int)small_count(name, args[2 + p + j], "derivative orders", 1000);
}

const Head* derivative_head(Context* ctx) { return ctx->function("hypergeometricPFQDerivative", -1); }

Expr raw_derivative(Context* ctx, const std::vector<Expr>& upper, const std::vector<Expr>& lower, const Expr& z,
                    const std::vector<int>& mu, const std::vector<int>& nu) {
    std::vector<Expr> args{integer(ctx, (long)upper.size()), integer(ctx, (long)lower.size())};
    for (int m : mu) args.push_back(integer(ctx, m));
    for (int n : nu) args.push_back(integer(ctx, n));
    args.insert(args.end(), upper.begin(), upper.end());
    args.insert(args.end(), lower.begin(), lower.end());
    args.push_back(z);
    return call(derivative_head(ctx), args, ctx);
}

Expr deriv_l0(Context* ctx, const Head* head, const std::vector<Expr>& args) {
    long p, q;
    std::vector<int> mu, nu;
    deriv_shape(head->name, args, p, q, mu, nu);
    std::vector<Expr> up(args.begin() + 2 + p + q, args.begin() + 2 + 2 * p + q);
    std::vector<Expr> lo(args.begin() + 2 + 2 * p + q, args.end() - 1);
    const Expr& z = args.back();
    bool any = false;
    for (int m : mu) any = any || m > 0;
    for (int n : nu) any = any || n > 0;
    if (!any) return make_pfq(ctx, up, lo, z, false);
    if (is_zero(z)) return ctx->zero();  // F(.; .; 0) = 1 for all parameters
    for (long i = 0; i < p; ++i)
        if (mu[i] == 0 && is_zero(up[i])) return ctx->zero();  // F = 1 identically in the other parameters
    if (q == 1 && p <= 2) return make_pfq_derivative(ctx, up, lo, z, mu, nu);
    return Expr();
}

Expr binomial(Context* ctx, long n, long k) {
    Num r(1);
    for (long i = 1; i <= k; ++i) r = r * Num(n - k + i) / Num(i);
    return number(ctx, r);
}

// d/dz of d^mu d^nu F: d^mu d^nu [prod a / prod b F(a + 1; b + 1; z)] by Leibniz (each a_i enters linearly).
Expr z_partial(Context* ctx, const std::vector<Expr>& up, const std::vector<Expr>& lo, const Expr& z,
               const std::vector<int>& mu, const std::vector<int>& nu, bool regularized) {
    size_t p = up.size(), q = lo.size();
    Expr one = ctx->one();
    std::vector<Expr> up1, lo1;
    for (const Expr& a : up) up1.push_back(add(a, one));
    for (const Expr& b : lo) lo1.push_back(add(b, one));
    std::vector<Expr> terms;
    std::vector<int> ma(p, 0), nb(q, 0);  // the orders falling on the coefficient
    std::function<void(size_t)> rec = [&](size_t slot) {
        if (slot < p) {
            for (int m = 0; m <= std::min(mu[slot], 1); ++m) {
                ma[slot] = m;
                rec(slot + 1);
            }
            ma[slot] = 0;
            return;
        }
        if (slot < p + q) {
            size_t j = slot - p;
            int top = regularized ? 0 : nu[j];
            for (int n = 0; n <= top; ++n) {
                nb[j] = n;
                rec(slot + 1);
            }
            nb[j] = 0;
            return;
        }
        std::vector<Expr> f;
        std::vector<int> mr(p), nr(q);
        for (size_t i = 0; i < p; ++i) {
            mr[i] = mu[i] - ma[i];
            if (ma[i] == 0) f.push_back(up[i]);
            else f.push_back(binomial(ctx, mu[i], 1));
        }
        for (size_t j = 0; j < q; ++j) {
            nr[j] = nu[j] - nb[j];
            if (regularized) continue;
            // d^n (1/b) = (-1)^n n! b^(-1-n)
            Num c(1);
            for (int k = 1; k <= nb[j]; ++k) c = c * Num(-k);
            f.push_back(number(ctx, c));
            f.push_back(binomial(ctx, nu[j], nb[j]));
            f.push_back(pow(lo[j], integer(ctx, -1 - nb[j])));
        }
        if (regularized) {
            // regularized: d/dz pFq~ = prod a pFq~(a + 1; b + 1; z); a b-derivative stays on the regularized function
            // (only reachable for the fixed derivative heads, whose z-derivative is a derivative head instead).
            throw UnsupportedDomainError("diff: z-derivative of a parameter derivative of a regularized pFq");
        }
        f.push_back(make_pfq_derivative(ctx, up1, lo1, z, mr, nr));
        terms.push_back(mul(ctx, f));
    };
    rec(0);
    return add(ctx, terms);
}

Expr deriv_partial(const CallNode& c, size_t k, Context* ctx) {
    long p, q;
    std::vector<int> mu, nu;
    deriv_shape(c.head->name, c.args, p, q, mu, nu);
    size_t first = 2 + (size_t)(p + q);
    if (k < first)
        throw UnsupportedDomainError("diff: '" + c.head->name + "' is not differentiable in p, q or its derivative orders");
    std::vector<Expr> up(c.args.begin() + first, c.args.begin() + first + p);
    std::vector<Expr> lo(c.args.begin() + first + p, c.args.end() - 1);
    if (k + 1 == c.args.size()) return z_partial(ctx, up, lo, c.args.back(), mu, nu, false);
    size_t s = k - first;
    if (s < (size_t)p) ++mu[s];
    else ++nu[s - p];
    return make_pfq_derivative(ctx, up, lo, c.args.back(), mu, nu);
}

// ------------------------------------------------------------------ numerics

struct Poly {
    acb_poly_t v;
    Poly() { acb_poly_init(v); }
    ~Poly() { acb_poly_clear(v); }
    Poly(const Poly&) = delete;
};

struct PolyVec {
    acb_poly_struct* v = nullptr;
    slong n = 0;
    explicit PolyVec(slong len) : n(len) {
        v = (acb_poly_struct*)flint_malloc(sizeof(acb_poly_struct) * (len > 0 ? len : 1));
        for (slong i = 0; i < len; ++i) acb_poly_init(v + i);
    }
    ~PolyVec() {
        for (slong i = 0; i < n; ++i) acb_poly_clear(v + i);
        flint_free(v);
    }
    PolyVec(const PolyVec&) = delete;
};

struct Tmp {
    acb_t v;
    Tmp() { acb_init(v); }
    ~Tmp() { acb_clear(v); }
    Tmp(const Tmp&) = delete;
};

// Coefficients t^0 .. t^(len-1) of F(a + va t; b + vb t; z + vz t) by the direct series (Arb's tail bound).
void series_direct(acb_poly_t out, const std::vector<const acb_struct*>& a, const std::vector<long>& va,
                   const std::vector<const acb_struct*>& b, const std::vector<long>& vb, const acb_struct* z, long vz,
                   bool regularized, slong nterms, slong len, slong prec) {
    size_t p = a.size(), q = b.size();
    PolyVec A((slong)p), B((slong)q + 1);  // Arb's series sums have no implicit 1/k!: the lower parameter 1
    Tmp t;
    acb_poly_one(B.v + q);
    for (size_t i = 0; i < p; ++i) {
        acb_poly_set_coeff_acb(A.v + i, 0, a[i]);
        acb_set_si(t.v, va[i]);
        acb_poly_set_coeff_acb(A.v + i, 1, t.v);
    }
    for (size_t j = 0; j < q; ++j) {
        acb_poly_set_coeff_acb(B.v + j, 0, b[j]);
        acb_set_si(t.v, vb[j]);
        acb_poly_set_coeff_acb(B.v + j, 1, t.v);
    }
    Poly Z;
    acb_poly_set_coeff_acb(Z.v, 0, z);
    acb_set_si(t.v, vz);
    acb_poly_set_coeff_acb(Z.v, 1, t.v);
    acb_hypgeom_pfq_series_direct(out, A.v, (slong)p, B.v, (slong)q + 1, Z.v, regularized ? 1 : 0, nterms, len, prec);
}

}  // namespace

bool is_pfq_derivative_head(const Head* h) { return !h->is_derivative() && h->special == Special::PFQDerivative; }

std::optional<DerivativeCall> describe_derivative(const CallNode& c) {
    const Head* h = c.head;
    DerivativeCall r;
    if (is_pfq_derivative_head(h)) {
        long p, q;
        deriv_shape(h->name, c.args, p, q, r.mu, r.nu);
        size_t first = 2 + (size_t)(p + q);
        r.h.upper.assign(c.args.begin() + first, c.args.begin() + first + p);
        r.h.lower.assign(c.args.begin() + first + p, c.args.end() - 1);
        r.h.z = c.args.back();
        return r;
    }
    if (!h->is_derivative() || !is_hyper_head(h->base)) return std::nullopt;
    CallNode tmp(h->base, c.args);
    auto d = describe(tmp);
    if (!d || d->tricomi) return std::nullopt;
    r.h = *d;
    size_t p = d->upper.size(), q = d->lower.size();
    r.mu.assign(h->orders.begin(), h->orders.begin() + p);
    r.nu.assign(h->orders.begin() + p, h->orders.begin() + p + q);
    r.nz = h->orders.back();
    return r;
}

Expr make_pfq_derivative(Context* ctx, const std::vector<Expr>& upper, const std::vector<Expr>& lower, const Expr& z,
                         const std::vector<int>& mu, const std::vector<int>& nu) {
    bool any = false;
    for (int m : mu) any = any || m > 0;
    for (int n : nu) any = any || n > 0;
    if (!any) return make_pfq(ctx, upper, lower, z, false);
    size_t p = upper.size(), q = lower.size();
    if (q == 1 && p <= 2) {
        Expr f = make_pfq(ctx, upper, lower, z, false);
        std::vector<int> orders(mu);
        orders.insert(orders.end(), nu.begin(), nu.end());
        orders.push_back(0);
        return call(ctx->derivative(as<CallNode>(f).head, orders), as<CallNode>(f).args, ctx);
    }
    return raw_derivative(ctx, upper, lower, z, mu, nu);
}

Expr pfq_parameter_partial(const CallNode& c, size_t k, Context* ctx) {
    auto h = describe(c);
    if (!h) throw UnsupportedDomainError("diff: not a hypergeometric call");
    size_t p = h->upper.size(), q = h->lower.size();
    if (k < 2) throw UnsupportedDomainError("diff: '" + c.head->name + "' is not differentiable in p or q");
    size_t s = k - 2;
    std::vector<int> mu(p, 0), nu(q, 0);
    if (s < p) mu[s] = 1;
    else nu[s - p] = 1;
    if (!h->regularized) return make_pfq_derivative(ctx, h->upper, h->lower, h->z, mu, nu);
    // regularized: pFq~ = pFq / prod Gamma(b): an upper parameter derivative divides through; a lower one also
    // differentiates 1/Gamma(b_j) (finite at the poles only as the whole product: a derivative head there).
    std::vector<Expr> f;
    for (const Expr& b : h->lower) f.push_back(pow(call(ctx->builtin(Builtin::Gamma), {b}, ctx), ctx->minus_one()));
    Expr inv = mul(ctx, f);
    Expr d = mul(make_pfq_derivative(ctx, h->upper, h->lower, h->z, mu, nu), inv);
    if (s < p) return d;
    const Expr& bj = h->lower[s - p];
    Expr psi = call(ctx->builtin(Builtin::PolyGamma), {ctx->zero(), bj}, ctx);
    return sub(d, mul(psi, call(c.head, c.args, ctx)));
}

void evaluate_derivative(acb_t res, const CallNode& c, const std::function<const acb_struct*(const Expr&)>& at,
                         slong prec) {
    auto dc = describe_derivative(c);
    if (!dc) throw UnsupportedDomainError("evaluate: not a hypergeometric parameter derivative");
    const HyperCall& h = dc->h;
    size_t p = h.upper.size(), q = h.lower.size();
    bool reg = h.regularized;
    long n_term = -1;  // an upper parameter at a nonpositive integer that is not differentiated: termination
    for (size_t i = 0; i < p; ++i) {
        long m;
        if (dc->mu[i] == 0 && nonpositive_integer(h.upper[i], m) && (n_term < 0 || m < n_term)) n_term = m;
    }
    for (size_t j = 0; j < q; ++j) {
        long m;
        if (!reg && nonpositive_integer(h.lower[j], m) && !(n_term >= 0 && n_term <= m && dc->nu[j] == 0))
            throw ParameterPole("evaluate: a parameter derivative of " + c.head->name +
                                " at a lower-parameter pole of the ordinary function");
    }
    if (n_term < 0) {
        if (p > q + 1)
            throw NoCertifiedMethod("evaluate: a parameter derivative of a divergent pFq (p > q + 1) has no value without "
                                    "a summation prescription (hypergeom.mb)");
        if (p == q + 1) {
            Tmp m, one;
            acb_abs(acb_realref(m.v), at(h.z), prec);
            acb_one(one.v);
            if (!arb_lt(acb_realref(m.v), acb_realref(one.v)))
                throw NoCertifiedMethod("evaluate: parameter derivatives of q+1Fq for |z| >= 1 are computed by path "
                                        "transport (wolfsymb.hypergeom.pfq_parameter_derivative), not here");
        }
    }
    std::vector<const acb_struct*> a, b;
    for (const Expr& x : h.upper) a.push_back(at(x));
    for (const Expr& x : h.lower) b.push_back(at(x));
    const acb_struct* z = at(h.z);
    long K = dc->nz;
    for (int m : dc->mu) K += m;
    for (int n : dc->nu) K += n;
    // polarization over v <= (mu, nu, nz)
    std::vector<int> top(dc->mu);
    top.insert(top.end(), dc->nu.begin(), dc->nu.end());
    top.push_back(dc->nz);
    std::vector<long> v(top.size(), 0);
    Tmp sum, term;
    acb_zero(sum.v);
    Poly out;
    slong nterms = n_term >= 0 ? n_term + 1 : -1;
    while (true) {
        long weight = 1;
        bool zero_weight = false;
        long vs = 0;
        for (size_t i = 0; i < top.size(); ++i) {
            Num bc(1);
            for (long k = 1; k <= v[i]; ++k) bc = bc * Num(top[i] - v[i] + k) / Num(k);
            weight *= bc.get_si();
            vs += v[i];
        }
        (void)zero_weight;
        if ((K - vs) % 2) weight = -weight;
        std::vector<long> va(v.begin(), v.begin() + p), vb(v.begin() + p, v.begin() + p + q);
        series_direct(out.v, a, va, b, vb, z, v.back(), reg, nterms, K + 1, prec);
        acb_poly_get_coeff_acb(term.v, out.v, K);
        acb_mul_si(term.v, term.v, weight, prec);
        acb_add(sum.v, sum.v, term.v, prec);
        size_t i = 0;  // next multi-index
        while (i < top.size() && v[i] == top[i]) v[i++] = 0;
        if (i == top.size()) break;
        ++v[i];
    }
    // d^alpha F = sum_v ... [t^K] F(x + v t) (the K!/alpha! factors cancel; see derivative.hpp)
    acb_swap(res, sum.v);
}

std::vector<std::string> parameter_series(const std::vector<holo::Source>& a0, const std::vector<holo::Source>& alpha,
                                          const std::vector<holo::Source>& b0, const std::vector<holo::Source>& beta,
                                          const holo::Source& z0, const holo::Source& gz,
                                          const std::vector<long>& lower_poles, long nterms, long len, long digits,
                                          bool regularized, long& valuation) {
    if (len < 1 || len > 10000) throw UnsupportedDomainError("parameter_series: len must be between 1 and 10000");
    if (digits < 1 || digits > 100000) throw UnsupportedDomainError("parameter_series: digits out of range");
    size_t p = a0.size(), q = b0.size();
    if (alpha.size() != p || beta.size() != q || lower_poles.size() != q)
        throw UnsupportedDomainError("parameter_series: parameter and direction lists differ in length");
    long P = 0;
    if (!regularized)
        for (long m : lower_poles) P += m >= 0 ? 1 : 0;
    const slong want = (slong)std::ceil(digits * 3.3219280948873623) + 8;
    slong L = len + P;
    for (slong prec = want + 32; prec < 16 * want + 4096; prec *= 2) {
        PolyVec A((slong)p), B((slong)q + 1);  // the extra lower parameter 1 is the 1/k! (Arb's convention)
        Tmp t;
        acb_poly_one(B.v + q);
        bool finite = true;
        auto load = [&](acb_poly_t poly, const holo::Source& c0, const holo::Source& c1) {
            c0(t.v, prec);
            finite = finite && acb_is_finite(t.v);
            acb_poly_set_coeff_acb(poly, 0, t.v);
            c1(t.v, prec);
            finite = finite && acb_is_finite(t.v);
            acb_poly_set_coeff_acb(poly, 1, t.v);
        };
        for (size_t i = 0; i < p; ++i) load(A.v + i, a0[i], alpha[i]);
        for (size_t j = 0; j < q; ++j) load(B.v + j, b0[j], beta[j]);
        Poly Z, out;
        load(Z.v, z0, gz);
        if (!finite) continue;
        bool use_reg = regularized || P > 0;
        acb_hypgeom_pfq_series_direct(out.v, A.v, (slong)p, B.v, (slong)q + 1, Z.v, use_reg ? 1 : 0, nterms, L, prec);
        if (P > 0 || (!regularized && use_reg)) {
            // multiply by prod Gamma(b_j(t)); at a pole b0 = -m: Gamma(-m + beta t) = t^(-1) Gamma(1 + beta t) /
            // (beta prod_{k=0}^{m-1} (k - m + beta t))
            for (size_t j = 0; j < q; ++j) {
                Poly G, bt;
                acb_poly_set(bt.v, B.v + j);
                if (lower_poles[j] < 0) {
                    acb_poly_gamma_series(G.v, bt.v, L, prec);
                } else {
                    long m = lower_poles[j];
                    Tmp beta_j;
                    acb_poly_get_coeff_acb(beta_j.v, bt.v, 1);
                    Poly g1, den, lin, inv;
                    acb_poly_one(lin.v);
                    acb_poly_set_coeff_acb(lin.v, 1, beta_j.v);  // 1 + beta t
                    acb_poly_gamma_series(g1.v, lin.v, L, prec);
                    acb_poly_one(den.v);
                    acb_poly_scalar_mul(den.v, den.v, beta_j.v, prec);
                    for (long k = 0; k < m; ++k) {
                        Poly f;
                        acb_set_si(t.v, k - m);
                        acb_poly_set_coeff_acb(f.v, 0, t.v);
                        acb_poly_set_coeff_acb(f.v, 1, beta_j.v);
                        acb_poly_mul(den.v, den.v, f.v, prec);
                    }
                    acb_poly_inv_series(inv.v, den.v, L, prec);
                    acb_poly_mullow(G.v, g1.v, inv.v, L, prec);
                }
                acb_poly_mullow(out.v, out.v, G.v, L, prec);
            }
        }
        // certified to `digits` relative to the largest coefficient
        mag_t mx, r, tmp;
        mag_init(mx);
        mag_init(r);
        mag_init(tmp);
        bool ok = true;
        for (slong k = 0; k < len; ++k) {
            acb_poly_get_coeff_acb(t.v, out.v, k);
            if (!acb_is_finite(t.v)) ok = false;
            acb_get_mag(tmp, t.v);
            mag_max(mx, mx, tmp);
        }
        for (slong k = 0; k < len && ok; ++k) {
            acb_poly_get_coeff_acb(t.v, out.v, k);
            mag_hypot(r, arb_radref(acb_realref(t.v)), arb_radref(acb_imagref(t.v)));
            mag_mul_2exp_si(tmp, mx, -want);
            if (mag_cmp(r, tmp) > 0) ok = false;
        }
        mag_clear(mx);
        mag_clear(r);
        mag_clear(tmp);
        if (!ok) continue;
        std::vector<std::string> res;
        for (slong k = 0; k < len; ++k) {
            acb_poly_get_coeff_acb(t.v, out.v, k);
            res.push_back(holo::ball_dump(t.v));
        }
        valuation = -P;
        return res;
    }
    throw NumericalPrecisionError("parameter_series: the requested accuracy was not reached (|z| >= 1 for a q+1Fq "
                                  "series, or a divergent series?)");
}

void register_pfq_derivative_traits() {
    register_head_traits(Special::PFQDerivative, HeadTraits{deriv_l0, deriv_partial});
}

}  // namespace wolfsymb::hypergeom
