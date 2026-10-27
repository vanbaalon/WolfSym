#include "poly/polytools.hpp"

#include <algorithm>
#include <memory>
#include <stdexcept>
#include <tuple>

#include <flint/acb.h>
#include <flint/arb.h>
#include <flint/arb_fmpz_poly.h>
#include <flint/arf.h>
#include <flint/fmpq.h>
#include <flint/fmpq_mpoly.h>
#include <flint/fmpq_mpoly_factor.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>

#include "core/deadline.hpp"
#include "expr/ops.hpp"
#include "numeric/roots.hpp"
#include "poly/mpoly.hpp"
#include "poly/rational.hpp"
#include "poly/univariate.hpp"

namespace wolfsymb {

using namespace poly_detail;

SquareFree factor_square_free(const Expr& e) {
    check_exponents_fit(e);
    Context* ctx = e.ctx();
    ExprSet gens;
    collect_gens(e, Mode::Rational, gens);
    Space s(ctx, gens);
    RationalConverter conv(s);
    RF r = conv.canonicalize(conv.convert(e));
    if (s.has_I(r.n) || s.has_I(r.d)) throw UnsupportedDomainError("factor_square_free: rational coefficients only");
    SquareFree out{ctx->one(), {}};
    Num constant(1);
    auto run = [&](const MP& p, long sign) {
        check_deadline();
        fmpq_mpoly_factor_t f;
        fmpq_mpoly_factor_init(f, s.ctx());
        if (!fmpq_mpoly_factor_squarefree(f, p.get(), s.ctx())) {
            fmpq_mpoly_factor_clear(f, s.ctx());
            throw UnsupportedDomainError("factor_square_free: FLINT failed");
        }
        fmpq_mpoly_factor_make_integral(f, s.ctx());
        Num c(f->constant, Num(0).im());
        for (slong i = 0; i < f->num; ++i) {
            MP base(s.ctx());
            fmpq_mpoly_set(base.get(), f->poly + i, s.ctx());
            fmpq_t cnt, lc;
            fmpq_init(cnt);
            fmpq_init(lc);
            fmpq_mpoly_content(cnt, base.get(), s.ctx());
            fmpq_mpoly_get_term_coeff_fmpq(lc, base.get(), 0, s.ctx());
            if (fmpq_sgn(lc) < 0) fmpq_neg(cnt, cnt);
            fmpq_mpoly_scalar_div_fmpq(base.get(), base.get(), cnt, s.ctx());
            long k = fmpz_get_si(f->exp + i);
            c = c * Num(cnt, Num(0).im()).pow_si(k);
            fmpq_clear(cnt);
            fmpq_clear(lc);
            out.factors.emplace_back(s.to_expr(base), sign * k);
        }
        constant = constant * (sign > 0 ? c : Num(1) / c);
        fmpq_mpoly_factor_clear(f, s.ctx());
    };
    run(r.n, 1);
    if (!r.d.is_one()) run(r.d, -1);
    out.constant = number(ctx, constant);
    return out;
}

namespace {

fmpq_mpoly_ctx_struct* make_ctx(slong n, const std::string& order, fmpq_mpoly_ctx_t c) {
    ordering_t o;
    if (order == "lex") o = ORD_LEX;
    else if (order == "deglex") o = ORD_DEGLEX;
    else if (order == "degrevlex") o = ORD_DEGREVLEX;
    else throw UnsupportedDomainError("polynomial_reduce: order must be 'lex', 'deglex' or 'degrevlex'");
    fmpq_mpoly_ctx_init(c, n, o);
    return c;
}

// Terms of p (in Space s, last variable I absent) into a polynomial of ctx c with n variables.
void transfer_to(fmpq_mpoly_t out, const MP& p, const Space& s, const fmpq_mpoly_ctx_t c, slong n) {
    fmpq_mpoly_zero(out, c);
    std::vector<ulong> e(s.nv());
    fmpq_t q;
    fmpq_init(q);
    for (slong t = 0; t < p.length(); ++t) {
        fmpq_mpoly_get_term_coeff_fmpq(q, p.get(), t, s.ctx());
        fmpq_mpoly_get_term_exp_ui(e.data(), p.get(), t, s.ctx());
        fmpq_mpoly_push_term_fmpq_ui(out, q, e.data(), c);
    }
    fmpq_clear(q);
    (void)n;
    fmpq_mpoly_sort_terms(out, c);
    fmpq_mpoly_combine_like_terms(out, c);
}

MP transfer_from(const fmpq_mpoly_t p, const fmpq_mpoly_ctx_t c, const Space& s) {
    MP out(s.ctx());
    std::vector<ulong> e(s.nv(), 0);
    fmpq_t q;
    fmpq_init(q);
    slong len = fmpq_mpoly_length(p, c);
    for (slong t = 0; t < len; ++t) {
        fmpq_mpoly_get_term_coeff_fmpq(q, p, t, c);
        fmpq_mpoly_get_term_exp_ui(e.data(), p, t, c);  // fills the first n entries
        fmpq_mpoly_push_term_fmpq_ui(out.get(), q, e.data(), s.ctx());
    }
    fmpq_clear(q);
    fmpq_mpoly_sort_terms(out.get(), s.ctx());
    fmpq_mpoly_combine_like_terms(out.get(), s.ctx());
    return out;
}

}  // namespace

std::pair<std::vector<Expr>, Expr> polynomial_reduce(const Expr& f, const std::vector<Expr>& polys,
                                                     const std::vector<Expr>& gens, const std::string& order) {
    if (polys.empty()) throw UnsupportedDomainError("polynomial_reduce: the list of divisors is empty");
    Context* ctx = f.ctx();
    Space s(ctx, gens);
    RationalConverter conv(s);
    slong n = (slong)gens.size();
    fmpq_mpoly_ctx_t c;
    make_ctx(n + 1, order, c);  // n generators plus the (absent) I slot, kept so exponent vectors line up
    struct Guard { fmpq_mpoly_ctx_struct* c; ~Guard() { fmpq_mpoly_ctx_clear(c); } } guard{c};
    auto to_poly = [&](const Expr& e, fmpq_mpoly_t out) {
        RF r = conv.canonicalize(conv.convert(e));
        if (!r.d.is_one()) throw UnsupportedDomainError("polynomial_reduce: arguments must be polynomials");
        if (s.has_I(r.n)) throw UnsupportedDomainError("polynomial_reduce: rational coefficients only");
        transfer_to(out, r.n, s, c, n + 1);
    };
    // The I slot is a variable of the new ring too (always exponent 0), which keeps nv equal.
    size_t m = polys.size();
    std::vector<fmpq_mpoly_struct> G(m), Q(m);
    fmpq_mpoly_t F, R;
    fmpq_mpoly_init(F, c);
    fmpq_mpoly_init(R, c);
    for (size_t i = 0; i < m; ++i) { fmpq_mpoly_init(&G[i], c); fmpq_mpoly_init(&Q[i], c); }
    auto cleanup = [&]() {
        fmpq_mpoly_clear(F, c);
        fmpq_mpoly_clear(R, c);
        for (size_t i = 0; i < m; ++i) { fmpq_mpoly_clear(&G[i], c); fmpq_mpoly_clear(&Q[i], c); }
    };
    try {
        to_poly(f, F);
        std::vector<fmpq_mpoly_struct*> Gp(m), Qp(m);
        for (size_t i = 0; i < m; ++i) {
            to_poly(polys[i], &G[i]);
            if (fmpq_mpoly_is_zero(&G[i], c)) throw UnsupportedDomainError("polynomial_reduce: a divisor is zero");
            Gp[i] = &G[i];
            Qp[i] = &Q[i];
        }
        fmpq_mpoly_divrem_ideal(Qp.data(), R, F, Gp.data(), (slong)m, c);
        std::vector<Expr> qs;
        for (size_t i = 0; i < m; ++i) qs.push_back(s.to_expr(transfer_from(&Q[i], c, s)));
        Expr r = s.to_expr(transfer_from(R, c, s));
        cleanup();
        return {qs, r};
    } catch (...) {
        cleanup();
        throw;
    }
}

std::vector<std::pair<std::string, std::string>> real_root_intervals(const std::vector<std::string>& coeffs) {
    return isolate_real_roots(coeffs);
}

namespace {

// True when e is built from the symbol x and rational numbers with +, * and integer powers only.
bool is_rational_expr_in(const Expr& e, const Expr& x, ExprSet& seen) {
    if (!seen.insert(e).second) return true;
    switch (e.kind()) {
        case Kind::Number: return num_of(e).is_real();
        case Kind::Symbol: return e == x;
        case Kind::Add: {
            auto& a = as<AddNode>(e);
            if (!a.constant.is_real()) return false;
            for (const Num& c : a.coeffs) if (!c.is_real()) return false;
            for (const Expr& t : a.terms) if (!is_rational_expr_in(t, x, seen)) return false;
            return true;
        }
        case Kind::Mul: {
            auto& m = as<MulNode>(e);
            if (!m.coeff.is_real()) return false;
            for (const Expr& t : m.factors) if (!is_rational_expr_in(t, x, seen)) return false;
            return true;
        }
        case Kind::Pow: {
            auto& p = as<PowNode>(e);
            return is_integer_number(p.exp) && is_rational_expr_in(p.base, x, seen);
        }
        default: return false;
    }
}

// A polynomial in x with rational coefficients (no other symbol, no I) as an fmpq_poly in Space s.
void univariate_in(fmpq_poly_t out, const Expr& e, const Space& s, const char* what) {
    {
        ExprSet seen;
        if (!is_rational_expr_in(e, s.gens()[0], seen))
            throw UnsupportedDomainError(std::string(what) + ": a polynomial with rational coefficients is required");
    }
    RationalConverter conv(s);
    RF r = conv.canonicalize(conv.convert(e));
    if (!r.d.is_one() || s.has_I(r.n)) throw UnsupportedDomainError(std::string(what) + ": a polynomial with rational coefficients is required");
    to_fmpq_poly(out, r.n, s);
}

struct QPoly {
    fmpq_poly_t p;
    QPoly() { fmpq_poly_init(p); }
    ~QPoly() { fmpq_poly_clear(p); }
    QPoly(const QPoly&) = delete;
    QPoly& operator=(const QPoly&) = delete;
};

struct Q {
    fmpq_t v;
    Q() { fmpq_init(v); }
    ~Q() { fmpq_clear(v); }
    Q(const Q&) = delete;
    Q& operator=(const Q&) = delete;
};


}  // namespace

// Quotient and remainder of p by q in Q[x] (FLINT fmpq_poly_divrem).
std::pair<Expr, Expr> polynomial_divrem_q(const Expr& p, const Expr& q, const Expr& x) {
    Space s(p.ctx(), std::vector<Expr>{x});
    QPoly a, b, qu, re;
    univariate_in(a.p, p, s, "polynomial_quotient_remainder");
    univariate_in(b.p, q, s, "polynomial_quotient_remainder");
    if (fmpq_poly_is_zero(b.p)) throw DivisionByZeroError("polynomial division by zero");
    fmpq_poly_divrem(qu.p, re.p, a.p, b.p);
    return {from_fmpq_poly(s, qu.p), from_fmpq_poly(s, re.p)};
}

// Monic lcm of two nonzero polynomials over Q (several variables), as a/gcd * b made monic.
Expr lcm_poly_q(const Expr& a, const Expr& b) {
    ExprSet gens;
    collect_gens(a, Mode::Rational, gens);
    collect_gens(b, Mode::Rational, gens);
    Space s(a.ctx(), gens);
    RationalConverter conv(s);
    {   // lcm(c*x, c*y) = c*lcm(x, y) for a common syntactic factor c
        Expr com, xa, xb;
        MP C(s.ctx()), X(s.ctx()), Y(s.ctx()), h(s.ctx());
        if (split_common_factors(a, b, com, xa, xb) && to_poly_q(s, conv, com, C) && to_poly_q(s, conv, xa, X) &&
            to_poly_q(s, conv, xb, Y) && gcd_fast(h, X, Y, s)) {
            MP l = C * X.exact_div(h) * Y;
            make_monic(l, s);
            return s.to_expr(l);
        }
    }
    RF ra = conv.canonicalize(conv.convert(a));
    RF rb = conv.canonicalize(conv.convert(b));
    if (!ra.d.is_one() || !rb.d.is_one() || s.has_I(ra.n) || s.has_I(rb.n))
        throw UnsupportedDomainError("lcm: polynomials with rational coefficients are required");
    if (ra.n.is_zero() || rb.n.is_zero()) return number(a.ctx(), Num(0));
    MP g(s.ctx());
    if (!gcd_fast(g, ra.n, rb.n, s)) throw UnsupportedDomainError("lcm: FLINT gcd failed");
    MP l = ra.n.exact_div(g) * rb.n;
    fmpq_t lc;
    fmpq_init(lc);
    fmpq_mpoly_get_term_coeff_fmpq(lc, l.get(), 0, s.ctx());
    fmpq_mpoly_scalar_div_fmpq(l.get(), l.get(), lc, s.ctx());
    fmpq_clear(lc);
    return s.to_expr(l);
}

// Newton interpolation through (xs[i], ys[i]) (rational numbers as "p/q" strings): the polynomial in x.
Expr interpolate_q(const std::vector<std::string>& xs, const std::vector<std::string>& ys, const Expr& x) {
    const size_t n = xs.size();
    if (n == 0 || ys.size() != n) throw UnsupportedDomainError("interpolating_polynomial: no data");
    std::vector<Q> X(n), D(n);
    for (size_t i = 0; i < n; ++i) {
        if (fmpq_set_str(X[i].v, xs[i].c_str(), 10) != 0 || fmpq_set_str(D[i].v, ys[i].c_str(), 10) != 0)
            throw UnsupportedDomainError("interpolating_polynomial: bad rational number");
        fmpq_canonicalise(X[i].v);
        fmpq_canonicalise(D[i].v);
    }
    Q t;
    for (size_t lvl = 1; lvl < n; ++lvl)
        for (size_t i = n - 1; i >= lvl; --i) {
            fmpq_sub(t.v, X[i].v, X[i - lvl].v);
            if (fmpq_is_zero(t.v)) throw std::invalid_argument("interpolating_polynomial: the abscissae must be distinct");
            fmpq_sub(D[i].v, D[i].v, D[i - 1].v);
            fmpq_div(D[i].v, D[i].v, t.v);
        }
    QPoly p, sh, sc;
    fmpq_poly_set_fmpq(p.p, D[n - 1].v);
    Q c;
    for (size_t kk = n - 1; kk-- > 0;) {
        fmpq_poly_shift_left(sh.p, p.p, 1);
        fmpq_poly_scalar_mul_fmpq(sc.p, p.p, X[kk].v);
        fmpq_poly_sub(p.p, sh.p, sc.p);
        fmpq_poly_get_coeff_fmpq(c.v, p.p, 0);
        fmpq_add(c.v, c.v, D[kk].v);
        fmpq_poly_set_coeff_fmpq(p.p, 0, c.v);
    }
    Space s(x.ctx(), std::vector<Expr>{x});
    return from_fmpq_poly(s, p.p);
}

namespace {

// F = g(h) with deg h = d (any leading coefficient of F): fills g and h, false if no such decomposition exists.
bool decompose_step(const fmpq_poly_t F, slong d, fmpq_poly_t g, fmpq_poly_t h) {
    const slong n = fmpq_poly_degree(F);
    const slong k = n / d;
    Q lc, c, cur, kq;
    fmpq_poly_get_coeff_fmpq(lc.v, F, n);
    fmpq_set_si(kq.v, k, 1);
    fmpq_poly_zero(h);
    fmpq_poly_set_coeff_si(h, d, 1);
    QPoly pw;
    for (slong i = 1; i <= d; ++i) {
        fmpq_poly_pow(pw.p, h, (ulong)k);
        fmpq_poly_get_coeff_fmpq(c.v, F, n - i);
        fmpq_div(c.v, c.v, lc.v);
        fmpq_poly_get_coeff_fmpq(cur.v, pw.p, n - i);
        fmpq_sub(c.v, c.v, cur.v);
        fmpq_div(c.v, c.v, kq.v);
        fmpq_poly_set_coeff_fmpq(h, d - i, c.v);
    }
    fmpq_poly_set_coeff_si(h, 0, 0);  // h(0) = 0: constants go into g
    QPoly rest, qq, rr;
    fmpq_poly_set(rest.p, F);
    fmpq_poly_zero(g);
    slong pos = 0;
    while (!fmpq_poly_is_zero(rest.p)) {
        fmpq_poly_divrem(qq.p, rr.p, rest.p, h);
        if (fmpq_poly_degree(rr.p) > 0) return false;
        fmpq_poly_get_coeff_fmpq(c.v, rr.p, 0);
        fmpq_poly_set_coeff_fmpq(g, pos++, c.v);
        fmpq_poly_swap(rest.p, qq.p);
    }
    return true;
}

}  // namespace

// Complete functional decomposition [g1, ..., gk] (outermost first) of a polynomial over Q.
std::vector<Expr> decompose_q(const Expr& f, const Expr& x) {
    Space s(f.ctx(), std::vector<Expr>{x});
    QPoly F;
    univariate_in(F.p, f, s, "decompose");
    if (fmpq_poly_degree(F.p) <= 0) return {f};
    std::vector<std::unique_ptr<QPoly>> inner;
    while (true) {
        const slong n = fmpq_poly_degree(F.p);
        bool found = false;
        for (slong d = 2; d < n && !found; ++d) {
            if (n % d) continue;
            auto h = std::make_unique<QPoly>();
            QPoly g;
            if (decompose_step(F.p, d, g.p, h->p)) {
                fmpq_poly_swap(F.p, g.p);
                inner.push_back(std::move(h));
                found = true;
            }
        }
        if (!found) break;
    }
    std::vector<Expr> out{from_fmpq_poly(s, F.p)};
    for (auto it = inner.rbegin(); it != inner.rend(); ++it) out.push_back(from_fmpq_poly(s, (*it)->p));
    return out;
}

namespace {

void qfloor(fmpz_t out, const fmpq_t q) { fmpz_fdiv_q(out, fmpq_numref(q), fmpq_denref(q)); }

// The rational of smallest denominator in the closed interval [lo, hi] (continued fractions).
void simplest_closed(fmpq_t out, const fmpq_t lo, const fmpq_t hi) {
    if (fmpq_sgn(lo) > 0 || fmpq_sgn(hi) < 0) {
        if (fmpq_sgn(hi) < 0) {
            Q a, b;
            fmpq_neg(a.v, hi);
            fmpq_neg(b.v, lo);
            simplest_closed(out, a.v, b.v);
            fmpq_neg(out, out);
            return;
        }
        fmpz_t fl;
        fmpz_init(fl);
        qfloor(fl, lo);
        Q f, t;
        fmpq_set_fmpz_frac(f.v, fl, fmpq_denref(t.v));  // t = 0/1: denominator 1
        fmpz_clear(fl);
        if (fmpq_equal(f.v, lo)) { fmpq_set(out, lo); return; }
        fmpq_add_ui(t.v, f.v, 1);  // fl + 1
        if (fmpq_cmp(t.v, hi) <= 0) { fmpq_set(out, t.v); return; }
        Q a, b, r;
        fmpq_sub(a.v, hi, f.v);
        fmpq_inv(a.v, a.v);
        fmpq_sub(b.v, lo, f.v);
        fmpq_inv(b.v, b.v);
        simplest_closed(r.v, a.v, b.v);
        fmpq_inv(r.v, r.v);
        fmpq_add(out, f.v, r.v);
        return;
    }
    fmpq_zero(out);
}

// The rational of smallest denominator in the open interval (a, b), a < b.
void simplest_open_q(fmpq_t out, const fmpq_t a, const fmpq_t b) {
    fmpz_t fl;
    fmpz_init(fl);
    qfloor(fl, a);
    Q f, t, r;
    fmpq_set_fmpz_frac(f.v, fl, fmpq_denref(t.v));
    fmpz_clear(fl);
    fmpq_add_ui(t.v, f.v, 1);
    if (fmpq_cmp(t.v, b) < 0) { fmpq_set(out, t.v); return; }
    Q d;
    fmpq_sub(d.v, b, f.v);
    if (fmpq_equal(a, f.v)) {  // fl + 1/(floor(1/(b - fl)) + 1)
        fmpq_inv(d.v, d.v);
        fmpz_t k;
        fmpz_init(k);
        qfloor(k, d.v);
        fmpz_add_ui(k, k, 1);
        fmpz_one(fmpq_numref(r.v));
        fmpz_set(fmpq_denref(r.v), k);
        fmpz_clear(k);
        fmpq_add(out, f.v, r.v);
        return;
    }
    Q lo2, hi2;
    fmpq_inv(lo2.v, d.v);
    fmpq_sub(d.v, a, f.v);
    fmpq_inv(hi2.v, d.v);
    simplest_open_q(r.v, lo2.v, hi2.v);
    fmpq_inv(r.v, r.v);
    fmpq_add(out, f.v, r.v);
}

struct RootItem {
    Q lo, hi;
    long mult = 1;
    const fmpz_poly_struct* g = nullptr;
};

int sgn_at(const fmpz_poly_struct* g, const fmpq_t x) {
    Q r;
    fmpz_poly_evaluate_fmpq(r.v, g, x);
    return fmpq_sgn(r.v);
}

void bisect_item(RootItem& t) {
    if (fmpq_equal(t.lo.v, t.hi.v)) return;
    Q mid;
    fmpq_add(mid.v, t.lo.v, t.hi.v);
    fmpq_div_2exp(mid.v, mid.v, 1);
    int sm = sgn_at(t.g, mid.v);
    if (sm == 0) { fmpq_set(t.lo.v, mid.v); fmpq_set(t.hi.v, mid.v); }
    else if (sm == sgn_at(t.g, t.lo.v)) fmpq_set(t.lo.v, mid.v);
    else fmpq_set(t.hi.v, mid.v);
}

}  // namespace

// Exact isolation of the real roots of a polynomial over Q (see polytools.root_intervals): (lo, hi, multiplicity) with
// "p/q" strings; `width` ("" for none) bisects every interval to at most that width.
std::vector<std::tuple<std::string, std::string, long>> root_intervals_q(const Expr& p, const Expr& x, const std::string& width) {
    Space s(p.ctx(), std::vector<Expr>{x});
    QPoly f;
    univariate_in(f.p, p, s, "root_intervals");
    if (fmpq_poly_is_zero(f.p)) throw std::invalid_argument("root_intervals: the zero polynomial has every number as a root");
    std::vector<std::tuple<std::string, std::string, long>> out;
    if (fmpq_poly_degree(f.p) < 1) return out;
    Q w;
    if (!width.empty()) {
        if (fmpq_set_str(w.v, width.c_str(), 10) != 0) throw UnsupportedDomainError("root_intervals: bad width");
        fmpq_canonicalise(w.v);
    }
    fmpz_poly_t fz;
    fmpz_poly_init(fz);
    fmpq_poly_get_numerator(fz, f.p);
    fmpz_poly_factor_t fac;
    fmpz_poly_factor_init(fac);
    fmpz_poly_factor_squarefree(fac, fz);
    auto cleanup = [&]() { fmpz_poly_factor_clear(fac); fmpz_poly_clear(fz); };
    try {
        std::vector<std::unique_ptr<RootItem>> items;
        for (slong i = 0; i < fac->num; ++i) {
            const fmpz_poly_struct* g = fac->p + i;
            if (fmpz_poly_degree(g) < 1) continue;
            std::vector<std::string> cs;
            for (slong k = 0; k <= fmpz_poly_degree(g); ++k) {
                char* c = fmpz_get_str(nullptr, 10, fmpz_poly_get_coeff_ptr(g, k));
                cs.emplace_back(c);
                flint_free(c);
            }
            Q q2;
            fmpz_mul(fmpq_numref(q2.v), fmpz_poly_get_coeff_ptr(g, fmpz_poly_degree(g)), fmpz_poly_get_coeff_ptr(g, fmpz_poly_degree(g)));
            fmpz_one(fmpq_denref(q2.v));
            fmpq_inv(q2.v, q2.v);  // 1 / lc^2
            for (auto& [slo, shi] : isolate_real_roots(cs)) {
                auto t = std::make_unique<RootItem>();
                fmpq_set_str(t->lo.v, slo.c_str(), 10);
                fmpq_set_str(t->hi.v, shi.c_str(), 10);
                t->mult = (long)fac->exp[i];
                t->g = g;
                int a = sgn_at(g, t->lo.v), b = sgn_at(g, t->hi.v);
                if (a == 0) fmpq_set(t->hi.v, t->lo.v);
                else if (b == 0) fmpq_set(t->lo.v, t->hi.v);
                else if (a * b < 0) {
                    Q d;
                    fmpq_sub(d.v, t->hi.v, t->lo.v);
                    for (int guard = 0; fmpq_cmp(d.v, q2.v) >= 0 && !fmpq_equal(t->lo.v, t->hi.v); ++guard) {  // q | lc
                        if (guard > 200000) throw UnsupportedDomainError("root_intervals: bisection did not terminate");
                        bisect_item(*t);
                        fmpq_sub(d.v, t->hi.v, t->lo.v);
                    }
                    if (!fmpq_equal(t->lo.v, t->hi.v)) {
                        Q sm;
                        simplest_closed(sm.v, t->lo.v, t->hi.v);
                        if (sgn_at(g, sm.v) == 0) { fmpq_set(t->lo.v, sm.v); fmpq_set(t->hi.v, sm.v); }
                    }
                } else throw UnsupportedDomainError("root_intervals: an isolating interval lost its sign change");
                items.push_back(std::move(t));
            }
        }
        auto less = [](const std::unique_ptr<RootItem>& a, const std::unique_ptr<RootItem>& b) {
            int c = fmpq_cmp(a->lo.v, b->lo.v);
            return c != 0 ? c < 0 : fmpq_cmp(a->hi.v, b->hi.v) < 0;
        };
        std::sort(items.begin(), items.end(), less);
        for (int guard = 0;; ++guard) {
            if (guard > 200000) throw UnsupportedDomainError("root_intervals: bisection did not terminate");
            std::vector<size_t> bad;
            for (size_t i = 0; i + 1 < items.size(); ++i)
                if (fmpq_cmp(items[i]->hi.v, items[i + 1]->lo.v) >= 0) bad.push_back(i);
            if (bad.empty()) break;
            for (size_t i : bad) { bisect_item(*items[i]); bisect_item(*items[i + 1]); }
            std::sort(items.begin(), items.end(), less);
        }
        // coarsen: endpoints become the simplest rationals in the gaps between roots
        std::vector<std::pair<Q, Q>> tiny(items.size());
        for (size_t i = 0; i < items.size(); ++i) { fmpq_set(tiny[i].first.v, items[i]->lo.v); fmpq_set(tiny[i].second.v, items[i]->hi.v); }
        for (size_t i = 0; i < items.size(); ++i) {
            const fmpq_t& a = tiny[i].first.v;
            const fmpq_t& b = tiny[i].second.v;
            if (fmpq_equal(a, b)) continue;
            Q lo, hi, u, v;
            if (i == 0) { fmpq_sub_ui(u.v, a, 1); simplest_open_q(lo.v, u.v, a); }
            else { fmpq_add(u.v, tiny[i - 1].second.v, a); fmpq_div_2exp(u.v, u.v, 1); simplest_open_q(lo.v, u.v, a); }
            if (i + 1 == items.size()) { fmpq_add_ui(v.v, b, 1); simplest_open_q(hi.v, b, v.v); }
            else { fmpq_add(v.v, b, tiny[i + 1].first.v); fmpq_div_2exp(v.v, v.v, 1); simplest_open_q(hi.v, b, v.v); }
            if (sgn_at(items[i]->g, lo.v) * sgn_at(items[i]->g, hi.v) < 0) {
                fmpq_set(items[i]->lo.v, lo.v);
                fmpq_set(items[i]->hi.v, hi.v);
            }
        }
        if (!width.empty())
            for (auto& t : items) {
                Q d;
                fmpq_sub(d.v, t->hi.v, t->lo.v);
                for (int guard = 0; fmpq_cmp(d.v, w.v) > 0; ++guard) {
                    if (guard > 1000000) throw UnsupportedDomainError("root_intervals: bisection did not terminate");
                    bisect_item(*t);
                    fmpq_sub(d.v, t->hi.v, t->lo.v);
                }
            }
        auto str = [](const fmpq_t q) {
            char* c = fmpq_get_str(nullptr, 10, q);
            std::string r(c);
            flint_free(c);
            return r;
        };
        for (auto& t : items) out.emplace_back(str(t->lo.v), str(t->hi.v), t->mult);
    } catch (...) {
        cleanup();
        throw;
    }
    cleanup();
    return out;
}

}  // namespace wolfsymb
