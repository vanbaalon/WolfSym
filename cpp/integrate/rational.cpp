// Integration of rational functions (integration plan P4): see rational.hpp.
#include "integrate/rational.hpp"

#include <algorithm>
#include <chrono>
#include <utility>

#include <flint/arb.h>
#include <flint/fmpq.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz_factor.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>
#include <flint/qqbar.h>

#include "core/deadline.hpp"
#include "core/error.hpp"
#include "expr/ops.hpp"
#include "poly/poly.hpp"
#include "tools/tools.hpp"

namespace wolfsymb::ratint {
namespace {

struct Fail {};  // this route does not apply here; the caller takes another one

// ---------------------------------------------------------------- Q[x] (FLINT fmpq_poly)

struct QP {
    fmpq_poly_t p;
    QP() { fmpq_poly_init(p); }
    QP(const QP& o) { fmpq_poly_init(p); fmpq_poly_set(p, o.p); }
    QP(QP&& o) noexcept { fmpq_poly_init(p); fmpq_poly_swap(p, o.p); }
    QP& operator=(const QP& o) {
        if (this != &o) fmpq_poly_set(p, o.p);
        return *this;
    }
    QP& operator=(QP&& o) noexcept {
        fmpq_poly_swap(p, o.p);
        return *this;
    }
    ~QP() { fmpq_poly_clear(p); }
    long deg() const { return fmpq_poly_degree(p); }
    bool zero() const { return fmpq_poly_is_zero(p); }
};

Num num_from(const fmpq_t q) {
    fmpq_t c;
    fmpq_init(c);
    fmpq_set(c, q);
    Num r = Num::take_real(c);
    fmpq_clear(c);
    return r;
}

Num coeff(const QP& a, long k) {
    fmpq_t c;
    fmpq_init(c);
    fmpq_poly_get_coeff_fmpq(c, a.p, k);
    Num r = Num::take_real(c);
    fmpq_clear(c);
    return r;
}
Num lead(const QP& a) { return coeff(a, a.deg()); }
void set_coeff(QP& a, long k, const Num& v) { fmpq_poly_set_coeff_fmpq(a.p, k, v.re()); }

QP qconst(const Num& v) {
    QP r;
    set_coeff(r, 0, v);
    return r;
}
QP qadd(const QP& a, const QP& b) { QP r; fmpq_poly_add(r.p, a.p, b.p); return r; }
QP qsub(const QP& a, const QP& b) { QP r; fmpq_poly_sub(r.p, a.p, b.p); return r; }
QP qmul(const QP& a, const QP& b) { QP r; fmpq_poly_mul(r.p, a.p, b.p); return r; }
QP qneg(const QP& a) { QP r; fmpq_poly_neg(r.p, a.p); return r; }
QP qscale(const QP& a, const Num& c) { QP r; fmpq_poly_scalar_mul_fmpq(r.p, a.p, c.re()); return r; }
QP qderiv(const QP& a) { QP r; fmpq_poly_derivative(r.p, a.p); return r; }
QP qgcd(const QP& a, const QP& b) { QP r; fmpq_poly_gcd(r.p, a.p, b.p); return r; }  // monic
QP qrem(const QP& a, const QP& b) { QP r; fmpq_poly_rem(r.p, a.p, b.p); return r; }
void qdivrem(const QP& a, const QP& b, QP& q, QP& r) {
    QP qq, rr;
    fmpq_poly_divrem(qq.p, rr.p, a.p, b.p);
    q = std::move(qq);
    r = std::move(rr);
}
QP qexact(const QP& a, const QP& b) {  // a / b, the division being exact
    QP q, r;
    qdivrem(a, b, q, r);
    if (!r.zero()) throw Fail{};
    return q;
}
QP qmonic(const QP& a) {
    if (a.zero()) return a;
    QP r;
    fmpq_poly_make_monic(r.p, a.p);
    return r;
}
QP qpow(const QP& a, long e) {
    QP r;
    fmpq_poly_pow(r.p, a.p, (ulong)e);
    return r;
}
// The polynomial with the integer coefficients of a's primitive part (positive leading coefficient).
void to_fmpz(fmpz_poly_t out, const QP& a) {
    fmpq_poly_get_numerator(out, a.p);
    fmpz_poly_primitive_part(out, out);
    if (fmpz_poly_length(out) && fmpz_sgn(fmpz_poly_lead(out)) < 0) fmpz_poly_neg(out, out);
}
QP from_fmpz(const fmpz_poly_t a) {
    QP r;
    fmpq_poly_set_fmpz_poly(r.p, a);
    return r;
}

// Squarefree factorisation and factorisation over Q: (factor, multiplicity), factors primitive with
// positive leading coefficient.
std::vector<std::pair<QP, long>> qfactor(const QP& a, bool full) {
    std::vector<std::pair<QP, long>> out;
    if (a.deg() < 1) return out;
    fmpz_poly_t z;
    fmpz_poly_init(z);
    to_fmpz(z, a);
    fmpz_poly_factor_t f;
    fmpz_poly_factor_init(f);
    if (full) fmpz_poly_factor(f, z);
    else fmpz_poly_factor_squarefree(f, z);
    for (slong i = 0; i < f->num; ++i) {
        fmpz_poly_struct* g = f->p + i;
        if (fmpz_poly_length(g) && fmpz_sgn(fmpz_poly_lead(g)) < 0) fmpz_poly_neg(g, g);
        out.push_back({from_fmpz(g), (long)f->exp[i]});
    }
    fmpz_poly_factor_clear(f);
    fmpz_poly_clear(z);
    return out;
}

// ---------------------------------------------------------------- expressions <-> polynomials

bool real_rational(const Expr& c, Num& out) {
    if (!is_number(c) || !num_of(c).is_real()) return false;
    out = num_of(c);
    return true;
}

std::optional<QP> to_qp(const Expr& e, const Expr& x) {
    std::vector<std::pair<std::vector<long>, Expr>> cs;
    try {
        cs = coefficients(e, {x});
    } catch (const std::exception&) {
        return std::nullopt;
    }
    QP r;
    for (auto& [k, c] : cs) {
        Num v;
        if (k[0] < 0 || !real_rational(c, v)) return std::nullopt;
        set_coeff(r, k[0], v);
    }
    return r;
}

// a polynomial in (outer, inner): coefficients of outer^k as polynomials in inner
using QP2 = std::vector<QP>;
std::optional<QP2> to_qp2(const Expr& e, const Expr& outer, const Expr& inner) {
    std::vector<std::pair<std::vector<long>, Expr>> cs;
    try {
        cs = coefficients(e, {outer, inner});
    } catch (const std::exception&) {
        return std::nullopt;
    }
    QP2 r;
    for (auto& [k, c] : cs) {
        Num v;
        if (k[0] < 0 || k[1] < 0 || !real_rational(c, v)) return std::nullopt;
        if ((long)r.size() <= k[0]) r.resize(k[0] + 1);
        set_coeff(r[k[0]], k[1], v);
    }
    return r;
}

Expr qp_expr(const QP& a, const Expr& x) {
    Context* ctx = x.ctx();
    std::vector<Expr> terms;
    for (long k = a.deg(); k >= 0; --k) {
        Num c = coeff(a, k);
        if (!c.is_zero()) terms.push_back(mul(number(ctx, c), pow_si(x, k)));
    }
    return add(ctx, terms);
}

Expr qp2_expr(const QP2& a, const Expr& outer, const Expr& inner) {
    Context* ctx = outer.ctx();
    std::vector<Expr> terms;
    for (size_t k = 0; k < a.size(); ++k)
        if (!a[k].zero()) terms.push_back(mul(qp_expr(a[k], inner), pow_si(outer, (long)k)));
    return add(ctx, terms);
}

// ---------------------------------------------------------------- polynomials over a field F
// F provides E, zero(), one(), is_zero, add, sub, mul, neg, inv (throws Fail for non-units).

template <class F>
using Pol = std::vector<typename F::E>;

template <class F>
void trim(const F& f, Pol<F>& a) {
    while (!a.empty() && f.is_zero(a.back())) a.pop_back();
}
template <class V>
long pdeg(const V& a) { return (long)a.size() - 1; }

template <class F>
Pol<F> padd(const F& f, const Pol<F>& a, const Pol<F>& b) {
    Pol<F> r(std::max(a.size(), b.size()), f.zero());
    for (size_t i = 0; i < a.size(); ++i) r[i] = a[i];
    for (size_t i = 0; i < b.size(); ++i) r[i] = f.add(r[i], b[i]);
    trim(f, r);
    return r;
}
template <class F>
Pol<F> pneg(const F& f, const Pol<F>& a) {
    Pol<F> r;
    for (auto& c : a) r.push_back(f.neg(c));
    return r;
}
template <class F>
Pol<F> psub(const F& f, const Pol<F>& a, const Pol<F>& b) { return padd(f, a, pneg(f, b)); }
template <class F>
Pol<F> pscale(const F& f, const Pol<F>& a, const typename F::E& c) {
    Pol<F> r;
    for (auto& v : a) r.push_back(f.mul(v, c));
    trim(f, r);
    return r;
}
template <class F>
Pol<F> pmul(const F& f, const Pol<F>& a, const Pol<F>& b) {
    if (a.empty() || b.empty()) return {};
    Pol<F> r(a.size() + b.size() - 1, f.zero());
    for (size_t i = 0; i < a.size(); ++i) {
        if (f.is_zero(a[i])) continue;
        for (size_t j = 0; j < b.size(); ++j)
            if (!f.is_zero(b[j])) r[i + j] = f.add(r[i + j], f.mul(a[i], b[j]));
    }
    trim(f, r);
    return r;
}
template <class F>
void pdivrem(const F& f, const Pol<F>& a, Pol<F> b, Pol<F>& q, Pol<F>& r) {
    trim(f, b);
    if (b.empty()) throw Fail{};
    r = a;
    trim(f, r);
    q.assign(r.size() >= b.size() ? r.size() - b.size() + 1 : 0, f.zero());
    auto il = f.inv(b.back());
    while (!r.empty() && r.size() >= b.size()) {
        check_deadline();
        size_t s = r.size() - b.size();
        auto c = f.mul(r.back(), il);
        q[s] = c;
        for (size_t i = 0; i + 1 < b.size(); ++i) r[s + i] = f.sub(r[s + i], f.mul(c, b[i]));
        r.pop_back();
        trim(f, r);
    }
    trim(f, q);
}
template <class F>
Pol<F> prem(const F& f, const Pol<F>& a, const Pol<F>& b) {
    Pol<F> q, r;
    pdivrem(f, a, b, q, r);
    return r;
}
template <class F>
Pol<F> pmonic(const F& f, const Pol<F>& a) {
    if (a.empty()) return a;
    return pscale(f, a, f.inv(a.back()));
}
// monic gcd g = s a + t b
template <class F>
Pol<F> pxgcd(const F& f, Pol<F> a, Pol<F> b, Pol<F>& s, Pol<F>& t) {
    trim(f, a);
    trim(f, b);
    Pol<F> s0{f.one()}, s1, t0, t1{f.one()};
    while (!b.empty()) {
        Pol<F> q, r;
        pdivrem(f, a, b, q, r);
        a = std::move(b);
        b = std::move(r);
        Pol<F> ns = psub(f, s0, pmul(f, q, s1));
        s0 = std::move(s1);
        s1 = std::move(ns);
        Pol<F> nt = psub(f, t0, pmul(f, q, t1));
        t0 = std::move(t1);
        t1 = std::move(nt);
    }
    if (a.empty()) {
        s.clear();
        t.clear();
        return a;
    }
    auto il = f.inv(a.back());
    s = pscale(f, s0, il);
    t = pscale(f, t0, il);
    return pscale(f, a, il);
}
template <class F>
Pol<F> pgcd(const F& f, const Pol<F>& a, const Pol<F>& b) {
    Pol<F> s, t;
    return pxgcd(f, a, b, s, t);
}

// Q[t]/(m), m irreducible: a number field
struct NF {
    QP m;
    using E = QP;
    E zero() const { return QP(); }
    E one() const { return qconst(Num(1)); }
    bool is_zero(const E& a) const { return a.zero(); }
    E add(const E& a, const E& b) const { return qadd(a, b); }
    E sub(const E& a, const E& b) const { return qsub(a, b); }
    E neg(const E& a) const { return qneg(a); }
    E mul(const E& a, const E& b) const { return qrem(qmul(a, b), m); }
    E reduce(const QP& a) const { return qrem(a, m); }
    E inv(const E& a) const {
        if (a.zero()) throw Fail{};
        QP g, s, t;
        fmpq_poly_xgcd(g.p, s.p, t.p, a.p, m.p);
        if (g.deg() != 0) throw Fail{};
        return qscale(s, Num(1) / coeff(g, 0));
    }
};

// Q(x): rational functions n/d (coprime, d monic)
struct RF {
    QP n, d;
};
struct RX {
    using E = RF;
    static RF make(QP n, QP d) {
        if (d.zero()) throw Fail{};
        if (n.zero()) return {QP(), qconst(Num(1))};
        QP g = qgcd(n, d);
        if (g.deg() > 0) {
            n = qexact(n, g);
            d = qexact(d, g);
        }
        Num l = lead(d);
        if (!l.is_one()) {
            n = qscale(n, Num(1) / l);
            d = qscale(d, Num(1) / l);
        }
        return {std::move(n), std::move(d)};
    }
    E zero() const { return {QP(), qconst(Num(1))}; }
    E one() const { return {qconst(Num(1)), qconst(Num(1))}; }
    bool is_zero(const E& a) const { return a.n.zero(); }
    E add(const E& a, const E& b) const { return make(qadd(qmul(a.n, b.d), qmul(b.n, a.d)), qmul(a.d, b.d)); }
    E sub(const E& a, const E& b) const { return make(qsub(qmul(a.n, b.d), qmul(b.n, a.d)), qmul(a.d, b.d)); }
    E mul(const E& a, const E& b) const { return make(qmul(a.n, b.n), qmul(a.d, b.d)); }
    E neg(const E& a) const { return {qneg(a.n), a.d}; }
    E inv(const E& a) const {
        if (a.n.zero()) throw Fail{};
        return make(a.d, a.n);
    }
};

// ---------------------------------------------------------------- Hermite reduction (Mack's linear version)

// (s, t) with s a + t b = c, deg s < deg b (a, b coprime)
void ext_euclid(const QP& a, const QP& b, const QP& c, QP& s, QP& t) {
    QP g, s0, t0;
    fmpq_poly_xgcd(g.p, s0.p, t0.p, a.p, b.p);
    if (g.deg() != 0) throw Fail{};
    s0 = qscale(s0, Num(1) / coeff(g, 0));
    s = qrem(qmul(c, s0), b);
    t = qexact(qsub(c, qmul(s, a)), b);
}

// A/D = (gn/gd)' + hn/hd with hd squarefree (Bronstein, Symbolic Integration I, 2.2).
void hermite(QP A, const QP& D, QP& gn, QP& gd, QP& hn, QP& hd) {
    gn = QP();
    gd = qconst(Num(1));
    QP Dm = qgcd(D, qderiv(D));
    QP Ds = qexact(D, Dm);
    while (Dm.deg() > 0) {
        check_deadline();
        QP Dmp = qderiv(Dm);
        QP Dm2 = qgcd(Dm, Dmp);
        QP Dms = qexact(Dm, Dm2);
        QP a = qneg(qexact(qmul(Ds, Dmp), Dm));
        QP B, C;
        ext_euclid(a, Dms, A, B, C);
        A = qsub(C, qexact(qmul(qderiv(B), Ds), Dms));
        // g += B / Dm
        QP n = qadd(qmul(gn, Dm), qmul(B, gd)), d = qmul(gd, Dm);
        QP g = qgcd(n, d);
        if (!n.zero() && g.deg() > 0) {
            n = qexact(n, g);
            d = qexact(d, g);
        }
        if (n.zero()) d = qconst(Num(1));
        gn = std::move(n);
        gd = std::move(d);
        Dm = std::move(Dm2);
    }
    hn = std::move(A);
    hd = Ds;
}

// ---------------------------------------------------------------- Lazard-Rioboo-Trager

// polynomials in x with coefficients in Q[t]
using PT = std::vector<QP>;
void ttrim(PT& a) {
    while (!a.empty() && a.back().zero()) a.pop_back();
}
long tdeg(const PT& a) { return (long)a.size() - 1; }

PT tscale(const PT& a, const QP& c) {
    PT r;
    for (auto& v : a) r.push_back(qmul(v, c));
    ttrim(r);
    return r;
}
PT tdivexact(const PT& a, const QP& c) {
    PT r;
    for (auto& v : a) r.push_back(qexact(v, c));
    return r;
}
// pseudo-remainder: lc(b)^(deg a - deg b + 1) a mod b
PT tprem(PT a, const PT& b) {
    ttrim(a);
    long db = tdeg(b);
    const QP& lb = b.back();
    long e = tdeg(a) - db + 1;
    while (!a.empty() && tdeg(a) >= db) {
        check_deadline();
        long s = tdeg(a) - db;
        QP la = a.back();
        for (auto& v : a) v = qmul(v, lb);
        for (long i = 0; i <= db; ++i) a[s + i] = qsub(a[s + i], qmul(la, b[i]));
        a.pop_back();
        ttrim(a);
        --e;
    }
    if (e > 0) a = tscale(a, qpow(lb, e));
    return a;
}

// Bronstein's SubResultant: the subresultant PRS R0 = A, R1 = B, ... (deg A >= deg B).
std::vector<PT> subresultant_prs(const PT& A, const PT& B) {
    std::vector<PT> R{A, B};
    long delta = tdeg(A) - tdeg(B);
    QP gamma = qconst(Num(-1));
    QP beta = qconst(Num((delta + 1) % 2 == 0 ? 1 : -1));
    size_t i = 1;
    while (!R[i].empty()) {
        QP r = R[i].back();
        PT rem = tprem(R[i - 1], R[i]);
        R.push_back(tdivexact(rem, beta));
        ++i;
        // gamma_i = (-r)^delta gamma^(1 - delta)
        QP mr = qneg(r);
        gamma = qexact(qpow(mr, delta), qpow(gamma, delta - 1));
        ttrim(R[i]);
        if (R[i].empty()) break;
        delta = tdeg(R[i - 1]) - tdeg(R[i]);
        beta = qmul(qneg(r), qpow(gamma, delta));
    }
    if (R.back().empty()) R.pop_back();
    return R;
}

// the polynomial of degree < n through (ts[i], vs[i]) (Newton's divided differences)
QP interpolate(const std::vector<Num>& ts, const std::vector<Num>& vs) {
    size_t m = ts.size();
    std::vector<Num> c = vs;
    for (size_t j = 1; j < m; ++j)
        for (size_t i = m - 1; i >= j; --i) c[i] = (c[i] - c[i - 1]) / (ts[i] - ts[i - j]);
    QP P = qconst(c[m - 1]);
    for (size_t i = m - 1; i-- > 0;) {
        QP lin;
        set_coeff(lin, 1, Num(1));
        set_coeff(lin, 0, -ts[i]);
        P = qadd(qmul(P, lin), qconst(c[i]));
    }
    return P;
}

// res_x(D, A - t D') as a polynomial in t, by interpolation at points where deg_x(A - t D') = deg D - 1.
QP resultant_in_t(const QP& D, const QP& A) {
    long n = D.deg();
    QP Dp = qderiv(D);
    Num bad = coeff(A, n - 1) / (Num(n) * lead(D));
    std::vector<Num> ts, vs;
    fmpq_t r;
    fmpq_init(r);
    for (long k = 0; (long)ts.size() < n + 1; ++k) {
        Num tk(k);
        if (tk == bad) continue;
        QP E = qsub(A, qscale(Dp, tk));
        fmpq_poly_resultant(r, D.p, E.p);
        ts.push_back(tk);
        vs.push_back(num_from(r));
    }
    fmpq_clear(r);
    return interpolate(ts, vs);
}

Expr int_poly_expr(const QP& R, const Expr& t) {  // R as an expression with integer coefficients
    fmpz_poly_t z;
    fmpz_poly_init(z);
    to_fmpz(z, R);
    QP q = from_fmpz(z);
    fmpz_poly_clear(z);
    return qp_expr(q, t);
}

// gcd over Q[t]/(q) of D and A - t D', monic (Trager)
Pol<NF> trager_gcd(const NF& K, const QP& D, const QP& A) {
    QP Dp = qderiv(D);
    Pol<NF> d, b;
    for (long k = 0; k <= D.deg(); ++k) d.push_back(qconst(coeff(D, k)));
    for (long k = 0; k <= std::max(A.deg(), Dp.deg()); ++k) {
        QP c;
        set_coeff(c, 0, coeff(A, k));
        set_coeff(c, 1, -coeff(Dp, k));
        b.push_back(K.reduce(c));
    }
    trim(K, d);
    trim(K, b);
    return pgcd(K, d, b);
}

// The logarithmic part of A/D (D squarefree, deg A < deg D, A != 0).
std::vector<LogPart> lrt(const QP& A, const QP& D, const Expr& x, const Expr& t) {
    long n = D.deg();
    QP Dp = qderiv(D);
    PT Dt, Bt;
    for (long k = 0; k <= n; ++k) Dt.push_back(qconst(coeff(D, k)));
    for (long k = 0; k <= n - 1; ++k) {
        QP c;
        set_coeff(c, 0, coeff(A, k));
        set_coeff(c, 1, -coeff(Dp, k));
        Bt.push_back(c);
    }
    ttrim(Bt);
    std::vector<PT> prs = subresultant_prs(Dt, Bt);
    QP R = resultant_in_t(D, A);
    std::vector<LogPart> out;
    Context* ctx = x.ctx();
    for (auto& [Qi, i] : qfactor(R, false)) {
        PT S;
        bool have = false;
        if (i == n) {
            S = Dt;
            have = true;
        } else {
            for (size_t m = 1; m < prs.size(); ++m)
                if (tdeg(prs[m]) == i) {
                    S = prs[m];
                    have = true;
                    break;
                }
        }
        if (have) {
            for (auto& [Aj, j] : qfactor(S.back(), false)) {
                QP g = qgcd(Aj, Qi);
                if (g.deg() > 0) S = tdivexact(S, qpow(g, j));
            }
        }
        for (auto& [q, e] : qfactor(Qi, true)) {
            NF K{qmonic(q)};
            Pol<NF> Sq;
            if (have) {
                for (auto& c : S) Sq.push_back(K.reduce(c));
                trim(K, Sq);
            }
            if (!have || pdeg(Sq) != i) Sq = trager_gcd(K, D, A);
            else Sq = pmonic(K, Sq);
            QP2 S2;
            for (auto& c : Sq) S2.push_back(c);
            LogPart part{int_poly_expr(q, t), t, qp2_expr(S2, x, t), Expr(), Expr()};
            if (pdeg(Sq) == 1) {
                // the poles: roots of N(y) = res_t(q(t), y + s0(t)), by interpolation in y
                const QP& s0 = Sq[0];
                long m = q.deg();
                std::vector<Num> ys, vs;
                fmpq_t r;
                fmpq_init(r);
                for (long k = 0; k <= m; ++k) {
                    QP e = qadd(s0, qconst(Num(k)));
                    fmpq_poly_resultant(r, q.p, e.p);
                    ys.push_back(Num(k));
                    vs.push_back(num_from(r));
                }
                fmpq_clear(r);
                QP N = interpolate(ys, vs);
                if (N.deg() == m) {
                    QP g = qmonic(N);
                    QP num = qrem(A, g), den = qrem(qderiv(D), g);
                    Expr coef = div(qp_expr(num, t), qp_expr(den, t));
                    part.G = int_poly_expr(g, t);
                    part.form = mul(coef, call(ctx->builtin(Builtin::Log), {sub(x, t)}, ctx));
                    try {
                        NF Kg{g};
                        part.Cpole = qp_expr(Kg.mul(num, Kg.inv(den)), t);
                    } catch (const Fail&) {
                    }
                }
            }
            out.push_back(part);
        }
    }
    return out;
}

// ---------------------------------------------------------------- real radical towers

// An element of Q(y_1, ..., y_L), y_j^d_j = a_j: level 0 a rational, level j a polynomial in y_j of
// degree < d_j with coefficients of level j - 1.
struct FE {
    Num q;
    std::vector<FE> c;
};

struct Step {
    int d;  // 2 or 3
    FE a;   // the radicand (level j - 1), positive for d = 2; for a general cubic step: P
    // A general cubic step (d = 3): y is a real root of the depressed cubic y^3 + P y + Q (P = a, Q = b, both of
    // level j - 1), written 2 sqrt(-P/3) cos(acos(3 Q/(2 P) sqrt(-3/P))/3 - 2 pi branch/3) when the three roots
    // are real (casus irreducibilis), by Cardano's real formula when only one is.
    bool cubic = false;
    FE b;
    int branch = 0;
    bool three_real = false;
};

class Tower;
struct LevelField {
    const Tower* T;
    int lev;
    using E = FE;
    E zero() const;
    E one() const;
    bool is_zero(const E& a) const;
    E add(const E& a, const E& b) const;
    E sub(const E& a, const E& b) const;
    E mul(const E& a, const E& b) const;
    E neg(const E& a) const;
    E inv(const E& a) const;
};

// n = s^k * r with r k-th power free (sign kept in r); n is left alone when large
void power_split(const fmpz_t n, int k, fmpz_t s, fmpz_t r) {
    fmpz_one(s);
    fmpz_set(r, n);
    if (fmpz_is_zero(n) || fmpz_bits(n) > 200) return;
    fmpz_factor_t f;
    fmpz_factor_init(f);
    fmpz_factor(f, n);
    fmpz_set_si(r, f->sign);
    fmpz_t pw;
    fmpz_init(pw);
    for (slong i = 0; i < f->num; ++i) {
        fmpz_pow_ui(pw, f->p + i, (ulong)(f->exp[i] / k));
        fmpz_mul(s, s, pw);
        fmpz_pow_ui(pw, f->p + i, (ulong)(f->exp[i] % k));
        fmpz_mul(r, r, pw);
    }
    fmpz_clear(pw);
    fmpz_factor_clear(f);
}

std::optional<Num> rational_sqrt(const Num& v) {
    if (v.is_negative_real()) return std::nullopt;
    const fmpq* q = v.re();
    if (!fmpz_is_square(fmpq_numref(q)) || !fmpz_is_square(fmpq_denref(q))) return std::nullopt;
    fmpz_t a, b;
    fmpz_init(a);
    fmpz_init(b);
    fmpz_sqrt(a, fmpq_numref(q));
    fmpz_sqrt(b, fmpq_denref(q));
    Num r = Num::rational(a, b);
    fmpz_clear(a);
    fmpz_clear(b);
    return r;
}

class Tower {
public:
    std::vector<Step> steps;

    int top() const { return (int)steps.size(); }
    int d(int lev) const { return steps[lev - 1].d; }

    FE zero(int lev) const {
        FE r;
        if (lev > 0) r.c.assign(d(lev), zero(lev - 1));
        return r;
    }
    FE rat(const Num& v, int lev) const {
        if (lev == 0) {
            FE r;
            r.q = v;
            return r;
        }
        FE r = zero(lev);
        r.c[0] = rat(v, lev - 1);
        return r;
    }
    FE lift(const FE& a, int from, int to) const {
        FE r = a;
        for (int l = from + 1; l <= to; ++l) {
            FE w = zero(l);
            w.c[0] = r;
            r = std::move(w);
        }
        return r;
    }
    FE gen(int lev) const {  // y_lev at level lev
        FE r = zero(lev);
        r.c[1] = rat(Num(1), lev - 1);
        return r;
    }
    bool is_zero(const FE& a, int lev) const {
        if (lev == 0) return a.q.is_zero();
        for (auto& c : a.c)
            if (!is_zero(c, lev - 1)) return false;
        return true;
    }
    bool as_rational(const FE& a, int lev, Num& out) const {
        if (lev == 0) {
            out = a.q;
            return true;
        }
        for (size_t k = 1; k < a.c.size(); ++k)
            if (!is_zero(a.c[k], lev - 1)) return false;
        return as_rational(a.c[0], lev - 1, out);
    }
    FE add(const FE& a, const FE& b, int lev) const {
        if (lev == 0) return rat(a.q + b.q, 0);
        FE r;
        for (size_t k = 0; k < a.c.size(); ++k) r.c.push_back(add(a.c[k], b.c[k], lev - 1));
        return r;
    }
    FE neg(const FE& a, int lev) const {
        if (lev == 0) return rat(-a.q, 0);
        FE r;
        for (auto& c : a.c) r.c.push_back(neg(c, lev - 1));
        return r;
    }
    FE sub(const FE& a, const FE& b, int lev) const { return add(a, neg(b, lev), lev); }
    FE mul(const FE& a, const FE& b, int lev) const {
        if (lev == 0) return rat(a.q * b.q, 0);
        int dd = d(lev);
        std::vector<FE> tmp(2 * dd - 1, zero(lev - 1));
        for (int i = 0; i < dd; ++i) {
            if (is_zero(a.c[i], lev - 1)) continue;
            for (int j = 0; j < dd; ++j)
                if (!is_zero(b.c[j], lev - 1)) tmp[i + j] = add(tmp[i + j], mul(a.c[i], b.c[j], lev - 1), lev - 1);
        }
        const Step& st = steps[lev - 1];
        for (int k = 2 * dd - 2; k >= dd; --k) {
            if (is_zero(tmp[k], lev - 1)) continue;
            if (!st.cubic) {
                tmp[k - dd] = add(tmp[k - dd], mul(tmp[k], st.a, lev - 1), lev - 1);
            } else {  // y^3 = -P y - Q
                tmp[k - 3] = sub(tmp[k - 3], mul(tmp[k], st.b, lev - 1), lev - 1);
                tmp[k - 2] = sub(tmp[k - 2], mul(tmp[k], st.a, lev - 1), lev - 1);
            }
        }
        FE r;
        r.c.assign(tmp.begin(), tmp.begin() + dd);
        return r;
    }
    FE inv(const FE& a, int lev) const {
        if (lev == 0) {
            if (a.q.is_zero()) throw Fail{};
            return rat(Num(1) / a.q, 0);
        }
        LevelField F{this, lev - 1};
        int dd = d(lev);
        Pol<LevelField> e(a.c.begin(), a.c.end()), m(dd + 1, zero(lev - 1));
        if (steps[lev - 1].cubic) {
            m[0] = steps[lev - 1].b;
            m[1] = steps[lev - 1].a;
        } else {
            m[0] = neg(steps[lev - 1].a, lev - 1);
        }
        m[dd] = rat(Num(1), lev - 1);
        trim(F, e);
        if (e.empty()) throw Fail{};
        Pol<LevelField> s, t;
        Pol<LevelField> g = pxgcd(F, e, m, s, t);
        if (pdeg(g) != 0) throw Fail{};  // a zero divisor: the radicand was a power
        FE r = zero(lev);
        for (size_t k = 0; k < s.size(); ++k) r.c[k] = s[k];
        return r;
    }

    void value(arb_t out, const FE& a, int lev, slong prec) const {
        if (lev == 0) {
            arb_set_fmpq(out, a.q.re(), prec);
            return;
        }
        arb_t r, term, pw;
        arb_init(r);
        arb_init(term);
        arb_init(pw);
        radical_value(r, lev, prec);
        arb_zero(out);
        arb_one(pw);
        for (auto& c : a.c) {
            value(term, c, lev - 1, prec);
            arb_mul(term, term, pw, prec);
            arb_add(out, out, term, prec);
            arb_mul(pw, pw, r, prec);
        }
        arb_clear(r);
        arb_clear(term);
        arb_clear(pw);
    }
    void radical_value(arb_t out, int lev, slong prec) const {
        const Step& s = steps[lev - 1];
        if (s.cubic) {
            cubic_value(out, lev, prec);
            return;
        }
        arb_t a;
        arb_init(a);
        value(a, s.a, lev - 1, prec);
        bool negative = arb_is_negative(a);
        if (negative) arb_neg(a, a);
        if (s.d == 2) arb_sqrt(out, a, prec);
        else arb_root_ui(out, a, (ulong)s.d, prec);
        if (negative) arb_neg(out, out);  // odd degree: the real root
        arb_clear(a);
    }
    // the real root of the cubic step at level lev (see Step)
    void cubic_value(arb_t out, int lev, slong prec) const {
        const Step& s = steps[lev - 1];
        arb_t P, Q, r, w, pi3;
        for (auto* v : {P, Q, r, w, pi3}) arb_init(v);
        value(P, s.a, lev - 1, prec);
        value(Q, s.b, lev - 1, prec);
        if (s.three_real) {
            // r = 2 sqrt(-P/3), w = acos(3 Q/(2 P) sqrt(-3/P)), y = r cos(w/3 - 2 pi branch/3)
            arb_neg(r, P);
            arb_div_ui(r, r, 3, prec);
            arb_sqrt(r, r, prec);
            arb_inv(w, r, prec);           // 1/sqrt(-P/3) = sqrt(-3/P)
            arb_mul(w, w, Q, prec);
            arb_mul_ui(w, w, 3, prec);
            arb_div(w, w, P, prec);
            arb_mul_2exp_si(w, w, -1);
            arb_acos(w, w, prec);
            arb_const_pi(pi3, prec);
            arb_mul_si(pi3, pi3, -2 * s.branch, prec);
            arb_add(w, w, pi3, prec);
            arb_div_ui(w, w, 3, prec);
            arb_cos(w, w, prec);
            arb_mul(out, r, w, prec);
            arb_mul_2exp_si(out, out, 1);
        } else {
            // D = Q^2/4 + P^3/27, y = cbrt(-Q/2 + sqrt D) + cbrt(-Q/2 - sqrt D)
            arb_mul(r, Q, Q, prec);
            arb_mul_2exp_si(r, r, -2);
            arb_pow_ui(w, P, 3, prec);
            arb_div_ui(w, w, 27, prec);
            arb_add(r, r, w, prec);
            arb_sqrt(r, r, prec);
            arb_mul_2exp_si(w, Q, -1);
            arb_neg(w, w);                // -Q/2
            arb_zero(out);
            for (int sg : {1, -1}) {
                arb_t c;
                arb_init(c);
                if (sg > 0) arb_add(c, w, r, prec);
                else arb_sub(c, w, r, prec);
                bool negative = arb_is_negative(c);
                if (negative) arb_neg(c, c);
                arb_root_ui(c, c, 3, prec);
                if (negative) arb_neg(c, c);
                arb_add(out, out, c, prec);
                arb_clear(c);
            }
        }
        for (auto* v : {P, Q, r, w, pi3}) arb_clear(v);
    }
    int sign(const FE& a, int lev) const {
        if (is_zero(a, lev)) return 0;
        int s = 2;
        arb_t v;
        arb_init(v);
        for (slong prec = 128; prec <= 16384 && s == 2; prec *= 2) {
            value(v, a, lev, prec);
            if (arb_is_positive(v)) s = 1;
            else if (arb_is_negative(v)) s = -1;
        }
        arb_clear(v);
        if (s == 2) throw Fail{};
        return s;
    }

    Expr to_expr(const FE& a, int lev, Context* ctx) const {
        if (lev == 0) return number(ctx, a.q);
        Expr r = radical_expr(lev, ctx);
        std::vector<Expr> terms;
        for (size_t k = 0; k < a.c.size(); ++k)
            if (!is_zero(a.c[k], lev - 1)) terms.push_back(::wolfsymb::mul(to_expr(a.c[k], lev - 1, ctx), pow_si(r, (long)k)));
        return ::wolfsymb::add(ctx, terms);
    }
    Expr radical_expr(int lev, Context* ctx) const {
        const Step& s = steps[lev - 1];
        if (s.cubic) return cubic_expr(lev, ctx);
        Expr a = to_expr(s.a, lev - 1, ctx);
        Expr e = number(ctx, Num(1, (unsigned long)s.d));
        if (s.d != 2 && sign(s.a, lev - 1) < 0) return ::wolfsymb::neg(pow(::wolfsymb::neg(a), e));
        return pow(a, e);
    }

    Expr cubic_expr(int lev, Context* ctx) const {
        const Step& s = steps[lev - 1];
        Expr P = to_expr(s.a, lev - 1, ctx), Q = to_expr(s.b, lev - 1, ctx);
        Expr half = number(ctx, Num(1, 2)), third = number(ctx, Num(1, 3));
        if (s.three_real) {
            Expr r = ::wolfsymb::mul(integer(ctx, 2), pow(::wolfsymb::mul(number(ctx, Num(-1, 3)), P), half));
            Expr c = ::wolfsymb::mul(ctx, {number(ctx, Num(3, 2)), Q, pow(P, integer(ctx, -1)),
                                           pow(::wolfsymb::mul(integer(ctx, -3), pow(P, integer(ctx, -1))), half)});
            Expr w = ::wolfsymb::mul(third, call(ctx->builtin(Builtin::ACos), {c}, ctx));
            if (s.branch)
                w = ::wolfsymb::add(w, ::wolfsymb::mul(number(ctx, Num(-2 * s.branch, 3)), constant(ctx, ConstantId::Pi)));
            return ::wolfsymb::mul(r, call(ctx->builtin(Builtin::Cos), {w}, ctx));
        }
        // Cardano: the real cube roots of -Q/2 +- sqrt(D), D = Q^2/4 + P^3/27 > 0
        int L = lev - 1;
        FE D = add(mul(mul(s.b, s.b, L), rat(Num(1, 4), L), L), mul(mul(mul(s.a, s.a, L), s.a, L), rat(Num(1, 27), L), L), L);
        Expr sd = pow(to_expr(D, L, ctx), half);
        Expr mq = ::wolfsymb::mul(number(ctx, Num(-1, 2)), Q);
        std::vector<Expr> terms;
        arb_t c, dv, qv;
        arb_init(c);
        arb_init(dv);
        arb_init(qv);
        for (int sg : {1, -1}) {
            Expr base = sg > 0 ? ::wolfsymb::add(mq, sd) : ::wolfsymb::sub(mq, sd);
            int sgn = 0;
            for (slong prec = 128; prec <= 8192 && !sgn; prec *= 2) {
                value(dv, D, L, prec);
                arb_sqrt(dv, dv, prec);
                value(qv, s.b, L, prec);
                arb_mul_2exp_si(qv, qv, -1);
                arb_neg(qv, qv);
                if (sg > 0) arb_add(c, qv, dv, prec);
                else arb_sub(c, qv, dv, prec);
                if (arb_is_positive(c)) sgn = 1;
                else if (arb_is_negative(c)) sgn = -1;
            }
            if (!sgn) {
                arb_clear(c);
                arb_clear(dv);
                arb_clear(qv);
                throw Fail{};
            }
            terms.push_back(sgn > 0 ? pow(base, third) : ::wolfsymb::neg(pow(::wolfsymb::neg(base), third)));
        }
        arb_clear(c);
        arb_clear(dv);
        arb_clear(qv);
        return ::wolfsymb::add(ctx, terms);
    }

    bool has_cubic() const {
        for (auto& s : steps)
            if (s.cubic) return true;
        return false;
    }

    // y with y^3 + P y + Q = 0 (P, Q at the top level) and value close to the real number target: a new level
    // (pure cube root when P = 0). Throws Fail when no real root of the cubic matches the target.
    FE adjoin_cubic_root(const FE& P, const FE& Q, const arb_t target) {
        int L = top();
        if (is_zero(P, L)) {
            Num q;
            FE r;
            if (as_rational(Q, L, q)) {
                r = adjoin_cbrt(-q);
            } else {
                steps.push_back({3, neg(Q, L)});
                r = gen(L + 1);
            }
            check_close(r, target);
            return r;
        }
        // three real roots when 4 P^3 + 27 Q^2 < 0
        FE disc = add(mul(rat(Num(4), L), mul(mul(P, P, L), P, L), L), mul(rat(Num(27), L), mul(Q, Q, L), L), L);
        int sd = sign(disc, L);
        if (sd == 0) throw Fail{};
        Step st{3, P};
        st.cubic = true;
        st.b = Q;
        st.three_real = sd < 0;
        for (int br = 0; br < (st.three_real ? 3 : 1); ++br) {
            st.branch = br;
            steps.push_back(st);
            FE r = gen(L + 1);
            try {
                check_close(r, target);
                return r;
            } catch (const Fail&) {
                steps.pop_back();
            }
        }
        throw Fail{};
    }

    // Fail unless the value of a (top level) is within a tight distance of target (both certified enclosures)
    void check_close(const FE& a, const arb_t target) const {
        arb_t v;
        arb_init(v);
        value(v, a, top(), 256);
        bool ok = arb_overlaps(v, target);
        arb_clear(v);
        if (!ok) throw Fail{};
    }

    // a square root of e inside the field (any sign), or nullopt
    std::optional<FE> sqrt_in(const FE& e, int lev) const {
        if (lev == 0) {
            auto r = rational_sqrt(e.q);
            if (!r) return std::nullopt;
            return rat(*r, 0);
        }
        if (d(lev) != 2) {
            for (size_t k = 1; k < e.c.size(); ++k)
                if (!is_zero(e.c[k], lev - 1)) return std::nullopt;
            auto s = sqrt_in(e.c[0], lev - 1);
            if (!s) return std::nullopt;
            return lift(*s, lev - 1, lev);
        }
        const FE &x = e.c[0], &y = e.c[1], &a = steps[lev - 1].a;
        int L = lev - 1;
        if (is_zero(y, L)) {
            if (auto s = sqrt_in(x, L)) return lift(*s, L, lev);
            if (auto s = sqrt_in(mul(x, inv(a, L), L), L)) {
                FE r = zero(lev);
                r.c[1] = *s;
                return r;
            }
            return std::nullopt;
        }
        auto n = sqrt_in(sub(mul(x, x, L), mul(mul(y, y, L), a, L), L), L);
        if (!n) return std::nullopt;
        FE half = rat(Num(1, 2), L);
        for (int sg : {1, -1}) {
            FE p2 = mul(half, sg > 0 ? add(x, *n, L) : sub(x, *n, L), L);
            auto p = sqrt_in(p2, L);
            if (!p || is_zero(*p, L)) continue;
            FE q = mul(y, inv(mul(rat(Num(2), L), *p, L), L), L);
            FE r = zero(lev);
            r.c[0] = *p;
            r.c[1] = q;
            FE sq = mul(r, r, lev);
            if (is_zero(sub(sq, e, lev), lev)) return r;
        }
        return std::nullopt;
    }

    // the rational content: e = (G/L) e' with e' having coprime integer leaves
    void content(const FE& e, int lev, fmpz_t g, fmpz_t l) const {
        if (lev == 0) {
            fmpz_gcd(g, g, fmpq_numref(e.q.re()));
            fmpz_lcm(l, l, fmpq_denref(e.q.re()));
            return;
        }
        for (auto& c : e.c) content(c, lev - 1, g, l);
    }

    // w > 0 with w^2 = e (e > 0 at the top level); may adjoin a square root. w is at the new top level.
    FE adjoin_sqrt(const FE& e) {
        int L = top();
        Num r;
        if (as_rational(e, L, r)) {
            // sqrt(a/b) = sqrt(a b)/b = (s/b) sqrt(k)
            if (!r.is_positive_real()) throw Fail{};
            fmpz_t ab, s, k;
            fmpz_init(ab);
            fmpz_init(s);
            fmpz_init(k);
            fmpz_mul(ab, fmpq_numref(r.re()), fmpq_denref(r.re()));
            power_split(ab, 2, s, k);
            Num coef = Num::rational(s, fmpq_denref(r.re()));
            Num kk = Num(k);
            fmpz_clear(ab);
            fmpz_clear(s);
            fmpz_clear(k);
            if (kk.is_one()) return rat(coef, L);
            for (int j = 1; j <= L; ++j) {
                Num rj;
                if (d(j) == 2 && as_rational(steps[j - 1].a, j - 1, rj) && rj == kk)
                    return mul(rat(coef, L), lift(gen(j), j, L), L);
            }
            steps.push_back({2, rat(kk, L)});
            return mul(rat(coef, L + 1), gen(L + 1), L + 1);
        }
        if (auto s = sqrt_in(e, L)) {
            FE w = *s;
            if (sign(w, L) < 0) w = neg(w, L);
            return w;
        }
        // e = (G/Lc) e': sqrt(e) = (s/Lc) sqrt(k e') with G Lc = s^2 k
        fmpz_t g, l, gl, s, k;
        for (auto* v : {g, l, gl, s, k}) fmpz_init(v);
        fmpz_zero(g);
        fmpz_one(l);
        content(e, L, g, l);
        fmpz_mul(gl, g, l);
        power_split(gl, 2, s, k);
        Num scale_in = Num::rational(l, g);                              // e' = e Lc/G
        Num kk = Num(k);
        Num coef = Num::rational(s, l);
        for (auto* v : {g, l, gl, s, k}) fmpz_clear(v);
        FE radicand = mul(e, rat(scale_in * kk, L), L);  // k e'
        steps.push_back({2, radicand});
        return mul(rat(coef, L + 1), gen(L + 1), L + 1);
    }

    // the real cube root of the rational c, at the new top level
    FE adjoin_cbrt(const Num& c) {
        int L = top();
        // c = a/b: cbrt(a b^2)/b = (s/b) cbrt(k)
        fmpz_t ab2, s, k;
        fmpz_init(ab2);
        fmpz_init(s);
        fmpz_init(k);
        fmpz_mul(ab2, fmpq_denref(c.re()), fmpq_denref(c.re()));
        fmpz_mul(ab2, ab2, fmpq_numref(c.re()));
        power_split(ab2, 3, s, k);
        Num coef = Num::rational(s, fmpq_denref(c.re()));
        Num kk = Num(k);
        fmpz_clear(ab2);
        fmpz_clear(s);
        fmpz_clear(k);
        if (kk.is_one() || kk.is_minus_one()) return rat(kk.is_one() ? coef : -coef, L);
        steps.push_back({3, rat(kk, L)});
        return mul(rat(coef, L + 1), gen(L + 1), L + 1);
    }
};

FE LevelField::zero() const { return T->zero(lev); }
FE LevelField::one() const { return T->rat(Num(1), lev); }
bool LevelField::is_zero(const FE& a) const { return T->is_zero(a, lev); }
FE LevelField::add(const FE& a, const FE& b) const { return T->add(a, b, lev); }
FE LevelField::sub(const FE& a, const FE& b) const { return T->sub(a, b, lev); }
FE LevelField::mul(const FE& a, const FE& b) const { return T->mul(a, b, lev); }
FE LevelField::neg(const FE& a) const { return T->neg(a, lev); }
FE LevelField::inv(const FE& a) const { return T->inv(a, lev); }

// ---------------------------------------------------------------- roots in radicals

// the roots of one factor over a real tower: real roots and pairs u +- i v (v > 0), all at the top level
struct RootSet {
    Tower T;
    std::vector<FE> real;
    std::vector<std::pair<FE, FE>> pairs;
};

// t^2 + p t + s over the tower T (p, s at its top level)
RootSet quadratic(Tower T, FE p, FE s) {
    int L = T.top();
    FE delta = T.sub(T.mul(p, p, L), T.mul(T.rat(Num(4), L), s, L), L);
    int sg = T.sign(delta, L);
    if (sg == 0) throw Fail{};
    FE w = T.adjoin_sqrt(sg > 0 ? delta : T.neg(delta, L));
    int L2 = T.top();
    p = T.lift(p, L, L2);
    FE half = T.rat(Num(1, 2), L2);
    RootSet rs;
    if (sg > 0) {
        rs.real.push_back(T.mul(half, T.sub(w, p, L2), L2));
        rs.real.push_back(T.mul(half, T.neg(T.add(w, p, L2), L2), L2));
    } else {
        rs.pairs.push_back({T.mul(half, T.neg(p, L2), L2), T.mul(half, w, L2)});
    }
    rs.T = std::move(T);
    return rs;
}

// q monic of degree n (coefficients c[0..n]); candidate root descriptions (each covering all roots)
std::vector<std::vector<RootSet>> root_candidates(const std::vector<Num>& c) {
    long n = (long)c.size() - 1;
    std::vector<std::vector<RootSet>> out;
    auto attempt = [&](auto&& build) {
        try {
            out.push_back(build());
        } catch (const Fail&) {
        }
    };
    if (n == 1) {
        attempt([&] {
            RootSet rs;
            rs.real.push_back(rs.T.rat(-c[0], 0));
            return std::vector<RootSet>{rs};
        });
    } else if (n == 2) {
        attempt([&] {
            Tower T;
            return std::vector<RootSet>{quadratic(T, T.rat(c[1], 0), T.rat(c[0], 0))};
        });
    } else if (n == 3) {
        // t = s - a/3: s^3 + P s + Q; pure when P = 0: s^3 = -Q
        Num a = c[2], b = c[1], cc = c[0];
        Num P = b - a * a / Num(3);
        Num Q = Num(2) * a * a * a / Num(27) - a * b / Num(3) + cc;
        if (P.is_zero()) {
            attempt([&] {
                RootSet rs;
                Tower& T = rs.T;
                FE y = T.adjoin_cbrt(-Q);
                int L1 = T.top();
                FE z = T.adjoin_sqrt(T.rat(Num(3), L1));
                int L = T.top();
                y = T.lift(y, L1, L);
                FE shift = T.rat(-a / Num(3), L);
                rs.real.push_back(T.add(y, shift, L));
                FE u = T.add(T.mul(T.rat(Num(-1, 2), L), y, L), shift, L);
                FE v = T.mul(T.mul(T.rat(Num(1, 2), L), y, L), z, L);
                if (T.sign(v, L) < 0) v = T.neg(v, L);
                rs.pairs.push_back({u, v});
                return std::vector<RootSet>{rs};
            });
        }
    } else if (n == 4) {
        // t = s - a/4: s^4 + P s^2 + Q s + R
        Num a = c[3], b = c[2], cc = c[1], dd = c[0];
        Num a2 = a * a;
        Num P = b - Num(3) * a2 / Num(8);
        Num Q = cc - a * b / Num(2) + a2 * a / Num(8);
        Num R = dd - a * cc / Num(4) + a2 * b / Num(16) - Num(3) * a2 * a2 / Num(256);
        Num sh = a / Num(4);
        // s^2 + p s + q0 -> t^2 + (p + a/2) t + (q0 + p a/4 + a^2/16)
        auto to_t = [&](Tower& T, const FE& p, const FE& q0, FE& pt, FE& qt) {
            int L = T.top();
            pt = T.add(p, T.rat(a / Num(2), L), L);
            qt = T.add(T.add(q0, T.mul(p, T.rat(sh, L), L), L), T.rat(sh * sh, L), L);
        };
        if (Q.is_zero()) {  // biquadratic: s^2 = (-P +- sqrt(P^2 - 4R))/2
            Num disc = P * P - Num(4) * R;
            if (disc.is_positive_real()) {
                attempt([&] {
                    Tower T;
                    FE w = T.adjoin_sqrt(T.rat(disc, 0));
                    int L = T.top();
                    std::vector<RootSet> sets;
                    for (int sg : {1, -1}) {
                        FE wpm = T.mul(T.rat(Num(1, 2), L), T.add(T.rat(-P, L), sg > 0 ? w : T.neg(w, L), L), L);
                        FE pt, qt;
                        to_t(T, T.zero(L), T.neg(wpm, L), pt, qt);
                        sets.push_back(quadratic(T, pt, qt));
                    }
                    return sets;
                });
            }
        }
        // Ferrari: 8y^3 - 4P y^2 - 8R y + (4PR - Q^2) = 0; a rational root y0 with m = 2 y0 - P > 0 gives
        // (s^2 + y0)^2 - (sqrt(m) s - Q/(2 sqrt(m)))^2
        QP res;
        set_coeff(res, 3, Num(8));
        set_coeff(res, 2, Num(-4) * P);
        set_coeff(res, 1, Num(-8) * R);
        set_coeff(res, 0, Num(4) * P * R - Q * Q);
        // y0 rational or in a real quadratic field (biquadratics: y0 = +-sqrt(R)); m may need a nested root
        auto ferrari = [&](Tower T, FE y0) {
            int L0 = T.top();
            FE m = T.sub(T.mul(T.rat(Num(2), L0), y0, L0), T.rat(P, L0), L0);
            if (T.sign(m, L0) <= 0) throw Fail{};
            FE r = T.adjoin_sqrt(m);
            int L = T.top();
            if (L == 0) throw Fail{};  // m a rational square: q would factor over Q
            y0 = T.lift(y0, L0, L);
            m = T.lift(m, L0, L);
            FE qr = T.mul(T.rat(Q / Num(2), L), T.inv(r, L), L);  // Q/(2 sqrt(m))
            std::vector<RootSet> sets;
            for (int sg : {1, -1}) {
                // s^2 - sg r s + (y0 + sg Q/(2 r))
                FE p = sg > 0 ? T.neg(r, L) : r;
                FE q0 = T.add(y0, sg > 0 ? qr : T.neg(qr, L), L);
                FE pt, qt;
                to_t(T, p, q0, pt, qt);
                sets.push_back(quadratic(T, pt, qt));
            }
            return sets;
        };
        for (auto& [f, e] : qfactor(res, true)) {
            if (f.deg() == 1) {
                Num y0 = -coeff(f, 0) / coeff(f, 1);
                attempt([&] {
                    Tower T;
                    return ferrari(T, T.rat(y0, 0));
                });
            } else if (f.deg() == 2) {
                Num c2 = coeff(f, 2), c1 = coeff(f, 1), c0 = coeff(f, 0);
                Num disc = c1 * c1 - Num(4) * c2 * c0;
                if (!disc.is_positive_real()) continue;
                for (int sg : {1, -1})
                    attempt([&] {
                        Tower T;
                        FE w = T.adjoin_sqrt(T.rat(disc, 0));
                        int L = T.top();
                        FE y0 = T.mul(T.rat(Num(1) / (Num(2) * c2), L),
                                      T.add(T.rat(-c1, L), sg > 0 ? w : T.neg(w, L), L), L);
                        return ferrari(T, y0);
                    });
            }
        }
    }
    return out;
}

// ---------------------------------------------------------------- real towers from exact algebraic numbers

// Roots of factors of degree > 4 (and non-pure cubics on request) through FLINT's exact algebraic numbers
// (qqbar). A real algebraic number a whose Galois closure is a {2, 3}-group is put into a real radical tower
// by descent along blocks of conjugates: a block {a, b} of real conjugates (L = Q(a) has the subfield
// L1 = Q(a + b, a b) of index 2) gives a = (s + sqrt(s^2 - 4 p))/2 over a tower for L1; a block {a, b, c}
// gives a root of a cubic over the tower for L1 = Q(e1, e2, e3) (a general cubic step: cosine form or
// Cardano). Every element of the tower is then exact (Q(y1, ..., yk)); membership in a field (Q(g)) uses
// qqbar_express_in_field, checked exactly with qqbar_equal_fmpq_poly_val.

struct QQ {
    qqbar_t v;
    QQ() { qqbar_init(v); }
    QQ(const QQ& o) { qqbar_init(v); qqbar_set(v, o.v); }
    QQ& operator=(const QQ& o) {
        if (this != &o) qqbar_set(v, o.v);
        return *this;
    }
    ~QQ() { qqbar_clear(v); }
    long deg() const { return qqbar_degree(v); }
    bool real() const { return qqbar_is_real(v); }
};
QQ qq_add(const QQ& a, const QQ& b) { QQ r; qqbar_add(r.v, a.v, b.v); return r; }
QQ qq_sub(const QQ& a, const QQ& b) { QQ r; qqbar_sub(r.v, a.v, b.v); return r; }
QQ qq_mul(const QQ& a, const QQ& b) { QQ r; qqbar_mul(r.v, a.v, b.v); return r; }
QQ qq_mul_si(const QQ& a, long k) { QQ r; qqbar_mul_si(r.v, a.v, k); return r; }

constexpr long kMaxFieldDegree = 16;

FE eval_q_at(const Tower& T, const QP& c, const FE& at) {  // c(at), at at the top level
    int L = T.top();
    FE r = T.zero(L);
    for (long k = c.deg(); k >= 0; --k) r = T.add(T.mul(r, at, L), T.rat(coeff(c, k), L), L);
    return r;
}

struct Budget {
    std::chrono::steady_clock::time_point end;
    void check() const {
        check_deadline();
        if (std::chrono::steady_clock::now() > end) throw Fail{};
    }
};

// x as a polynomial in g (x in Q(g)), or nullopt
std::optional<QP> express(const QQ& g, const QQ& x) {
    if (x.deg() == 1) {
        fmpq_t c;
        fmpq_init(c);
        qqbar_get_fmpq(c, x.v);
        Num v = num_from(c);
        fmpq_clear(c);
        return qconst(v);
    }
    if (g.deg() % x.deg() != 0 || g.deg() > kMaxFieldDegree) return std::nullopt;
    QP r;
    for (slong bits : {256, 1024}) {
        if (qqbar_express_in_field(r.p, g.v, x.v, bits, 0, 2 * bits) && qqbar_equal_fmpq_poly_val(x.v, r.p, g.v))
            return r;
    }
    return std::nullopt;
}

Num qq_rational(const QQ& a) {
    fmpq_t c;
    fmpq_init(c);
    qqbar_get_fmpq(c, a.v);
    Num v = num_from(c);
    fmpq_clear(c);
    return v;
}

struct Built {
    Tower T;
    FE a;  // at T's top level
};

// a generator g of Q(xs) among small integer combinations, with each x as a polynomial in g
std::optional<std::pair<QQ, std::vector<QP>>> common_generator(const std::vector<QQ>& xs, long target_deg,
                                                               const Budget& budget) {
    std::vector<std::vector<long>> combos;
    size_t m = xs.size();
    for (size_t i = 0; i < m; ++i) {
        std::vector<long> c(m, 0);
        c[i] = 1;
        combos.push_back(c);
    }
    for (long k : {1, -1, 2, -2, 3}) {
        std::vector<long> c(m, 1);
        for (size_t i = 1; i < m; ++i) c[i] = k * (long)i;
        combos.push_back(c);
    }
    for (auto& c : combos) {
        budget.check();
        QQ g;
        bool first = true;
        for (size_t i = 0; i < m; ++i) {
            if (!c[i]) continue;
            QQ term = c[i] == 1 ? xs[i] : qq_mul_si(xs[i], c[i]);
            g = first ? term : qq_add(g, term);
            first = false;
        }
        if (g.deg() > kMaxFieldDegree || (target_deg > 0 && g.deg() != target_deg)) continue;
        std::vector<QP> ps;
        for (auto& x : xs) {
            auto p = express(g, x);
            if (!p) break;
            ps.push_back(*p);
        }
        if (ps.size() == m) return std::make_pair(g, ps);
    }
    return std::nullopt;
}

std::optional<Built> build_real(const QQ& a, bool allow_cubic, const Budget& budget, int depth = 0) {
    budget.check();
    long e = a.deg();
    if (!a.real() || e > kMaxFieldDegree || depth > 8) return std::nullopt;
    arb_t av;
    arb_init(av);
    qqbar_get_arb(av, a.v, 256);
    struct Clear {
        arb_ptr p;
        ~Clear() { arb_clear(p); }
    } clear_av{av};
    if (e == 1) {
        Built b;
        b.a = b.T.rat(qq_rational(a), 0);
        return b;
    }
    if (e == 2) {
        const fmpz* c = QQBAR_COEFFS(a.v);
        Num c0(c + 0), c1(c + 1), c2(c + 2);
        Built b;
        FE w = b.T.adjoin_sqrt(b.T.rat(c1 * c1 - Num(4) * c0 * c2, 0));
        int L = b.T.top();
        for (int sg : {1, -1}) {
            FE r = b.T.mul(b.T.rat(Num(1) / (Num(2) * c2), L), b.T.add(b.T.rat(-c1, L), sg > 0 ? w : b.T.neg(w, L), L), L);
            try {
                b.T.check_close(r, av);
                b.a = r;
                return b;
            } catch (const Fail&) {
            }
        }
        return std::nullopt;
    }
    std::vector<QQ> conj(e);
    {
        qqbar_ptr cs = _qqbar_vec_init(e);
        qqbar_conjugates(cs, a.v);
        for (long i = 0; i < e; ++i) qqbar_set(conj[i].v, cs + i);
        _qqbar_vec_clear(cs, e);
    }
    long self = -1;
    for (long i = 0; i < e; ++i)
        if (qqbar_equal(conj[i].v, a.v)) self = i;
    if (self < 0) return std::nullopt;
    // blocks of size 2: real partners, those with (a - b)^2 of small degree first (rational radicands)
    if (e % 2 == 0) {
        std::vector<std::pair<long, long>> partners;  // (deg (a - b)^2, index)
        for (long i = 0; i < e; ++i) {
            if (i == self || !conj[i].real()) continue;
            budget.check();
            QQ d = qq_sub(a, conj[i]);
            partners.push_back({qq_mul(d, d).deg(), i});
        }
        std::sort(partners.begin(), partners.end());
        for (auto& [dd, i] : partners) {
            if (dd > e / 2) continue;
            QQ s = qq_add(a, conj[i]), p = qq_mul(a, conj[i]);
            auto gen = common_generator({s, p}, e / 2, budget);
            if (!gen) continue;
            auto sub = build_real(gen->first, allow_cubic, budget, depth + 1);
            if (!sub) continue;
            try {
                Tower T = std::move(sub->T);
                int L = T.top();
                FE st = eval_q_at(T, gen->second[0], sub->a), pt = eval_q_at(T, gen->second[1], sub->a);
                FE w = T.adjoin_sqrt(T.sub(T.mul(st, st, L), T.mul(T.rat(Num(4), L), pt, L), L));
                int L2 = T.top();
                st = T.lift(st, L, L2);
                FE half = T.rat(Num(1, 2), L2);
                for (int sg : {1, -1}) {
                    FE r = T.mul(half, sg > 0 ? T.add(st, w, L2) : T.sub(st, w, L2), L2);
                    try {
                        T.check_close(r, av);
                        return Built{std::move(T), r};
                    } catch (const Fail&) {
                    }
                }
            } catch (const Fail&) {
            }
        }
    }
    // blocks of size 3: a root of a cubic over the tower of Q(e1, e2, e3)
    if (allow_cubic && e % 3 == 0) {
        for (long i = 0; i < e; ++i) {
            if (i == self) continue;
            for (long j = i + 1; j < e; ++j) {
                if (j == self) continue;
                bool ok = conj[i].real() && conj[j].real();
                if (!ok) {
                    QQ cc;
                    qqbar_conj(cc.v, conj[i].v);
                    ok = qqbar_equal(cc.v, conj[j].v);
                }
                if (!ok) continue;
                budget.check();
                QQ e1 = qq_add(qq_add(a, conj[i]), conj[j]);
                QQ e2 = qq_add(qq_add(qq_mul(a, conj[i]), qq_mul(a, conj[j])), qq_mul(conj[i], conj[j]));
                QQ e3 = qq_mul(qq_mul(a, conj[i]), conj[j]);
                if (e1.deg() > e / 3 || e2.deg() > e / 3 || e3.deg() > e / 3) continue;
                auto gen = common_generator({e1, e2, e3}, e / 3, budget);
                if (!gen) continue;
                auto sub = build_real(gen->first, allow_cubic, budget, depth + 1);
                if (!sub) continue;
                try {
                    Tower T = std::move(sub->T);
                    int L = T.top();
                    FE E1 = eval_q_at(T, gen->second[0], sub->a), E2 = eval_q_at(T, gen->second[1], sub->a),
                       E3 = eval_q_at(T, gen->second[2], sub->a);
                    // Y^3 - E1 Y^2 + E2 Y - E3, Y = z + E1/3: z^3 + P z + Q
                    FE sh = T.mul(E1, T.rat(Num(1, 3), L), L);
                    FE P = T.sub(E2, T.mul(E1, sh, L), L);
                    FE Q = T.add(T.sub(T.mul(T.rat(Num(-2), L), T.mul(T.mul(sh, sh, L), sh, L), L), E3, L),
                                 T.mul(sh, E2, L), L);
                    arb_t target, shv;
                    arb_init(target);
                    arb_init(shv);
                    T.value(shv, sh, L, 256);
                    arb_sub(target, av, shv, 256);
                    FE z;
                    try {
                        z = T.adjoin_cubic_root(P, Q, target);
                    } catch (const Fail&) {
                        arb_clear(target);
                        arb_clear(shv);
                        throw;
                    }
                    arb_clear(target);
                    arb_clear(shv);
                    int L2 = T.top();
                    FE r = T.add(z, T.lift(sh, L, L2), L2);
                    T.check_close(r, av);
                    return Built{std::move(T), r};
                } catch (const Fail&) {
                }
            }
        }
    }
    return std::nullopt;
}

// all roots of q (monic, irreducible over Q, degree n <= 16) in real towers: real roots and pairs u +- i v.
// Items whose data lie in the field of an earlier tower share it.
std::vector<RootSet> general_roots(const QP& q, bool allow_cubic, double seconds, bool share = false) {
    long n = q.deg();
    if (n < 2 || n > kMaxFieldDegree) throw Fail{};
    Budget budget{std::chrono::steady_clock::now() + std::chrono::microseconds((long)(seconds * 1e6))};
    fmpz_poly_t z;
    fmpz_poly_init(z);
    to_fmpz(z, q);
    std::vector<QQ> roots(n);
    {
        qqbar_ptr rs = _qqbar_vec_init(n);
        qqbar_roots_fmpz_poly(rs, z, QQBAR_ROOTS_IRREDUCIBLE);
        for (long i = 0; i < n; ++i) qqbar_set(roots[i].v, rs + i);
        _qqbar_vec_clear(rs, n);
    }
    fmpz_poly_clear(z);
    struct Item {
        std::vector<QQ> data;  // (r) or (u, N)
        bool pair;
    };
    std::vector<Item> items;
    for (auto& r : roots) {
        int si = qqbar_sgn_im(r.v);
        if (si == 0) {
            items.push_back({{r}, false});
        } else if (si > 0) {
            QQ u, N;
            qqbar_re(u.v, r.v);
            qqbar_abs2(N.v, r.v);
            if (u.deg() > kMaxFieldDegree || N.deg() > kMaxFieldDegree) throw Fail{};
            items.push_back({{u, N}, true});
        }
    }
    struct Builder {
        Tower T;
        QQ gen;
        FE g;
        int glev;
        std::vector<std::pair<FE, int>> real;
        std::vector<std::tuple<FE, FE, int>> pairs;
    };
    std::vector<Builder> bs;
    auto place = [&](Builder& b, const Item& it, const std::vector<QP>& ps) {
        int L = b.T.top();
        FE g = b.T.lift(b.g, b.glev, L);
        if (!it.pair) {
            b.real.push_back({eval_q_at(b.T, ps[0], g), L});
            return;
        }
        FE u = eval_q_at(b.T, ps[0], g), N = eval_q_at(b.T, ps[1], g);
        FE v = b.T.adjoin_sqrt(b.T.sub(N, b.T.mul(u, u, L), L));
        int L2 = b.T.top();
        b.pairs.push_back({b.T.lift(u, L, L2), v, L2});
    };
    for (auto& it : items) {
        budget.check();
        bool placed = false;
        // each item gets its own tower (the real roots of a cubic as cosines of their own angles; sharing a
        // tower writes the other roots as polynomials in the first one)
        for (auto& b : bs) {
            if (!share) break;
            std::vector<QP> ps;
            for (auto& d : it.data) {
                auto p = express(b.gen, d);
                if (!p) break;
                ps.push_back(*p);
            }
            if (ps.size() == it.data.size()) {
                place(b, it, ps);
                placed = true;
                break;
            }
        }
        if (placed) continue;
        auto gen = common_generator(it.data, 0, budget);
        if (!gen) throw Fail{};
        auto built = build_real(gen->first, allow_cubic, budget);
        if (!built) throw Fail{};
        Builder b{std::move(built->T), gen->first, built->a, 0, {}, {}};
        b.glev = b.T.top();
        place(b, it, gen->second);
        bs.push_back(std::move(b));
    }
    std::vector<RootSet> out;
    for (auto& b : bs) {
        RootSet rs;
        int L = b.T.top();
        for (auto& [r, l] : b.real) rs.real.push_back(b.T.lift(r, l, L));
        for (auto& [u, v, l] : b.pairs) rs.pairs.push_back({b.T.lift(u, l, L), b.T.lift(v, l, L)});
        rs.T = std::move(b.T);
        out.push_back(std::move(rs));
    }
    return out;
}

// ---------------------------------------------------------------- LogToAtan (Rioboo)

// pairs (P, G): the sum of 2 atan(P/G) has the derivative of i log((A + i B)/(A - i B))
template <class F>
void log_to_atan(const F& f, Pol<F> A, Pol<F> B, std::vector<std::pair<Pol<F>, Pol<F>>>& out, int depth = 0) {
    trim(f, A);
    trim(f, B);
    if (B.empty() || depth > 200) throw Fail{};
    if (A.empty()) return;
    Pol<F> q, r;
    pdivrem(f, A, B, q, r);
    if (r.empty()) {
        out.push_back({A, B});
        return;
    }
    if (pdeg(A) < pdeg(B)) {
        log_to_atan(f, pneg(f, B), A, out, depth + 1);
        return;
    }
    Pol<F> D, C;
    Pol<F> G = pxgcd(f, B, pneg(f, A), D, C);  // B D - A C = G
    Pol<F> num = padd(f, pmul(f, A, D), pmul(f, B, C));
    Pol<F> qq, rr;
    pdivrem(f, num, G, qq, rr);
    if (!rr.empty()) throw Fail{};
    out.push_back({qq, Pol<F>{f.one()}});
    log_to_atan(f, D, C, out, depth + 1);
}

// ---------------------------------------------------------------- explicit forms

Expr tpoly_expr(const Tower& T, const Pol<LevelField>& a, const Expr& x, int L = -1) {
    Context* ctx = x.ctx();
    if (L < 0) L = T.top();
    std::vector<Expr> terms;
    for (size_t k = a.size(); k-- > 0;)
        if (!T.is_zero(a[k], L)) terms.push_back(mul(T.to_expr(a[k], L, ctx), pow_si(x, (long)k)));
    return add(ctx, terms);
}

// a polynomial argument of log made canonical: integer and primitive when rational, else monic
Expr log_arg(const Tower& T, Pol<LevelField> a, const Expr& x) {
    LevelField F{&T, T.top()};
    trim(F, a);
    if (a.empty()) throw Fail{};
    a = pmonic(F, a);
    bool rational = true;
    fmpz_t l;
    fmpz_init(l);
    fmpz_one(l);
    for (auto& c : a) {
        Num v;
        if (!T.as_rational(c, T.top(), v)) {
            rational = false;
            break;
        }
        fmpz_lcm(l, l, fmpq_denref(v.re()));
    }
    if (rational) a = pscale(F, a, T.rat(Num(l), T.top()));
    fmpz_clear(l);
    return tpoly_expr(T, a, x);
}

FE eval_q(const Tower& T, const QP& c, const FE& at) {  // c(at), c with rational coefficients
    int L = T.top();
    FE r = T.zero(L);
    for (long k = c.deg(); k >= 0; --k) r = T.add(T.mul(r, at, L), T.rat(coeff(c, k), L), L);
    return r;
}

// P/g for a constant g = b y_L (y_L the last radical, b and P in the field below it): (lam P/b)/(lam y_L),
// lam clearing the denominators, as Mathematica writes atan((1 + sqrt(5) - 4 x)/sqrt(10 - 2 sqrt(5))).
// sgn becomes -2 when the argument is negated (leading coefficient made positive). Null when not of that shape.
Expr radical_quotient(const Tower& T, const Pol<LevelField>& P, const FE& g, const Expr& x, Num& sgn) {
    int L = T.top();
    if (L < 1 || T.d(L) != 2 || !T.is_zero(g.c[0], L - 1) || P.empty()) return Expr();
    for (auto& c : P)
        if (!T.is_zero(c.c[1], L - 1)) return Expr();
    FE ib = T.inv(g.c[1], L - 1);
    Pol<LevelField> Q;
    for (auto& c : P) Q.push_back(T.mul(c.c[0], ib, L - 1));
    if (T.sign(Q.back(), L - 1) < 0) {
        for (auto& c : Q) c = T.neg(c, L - 1);
        sgn = -sgn;
    }
    fmpz_t gg, ll;
    fmpz_init(gg);
    fmpz_init(ll);
    fmpz_zero(gg);
    fmpz_one(ll);
    for (auto& c : Q) T.content(c, L - 1, gg, ll);
    Num lam = Num::rational(ll, gg);
    fmpz_clear(gg);
    fmpz_clear(ll);
    for (auto& c : Q) c = T.mul(c, T.rat(lam, L - 1), L - 1);
    Context* ctx = x.ctx();
    return div(tpoly_expr(T, Q, x, L - 1), mul(number(ctx, lam), T.radical_expr(L, ctx)));
}

template <class F>
Pol<F> pderiv(const F& f, const Pol<F>& a, const Tower& T, int L) {
    Pol<F> r;
    for (size_t k = 1; k < a.size(); ++k) r.push_back(f.mul(a[k], T.rat(Num((long)k), L)));
    trim(f, r);
    return r;
}

// The check by differentiation of Rioboo's conversion, exactly in the tower: the arctangents (P_j, G_j) satisfy
// sum (P_j' G_j - P_j G_j')/(P_j^2 + G_j^2) = (A' B - A B')/(A^2 + B^2). Throws Fail otherwise.
void verify_log_to_atan(const Tower& T, const Pol<LevelField>& A, const Pol<LevelField>& B,
                        const std::vector<std::pair<Pol<LevelField>, Pol<LevelField>>>& atans) {
    int L = T.top();
    LevelField F{&T, L};
    Pol<LevelField> num, den{F.one()};
    for (auto& [P, G] : atans) {
        Pol<LevelField> n1 = psub(F, pmul(F, pderiv(F, P, T, L), G), pmul(F, P, pderiv(F, G, T, L)));
        Pol<LevelField> d1 = padd(F, pmul(F, P, P), pmul(F, G, G));
        num = padd(F, pmul(F, num, d1), pmul(F, n1, den));
        den = pmul(F, den, d1);
    }
    Pol<LevelField> rn = psub(F, pmul(F, pderiv(F, A, T, L), B), pmul(F, A, pderiv(F, B, T, L)));
    Pol<LevelField> rd = padd(F, pmul(F, A, A), pmul(F, B, B));
    if (!psub(F, pmul(F, num, rd), pmul(F, rn, den)).empty()) throw Fail{};
}

// The roots of a candidate are exact roots of q (monic, degree n) in their towers, and n distinct ones.
void verify_roots(const std::vector<RootSet>& cand, const QP& q) {
    long n = q.deg();
    long count = 0;
    for (auto& rs : cand) count += (long)rs.real.size() + 2 * (long)rs.pairs.size();
    if (count != n) throw Fail{};
    for (auto& rs : cand) {
        const Tower& T = rs.T;
        int L = T.top();
        for (auto& r : rs.real)
            if (!T.is_zero(eval_q_at(T, q, r), L)) throw Fail{};
        for (auto& [u, v] : rs.pairs) {
            // q(u + i v) by Horner on real and imaginary parts
            FE re = T.zero(L), im = T.zero(L);
            for (long k = n; k >= 0; --k) {
                FE nr = T.sub(T.mul(re, u, L), T.mul(im, v, L), L);
                FE ni = T.add(T.mul(re, v, L), T.mul(im, u, L), L);
                re = T.add(nr, T.rat(coeff(q, k), L), L);
                im = ni;
            }
            if (!T.is_zero(re, L) || !T.is_zero(im, L)) throw Fail{};
        }
    }
    // distinct values (certified enclosures)
    for (slong prec = 128;; prec *= 4) {
        std::vector<acb_struct> vals(n);
        for (auto& v : vals) acb_init(&v);
        long k = 0;
        for (auto& rs : cand) {
            int L = rs.T.top();
            for (auto& r : rs.real) rs.T.value(acb_realref(&vals[k++]), r, L, prec);
            for (auto& [u, v] : rs.pairs) {
                for (int sg : {1, -1}) {
                    rs.T.value(acb_realref(&vals[k]), u, L, prec);
                    rs.T.value(acb_imagref(&vals[k]), v, L, prec);
                    if (sg < 0) arb_neg(acb_imagref(&vals[k]), acb_imagref(&vals[k]));
                    ++k;
                }
            }
        }
        bool separated = true;
        for (long i = 0; i < n && separated; ++i)
            for (long j = i + 1; j < n && separated; ++j)
                if (acb_overlaps(&vals[i], &vals[j])) separated = false;
        for (auto& v : vals) acb_clear(&v);
        if (separated) return;
        if (prec > 4096) throw Fail{};
    }
}

Expr root_set_terms(const RootSet& rs, long n, const QP& C, const QP2& S, const Expr& x) {
    const Tower& T = rs.T;
    int L = T.top();
    Context* ctx = x.ctx();
    LevelField F{&T, L};
    auto logc = [&](const Expr& a) { return call(ctx->builtin(Builtin::Log), {a}, ctx); };
    auto atanc = [&](const Expr& a) { return call(ctx->builtin(Builtin::ATan), {a}, ctx); };
    std::vector<Expr> terms;
    for (const FE& r : rs.real) {
        FE c = eval_q(T, C, r);
        if (T.is_zero(c, L)) continue;
        Pol<LevelField> s;
        for (auto& sk : S) s.push_back(eval_q(T, sk, r));
        terms.push_back(mul(T.to_expr(c, L, ctx), logc(log_arg(T, s, x))));
    }
    for (auto& [u, v] : rs.pairs) {
        // powers of u + i v
        std::vector<FE> re{T.rat(Num(1), L)}, im{T.zero(L)};
        for (long j = 1; j < n; ++j) {
            FE a = re.back(), b = im.back();
            re.push_back(T.sub(T.mul(a, u, L), T.mul(b, v, L), L));
            im.push_back(T.add(T.mul(a, v, L), T.mul(b, u, L), L));
        }
        auto evalc = [&](const QP& c, FE& cr, FE& ci) {
            cr = T.zero(L);
            ci = T.zero(L);
            for (long j = 0; j <= c.deg(); ++j) {
                FE k = T.rat(coeff(c, j), L);
                cr = T.add(cr, T.mul(k, re[j], L), L);
                ci = T.add(ci, T.mul(k, im[j], L), L);
            }
        };
        if (C.deg() >= n || n < 1) throw Fail{};
        Pol<LevelField> A, B;
        for (auto& sk : S) {
            if (sk.deg() >= n) throw Fail{};
            FE a, b;
            evalc(sk, a, b);
            A.push_back(a);
            B.push_back(b);
        }
        FE cr, ci;
        evalc(C, cr, ci);
        trim(F, A);
        trim(F, B);
        if (!T.is_zero(cr, L)) {
            Pol<LevelField> N = padd(F, pmul(F, A, A), pmul(F, B, B));
            terms.push_back(mul(T.to_expr(cr, L, ctx), logc(log_arg(T, N, x))));
        }
        if (!T.is_zero(ci, L) && !B.empty()) {
            std::vector<std::pair<Pol<LevelField>, Pol<LevelField>>> atans;
            log_to_atan(F, A, B, atans);
            verify_log_to_atan(T, A, B, atans);
            Expr cie = T.to_expr(ci, L, ctx);
            for (auto& [P, G] : atans) {
                Expr arg;
                Num sgn(2);
                if (pdeg(G) == 0 && (arg = radical_quotient(T, P, G[0], x, sgn))) {
                } else if (pdeg(G) == 0) {
                    Pol<LevelField> p = pscale(F, P, F.inv(G[0]));
                    if (p.empty()) continue;
                    if (T.sign(p.back(), L) < 0) {
                        p = pneg(F, p);
                        sgn = Num(-2);
                    }
                    arg = tpoly_expr(T, p, x);
                } else {
                    arg = div(tpoly_expr(T, P, x), tpoly_expr(T, G, x));
                }
                terms.push_back(mul(ctx, {number(ctx, sgn), cie, atanc(arg)}));
            }
        }
    }
    return add(ctx, terms);
}

bool is_rs(const Expr& e) {
    return e.kind() == Kind::Call && as<CallNode>(e).head->builtin == Builtin::RootSum;
}

}  // namespace

bool is_root_sum(const Expr& e) { return is_rs(e); }

// ---------------------------------------------------------------- public entry points

std::optional<RationalIntegral> integrate_rational(const Expr& f, const Expr& x, const Expr& t) {
    if (x.kind() != Kind::Symbol || t.kind() != Kind::Symbol || x == t) return std::nullopt;
    Context* ctx = x.ctx();
    std::pair<Expr, Expr> nd;
    try {
        nd = fraction(f);
    } catch (const std::exception&) {
        return std::nullopt;
    }
    auto N = to_qp(nd.first, x), D = to_qp(nd.second, x);
    if (!N || !D || D->zero()) return std::nullopt;
    try {
        RationalIntegral out;
        QP P, A;
        qdivrem(*N, *D, P, A);
        QP gn, gd, hn, hd;
        if (A.zero()) {
            gd = qconst(Num(1));
        } else {
            hermite(A, *D, gn, gd, hn, hd);
            QP P2, A2;
            qdivrem(hn, hd, P2, A2);
            P = qadd(P, P2);
            if (!A2.zero()) out.logs = lrt(A2, hd, x, t);
        }
        QP Pi;  // the integral of P
        for (long k = 0; k <= P.deg(); ++k) set_coeff(Pi, k + 1, coeff(P, k) / Num(k + 1));
        out.polynomial = qp_expr(Pi, x);
        if (gn.zero()) {
            out.rational = ctx->zero();
        } else {  // the denominator in its squarefree factorisation
            std::vector<Expr> den;
            QP prod = qconst(Num(1));
            for (auto& [g, e] : qfactor(gd, false)) {
                den.push_back(pow_si(qp_expr(g, x), e));
                prod = qmul(prod, qpow(g, e));
            }
            Num c = lead(gd) / lead(prod);
            out.rational = div(qp_expr(qscale(gn, Num(1) / c), x), mul(ctx, den));
        }
        return out;
    } catch (const Fail&) {
        return std::nullopt;
    }
}

namespace {

struct Explicit {
    Expr e;
    long leaves;
    bool cubic;  // uses a non-pure cubic (cosine form or Cardano)
};

// the verified explicit forms of a part (roots exact in their towers, n distinct roots, Rioboo's arctangents
// checked by differentiation in the tower)
void explicit_candidates_of(const Expr& Re, const Expr& Ce, const Expr& Se, const Expr& x, const Expr& t, bool cubic,
                            double seconds, bool general, std::vector<Explicit>& out);

std::vector<Explicit> explicit_candidates(const LogPart& part, const Expr& x, const Expr& t, bool cubic,
                                          double seconds) {
    std::vector<Explicit> out;
    auto q = to_qp(part.R, t);
    if (!q) return out;
    // over the poles (S = x - t, residues Cpole) and over the residues (R, C = t, S); the tower of the poles
    // first: the residues of a pole field Q(a) generate the same field with more complicated towers
    bool poles = part.G && part.Cpole;
    if (poles) explicit_candidates_of(part.G, part.Cpole, sub(x, t), x, t, cubic, seconds, true, out);
    if (!poles || q->deg() <= 4 || out.empty())
        explicit_candidates_of(part.R, part.C, part.S, x, t, cubic, seconds, !poles || out.empty(), out);
    return out;
}

void explicit_candidates_of(const Expr& Re, const Expr& Ce, const Expr& Se, const Expr& x, const Expr& t, bool cubic,
                            double seconds, bool general, std::vector<Explicit>& out) {
    auto q = to_qp(Re, t);
    auto C = to_qp(Ce, t);
    auto S = to_qp2(Se, x, t);
    if (!q || !C || !S || q->deg() < 1) return;
    long n = q->deg();
    if (n > kMaxFieldDegree) return;
    QP qm = qmonic(*q);
    std::vector<Num> c;
    for (long k = 0; k <= n; ++k) c.push_back(coeff(qm, k));
    QP Cr = qrem(*C, qm);
    QP2 Sr;
    for (auto& s : *S) Sr.push_back(qrem(s, qm));
    auto take = [&](const std::vector<RootSet>& cand) {
        try {
            verify_roots(cand, qm);
            std::vector<Expr> terms;
            bool cub = false;
            for (auto& rs : cand) {
                terms.push_back(root_set_terms(rs, n, Cr, Sr, x));
                cub = cub || rs.T.has_cubic();
            }
            Expr e = add(x.ctx(), terms);
            out.push_back({e, leaf_count(e), cub});
        } catch (const Fail&) {
        }
    };
    size_t before = out.size();
    try {
        if (n <= 4)
            for (auto& cand : root_candidates(c)) take(cand);
    } catch (const Fail&) {
    }
    // n = 2^a 3^b: towers from blocks of conjugates (degree <= 4 only when the formulas above found nothing)
    long m = n;
    while (m % 2 == 0) m /= 2;
    while (cubic && m % 3 == 0) m /= 3;
    if (general && out.size() == before && m == 1 && n >= 3) {
        try {
            take(general_roots(qm, cubic, seconds));
        } catch (const Fail&) {
        }
    }
}

}  // namespace

std::optional<Expr> log_part_explicit_mode(const LogPart& part, const Expr& x, const Expr& t, Forms mode,
                                           long max_leaves, bool* uses_cubic) {
    auto q = to_qp(part.R, t);
    if (!q) return std::nullopt;
    if (mode == Forms::RootSum && q->deg() >= 3) return std::nullopt;
    long rs_leaves = leaf_count(log_part_root_sum(part, t));
    auto cands = explicit_candidates(part, x, t, true, mode == Forms::Radicals ? 10.0 : 1.0);
    const Explicit* best = nullptr;
    for (auto& c : cands) {
        bool ok;
        if (mode == Forms::Radicals) ok = c.leaves <= kRadicalsMaxLeaves;
        else if (c.cubic) ok = c.leaves <= rs_leaves;
        else ok = c.leaves <= std::max(max_leaves, 3 * rs_leaves);
        if (ok && (!best || c.leaves < best->leaves)) best = &c;
    }
    if (!best) return std::nullopt;
    if (uses_cubic) *uses_cubic = best->cubic;
    return best->e;
}

std::optional<Expr> log_part_explicit(const LogPart& part, const Expr& x, const Expr& t, long max_leaves) {
    const Explicit* best = nullptr;
    auto cands = explicit_candidates(part, x, t, false, 1.0);
    for (auto& c : cands)
        if (c.leaves <= max_leaves && (!best || c.leaves < best->leaves)) best = &c;
    if (!best) return std::nullopt;
    return best->e;
}

Expr log_part_root_sum(const LogPart& part, const Expr& t) {
    Context* ctx = t.ctx();
    if (part.G) return call(ctx->builtin(Builtin::RootSum), {part.G, part.form, t}, ctx);
    Expr form = mul(part.C, call(ctx->builtin(Builtin::Log), {part.S}, ctx));
    return call(ctx->builtin(Builtin::RootSum), {part.R, form, t}, ctx);
}

std::optional<Expr> integrate_rational_expr(const Expr& f, const Expr& x, const Expr& t, long max_leaves, Forms mode) {
    auto r = integrate_rational(f, x, t);
    if (!r) return std::nullopt;
    Context* ctx = x.ctx();
    std::vector<Expr> terms{r->polynomial, r->rational};
    for (auto& part : r->logs) {
        auto e = log_part_explicit_mode(part, x, t, mode, max_leaves);
        terms.push_back(e ? *e : log_part_root_sum(part, t));
    }
    return add(ctx, terms);
}

// ---------------------------------------------------------------- rootSum

std::optional<Expr> root_sum_value(const Expr& p, const Expr& form, const Expr& t) {
    if (t.kind() != Kind::Symbol) return std::nullopt;
    Context* ctx = t.ctx();
    auto P = to_qp(p, t);
    if (!P) return std::nullopt;
    long n = P->deg();
    if (n < 0) return std::nullopt;
    if (n == 0) return ctx->zero();
    if (!depends_on(form, t)) return mul(integer(ctx, n), form);
    if (n == 1) {
        ExprMap<Expr> m;
        m.emplace(t, number(ctx, -coeff(*P, 0) / coeff(*P, 1)));
        return substitute(form, m);
    }
    std::vector<Expr> syms;
    for (const Expr& s : free_symbols(form))
        if (s != t) syms.push_back(s);
    if (syms.size() > 1) return std::nullopt;
    Expr x = syms.empty() ? symbol(ctx, "rootSumDummy") : syms[0];
    try {
        auto nd = fraction(form);
        auto Nn = to_qp2(nd.first, t, x), Md = to_qp2(nd.second, t, x);
        if (!Nn || !Md) return std::nullopt;
        RX F;
        auto lift = [&](const QP2& a) {
            Pol<RX> r;
            for (auto& c : a) r.push_back(RX::make(c, qconst(Num(1))));
            trim(F, r);
            return r;
        };
        Pol<RX> Pt;
        for (long k = 0; k <= n; ++k) Pt.push_back(RX::make(qconst(coeff(*P, k)), qconst(Num(1))));
        Pol<RX> Nt = prem(F, lift(*Nn), Pt), Mt = prem(F, lift(*Md), Pt);
        if (Mt.empty()) return std::nullopt;
        Pol<RX> s, tt;
        Pol<RX> g = pxgcd(F, Mt, Pt, s, tt);
        if (pdeg(g) != 0) return std::nullopt;  // a root of p is a pole of form
        Pol<RX> h = prem(F, pmul(F, Nt, s), Pt);
        // power sums of the roots (Newton), p monic
        QP pm = qmonic(*P);
        std::vector<Num> ps(n);
        ps[0] = Num(n);
        for (long k = 1; k < n; ++k) {
            Num acc = Num(k) * coeff(pm, n - k);
            for (long i = 1; i < k; ++i) acc = acc + coeff(pm, n - i) * ps[k - i];
            ps[k] = -acc;
        }
        RF total = F.zero();
        for (size_t k = 0; k < h.size(); ++k) total = F.add(total, F.mul(h[k], RX::make(qconst(ps[k]), qconst(Num(1)))));
        return div(qp_expr(total.n, x), qp_expr(total.d, x));
    } catch (const Fail&) {
        return std::nullopt;
    } catch (const UnsupportedDomainError&) {
        return std::nullopt;
    }
}

Expr root_sum_diff(const Expr& rs, const Expr& x) {
    auto& c = as<CallNode>(rs);
    Context* ctx = rs.ctx();
    const Expr &p = c.args[0], &form = c.args[1], &t = c.args[2];
    if (x == t) return ctx->zero();
    Expr df = diff(form, x);
    if (depends_on(p, x))  // the roots move: da/dx = -p_x / p_t
        df = sub(df, mul(diff(form, t), div(diff(p, x), diff(p, t))));
    return call(c.head, {p, df, t}, ctx);
}

Expr root_sum_explicit(const Expr& e, long max_leaves) {
    return map_bottom_up(e, [&](const Expr& n, std::vector<Expr>& kids) -> Expr {
        Expr m = kids.empty() ? n : rebuild(n, kids);
        if (!is_rs(m)) return m;
        auto& c = as<CallNode>(m);
        Context* ctx = m.ctx();
        const Expr &p = c.args[0], &form = c.args[1], &t = c.args[2];
        auto P = to_qp(p, t);
        if (!P || P->deg() < 1) return m;
        std::vector<Expr> out;
        try {
            for (auto& [q, mult] : qfactor(*P, true)) {
                Expr qe = qp_expr(q, t);
                Expr part;
                if (q.deg() == 1) {
                    ExprMap<Expr> sub1;
                    sub1.emplace(t, number(ctx, -coeff(q, 0) / coeff(q, 1)));
                    part = substitute(form, sub1);
                } else {
                    // form = C(t) log(S(t, x)): the real conversion
                    std::optional<Expr> conv;
                    Expr L, C = ctx->one();
                    std::vector<Expr> fs = form.kind() == Kind::Mul ? as<MulNode>(form).factors : std::vector<Expr>{form};
                    Num k = form.kind() == Kind::Mul ? as<MulNode>(form).coeff : Num(1);
                    int logs = 0;
                    for (auto& f : fs) {
                        if (f.kind() == Kind::Call && as<CallNode>(f).head->builtin == Builtin::Log) {
                            L = as<CallNode>(f).args[0];
                            ++logs;
                        } else {
                            C = mul(C, f);
                        }
                    }
                    C = mul(number(ctx, k), C);
                    std::vector<Expr> xs;
                    if (logs == 1)
                        for (const Expr& s : free_symbols(L))
                            if (s != t) xs.push_back(s);
                    if (logs == 1 && xs.size() == 1 && !depends_on(C, xs[0])) {
                        // C mod q: C rational in t
                        auto cnd = fraction(C);
                        auto Cn = to_qp(cnd.first, t), Cd = to_qp(cnd.second, t);
                        if (Cn && Cd) {
                            NF K{qmonic(q)};
                            QP Cq = K.mul(K.reduce(*Cn), K.inv(K.reduce(*Cd)));
                            LogPart lp{qe, qp_expr(Cq, t), L, Expr(), Expr()};
                            conv = log_part_explicit(lp, xs[0], t, max_leaves);
                        }
                    }
                    if (!conv) {
                        if (qfactor(*P, true).size() == 1) return m;
                        part = call(c.head, {qe, form, t}, ctx);
                    } else {
                        part = *conv;
                    }
                }
                out.push_back(mul(integer(ctx, mult), part));
            }
        } catch (const Fail&) {
            return m;
        } catch (const UnsupportedDomainError&) {
            return m;
        }
        return add(ctx, out);
    });
}

}  // namespace wolfsymb::ratint
