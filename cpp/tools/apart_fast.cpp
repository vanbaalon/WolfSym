// Fast path of apart for rational functions of one variable with rational coefficients.
//
// The general apart (tools.cpp) works on polynomials with Expr coefficients, which is right for symbolic
// coefficients but costs a canonicalisation per coefficient operation. When numerator and denominator are
// polynomials in the variable over Q, everything here runs on FLINT's fmpq_poly / fmpz_poly: the denominator
// is factored one given factor at a time (linear factors need no factoring; equal irreducible factors from
// different given factors are merged), then the classical partial-fraction step (Bronstein, "Symbolic
// Integration I", 2nd ed. 2005, §1.3: B-adic expansion of R * M^{-1} mod q^k) gives the same unique
// decomposition as the general path, written with the same builders so the output is identical.
#include "tools/apart_fast.hpp"

#include <flint/fmpq_poly.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>

#include <vector>

#include "core/deadline.hpp"
#include "expr/ops.hpp"
#include "tools/tools.hpp"

namespace wolfsymb {

namespace {

struct NotRational {};

class QPoly {
public:
    QPoly() { fmpq_poly_init(p_); }
    QPoly(const QPoly& o) { fmpq_poly_init(p_); fmpq_poly_set(p_, o.p_); }
    QPoly& operator=(const QPoly& o) { if (this != &o) fmpq_poly_set(p_, o.p_); return *this; }
    ~QPoly() { fmpq_poly_clear(p_); }
    fmpq_poly_struct* get() { return p_; }
    const fmpq_poly_struct* get() const { return p_; }

private:
    fmpq_poly_t p_;
};

class ZPoly {
public:
    ZPoly() { fmpz_poly_init(p_); }
    ZPoly(const ZPoly& o) { fmpz_poly_init(p_); fmpz_poly_set(p_, o.p_); }
    ZPoly(ZPoly&& o) noexcept { fmpz_poly_init(p_); fmpz_poly_swap(p_, o.p_); }
    ZPoly& operator=(const ZPoly& o) { if (this != &o) fmpz_poly_set(p_, o.p_); return *this; }
    ~ZPoly() { fmpz_poly_clear(p_); }
    fmpz_poly_struct* get() { return p_; }
    const fmpz_poly_struct* get() const { return p_; }

private:
    fmpz_poly_t p_;
};

// e as a polynomial in v over Q; false for anything else (no exception: the callers probe many non-polynomials).
bool to_qpoly(fmpq_poly_t out, const Expr& e, const Expr& v) {
    switch (e.kind()) {
        case Kind::Number: {
            const Num& c = num_of(e);
            if (!c.is_real()) return false;
            fmpq_poly_set_fmpq(out, c.re());
            return true;
        }
        case Kind::Symbol:
            if (e != v) return false;
            fmpq_poly_zero(out);
            fmpq_poly_set_coeff_si(out, 1, 1);
            return true;
        case Kind::Add: {
            auto& a = as<AddNode>(e);
            if (!a.constant.is_real()) return false;
            fmpq_poly_set_fmpq(out, a.constant.re());
            QPoly t;
            for (size_t i = 0; i < a.terms.size(); ++i) {
                if (!a.coeffs[i].is_real()) return false;
                if (!to_qpoly(t.get(), a.terms[i], v)) return false;
                fmpq_poly_scalar_mul_fmpq(t.get(), t.get(), a.coeffs[i].re());
                fmpq_poly_add(out, out, t.get());
            }
            return true;
        }
        case Kind::Mul: {
            auto& m = as<MulNode>(e);
            if (!m.coeff.is_real()) return false;
            fmpq_poly_set_fmpq(out, m.coeff.re());
            QPoly t;
            for (const Expr& f : m.factors) {
                if (!to_qpoly(t.get(), f, v)) return false;
                fmpq_poly_mul(out, out, t.get());
            }
            return true;
        }
        case Kind::Pow: {
            auto& p = as<PowNode>(e);
            if (!is_number(p.exp) || !num_of(p.exp).fits_si() || num_of(p.exp).get_si() < 0) return false;
            long k = num_of(p.exp).get_si();
            if (k > 4096) return false;
            if (p.base == v) {
                fmpq_poly_zero(out);
                fmpq_poly_set_coeff_si(out, k, 1);
                return true;
            }
            QPoly b;
            if (!to_qpoly(b.get(), p.base, v)) return false;
            fmpq_poly_pow(out, b.get(), (ulong)k);
            return true;
        }
        default:
            return false;
    }
}

// Same construction as the general path's from_upoly: sum of c_k v^k.
Expr qpoly_expr(Context* ctx, const fmpq_poly_t p, const Expr& v) {
    std::vector<Expr> terms;
    fmpq_t c;
    fmpq_init(c);
    for (slong k = 0; k <= fmpq_poly_degree(p); ++k) {
        fmpq_poly_get_coeff_fmpq(c, p, k);
        if (fmpq_is_zero(c)) continue;
        terms.push_back(mul(number(ctx, Num::take_real(c)), pow_si(v, (long)k)));
    }
    fmpq_clear(c);
    return add(ctx, terms);
}

// Distinct irreducible factors with positive leading coefficient (merged) of the denominator, given as a
// product of powers.
struct Factors {
    std::vector<ZPoly> q;
    std::vector<long> k;

    void push(const fmpz_poly_t f, long e) {
        for (size_t i = 0; i < q.size(); ++i)
            if (fmpz_poly_equal(q[i].get(), f)) {
                k[i] += e;
                return;
            }
        ZPoly z;
        fmpz_poly_set(z.get(), f);
        q.push_back(std::move(z));
        k.push_back(e);
    }

    // Primitive part of base (a polynomial in v over Q), split into irreducibles, each with multiplicity e.
    bool add_base(const Expr& base, long e, const Expr& v) {
        QPoly b;
        if (!to_qpoly(b.get(), base, v)) return false;
        slong d = fmpq_poly_degree(b.get());
        if (d < 0) return false;  // zero denominator: the general path reports it
        if (d == 0) return true;
        ZPoly z;
        fmpq_poly_get_numerator(z.get(), b.get());
        fmpz_poly_primitive_part(z.get(), z.get());  // positive leading coefficient
        if (d == 1) {
            push(z.get(), e);
            return true;
        }
        fmpz_poly_factor_t fac;
        fmpz_poly_factor_init(fac);
        fmpz_poly_factor(fac, z.get());
        for (slong i = 0; i < fac->num; ++i) {
            if (fmpz_sgn(fmpz_poly_lead(fac->p + i)) < 0) fmpz_poly_neg(fac->p + i, fac->p + i);
            push(fac->p + i, e * fac->exp[i]);
        }
        fmpz_poly_factor_clear(fac);
        return true;
    }
};

}  // namespace

std::optional<Expr> apart_rational_fast(const Expr& num, const Expr& den, const Expr& v) {
    Context* ctx = v.ctx();
    try {
        QPoly N, D;
        if (!to_qpoly(N.get(), num, v) || !to_qpoly(D.get(), den, v)) return std::nullopt;
        if (fmpq_poly_degree(D.get()) < 1) return std::nullopt;
        Factors fs;
        if (den.kind() == Kind::Mul) {
            for (const Expr& f : as<MulNode>(den).factors) {
                bool ok = f.kind() == Kind::Pow && is_number(as<PowNode>(f).exp)
                              ? fs.add_base(as<PowNode>(f).base, num_of(as<PowNode>(f).exp).get_si(), v)
                              : fs.add_base(f, 1, v);
                if (!ok) return std::nullopt;
            }
        } else if (den.kind() == Kind::Pow) {
            if (!fs.add_base(as<PowNode>(den).base, num_of(as<PowNode>(den).exp).get_si(), v)) return std::nullopt;
        } else {
            if (!fs.add_base(den, 1, v)) return std::nullopt;
        }
        // D = c * prod q_i^k_i
        ZPoly prod;
        fmpz_poly_one(prod.get());
        std::vector<ZPoly> powers(fs.q.size());
        for (size_t i = 0; i < fs.q.size(); ++i) {
            fmpz_poly_pow(powers[i].get(), fs.q[i].get(), (ulong)fs.k[i]);
            fmpz_poly_mul(prod.get(), prod.get(), powers[i].get());
        }
        if (fmpz_poly_degree(prod.get()) != fmpq_poly_degree(D.get())) return std::nullopt;
        fmpq_t lc, inv_c;
        fmpq_init(lc);
        fmpq_init(inv_c);
        fmpq_poly_get_coeff_fmpq(lc, D.get(), fmpq_poly_degree(D.get()));
        fmpq_set_fmpz_frac(inv_c, fmpz_poly_lead(prod.get()), fmpq_numref(lc));
        fmpz_mul(fmpq_numref(inv_c), fmpq_numref(inv_c), fmpq_denref(lc));
        fmpq_canonicalise(inv_c);
        Expr inv_c_expr = number(ctx, Num::take_real(inv_c));
        fmpq_clear(lc);
        fmpq_clear(inv_c);

        QPoly Q, R;
        fmpq_poly_divrem(Q.get(), R.get(), N.get(), D.get());
        std::vector<Expr> out{qpoly_expr(ctx, Q.get(), v)};
        if (!fmpq_poly_is_zero(R.get())) {
            QPoly P, M, A, G, S, T, q, quo, rem;
            for (size_t i = 0; i < fs.q.size(); ++i) {
                check_deadline();
                fmpq_poly_set_fmpz_poly(P.get(), powers[i].get());
                fmpq_poly_set_fmpz_poly(q.get(), fs.q[i].get());
                fmpq_poly_rem(A.get(), R.get(), P.get());
                if (fs.q.size() > 1) {
                    // M = prod_{j != i} q_j^k_j; A = R * M^{-1} mod P
                    ZPoly m;
                    fmpz_poly_one(m.get());
                    for (size_t j = 0; j < fs.q.size(); ++j)
                        if (j != i) fmpz_poly_mul(m.get(), m.get(), powers[j].get());
                    fmpq_poly_set_fmpz_poly(M.get(), m.get());
                    fmpq_poly_rem(M.get(), M.get(), P.get());
                    fmpq_poly_xgcd(G.get(), S.get(), T.get(), M.get(), P.get());  // S M + T P = G = 1
                    if (fmpq_poly_degree(G.get()) != 0) return std::nullopt;
                    fmpq_poly_mul(A.get(), A.get(), S.get());
                    fmpq_poly_rem(A.get(), A.get(), P.get());
                }
                Expr qe = qpoly_expr(ctx, q.get(), v);
                long k = fs.k[i];
                for (long j = 0; j < k && !fmpq_poly_is_zero(A.get()); ++j) {
                    fmpq_poly_divrem(quo.get(), rem.get(), A.get(), q.get());
                    if (!fmpq_poly_is_zero(rem.get()))
                        out.push_back(mul(ctx, {inv_c_expr, factor_terms(qpoly_expr(ctx, rem.get(), v)), pow_si(qe, -(k - j))}));
                    fmpq_poly_swap(A.get(), quo.get());
                }
            }
        }
        return add(ctx, out);
    } catch (NotRational&) {
        return std::nullopt;
    }
}

}  // namespace wolfsymb
