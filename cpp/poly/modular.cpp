#include "poly/modular.hpp"

#include <algorithm>
#include <memory>

#include <flint/nmod.h>
#include <flint/nmod_mpoly.h>
#include <flint/nmod_mpoly_factor.h>
#include <flint/ulong_extras.h>

#include "core/deadline.hpp"
#include "expr/ops.hpp"
#include "poly/mpoly.hpp"

namespace wolfsymb {

namespace {

using namespace poly_detail;

class NP {  // RAII nmod_mpoly
public:
    explicit NP(const nmod_mpoly_ctx_struct* c) : c_(c) { nmod_mpoly_init(p_, c_); }
    NP(const NP& o) : c_(o.c_) { nmod_mpoly_init(p_, c_); nmod_mpoly_set(p_, o.p_, c_); }
    NP& operator=(const NP& o) { if (this != &o) nmod_mpoly_set(p_, o.p_, c_); return *this; }
    ~NP() { nmod_mpoly_clear(p_, c_); }
    nmod_mpoly_struct* get() { return p_; }
    const nmod_mpoly_struct* get() const { return p_; }
    bool is_zero() const { return nmod_mpoly_is_zero(p_, c_); }
    bool is_one() const { return nmod_mpoly_is_one(p_, c_); }

private:
    nmod_mpoly_t p_;
    const nmod_mpoly_ctx_struct* c_;
};

struct RFp {
    NP n, d;
};

class ModSpace {
public:
    ModSpace(Context* ctx, const ExprSet& gen_set, uint64_t p) : ctx_(ctx), p_(p) {
        if (p < 2 || !n_is_prime(p)) throw UnsupportedDomainError("modulus must be a word-size prime");
        gens_.assign(gen_set.begin(), gen_set.end());
        std::sort(gens_.begin(), gens_.end(), [](const Expr& a, const Expr& b) { return compare(a, b) < 0; });
        for (size_t i = 0; i < gens_.size(); ++i) index_.emplace(gens_[i], (slong)i);
        nmod_mpoly_ctx_init(c_, std::max<slong>(1, (slong)gens_.size()), ORD_LEX, p);
        nmod_init(&mod_, p);
    }
    ~ModSpace() { nmod_mpoly_ctx_clear(c_); }
    ModSpace(const ModSpace&) = delete;

    const nmod_mpoly_ctx_struct* ctx() const { return c_; }
    NP zero() const { return NP(c_); }
    NP one() const { NP r(c_); nmod_mpoly_one(r.get(), c_); return r; }
    NP constant(const Num& v) const {
        if (!v.is_real()) throw UnsupportedDomainError("modular arithmetic: the imaginary unit is not supported");
        ulong den = fmpz_fdiv_ui(fmpq_denref(v.re()), p_);
        if (den == 0) throw DivisionByZeroError("modular arithmetic: denominator divisible by the modulus");
        ulong c = nmod_mul(fmpz_fdiv_ui(fmpq_numref(v.re()), p_), nmod_inv(den, mod_), mod_);
        NP r(c_);
        nmod_mpoly_set_ui(r.get(), c, c_);
        return r;
    }
    NP gen(const Expr& g) const {
        NP r(c_);
        nmod_mpoly_gen(r.get(), index_.at(g), c_);
        return r;
    }
    bool has(const Expr& g) const { return index_.count(g) != 0; }

    NP mul(const NP& a, const NP& b) const { NP r(c_); nmod_mpoly_mul(r.get(), a.get(), b.get(), c_); return r; }
    NP add(const NP& a, const NP& b) const { NP r(c_); nmod_mpoly_add(r.get(), a.get(), b.get(), c_); return r; }
    NP pow(const NP& a, ulong k) const {
        NP r(c_);
        if (!nmod_mpoly_pow_ui(r.get(), a.get(), k, c_)) throw ExpansionBudgetExceeded("polynomial power too large");
        return r;
    }

    RFp canonical(RFp r) const {
        if (r.d.is_zero()) throw DivisionByZeroError("division by zero modulo p");
        if (r.n.is_zero()) return RFp{zero(), one()};
        NP g(c_);
        nmod_mpoly_gcd(g.get(), r.n.get(), r.d.get(), c_);
        if (!g.is_one()) {
            nmod_mpoly_div(r.n.get(), r.n.get(), g.get(), c_);
            nmod_mpoly_div(r.d.get(), r.d.get(), g.get(), c_);
        }
        ulong lc = nmod_mpoly_get_term_coeff_ui(r.d.get(), 0, c_);
        if (lc != 1) {
            ulong inv = nmod_inv(lc, mod_);
            nmod_mpoly_scalar_mul_ui(r.n.get(), r.n.get(), inv, c_);
            nmod_mpoly_scalar_mul_ui(r.d.get(), r.d.get(), inv, c_);
        }
        return r;
    }

    Expr to_expr(const NP& p) const {
        std::vector<Expr> terms;
        std::vector<ulong> e(std::max<size_t>(1, gens_.size()));
        for (slong t = 0; t < nmod_mpoly_length(p.get(), c_); ++t) {
            ulong c = nmod_mpoly_get_term_coeff_ui(p.get(), t, c_);
            nmod_mpoly_get_term_exp_ui(e.data(), p.get(), t, c_);
            std::vector<Expr> f{integer(ctx_, (long)c)};
            for (size_t i = 0; i < gens_.size(); ++i)
                if (e[i]) f.push_back(pow_si(gens_[i], (long)e[i]));
            terms.push_back(wolfsymb::mul(ctx_, f));
        }
        return wolfsymb::add(ctx_, terms);
    }

    // Conversion with memo; rational in the generators.
    RFp convert(const Expr& root) {
        for (const Expr& n : postorder(root)) {
            check_deadline();
            if (memo_.count(n)) continue;
            memo_.emplace(n, std::make_shared<RFp>(step(n)));
        }
        return *memo_.at(root);
    }

private:
    RFp step(const Expr& n) {
        if (has(n)) return RFp{gen(n), one()};
        switch (n.kind()) {
            case Kind::Number: return RFp{constant(num_of(n)), one()};
            case Kind::Add: {
                auto& a = as<AddNode>(n);
                RFp acc{constant(a.constant), one()};
                for (size_t i = 0; i < a.terms.size(); ++i) {
                    const RFp& t = *memo_.at(a.terms[i]);
                    NP c = constant(a.coeffs[i]);
                    acc = canonical(RFp{add(mul(acc.n, t.d), mul(mul(c, t.n), acc.d)), mul(acc.d, t.d)});
                }
                return acc;
            }
            case Kind::Mul: {
                auto& m = as<MulNode>(n);
                RFp acc{constant(m.coeff), one()};
                for (const Expr& f : m.factors) {
                    const RFp& t = *memo_.at(f);
                    acc = canonical(RFp{mul(acc.n, t.n), mul(acc.d, t.d)});
                }
                return acc;
            }
            case Kind::Pow: {
                auto& p = as<PowNode>(n);
                const RFp& b = *memo_.at(p.base);
                long k = num_of(p.exp).get_si();
                if (k >= 0) return canonical(RFp{pow(b.n, (ulong)k), pow(b.d, (ulong)k)});
                return canonical(RFp{pow(b.d, (ulong)-k), pow(b.n, (ulong)-k)});
            }
            default:
                throw Error("InternalError", "E_INTERNAL", "modular conversion: unexpected node");
        }
    }

    Context* ctx_;
    uint64_t p_;
    std::vector<Expr> gens_;
    ExprMap<slong> index_;
    nmod_mpoly_ctx_t c_;
    nmod_t mod_;
    ExprMap<std::shared_ptr<RFp>> memo_;
};

std::unique_ptr<ModSpace> space_for(const std::vector<Expr>& es, uint64_t p) {
    ExprSet gens;
    for (const Expr& e : es) {
        check_exponents_fit(e);
        collect_gens(e, Mode::Rational, gens);
    }
    for (const Expr& g : gens)
        if (g.kind() == Kind::Number) throw UnsupportedDomainError("modular arithmetic: radicals of numbers are not supported");
    return std::make_unique<ModSpace>(es[0].ctx(), gens, p);
}

Expr to_expr_rf(const ModSpace& s, const RFp& r, Context* ctx) {
    Expr n = s.to_expr(r.n);
    if (r.d.is_one()) return n;
    return mul(n, pow(s.to_expr(r.d), ctx->minus_one()));
}

}  // namespace

Expr together_mod(const Expr& e, uint64_t p) {
    auto s = space_for({e}, p);
    return to_expr_rf(*s, s->convert(e), e.ctx());
}

Expr expand_mod(const Expr& e, uint64_t p) {
    auto s = space_for({e}, p);
    RFp r = s->convert(e);
    if (!r.d.is_one()) throw UnsupportedDomainError("expand modulo p: the expression has denominators (use together)");
    return s->to_expr(r.n);
}

Expr gcd_mod(const Expr& a, const Expr& b, uint64_t p) {
    check_same_context(a, b);
    auto s = space_for({a, b}, p);
    RFp ra = s->convert(a), rb = s->convert(b);
    if (!ra.d.is_one() || !rb.d.is_one()) throw UnsupportedDomainError("gcd modulo p: arguments must be polynomials");
    NP g(s->ctx());
    nmod_mpoly_gcd(g.get(), ra.n.get(), rb.n.get(), s->ctx());
    return s->to_expr(g);
}

Expr factor_mod(const Expr& e, uint64_t p) {
    auto s = space_for({e}, p);
    RFp r = s->convert(e);
    Context* ctx = e.ctx();
    std::vector<Expr> parts;
    auto factor_into = [&](const NP& poly, long sign) {
        nmod_mpoly_factor_t f;
        nmod_mpoly_factor_init(f, s->ctx());
        if (!nmod_mpoly_factor(f, poly.get(), s->ctx())) {
            nmod_mpoly_factor_clear(f, s->ctx());
            throw UnsupportedDomainError("factor modulo p: FLINT factorisation failed");
        }
        if (f->constant != 1 || sign > 0) parts.push_back(pow(integer(ctx, (long)f->constant), integer(ctx, sign)));
        for (slong i = 0; i < f->num; ++i) {
            NP base(s->ctx());
            nmod_mpoly_set(base.get(), f->poly + i, s->ctx());
            parts.push_back(pow(s->to_expr(base), integer(ctx, sign * fmpz_get_si(f->exp + i))));
        }
        nmod_mpoly_factor_clear(f, s->ctx());
    };
    factor_into(r.n, 1);
    if (!r.d.is_one()) factor_into(r.d, -1);
    return mul(ctx, parts);
}

}  // namespace wolfsymb
