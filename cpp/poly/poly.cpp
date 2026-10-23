#include "core/deadline.hpp"
#include "poly/poly.hpp"

#include <algorithm>
#include <unordered_map>

#include <flint/fmpq_mpoly.h>
#include <flint/fmpq_mpoly_factor.h>

#include "expr/ops.hpp"
#include "poly/mpoly.hpp"

namespace wolfsymb {

namespace {

using namespace poly_detail;

// The polynomial ring Q[gens..., I] with gens in canonical order (LEX, first
// generator most significant), I last.
class Space {
public:
    Space(Context* ectx, const ExprSet& gen_set) : ectx_(ectx) {
        gens_.assign(gen_set.begin(), gen_set.end());
        std::sort(gens_.begin(), gens_.end(), [](const Expr& a, const Expr& b) { return compare(a, b) < 0; });
        for (size_t i = 0; i < gens_.size(); ++i) index_.emplace(gens_[i], (slong)i);
        nv_ = (slong)gens_.size() + 1;
        iv_ = nv_ - 1;
        fmpq_mpoly_ctx_init(ctx_, nv_, ORD_LEX);
    }
    ~Space() { fmpq_mpoly_ctx_clear(ctx_); }
    Space(const Space&) = delete;
    Space& operator=(const Space&) = delete;

    const fmpq_mpoly_ctx_struct* ctx() const { return ctx_; }
    slong nv() const { return nv_; }
    slong iv() const { return iv_; }
    const std::vector<Expr>& gens() const { return gens_; }
    Context* ectx() const { return ectx_; }
    slong index(const Expr& g) const { return index_.at(g); }
    bool has(const Expr& g) const { return index_.count(g) != 0; }

    MP zero() const { return MP(ctx_); }
    MP one() const { MP r(ctx_); fmpq_mpoly_one(r.get(), ctx_); return r; }
    MP gen(slong i) const { MP r(ctx_); fmpq_mpoly_gen(r.get(), i, ctx_); return r; }
    MP constant(const Num& c) const {
        MP r(ctx_);
        fmpq_mpoly_set_fmpq(r.get(), c.re(), ctx_);
        if (!c.is_real()) {
            MP t = gen(iv_);
            fmpq_mpoly_scalar_mul_fmpq(t.get(), t.get(), c.im(), ctx_);
            r = r + t;
        }
        return r;
    }
    MP monomial(const std::vector<slong>& exps) const {
        MP r(ctx_);
        std::vector<ulong> e(exps.begin(), exps.end());
        fmpq_t one;
        fmpq_init(one);
        fmpq_one(one);
        fmpq_mpoly_set_coeff_fmpq_ui(r.get(), one, e.data(), ctx_);
        fmpq_clear(one);
        return r;
    }

    // Reduce modulo I^2 + 1.
    MP reduce(const MP& p) const {
        if (fmpq_mpoly_degree_si(p.get(), iv_, ctx_) < 2) return p;
        MP m = gen(iv_).pow(2) + one();
        MP q(ctx_), r(ctx_);
        fmpq_mpoly_divrem(q.get(), r.get(), p.get(), m.get(), ctx_);
        return r;
    }
    // Split a reduced polynomial into A + I*B.
    std::pair<MP, MP> split_I(const MP& p) const {
        MP a(ctx_);
        fmpq_t z;
        fmpq_init(z);
        fmpq_mpoly_evaluate_one_fmpq(a.get(), p.get(), iv_, z, ctx_);
        fmpq_clear(z);
        MP b = (p - a).exact_div(gen(iv_));
        return {std::move(a), std::move(b)};
    }
    MP conj(const MP& p) const {
        auto [a, b] = split_I(p);
        return a - gen(iv_) * b;
    }
    bool has_I(const MP& p) const { return fmpq_mpoly_degree_si(p.get(), iv_, ctx_) > 0; }

    // p^k with I reduced after every multiplication, so the degree in I
    // never exceeds 2 (powering first and reducing afterwards is far slower).
    MP pow_reduced(const MP& p, ulong k) const {
        if (!has_I(p)) return p.pow(k);
        MP result = one(), base = p;
        while (k) {
            if (k & 1) result = reduce(result * base);
            k >>= 1;
            if (k) base = reduce(base * base);
        }
        return result;
    }

    // Generators whose powers are plain Pow nodes with distinct bases, so
    // back-conversion can build L0 nodes directly.
    bool simple_generators() const {
        for (auto& g : gens_) {
            switch (g.kind()) {
                case Kind::Symbol: case Kind::Constant: break;
                case Kind::Call:
                    if (as<CallNode>(g).head->builtin == Builtin::Exp) return false;
                    break;
                default: return false;
            }
        }
        return true;
    }

    Expr to_expr_fast(const MP& p, const std::vector<slong>* shift) const {
        slong len = p.length();
        std::vector<slong> exps(nv_), prev(nv_);
        std::vector<std::unordered_map<slong, Expr>> powcache(gens_.size());
        auto power = [&](slong i, slong k) -> const Expr& {
            auto it = powcache[i].find(k);
            if (it != powcache[i].end()) return it->second;
            return powcache[i].emplace(k, pow_si(gens_[i], k)).first->second;
        };
        fmpq_t c, zero;
        fmpq_init(c);
        fmpq_init(zero);
        Num constant(0);
        struct Term {
            Expr rest;
            Num coef;
            slong degree;  // equals compare_terms' degree: integer exponents of simple generators
        };
        std::vector<Term> terms;
        terms.reserve(len);
        bool have_prev = false;
        Num coef;
        auto flush = [&]() {
            if (!have_prev || coef.is_zero()) return;
            std::vector<Expr> f;
            slong degree = 0;
            for (slong i = 0; i < iv_; ++i) {
                slong k = prev[i] - (shift ? (*shift)[i] : 0);
                if (k != 0) f.push_back(power(i, k));
                degree += k;
            }
            if (f.empty()) constant += coef;
            else if (f.size() == 1) terms.push_back({f[0], coef, degree});
            else terms.push_back({make_mul_l0(ectx_, Num(1), std::move(f)), coef, degree});
        };
        for (slong t = 0; t < len; ++t) {
            fmpq_mpoly_get_term_coeff_fmpq(c, p.get(), t, ctx_);
            fmpq_mpoly_get_term_exp_si(exps.data(), p.get(), t, ctx_);
            Num v(c, zero);
            if (exps[iv_] & 1) v = v * Num::imaginary_unit();
            if (exps[iv_] & 2) v = -v;
            // Terms differing only in the power of I are adjacent in LEX order
            // (I is the last variable); merge them into one Gaussian coefficient.
            bool same = have_prev && std::equal(exps.begin(), exps.begin() + iv_, prev.begin());
            if (same) { coef += v; continue; }
            flush();
            std::copy(exps.begin(), exps.end(), prev.begin());
            coef = v;
            have_prev = true;
        }
        flush();
        fmpq_clear(c);
        fmpq_clear(zero);
        std::sort(terms.begin(), terms.end(), [](const Term& a, const Term& b) {
            if (a.degree != b.degree) return a.degree > b.degree;
            return compare_terms_same_degree(a.rest, b.rest) < 0;
        });
        if (terms.empty()) return number(ectx_, constant);
        if (terms.size() == 1 && constant.is_zero()) return scale(terms[0].coef, terms[0].rest);
        std::vector<Num> k;
        std::vector<Expr> r;
        k.reserve(terms.size());
        r.reserve(terms.size());
        for (auto& t : terms) {
            r.push_back(std::move(t.rest));
            k.push_back(std::move(t.coef));
        }
        return make_add_l0(ectx_, std::move(constant), std::move(k), std::move(r));
    }

    Expr to_expr(const MP& p, const std::vector<slong>* shift = nullptr) const {
        if (simple_generators()) return to_expr_fast(p, shift);
        slong len = p.length();
        std::vector<Expr> terms;
        terms.reserve(len);
        std::vector<slong> exps(nv_);
        fmpq_t c;
        fmpq_init(c);
        fmpq_t zero;
        fmpq_init(zero);
        Expr I = imaginary_unit(ectx_);
        for (slong t = 0; t < len; ++t) {
            if ((t & 255) == 0) check_deadline();
            fmpq_mpoly_get_term_coeff_fmpq(c, p.get(), t, ctx_);
            fmpq_mpoly_get_term_exp_si(exps.data(), p.get(), t, ctx_);
            std::vector<Expr> f;
            f.reserve(nv_ + 1);
            Num coef(c, zero);
            if (exps[iv_] % 4 == 1 || exps[iv_] % 4 == 3) coef = coef * Num::imaginary_unit();
            if (exps[iv_] % 4 == 2 || exps[iv_] % 4 == 3) coef = -coef;
            f.push_back(number(ectx_, coef));
            for (slong i = 0; i < iv_; ++i) {
                slong k = exps[i] - (shift ? (*shift)[i] : 0);
                if (k != 0) f.push_back(pow_si(gens_[i], k));
            }
            terms.push_back(mul(ectx_, f));
        }
        fmpq_clear(c);
        fmpq_clear(zero);
        return add(ectx_, terms);
    }

private:
    Context* ectx_;
    std::vector<Expr> gens_;
    ExprMap<slong> index_;
    slong nv_ = 0, iv_ = 0;
    fmpq_mpoly_ctx_t ctx_;
};

// Post-order over the polynomial structure only: generators and numbers are
// leaves, and the exponent of an integer power is not visited.
std::vector<Expr> poly_postorder(const Expr& root, const Space& s, Mode mode) {
    std::vector<Expr> out;
    ExprSet seen;
    std::vector<std::pair<Expr, bool>> stack{{root, false}};
    while (!stack.empty()) {
        auto [n, expanded] = stack.back();
        stack.pop_back();
        if (expanded) { out.push_back(n); continue; }
        if (!seen.insert(n).second) continue;
        stack.push_back({n, true});
        if (s.has(n) || n.kind() == Kind::Number) continue;
        switch (n.kind()) {
            case Kind::Add: for (auto& t : as<AddNode>(n).terms) stack.push_back({t, false}); break;
            case Kind::Mul: for (auto& f : as<MulNode>(n).factors) stack.push_back({f, false}); break;
            case Kind::Pow:
                // In Laurent mode a negative power uses the atom 1/(base) or a
                // shift, so the base itself is not converted.
                if (mode == Mode::Rational || !num_of(as<PowNode>(n).exp).is_negative_real())
                    stack.push_back({as<PowNode>(n).base, false});
                break;
            default: break;
        }
    }
    return out;
}

// ---------------------------------------------------------------- rational functions

struct RF {
    MP n, d;
};

class RationalConverter {
public:
    explicit RationalConverter(const Space& s) : s_(s) {}

    RF convert(const Expr& root) {
        for (const Expr& n : poly_postorder(root, s_, Mode::Rational)) {
            check_deadline();
            if (memo_.count(n)) continue;
            memo_.emplace(n, step(n));
        }
        return memo_.at(root);
    }

    // Canonical form: reduce mod I^2+1, make the denominator real, cancel
    // gcd(A, B, D) over Q, normalise D to a primitive integer polynomial with
    // positive leading coefficient.
    RF canonicalize(RF r) const {
        check_deadline();
        r.n = s_.reduce(r.n);
        r.d = s_.reduce(r.d);
        if (r.d.is_zero()) throw DivisionByZeroError("division by zero in a rational function");
        if (r.n.is_zero()) return RF{s_.zero(), s_.one()};
        if (s_.has_I(r.d)) {
            MP c = s_.conj(r.d);
            r.n = s_.reduce(r.n * c);
            r.d = s_.reduce(r.d * c);
        }
        auto [a, b] = s_.split_I(r.n);
        MP g(s_.ctx());
        if (!fmpq_mpoly_gcd(g.get(), a.get(), b.get(), s_.ctx()) ||
            !fmpq_mpoly_gcd(g.get(), g.get(), r.d.get(), s_.ctx()))
            throw UnsupportedDomainError("polynomial gcd failed (exponents too large)");
        if (!g.is_one() && !g.is_zero()) {
            r.n = r.n.exact_div(g);
            r.d = r.d.exact_div(g);
        }
        fmpq_t c, lc;
        fmpq_init(c);
        fmpq_init(lc);
        fmpq_mpoly_content(c, r.d.get(), s_.ctx());
        fmpq_mpoly_get_term_coeff_fmpq(lc, r.d.get(), 0, s_.ctx());
        if (fmpq_sgn(lc) < 0) fmpq_neg(c, c);
        fmpq_mpoly_scalar_div_fmpq(r.d.get(), r.d.get(), c, s_.ctx());
        fmpq_mpoly_scalar_div_fmpq(r.n.get(), r.n.get(), c, s_.ctx());
        fmpq_clear(c);
        fmpq_clear(lc);
        return r;
    }

    RF add(const RF& x, const RF& y) const {
        if (x.d.is_one() && y.d.is_one()) return RF{s_.reduce(x.n + y.n), s_.one()};
        return canonicalize(RF{x.n * y.d + y.n * x.d, x.d * y.d});
    }
    RF times(const RF& x, const RF& y) const {
        if (x.d.is_one() && y.d.is_one()) return RF{s_.reduce(x.n * y.n), s_.one()};
        return canonicalize(RF{x.n * y.n, x.d * y.d});
    }
    RF power(const RF& x, long k) const {
        if (k >= 0) return canonicalize(RF{s_.pow_reduced(x.n, (ulong)k), s_.pow_reduced(x.d, (ulong)k)});
        if (x.n.is_zero()) throw DivisionByZeroError("division by zero");
        return canonicalize(RF{s_.pow_reduced(x.d, (ulong)(-k)), s_.pow_reduced(x.n, (ulong)(-k))});
    }

private:
    RF make(MP p) const { return RF{std::move(p), s_.one()}; }

    // Sum of many polynomials: push every term, then sort and combine once.
    MP sum_polys(const std::vector<MP>& ps) const {
        MP r = s_.zero();
        if (ps.empty()) return r;
        const fmpq_mpoly_ctx_struct* ctx = s_.ctx();
        std::vector<ulong> exps(s_.nv());
        fmpq_t c;
        fmpq_init(c);
        for (const MP& p : ps)
            for (slong t = 0; t < p.length(); ++t) {
                fmpq_mpoly_get_term_coeff_fmpq(c, p.get(), t, ctx);
                fmpq_mpoly_get_term_exp_ui(exps.data(), p.get(), t, ctx);
                fmpq_mpoly_push_term_fmpq_ui(r.get(), c, exps.data(), ctx);
            }
        fmpq_clear(c);
        fmpq_mpoly_sort_terms(r.get(), ctx);
        fmpq_mpoly_combine_like_terms(r.get(), ctx);
        return r;
    }

    RF step(const Expr& n) {
        if (s_.has(n)) return make(s_.gen(s_.index(n)));
        switch (n.kind()) {
            case Kind::Number:
                return make(s_.constant(num_of(n)));
            case Kind::Add: {
                // Polynomial terms are summed in one pass (push all terms, sort
                // and combine once); terms with denominators are combined in a
                // balanced tree. Adding one term at a time is quadratic.
                auto& a = as<AddNode>(n);
                MP poly = s_.constant(a.constant);
                std::vector<RF> fractions;
                std::vector<MP> polys;
                for (size_t i = 0; i < a.terms.size(); ++i) {
                    const RF& t = memo_.at(a.terms[i]);
                    MP c = s_.constant(a.coeffs[i]);
                    if (t.d.is_one()) polys.push_back(a.coeffs[i].is_one() ? t.n : c * t.n);
                    else fractions.push_back(a.coeffs[i].is_one() ? t : times(make(c), t));
                }
                poly = s_.reduce(poly + sum_polys(polys));
                std::vector<RF> level = std::move(fractions);
                level.push_back(make(std::move(poly)));
                while (level.size() > 1) {
                    std::vector<RF> next;
                    for (size_t i = 0; i + 1 < level.size(); i += 2) next.push_back(add(level[i], level[i + 1]));
                    if (level.size() % 2) next.push_back(std::move(level.back()));
                    level = std::move(next);
                }
                return std::move(level[0]);
            }
            case Kind::Mul: {
                auto& m = as<MulNode>(n);
                RF r = make(s_.constant(m.coeff));
                for (auto& f : m.factors) r = times(r, memo_.at(f));
                return r;
            }
            case Kind::Pow: {
                auto& p = as<PowNode>(n);
                return power(memo_.at(p.base), num_of(p.exp).get_si());
            }
            default:
                throw Error("InternalError", "E_INTERNAL", "unexpected node in rational conversion");
        }
    }

    const Space& s_;
    ExprMap<RF> memo_;
};

struct Canonical {
    std::unique_ptr<Space> space;
    RF rf;
};

Canonical canonical_rf(const Expr& e) {
    check_exponents_fit(e);
    ExprSet gens;
    collect_gens(e, Mode::Rational, gens);
    auto space = std::make_unique<Space>(e.ctx(), gens);
    RationalConverter conv(*space);
    RF r = conv.canonicalize(conv.convert(e));
    return Canonical{std::move(space), std::move(r)};
}

}  // namespace

// ---------------------------------------------------------------- public API

Expr together(const Expr& e) {
    if (e.kind() == Kind::Number || e.kind() == Kind::Symbol || e.kind() == Kind::Constant) return e;
    Canonical c = canonical_rf(e);
    Expr num = c.space->to_expr(c.rf.n);
    if (c.rf.d.is_one()) return num;
    return mul(num, pow(c.space->to_expr(c.rf.d), e.ctx()->minus_one()));
}

Expr cancel(const Expr& e) { return together(e); }

std::pair<Expr, Expr> fraction(const Expr& e) {
    Canonical c = canonical_rf(e);
    const Space& s = *c.space;
    // Move the numerator's rational content p/q out: N/D = (p N')/(q D).
    auto [a, b] = s.split_I(c.rf.n);
    fmpq_t ca, cb, g;
    fmpq_init(ca);
    fmpq_init(cb);
    fmpq_init(g);
    fmpq_mpoly_content(ca, a.get(), s.ctx());
    fmpq_mpoly_content(cb, b.get(), s.ctx());
    fmpz_gcd(fmpq_numref(g), fmpq_numref(ca), fmpq_numref(cb));
    fmpz_lcm(fmpq_denref(g), fmpq_denref(ca), fmpq_denref(cb));
    if (fmpz_is_zero(fmpq_numref(g))) fmpq_one(g);
    fmpq_canonicalise(g);
    MP n = c.rf.n, d = c.rf.d;
    fmpq_mpoly_scalar_div_fmpq(n.get(), n.get(), g, s.ctx());
    fmpq_t p, q;
    fmpq_init(p);
    fmpq_init(q);
    fmpq_set_fmpz(p, fmpq_numref(g));
    fmpq_set_fmpz(q, fmpq_denref(g));
    fmpq_mpoly_scalar_mul_fmpq(n.get(), n.get(), p, s.ctx());
    fmpq_mpoly_scalar_mul_fmpq(d.get(), d.get(), q, s.ctx());
    for (auto* x : {ca, cb, g, p, q}) fmpq_clear(x);
    return {s.to_expr(n), s.to_expr(d)};
}

Expr factor(const Expr& e) {
    check_deadline();
    Canonical c = canonical_rf(e);
    check_deadline();
    const Space& s = *c.space;
    if (s.has_I(c.rf.n))
        throw UnsupportedDomainError("factor: factorisation over Q(i) is not supported yet");
    Context* ctx = e.ctx();
    std::vector<Expr> parts;
    auto factor_into = [&](const MP& p, long sign) {
        fmpq_mpoly_factor_t f;
        fmpq_mpoly_factor_init(f, s.ctx());
        if (!fmpq_mpoly_factor(f, p.get(), s.ctx())) {
            fmpq_mpoly_factor_clear(f, s.ctx());
            throw UnsupportedDomainError("factor: FLINT factorisation failed");
        }
        fmpq_mpoly_factor_make_integral(f, s.ctx());
        Num constant(f->constant, Num(0).im());
        for (slong i = 0; i < f->num; ++i) {
            MP base(s.ctx());
            fmpq_mpoly_set(base.get(), f->poly + i, s.ctx());
            // Normalise each factor: positive leading coefficient, content 1.
            fmpq_t cnt, lc;
            fmpq_init(cnt);
            fmpq_init(lc);
            fmpq_mpoly_content(cnt, base.get(), s.ctx());
            fmpq_mpoly_get_term_coeff_fmpq(lc, base.get(), 0, s.ctx());
            if (fmpq_sgn(lc) < 0) fmpq_neg(cnt, cnt);
            fmpq_mpoly_scalar_div_fmpq(base.get(), base.get(), cnt, s.ctx());
            long k = fmpz_get_si(f->exp + i);
            constant = constant * Num(cnt, Num(0).im()).pow_si(k);
            fmpq_clear(cnt);
            fmpq_clear(lc);
            parts.push_back(pow(s.to_expr(base), integer(ctx, sign * k)));
        }
        parts.push_back(number(ctx, sign > 0 ? constant : Num(1) / constant));
        fmpq_mpoly_factor_clear(f, s.ctx());
    };
    factor_into(c.rf.n, 1);
    if (!c.rf.d.is_one()) factor_into(c.rf.d, -1);
    return mul(ctx, parts);
}

Expr gcd_poly(const Expr& a, const Expr& b) {
    check_same_context(a, b);
    ExprSet gens;
    collect_gens(a, Mode::Rational, gens);
    collect_gens(b, Mode::Rational, gens);
    Space s(a.ctx(), gens);
    RationalConverter conv(s);
    RF ra = conv.canonicalize(conv.convert(a));
    RF rb = conv.canonicalize(conv.convert(b));
    if (!ra.d.is_one() || !rb.d.is_one()) throw UnsupportedDomainError("gcd_poly: arguments must be polynomials");
    if (s.has_I(ra.n) || s.has_I(rb.n))
        throw UnsupportedDomainError("gcd_poly: gcd over Q(i) is not supported yet");
    MP g(s.ctx());
    if (!fmpq_mpoly_gcd(g.get(), ra.n.get(), rb.n.get(), s.ctx()))
        throw UnsupportedDomainError("gcd_poly: FLINT gcd failed");
    return s.to_expr(g);
}

// Factor map of a term: base -> exponent, plus the coefficient.
static void term_factors(const Expr& t, Num& c, ExprMap<Expr>& f) {
    auto [k, rest] = split_coeff(t);
    c = k;
    std::vector<Expr> fs = rest.kind() == Kind::Mul ? as<MulNode>(rest).factors : std::vector<Expr>{rest};
    for (auto& x : fs) {
        if (is_one(x)) continue;
        auto [b, e] = x.kind() == Kind::Pow ? std::make_pair(as<PowNode>(x).base, as<PowNode>(x).exp)
                                            : std::make_pair(x, x.ctx()->one());
        f[b] = e;
    }
}

Expr coeff(const Expr& e, const Expr& monomial) {
    check_same_context(e, monomial);
    Context* ctx = e.ctx();
    Expr ex = expand(e);
    Num mc;
    ExprMap<Expr> mf;
    term_factors(monomial, mc, mf);
    if (!mc.is_one()) throw UnsupportedDomainError("coeff: the monomial must have coefficient 1");
    std::vector<Expr> terms;
    if (ex.kind() == Kind::Add) {
        auto& a = as<AddNode>(ex);
        for (size_t i = 0; i < a.terms.size(); ++i) terms.push_back(scale(a.coeffs[i], a.terms[i]));
        if (!a.constant.is_zero()) terms.push_back(number(ctx, a.constant));
    } else {
        terms.push_back(ex);
    }
    std::vector<Expr> out;
    for (auto& t : terms) {
        Num c;
        ExprMap<Expr> tf;
        if (is_number(t)) { c = num_of(t); } else { term_factors(t, c, tf); }
        bool match = true;
        for (auto& [b, k] : mf) {
            auto it = tf.find(b);
            if (it == tf.end() || it->second != k) { match = false; break; }
        }
        if (!match) continue;
        std::vector<Expr> rest{number(ctx, c)};
        for (auto& [b, k] : tf)
            if (!mf.count(b)) rest.push_back(pow(b, k));
        out.push_back(mul(ctx, rest));
    }
    return add(ctx, out);
}

long degree(const Expr& e, const Expr& var) {
    check_same_context(e, var);
    if (var.kind() != Kind::Symbol) throw UnsupportedDomainError("degree: the variable must be a symbol");
    Expr ex = expand(e);
    if (is_zero(ex)) return -1;  // documented: degree of 0 is -1
    long best = 0;
    std::vector<Expr> terms = ex.kind() == Kind::Add ? as<AddNode>(ex).terms : std::vector<Expr>{ex};
    for (auto& t : terms) {
        Num c;
        ExprMap<Expr> tf;
        if (is_number(t)) continue;
        term_factors(t, c, tf);
        for (auto& [b, k] : tf) {
            if (b == var) {
                if (!is_integer_number(k) || num_of(k).is_negative_real() || !num_of(k).fits_si())
                    throw UnsupportedDomainError("degree: the expression is not a polynomial in the variable");
                best = std::max(best, num_of(k).get_si());
            } else if (depends_on(b, var) || depends_on(k, var)) {
                throw UnsupportedDomainError("degree: the expression is not a polynomial in the variable");
            }
        }
    }
    return best;
}

bool is_rational_in_symbols(const Expr& e) {
    for (const Expr& n : postorder(e)) {
        switch (n.kind()) {
            case Kind::Number: case Kind::Symbol: case Kind::Add: case Kind::Mul:
                break;
            case Kind::Pow:
                if (!is_integer_number(as<PowNode>(n).exp) || is_number(as<PowNode>(n).base)) return false;
                break;
            default:
                return false;
        }
    }
    return true;
}

std::optional<bool> is_rational_zero(const Expr& e) {
    if (!is_rational_in_symbols(e)) return std::nullopt;
    Canonical c = canonical_rf(e);
    return c.rf.n.is_zero();
}

}  // namespace wolfsymb
