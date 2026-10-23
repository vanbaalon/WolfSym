// Internal: the polynomial space Q[gens..., I] and the canonical
// rational-function arithmetic shared by poly.cpp and the algebra layer
// (not a public header).
#pragma once

#include <algorithm>
#include <unordered_map>
#include <utility>
#include <vector>

#include "core/deadline.hpp"
#include "poly/mpoly.hpp"

namespace wolfsymb::poly_detail {

// The polynomial ring Q[gens..., I] with gens in canonical order (LEX, first
// generator most significant), I last.
class Space {
public:
    Space(Context* ectx, const ExprSet& gen_set) : ectx_(ectx) {
        gens_.assign(gen_set.begin(), gen_set.end());
        std::sort(gens_.begin(), gens_.end(), [](const Expr& a, const Expr& b) { return compare(a, b) < 0; });
        init();
    }
    // Generators in a given order (the first is the most significant in LEX).
    Space(Context* ectx, std::vector<Expr> ordered) : ectx_(ectx), gens_(std::move(ordered)) { init(); }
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

    // Reduce modulo I^2 + 1 in one pass: I^k -> (-1)^(k/2) I^(k mod 2). I is
    // the last variable in LEX order, so terms that differ only in their
    // power of I are adjacent; each run is merged into an I^1 and an I^0
    // term and the output stays sorted. The pass works on the integer
    // polynomial under the rational content (pushing rational terms would
    // rescale the content at every step).
    MP reduce(const MP& p) const {
        if (fmpq_mpoly_degree_si(p.get(), iv_, ctx_) < 2) return p;
        MP r(ctx_);
        const fmpz_mpoly_struct* zp = p.get()->zpoly;
        fmpz_mpoly_struct* zr = r.get()->zpoly;
        const fmpz_mpoly_ctx_struct* zc = ctx_->zctx;
        slong len = fmpz_mpoly_length(zp, zc);
        std::vector<ulong> e(nv_), run(nv_);
        fmpz_t c, c0, c1;
        fmpz_init(c);
        fmpz_init(c0);
        fmpz_init(c1);
        bool open = false;
        auto flush = [&]() {
            if (!open) return;
            if (!fmpz_is_zero(c1)) {
                run[iv_] = 1;
                fmpz_mpoly_push_term_fmpz_ui(zr, c1, run.data(), zc);
            }
            if (!fmpz_is_zero(c0)) {
                run[iv_] = 0;
                fmpz_mpoly_push_term_fmpz_ui(zr, c0, run.data(), zc);
            }
            fmpz_zero(c0);
            fmpz_zero(c1);
        };
        for (slong t = 0; t < len; ++t) {
            fmpz_mpoly_get_term_coeff_fmpz(c, zp, t, zc);
            fmpz_mpoly_get_term_exp_ui(e.data(), zp, t, zc);
            if (!open || !std::equal(e.begin(), e.begin() + iv_, run.begin())) {
                flush();
                std::copy(e.begin(), e.end(), run.begin());
                open = true;
            }
            ulong k = e[iv_];
            if (k & 2) fmpz_neg(c, c);
            if (k & 1) fmpz_add(c1, c1, c);
            else fmpz_add(c0, c0, c);
        }
        flush();
        fmpz_clear(c);
        fmpz_clear(c0);
        fmpz_clear(c1);
        fmpq_set(r.get()->content, p.get()->content);
        fmpq_mpoly_reduce(r.get(), ctx_);  // restore the content/primitive-part invariant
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
    void init() {
        for (size_t i = 0; i < gens_.size(); ++i) index_.emplace(gens_[i], (slong)i);
        nv_ = (slong)gens_.size() + 1;
        iv_ = nv_ - 1;
        fmpq_mpoly_ctx_init(ctx_, nv_, ORD_LEX);
    }

    Context* ectx_;
    std::vector<Expr> gens_;
    ExprMap<slong> index_;
    slong nv_ = 0, iv_ = 0;
    fmpq_mpoly_ctx_t ctx_;
};

// Post-order over the polynomial structure only: generators and numbers are
// leaves, and the exponent of an integer power is not visited.
inline std::vector<Expr> poly_postorder(const Expr& root, const Space& s, Mode mode) {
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

}  // namespace wolfsymb::poly_detail
