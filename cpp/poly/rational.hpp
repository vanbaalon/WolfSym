// Internal: the polynomial space Q[gens..., I] and the canonical
// rational-function arithmetic shared by poly.cpp and the algebra layer
// (not a public header).
#pragma once

#include <algorithm>
#include <optional>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

#include "core/deadline.hpp"
#include "poly/flint_ctx.hpp"
#include "poly/mpoly.hpp"
#include "poly/verify_build.hpp"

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
    // Generators in a given order (the first is the most significant in LEX). Any order is
    // allowed: the back-conversion writes products in the canonical factor order regardless.
    Space(Context* ectx, std::vector<Expr> ordered) : ectx_(ectx), gens_(std::move(ordered)) {
        init();
        canonical_factor_order();
    }
    ~Space() {
        if (ctx_ == own_) fmpq_mpoly_ctx_clear(own_);
    }
    Space(const Space&) = delete;
    Space& operator=(const Space&) = delete;

    const fmpq_mpoly_ctx_struct* ctx() const { return ctx_; }
    slong nv() const { return nv_; }
    slong iv() const { return iv_; }
    const std::vector<Expr>& gens() const { return gens_; }
    Context* ectx() const { return ectx_; }
    // Index of a generator, -1 when g is not one (a linear scan for few generators: no hashing).
    slong find(const Expr& g) const {
        if (gens_.size() <= kLinear) return find(g.get());
        auto it = index_.find(g);
        return it == index_.end() ? -1 : it->second;
    }
    slong find(const Node* g) const {
        if (gens_.size() > kLinear) return find(Expr(g));
        for (size_t i = 0; i < gens_.size(); ++i)
            if (gens_[i].get() == g) return (slong)i;
        return -1;
    }
    slong index(const Expr& g) const {
        slong i = find(g);
        if (i < 0) throw std::out_of_range("Space::index: not a generator");
        return i;
    }
    bool has(const Expr& g) const { return find(g) >= 0; }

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
    MP reduce(MP&& p) const {   // a temporary that needs no reduction is moved, not copied
        if (fmpq_mpoly_degree_si(p.get(), iv_, ctx_) < 2) return std::move(p);
        return reduce(static_cast<const MP&>(p));
    }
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

    // Exponent vector of a monomial in the generators (a generator, a positive
    // integer power of one, or a product of those); false otherwise.
    bool monomial(const Expr& t, std::vector<ulong>& e) const {
        std::fill(e.begin(), e.end(), 0);
        auto factor = [&](const Expr& f) {
            slong i = find(f);
            if (i >= 0) { e[i] += 1; return true; }
            if (f.kind() != Kind::Pow) return false;
            auto& p = as<PowNode>(f);
            slong j = find(p.base);
            if (j < 0 || !is_integer_number(p.exp)) return false;
            const Num& k = num_of(p.exp);
            if (!k.is_positive_real() || !k.fits_si()) return false;
            e[j] += (ulong)k.get_si();
            return true;
        };
        if (t.kind() == Kind::Mul) {
            if (!as<MulNode>(t).coeff.is_one()) return false;
            for (const Expr& f : as<MulNode>(t).factors)
                if (!factor(f)) return false;
            return true;
        }
        return factor(t);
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
        // gens_[i]^k, built once per (i, k): a short list (a hash map only for many distinct powers)
        struct Power {
            slong i, k;
            Expr value;
        };
        SmallVector<Power, 16> powers;
        std::unordered_map<uint64_t, Expr> many;
        auto power = [&](slong i, slong k) -> Expr {
            if (powers.size() < 32) {
                for (const Power& q : powers)
                    if (q.i == i && q.k == k) return q.value;
                Expr v = pow_si(gens_[i], k);
                powers.push_back(Power{i, k, v});
                return v;
            }
            for (const Power& q : powers)
                if (q.i == i && q.k == k) return q.value;
            uint64_t key = ((uint64_t)i << 40) ^ (uint64_t)(k + ((slong)1 << 39));
            auto it = many.find(key);
            if (it != many.end()) return it->second;
            return many.emplace(key, pow_si(gens_[i], k)).first->second;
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
            SmallVector<Expr, 8> f;
            slong degree = 0;
            // Factors in the canonical order of their bases (the generators' order unless fac_ permutes it).
            for (slong j = 0; j < iv_; ++j) {
                slong i = fac_.empty() ? j : fac_[j];
                slong k = prev[i] - (shift ? (*shift)[i] : 0);
                if (k != 0) f.push_back(power(i, k));
                degree += k;
            }
            if (f.empty()) constant += coef;
            else if (f.size() == 1) terms.push_back({std::move(f[0]), coef, degree});
            else terms.push_back({make_mul_l0(ectx_, Num(1), std::vector<Expr>(f.begin(), f.end())), coef, degree});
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
        if (!simple_generators()) return to_expr_general(p, shift);
        Expr r = to_expr_fast(p, shift);
        if (verify_fast_build() && r != to_expr_general(p, shift))
            throw Error("InternalError", "E_INTERNAL", "Space::to_expr_fast: output differs from the canonical build");
        return r;
    }

    // The back-conversion through the canonicalising builders (mul, add): the reference for to_expr_fast.
    Expr to_expr_general(const MP& p, const std::vector<slong>* shift = nullptr) const {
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
    // fac_: the generator indices in canonical factor order (compare on the bases), left empty
    // when the generators are already in that order (always for the ExprSet constructor).
    void canonical_factor_order() {
        bool sorted = true;
        for (size_t i = 1; i < gens_.size() && sorted; ++i) sorted = compare(gens_[i - 1], gens_[i]) < 0;
        if (sorted) return;
        fac_.resize(gens_.size());
        for (size_t i = 0; i < gens_.size(); ++i) fac_[i] = (slong)i;
        std::sort(fac_.begin(), fac_.end(), [&](slong a, slong b) { return compare(gens_[a], gens_[b]) < 0; });
    }

    void init() {
        if (gens_.size() > kLinear)
            for (size_t i = 0; i < gens_.size(); ++i) index_.emplace(gens_[i], (slong)i);
        nv_ = (slong)gens_.size() + 1;
        iv_ = nv_ - 1;
        ctx_ = shared_fmpq_ctx(nv_, ORD_LEX);
        if (!ctx_) {
            fmpq_mpoly_ctx_init(own_, nv_, ORD_LEX);
            ctx_ = own_;
        }
    }

    Context* ectx_;
    std::vector<Expr> gens_;
    std::vector<slong> fac_;   // canonical factor order of the generators; empty = their own order
    static constexpr size_t kLinear = 8;
    ExprMap<slong> index_;   // only for more than kLinear generators
    slong nv_ = 0, iv_ = 0;
    const fmpq_mpoly_ctx_struct* ctx_ = nullptr;   // shared (flint_ctx.hpp), or own_ for many generators
    fmpq_mpoly_ctx_t own_;
};

// Post-order over the polynomial structure only: generators and numbers are
// leaves, and the exponent of an integer power is not visited.
// skip_monomials: monomial terms of sums are not listed (the rational
// converter reads them directly as exponent vectors).
inline std::vector<Expr> poly_postorder(const Expr& root, const Space& s, Mode mode, bool skip_monomials = false) {
    std::vector<Expr> out;
    out.reserve(16);
    std::vector<ulong> scratch(s.nv());
    NodeVisits seen;
    SmallVector<std::pair<const Node*, bool>, 32> stack;
    stack.emplace_back(root.get(), false);
    while (!stack.empty()) {
        auto [n, expanded] = stack.back();
        stack.pop_back();
        if (expanded) { out.emplace_back(n); continue; }
        if (!seen.insert(n)) continue;
        stack.emplace_back(n, true);
        if (n->kind == Kind::Number || s.find(n) >= 0) continue;
        switch (n->kind) {
            case Kind::Add:
                for (auto& t : static_cast<const AddNode*>(n)->terms)
                    if (!skip_monomials || !s.monomial(t, scratch)) stack.emplace_back(t.get(), false);
                break;
            case Kind::Mul:
                for (auto& f : static_cast<const MulNode*>(n)->factors) stack.emplace_back(f.get(), false);
                break;
            case Kind::Pow: {
                // In Laurent mode a negative power uses the atom 1/(base) or a
                // shift, so the base itself is not converted.
                auto* p = static_cast<const PowNode*>(n);
                if (mode == Mode::Rational || !num_of(p->exp).is_negative_real()) stack.emplace_back(p->base.get(), false);
                break;
            }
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
        for (const Expr& n : poly_postorder(root, s_, Mode::Rational, true)) {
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
        r.n = s_.reduce(std::move(r.n));
        r.d = s_.reduce(std::move(r.d));
        if (r.d.is_zero()) throw DivisionByZeroError("division by zero in a rational function");
        if (r.n.is_zero()) return RF{s_.zero(), s_.one()};
        if (s_.has_I(r.d)) {
            MP c = s_.conj(r.d);
            r.n = s_.reduce(r.n * c);
            r.d = s_.reduce(r.d * c);
        }
        if (r.d.length() == 1) {
            // Monomial denominator (common in Laurent coefficients): the gcd
            // is the monomial of smallest exponents, no polynomial gcd needed.
            slong nv = s_.nv();
            std::vector<ulong> ed(nv), et(nv), m(nv);
            fmpq_mpoly_get_term_exp_ui(ed.data(), r.d.get(), 0, s_.ctx());
            m = ed;
            bool any = std::any_of(m.begin(), m.end(), [](ulong v) { return v != 0; });
            for (slong t = 0; any && t < r.n.length(); ++t) {
                fmpq_mpoly_get_term_exp_ui(et.data(), r.n.get(), t, s_.ctx());
                any = false;
                for (slong v = 0; v < nv; ++v) {
                    m[v] = std::min(m[v], et[v]);
                    any = any || m[v] != 0;
                }
            }
            if (any) {
                std::vector<slong> ms(m.begin(), m.end());
                MP mono = s_.monomial(ms);
                r.n = r.n.exact_div(mono);
                r.d = r.d.exact_div(mono);
            }
        } else if (!s_.has_I(r.n)) {
            // gcd(A, 0, D) = gcd(A, D) (FLINT's gcds are monic, so the result is the same polynomial)
            MP g(s_.ctx());
            if (!fmpq_mpoly_gcd(g.get(), r.n.get(), r.d.get(), s_.ctx()))
                throw UnsupportedDomainError("polynomial gcd failed (exponents too large)");
            if (!g.is_one() && !g.is_zero()) {
                r.n = r.n.exact_div(g);
                r.d = r.d.exact_div(g);
            }
        } else {
            auto [a, b] = s_.split_I(r.n);
            MP g(s_.ctx());
            if (!fmpq_mpoly_gcd(g.get(), a.get(), b.get(), s_.ctx()) ||
                !fmpq_mpoly_gcd(g.get(), g.get(), r.d.get(), s_.ctx()))
                throw UnsupportedDomainError("polynomial gcd failed (exponents too large)");
            if (!g.is_one() && !g.is_zero()) {
                r.n = r.n.exact_div(g);
                r.d = r.d.exact_div(g);
            }
        }
        return normalize(std::move(r));
    }

    // Henrici's algorithms (Knuth TAOCP 4.5.1): for operands already in lowest terms only gcds of
    // the smaller pieces are needed, never of the full products. Used when no I is involved (the
    // Gaussian case keeps the general canonicalize).
    RF add(const RF& x, const RF& y) const {
        if (x.d.is_one() && y.d.is_one()) return RF{s_.reduce(x.n + y.n), s_.one()};
        if (!real(x) || !real(y)) return canonicalize(RF{x.n * y.d + y.n * x.d, x.d * y.d});
        check_deadline();
        if (x.n.is_zero()) return y;
        if (y.n.is_zero()) return x;
        // a + c/d = (a d + c)/d is in lowest terms: gcd(a d + c, d) = gcd(c, d) = 1
        if (x.d.is_one()) return normalize(RF{x.n * y.d + y.n, y.d});
        if (y.d.is_one()) return normalize(RF{y.n * x.d + x.n, x.d});
        MP g = equal(x.d, y.d) ? x.d : gcd(x.d, y.d);
        if (g.is_one()) return normalize(RF{x.n * y.d + y.n * x.d, x.d * y.d});
        MP bp = x.d.exact_div(g), dp = y.d.exact_div(g);
        MP t = x.n * dp + y.n * bp;
        if (t.is_zero()) return RF{s_.zero(), s_.one()};
        MP h = gcd(t, g);
        if (h.is_one()) return normalize(RF{std::move(t), bp * y.d});
        return normalize(RF{t.exact_div(h), bp * y.d.exact_div(h)});
    }
    RF times(const RF& x, const RF& y) const {
        if (x.d.is_one() && y.d.is_one()) return RF{s_.reduce(x.n * y.n), s_.one()};
        if (!real(x) || !real(y)) return canonicalize(RF{x.n * y.n, x.d * y.d});
        check_deadline();
        if (x.n.is_zero() || y.n.is_zero()) return RF{s_.zero(), s_.one()};
        // (a/b)(c/d) = ((a/g1)(c/g2)) / ((b/g2)(d/g1)) with g1 = gcd(a, d), g2 = gcd(c, b)
        // (the operands are only copied when a gcd is not 1)
        const MP *a = &x.n, *b = &x.d, *c = &y.n, *d = &y.d;
        std::optional<MP> a1, b1, c1, d1;
        if (!d->is_one() && !a->is_constant()) {
            MP g1 = gcd(*a, *d);
            if (!g1.is_one()) {
                a = &a1.emplace(a->exact_div(g1));
                d = &d1.emplace(d->exact_div(g1));
            }
        }
        if (!b->is_one() && !c->is_constant()) {
            MP g2 = gcd(*c, *b);
            if (!g2.is_one()) {
                c = &c1.emplace(c->exact_div(g2));
                b = &b1.emplace(b->exact_div(g2));
            }
        }
        if (b->is_one()) return normalize(RF{*a * *c, *d});
        if (d->is_one()) return normalize(RF{*a * *c, *b});
        return normalize(RF{*a * *c, *b * *d});
    }
    RF power(const RF& x, long k) const {
        if (k < 0 && x.n.is_zero()) throw DivisionByZeroError("division by zero");
        if (!real(x)) {
            if (k >= 0) return canonicalize(RF{s_.pow_reduced(x.n, (ulong)k), s_.pow_reduced(x.d, (ulong)k)});
            return canonicalize(RF{s_.pow_reduced(x.d, (ulong)(-k)), s_.pow_reduced(x.n, (ulong)(-k))});
        }
        // powers of a fraction in lowest terms stay in lowest terms
        if (k == 1) return x;
        if (k == -1) return normalize(RF{x.d, x.n});
        if (k >= 0) return normalize(RF{x.n.pow((ulong)k), x.d.pow((ulong)k)});
        return normalize(RF{x.d.pow((ulong)(-k)), x.n.pow((ulong)(-k))});
    }

private:
    RF make(MP p) const { return RF{std::move(p), s_.one()}; }

    bool real(const RF& r) const { return !s_.has_I(r.n) && !s_.has_I(r.d); }
    bool equal(const MP& a, const MP& b) const { return fmpq_mpoly_equal(a.get(), b.get(), s_.ctx()); }
    MP gcd(const MP& a, const MP& b) const {
        MP g(s_.ctx());
        if (!fmpq_mpoly_gcd(g.get(), a.get(), b.get(), s_.ctx()))
            throw UnsupportedDomainError("polynomial gcd failed (exponents too large)");
        return g;
    }
    // The denominator a primitive integer polynomial with positive leading coefficient.
    RF normalize(RF r) const {
        if (r.d.is_zero()) throw DivisionByZeroError("division by zero in a rational function");
        if (r.n.is_zero()) return RF{s_.zero(), s_.one()};
        if (r.d.is_one()) return r;
        fmpq_t c, lc;
        fmpq_init(c);
        fmpq_init(lc);
        fmpq_mpoly_content(c, r.d.get(), s_.ctx());
        fmpq_mpoly_get_term_coeff_fmpq(lc, r.d.get(), 0, s_.ctx());
        if (fmpq_sgn(lc) < 0) fmpq_neg(c, c);
        if (!fmpq_is_one(c)) {   // already primitive with a positive leading coefficient: nothing to divide
            fmpq_mpoly_scalar_div_fmpq(r.d.get(), r.d.get(), c, s_.ctx());
            fmpq_mpoly_scalar_div_fmpq(r.n.get(), r.n.get(), c, s_.ctx());
        }
        fmpq_clear(c);
        fmpq_clear(lc);
        return r;
    }

    // Sum of many polynomials: push every term, then sort and combine once.
    MP sum_polys(const std::vector<MP>& ps) const {
        if (ps.empty()) return s_.zero();
        const fmpq_mpoly_ctx_struct* ctx = s_.ctx();
        std::vector<ulong> exps(s_.nv());
        fmpq_t c;
        fmpq_init(c);
        TermSink sink(ctx);
        for (const MP& p : ps)
            for (slong t = 0; t < p.length(); ++t) {
                fmpq_mpoly_get_term_coeff_fmpq(c, p.get(), t, ctx);
                fmpq_mpoly_get_term_exp_ui(exps.data(), p.get(), t, ctx);
                sink.add(c, exps.data());
            }
        fmpq_clear(c);
        return sink.finish();
    }

    RF step(const Expr& n) {
        if (slong i = s_.find(n); i >= 0) return make(s_.gen(i));
        switch (n.kind()) {
            case Kind::Number:
                return make(s_.constant(num_of(n)));
            case Kind::Add: {
                // Polynomial terms are summed in one pass (push all terms, sort
                // and combine once); terms with denominators are combined in a
                // balanced tree. Adding one term at a time is quadratic.
                // Monomial terms go straight into the sink as exponent vectors.
                auto& a = as<AddNode>(n);
                std::vector<RF> fractions;
                std::vector<MP> polys;
                TermSink sink(s_.ctx());
                sink.reserve(a.terms.size() + 1);
                std::vector<ulong> e(s_.nv());
                auto push_num = [&](const Num& c, std::vector<ulong>& ex) {
                    ex[s_.iv()] = 0;
                    sink.add(c.re(), ex.data());
                    if (!c.is_real()) {
                        ex[s_.iv()] = 1;
                        sink.add(c.im(), ex.data());
                        ex[s_.iv()] = 0;
                    }
                };
                if (!a.constant.is_zero()) {
                    std::fill(e.begin(), e.end(), 0);
                    push_num(a.constant, e);
                }
                for (size_t i = 0; i < a.terms.size(); ++i) {
                    if (s_.monomial(a.terms[i], e)) {
                        push_num(a.coeffs[i], e);
                        continue;
                    }
                    const RF& t = memo_.at(a.terms[i]);
                    MP c = s_.constant(a.coeffs[i]);
                    if (t.d.is_one()) polys.push_back(a.coeffs[i].is_one() ? t.n : c * t.n);
                    else fractions.push_back(a.coeffs[i].is_one() ? t : times(make(c), t));
                }
                fmpq_t q;
                fmpq_init(q);
                for (const MP& p : polys)
                    for (slong t = 0; t < p.length(); ++t) {
                        fmpq_mpoly_get_term_coeff_fmpq(q, p.get(), t, s_.ctx());
                        fmpq_mpoly_get_term_exp_ui(e.data(), p.get(), t, s_.ctx());
                        sink.add(q, e.data());
                    }
                fmpq_clear(q);
                MP poly = s_.reduce(sink.finish());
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
                if (m.coeff.is_one() && !m.factors.empty()) {   // 1 * f1 * f2 ...: start from f1, not from 1
                    RF r = memo_.at(m.factors[0]);
                    for (size_t i = 1; i < m.factors.size(); ++i) r = times(r, memo_.at(m.factors[i]));
                    return r;
                }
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
    NodeMemo<RF> memo_;
};

}  // namespace wolfsymb::poly_detail
