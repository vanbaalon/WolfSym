// Algebraic expansion (catalogue 015).
//
// Expressions are mapped to Laurent polynomials over Q(i) in the generators
// (symbols and non-polynomial atoms). A Gaussian polynomial is a pair (re, im)
// of FLINT polynomials, so real problems pay nothing for complex support.
// FLINT's degree-lexicographic order with the generators in canonical order
// is exactly WolfSymb's graded term order, so for simple generators and
// non-negative exponents the result is built in canonical order directly,
// without sorting.
#include <algorithm>
#include <unordered_map>

#include "core/deadline.hpp"
#include "poly/mpoly.hpp"
#include "expr/parallel.hpp"

namespace wolfsymb {

namespace {

using namespace poly_detail;

// True when the polynomial structure (not the inside of atoms) contains a
// product with a sum factor or a positive integer power of a sum. Otherwise
// the expression is already in expanded L0 form and expand() returns it.
bool needs_expansion(const Expr& root) {
    ExprSet seen;
    std::vector<Expr> stack{root};
    while (!stack.empty()) {
        Expr n = stack.back();
        stack.pop_back();
        if (!seen.insert(n).second) continue;
        switch (n.kind()) {
            case Kind::Add:
                for (auto& t : as<AddNode>(n).terms) stack.push_back(t);
                break;
            case Kind::Mul:
                for (auto& f : as<MulNode>(n).factors) {
                    if (f.kind() == Kind::Add) return true;
                    stack.push_back(f);
                }
                break;
            case Kind::Pow: {
                auto& p = as<PowNode>(n);
                if (p.base.kind() == Kind::Add && is_integer_number(p.exp) && num_of(p.exp).is_positive_real())
                    return true;
                break;
            }
            default:
                break;
        }
    }
    return false;
}

// Gaussian Laurent polynomial: (re + i*im) * prod gens^(-shift).
struct GP {
    MP re, im;
    std::vector<slong> shift;
    slong length() const { return re.length() + im.length(); }
    bool real() const { return im.is_zero(); }
};

class Expander {
public:
    Expander(Context* ectx, const ExprSet& gen_set, const Budget& budget) : ectx_(ectx), budget_(budget) {
        gens_.assign(gen_set.begin(), gen_set.end());
        std::sort(gens_.begin(), gens_.end(), [](const Expr& a, const Expr& b) { return compare(a, b) < 0; });
        for (size_t i = 0; i < gens_.size(); ++i) index_.emplace(gens_[i], (slong)i);
        ng_ = (slong)gens_.size();
        nv_ = std::max<slong>(1, ng_);  // FLINT needs at least one variable
        fmpq_mpoly_ctx_init(ctx_, nv_, ORD_DEGLEX);
    }
    ~Expander() {
        fmpq_mpoly_ctx_clear(ctx_);
        if (have_ctxI_) fmpq_mpoly_ctx_clear(ctxI_);
    }
    Expander(const Expander&) = delete;
    Expander& operator=(const Expander&) = delete;

    Expr run(const Expr& root) {
        for (const Expr& n : order(root)) {
            check_deadline();
            memo_.emplace(n, step(n));
        }
        const GP& r = memo_.at(root);
        return to_expr(r);
    }

private:
    // ---------------------------------------------------------------- traversal

    bool is_gen(const Expr& e) const { return index_.count(e) != 0; }

    std::vector<Expr> order(const Expr& root) {
        std::vector<Expr> out;
        ExprSet seen;
        std::vector<std::pair<Expr, bool>> stack{{root, false}};
        while (!stack.empty()) {
            auto [n, done] = stack.back();
            stack.pop_back();
            if (done) { out.push_back(n); continue; }
            if (!seen.insert(n).second) continue;
            stack.push_back({n, true});
            if (is_gen(n) || n.kind() == Kind::Number) continue;
            switch (n.kind()) {
                case Kind::Add: for (auto& t : as<AddNode>(n).terms) stack.push_back({t, false}); break;
                case Kind::Mul: for (auto& f : as<MulNode>(n).factors) stack.push_back({f, false}); break;
                case Kind::Pow:
                    // A negative power uses the atom 1/(base) or a shift, not the base.
                    if (!num_of(as<PowNode>(n).exp).is_negative_real()) stack.push_back({as<PowNode>(n).base, false});
                    break;
                default: break;
            }
        }
        return out;
    }

    // ---------------------------------------------------------------- construction

    GP zero() const { return GP{MP(ctx_), MP(ctx_), std::vector<slong>(nv_, 0)}; }

    GP constant(const Num& c) const {
        GP r = zero();
        fmpq_mpoly_set_fmpq(r.re.get(), c.re(), ctx_);
        fmpq_mpoly_set_fmpq(r.im.get(), c.im(), ctx_);
        return r;
    }

    GP monomial(slong var, slong k) const {
        GP r = zero();
        std::vector<ulong> e(nv_, 0);
        fmpq_t one;
        fmpq_init(one);
        fmpq_one(one);
        if (k >= 0) e[var] = (ulong)k;
        else r.shift[var] = -k;
        fmpq_mpoly_set_coeff_fmpq_ui(r.re.get(), one, e.data(), ctx_);
        fmpq_clear(one);
        return r;
    }

    // ---------------------------------------------------------------- arithmetic

    // Sum of c_k * terms_k + constant, built in one pass: every term is pushed
    // into a single polynomial, then sorted and combined once.
    GP sum(const Num& constant_term, const std::vector<std::pair<const Num*, const GP*>>& parts) const {
        std::vector<slong> S(nv_, 0);
        for (auto& [c, g] : parts)
            for (slong i = 0; i < nv_; ++i) S[i] = std::max(S[i], g->shift[i]);
        GP r = zero();
        r.shift = S;
        std::vector<ulong> exps(nv_);
        fmpq_t c, t;
        fmpq_init(c);
        fmpq_init(t);
        TermSink re_sink(ctx_), im_sink(ctx_);
        auto push_all = [&](const MP& src, const fmpq* a, TermSink& dst, bool negate, const std::vector<slong>& shift) {
            if (fmpq_is_zero(a)) return;
            slong len = src.length();
            for (slong k = 0; k < len; ++k) {
                fmpq_mpoly_get_term_coeff_fmpq(c, src.get(), k, ctx_);
                fmpq_mpoly_get_term_exp_ui(exps.data(), src.get(), k, ctx_);
                for (slong i = 0; i < nv_; ++i) exps[i] += (ulong)(S[i] - shift[i]);
                fmpq_mul(t, c, a);
                if (negate) fmpq_neg(t, t);
                dst.add(t, exps.data());
            }
        };
        for (auto& [cf, g] : parts) {
            // (a + i b)(re + i im) = (a re - b im) + i (a im + b re)
            push_all(g->re, cf->re(), re_sink, false, g->shift);
            push_all(g->im, cf->im(), re_sink, true, g->shift);
            push_all(g->im, cf->re(), im_sink, false, g->shift);
            push_all(g->re, cf->im(), im_sink, false, g->shift);
        }
        if (!constant_term.is_zero()) {
            std::vector<ulong> e(S.begin(), S.end());
            re_sink.add(constant_term.re(), e.data());
            im_sink.add(constant_term.im(), e.data());
        }
        r.re = re_sink.finish();
        r.im = im_sink.finish();
        fmpq_clear(c);
        fmpq_clear(t);
        normalize(r);
        return r;
    }

    GP times(const GP& a, const GP& b) const {
        check_terms((double)a.length() * (double)b.length(), budget_);
        GP r = zero();
        if (a.real() && b.real()) {
            r.re = a.re * b.re;
        } else if (a.real()) {
            r.re = a.re * b.re;
            r.im = a.re * b.im;
        } else if (b.real()) {
            r.re = a.re * b.re;
            r.im = a.im * b.re;
        } else {
            r.re = a.re * b.re - a.im * b.im;
            r.im = a.re * b.im + a.im * b.re;
        }
        for (slong i = 0; i < nv_; ++i) r.shift[i] = a.shift[i] + b.shift[i];
        return r;
    }

    GP scaled(const GP& a, const Num& c) const {
        if (c.is_one()) return a;
        GP r = zero();
        r.shift = a.shift;
        MP t(ctx_);
        // (x + i y)(re + i im) = (x re - y im) + i (x im + y re)
        fmpq_mpoly_scalar_mul_fmpq(r.re.get(), a.re.get(), c.re(), ctx_);
        fmpq_mpoly_scalar_mul_fmpq(t.get(), a.im.get(), c.im(), ctx_);
        r.re = r.re - t;
        fmpq_mpoly_scalar_mul_fmpq(r.im.get(), a.im.get(), c.re(), ctx_);
        fmpq_mpoly_scalar_mul_fmpq(t.get(), a.re.get(), c.im(), ctx_);
        r.im = r.im + t;
        return r;
    }

    // Complex powers go through one multinomial power with I as an extra
    // variable, then I^k is reduced term by term (k mod 4). That is a single
    // FLINT call instead of a chain of squarings.
    GP power(const GP& b, ulong k) {
        check_terms(binomial_estimate((double)b.length(), (double)k), budget_);
        GP r = zero();
        for (slong i = 0; i < nv_; ++i) r.shift[i] = b.shift[i] * (slong)k;
        if (b.real()) {
            r.re = b.re.pow(k);
            return r;
        }
        if (!have_ctxI_) {
            fmpq_mpoly_ctx_init(ctxI_, nv_ + 1, ORD_DEGLEX);
            have_ctxI_ = true;
        }
        std::vector<ulong> e(nv_ + 1);
        fmpq_t c;
        fmpq_init(c);
        TermSink in(ctxI_);
        for (int part = 0; part < 2; ++part) {
            const MP& src = part == 0 ? b.re : b.im;
            for (slong t = 0; t < src.length(); ++t) {
                fmpq_mpoly_get_term_coeff_fmpq(c, src.get(), t, ctx_);
                fmpq_mpoly_get_term_exp_ui(e.data(), src.get(), t, ctx_);
                e[nv_] = (ulong)part;
                in.add(c, e.data());
            }
        }
        fmpq_clear(c);
        MP Q = in.finish().pow(k);
        // Q = content * (integer polynomial): split its integer terms by I^k
        // (k mod 4) into the real and imaginary parts, which share Q's content.
        // Removing the I exponent keeps DEGLEX order only within each part
        // up to resorting, so both are sorted and combined afterwards.
        const fmpz_mpoly_struct* zq = Q.get()->zpoly;
        const fmpz_mpoly_ctx_struct* zcI = ctxI_->zctx;
        const fmpz_mpoly_ctx_struct* zc = ctx_->zctx;
        fmpz_t z;
        fmpz_init(z);
        for (slong t = 0; t < fmpz_mpoly_length(zq, zcI); ++t) {
            fmpz_mpoly_get_term_coeff_fmpz(z, zq, t, zcI);
            fmpz_mpoly_get_term_exp_ui(e.data(), zq, t, zcI);
            ulong m = e[nv_] % 4;
            if (m >= 2) fmpz_neg(z, z);
            fmpz_mpoly_push_term_fmpz_ui((m % 2 ? r.im : r.re).get()->zpoly, z, e.data(), zc);
        }
        fmpz_clear(z);
        for (MP* p : {&r.re, &r.im}) {
            fmpz_mpoly_sort_terms(p->get()->zpoly, zc);
            fmpz_mpoly_combine_like_terms(p->get()->zpoly, zc);
            fmpq_set(p->get()->content, Q.get()->content);
            fmpq_mpoly_reduce(p->get(), ctx_);
        }
        return r;
    }

    // Divide out the largest common monomial of the negative-shift variables.
    void normalize(GP& a) const {
        bool any = false;
        for (slong s : a.shift) any |= s != 0;
        if (!any) return;
        if (a.re.is_zero() && a.im.is_zero()) {
            std::fill(a.shift.begin(), a.shift.end(), 0);
            return;
        }
        std::vector<slong> mins(a.shift);
        std::vector<ulong> e(nv_);
        for (const MP* p : {&a.re, &a.im})
            for (slong t = 0; t < p->length(); ++t) {
                fmpq_mpoly_get_term_exp_ui(e.data(), p->get(), t, ctx_);
                for (slong i = 0; i < nv_; ++i) mins[i] = std::min(mins[i], (slong)e[i]);
            }
        bool divide = false;
        for (slong m : mins) divide |= m != 0;
        if (!divide) return;
        fmpq_t one;
        fmpq_init(one);
        fmpq_one(one);
        MP mono(ctx_);
        std::vector<ulong> me(mins.begin(), mins.end());
        fmpq_mpoly_set_coeff_fmpq_ui(mono.get(), one, me.data(), ctx_);
        fmpq_clear(one);
        if (!a.re.is_zero()) a.re = a.re.exact_div(mono);
        if (!a.im.is_zero()) a.im = a.im.exact_div(mono);
        for (slong i = 0; i < nv_; ++i) a.shift[i] -= mins[i];
    }

    GP step(const Expr& n) {
        auto g = index_.find(n);
        if (g != index_.end()) return monomial(g->second, 1);
        switch (n.kind()) {
            case Kind::Number:
                return constant(num_of(n));
            case Kind::Add: {
                auto& a = as<AddNode>(n);
                std::vector<std::pair<const Num*, const GP*>> parts;
                parts.reserve(a.terms.size());
                for (size_t i = 0; i < a.terms.size(); ++i) parts.push_back({&a.coeffs[i], &memo_.at(a.terms[i])});
                return sum(a.constant, parts);
            }
            case Kind::Mul: {
                auto& m = as<MulNode>(n);
                // Multiply the smallest operands first.
                std::vector<const GP*> fs;
                for (auto& f : m.factors) fs.push_back(&memo_.at(f));
                std::sort(fs.begin(), fs.end(), [](const GP* x, const GP* y) { return x->length() < y->length(); });
                GP r = *fs[0];
                for (size_t i = 1; i < fs.size(); ++i) r = times(r, *fs[i]);
                r = scaled(r, m.coeff);
                normalize(r);
                return r;
            }
            case Kind::Pow: {
                auto& p = as<PowNode>(n);
                long k = num_of(p.exp).get_si();
                if (k >= 0) return power(memo_.at(p.base), (ulong)k);
                auto bg = index_.find(p.base);
                if (bg != index_.end()) return monomial(bg->second, k);
                // 1/(sum)^k: a power of the atom 1/(sum).
                return monomial(index_.at(pow(p.base, ectx_->minus_one())), -k);
            }
            default:
                throw Error("InternalError", "E_INTERNAL", "unexpected node in expansion");
        }
    }

    // ---------------------------------------------------------------- back to expressions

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

    // Degree-lexicographic comparison, descending (FLINT's storage order).
    static int cmp_deglex(const std::vector<ulong>& a, const std::vector<ulong>& b, slong n) {
        ulong da = 0, db = 0;
        for (slong i = 0; i < n; ++i) { da += a[i]; db += b[i]; }
        if (da != db) return da > db ? -1 : 1;
        for (slong i = 0; i < n; ++i)
            if (a[i] != b[i]) return a[i] > b[i] ? -1 : 1;
        return 0;
    }

    Expr to_expr(const GP& p) {
        struct Term {
            std::vector<ulong> exps;
            Num coef;
        };
        // Merge re and im, both in descending deglex order, into Gaussian terms.
        std::vector<Term> terms;
        terms.reserve(p.length());
        {
            std::vector<ulong> ea(nv_), eb(nv_);
            fmpq_t ca, cb, zero;
            fmpq_init(ca);
            fmpq_init(cb);
            fmpq_init(zero);
            slong i = 0, j = 0, la = p.re.length(), lb = p.im.length();
            while (i < la || j < lb) {
                if (i < la) fmpq_mpoly_get_term_exp_ui(ea.data(), p.re.get(), i, ctx_);
                if (j < lb) fmpq_mpoly_get_term_exp_ui(eb.data(), p.im.get(), j, ctx_);
                int c = i >= la ? 1 : j >= lb ? -1 : cmp_deglex(ea, eb, nv_);
                if (c <= 0) fmpq_mpoly_get_term_coeff_fmpq(ca, p.re.get(), i, ctx_);
                if (c >= 0) fmpq_mpoly_get_term_coeff_fmpq(cb, p.im.get(), j, ctx_);
                if (c < 0) { terms.push_back({ea, Num(ca, zero)}); ++i; }
                else if (c > 0) { terms.push_back({eb, Num(zero, cb)}); ++j; }
                else { terms.push_back({ea, Num(ca, cb)}); ++i; ++j; }
            }
            fmpq_clear(ca);
            fmpq_clear(cb);
            fmpq_clear(zero);
        }
        bool any_shift = false;
        for (slong s : p.shift) any_shift |= s != 0;

        if (!simple_generators()) {
            // General atoms (radicals, exponentials, 1/(sum)) may interact under
            // L0, so terms go through the builders.
            std::vector<Expr> out;
            out.reserve(terms.size());
            for (auto& t : terms) {
                std::vector<Expr> f{number(ectx_, t.coef)};
                for (slong i = 0; i < ng_; ++i) {
                    slong k = (slong)t.exps[i] - p.shift[i];
                    if (k) f.push_back(pow_si(gens_[i], k));
                }
                out.push_back(mul(ectx_, f));
            }
            return add(ectx_, out);
        }

        std::vector<std::unordered_map<slong, Expr>> cache(ng_);
        auto power_of = [&](slong i, slong k) -> const Expr& {
            auto it = cache[i].find(k);
            if (it != cache[i].end()) return it->second;
            return cache[i].emplace(k, k == 1 ? gens_[i] : pow_si(gens_[i], k)).first->second;
        };
        Num constant(0);
        std::vector<Expr> rests;
        std::vector<Num> coefs;
        std::vector<slong> degrees;
        rests.reserve(terms.size());
        coefs.reserve(terms.size());
        std::vector<Expr> f;
        for (auto& t : terms) {
            if ((rests.size() & 255) == 0) check_deadline();
            f.clear();
            slong degree = 0;
            for (slong i = 0; i < ng_; ++i) {
                slong k = (slong)t.exps[i] - p.shift[i];
                if (k) {
                    f.push_back(power_of(i, k));
                    degree += k;
                }
            }
            if (f.empty()) { constant += t.coef; continue; }
            rests.push_back(f.size() == 1 ? f[0] : make_mul_l0(ectx_, Num(1), f));
            coefs.push_back(std::move(t.coef));
            degrees.push_back(degree);
        }
        if (any_shift) {
            // Negative exponents: deglex order no longer matches the term order.
            std::vector<size_t> idx(rests.size());
            for (size_t i = 0; i < idx.size(); ++i) idx[i] = i;
            std::sort(idx.begin(), idx.end(), [&](size_t a, size_t b) {
                if (degrees[a] != degrees[b]) return degrees[a] > degrees[b];
                return compare_terms_same_degree(rests[a], rests[b]) < 0;
            });
            std::vector<Expr> r2;
            std::vector<Num> c2;
            r2.reserve(idx.size());
            c2.reserve(idx.size());
            for (size_t i : idx) {
                r2.push_back(std::move(rests[i]));
                c2.push_back(std::move(coefs[i]));
            }
            rests.swap(r2);
            coefs.swap(c2);
        }
#ifndef NDEBUG
        for (size_t i = 1; i < rests.size(); ++i)
            if (compare_terms(rests[i - 1], rests[i]) >= 0)
                throw Error("InternalError", "E_INTERNAL", "expansion produced terms out of canonical order");
#endif
        if (rests.empty()) return number(ectx_, constant);
        if (rests.size() == 1 && constant.is_zero()) return scale(coefs[0], rests[0]);
        return make_add_l0(ectx_, std::move(constant), std::move(coefs), std::move(rests));
    }

    Context* ectx_;
    const Budget& budget_;
    std::vector<Expr> gens_;
    ExprMap<slong> index_;
    slong ng_ = 0, nv_ = 1;
    fmpq_mpoly_ctx_t ctx_;
    fmpq_mpoly_ctx_t ctxI_;
    bool have_ctxI_ = false;
    ExprMap<GP> memo_;
};

}  // namespace

Expr expand(const Expr& e, const Budget& budget) {
    if (e.kind() == Kind::Number || e.kind() == Kind::Symbol || e.kind() == Kind::Constant) return e;
    check_exponents_fit(e);
    if (!needs_expansion(e)) return e;
    // Large sums: chunks of terms expand in parallel (expansion distributes over sums).
    if (Expr r = map_sum_parallel(e, [&](const Expr& part) { return expand(part, budget); }, 64)) return r;
    ExprSet gens;
    collect_gens(e, Mode::Laurent, gens);
    Expander x(e.ctx(), gens, budget);
    return x.run(e);
}

}  // namespace wolfsymb
