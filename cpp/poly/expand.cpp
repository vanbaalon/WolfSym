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
#include "poly/flint_ctx.hpp"
#include "poly/mpoly.hpp"
#include "poly/verify_build.hpp"
#include "expr/parallel.hpp"
#include "stream/terms.hpp"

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
        if (gens_.size() > kLinear)
            for (size_t i = 0; i < gens_.size(); ++i) index_.emplace(gens_[i], (slong)i);
        ng_ = (slong)gens_.size();
        nv_ = std::max<slong>(1, ng_);  // FLINT needs at least one variable
        ctx_ = shared_fmpq_ctx(nv_, ORD_DEGLEX);
        if (!ctx_) {
            fmpq_mpoly_ctx_init(own_, nv_, ORD_DEGLEX);
            ctx_ = own_;
        }
    }
    ~Expander() {
        memo_.clear();   // polynomials before their contexts
        if (ctx_ == own_) fmpq_mpoly_ctx_clear(own_);
        if (ctxI_ == ownI_) fmpq_mpoly_ctx_clear(ownI_);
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

    // Index of a generator or -1 (a linear scan for few generators).
    slong gen_index(const Node* e) const {
        if (gens_.size() > kLinear) {
            auto it = index_.find(Expr(e));
            return it == index_.end() ? -1 : it->second;
        }
        for (size_t i = 0; i < gens_.size(); ++i)
            if (gens_[i].get() == e) return (slong)i;
        return -1;
    }
    bool is_gen(const Expr& e) const { return gen_index(e.get()) >= 0; }

    std::vector<Expr> order(const Expr& root) {
        std::vector<Expr> out;
        out.reserve(16);
        NodeVisits seen;
        SmallVector<std::pair<const Node*, bool>, 32> stack;
        stack.emplace_back(root.get(), false);
        while (!stack.empty()) {
            auto [n, done] = stack.back();
            stack.pop_back();
            if (done) { out.emplace_back(n); continue; }
            if (!seen.insert(n)) continue;
            stack.emplace_back(n, true);
            if (n->kind == Kind::Number || gen_index(n) >= 0) continue;
            switch (n->kind) {
                case Kind::Add:
                    for (auto& t : static_cast<const AddNode*>(n)->terms) stack.emplace_back(t.get(), false);
                    break;
                case Kind::Mul:
                    for (auto& f : static_cast<const MulNode*>(n)->factors) stack.emplace_back(f.get(), false);
                    break;
                case Kind::Pow: {
                    // A negative power uses the atom 1/(base) or a shift, not the base.
                    auto* p = static_cast<const PowNode*>(n);
                    if (!num_of(p->exp).is_negative_real()) stack.emplace_back(p->base.get(), false);
                    break;
                }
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
        if (!ctxI_) {
            ctxI_ = shared_fmpq_ctx(nv_ + 1, ORD_DEGLEX);
            if (!ctxI_) {
                fmpq_mpoly_ctx_init(ownI_, nv_ + 1, ORD_DEGLEX);
                ctxI_ = ownI_;
            }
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
        if (slong g = gen_index(n.get()); g >= 0) return monomial(g, 1);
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
                if (slong bg = gen_index(p.base.get()); bg >= 0) return monomial(bg, k);
                // 1/(sum)^k: a power of the atom 1/(sum).
                slong atom = gen_index(pow(p.base, ectx_->minus_one()).get());
                if (atom < 0) throw std::out_of_range("expand: missing 1/(sum) generator");
                return monomial(atom, -k);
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
            size_t off;   // exponents at exps_flat[off, off + nv_)
            Num coef;
        };
        std::vector<ulong> exps_flat;
        exps_flat.reserve((size_t)p.length() * nv_);
        auto keep = [&](const std::vector<ulong>& e) {
            size_t off = exps_flat.size();
            exps_flat.insert(exps_flat.end(), e.begin(), e.end());
            return off;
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
                if (c < 0) { terms.push_back({keep(ea), Num(ca, zero)}); ++i; }
                else if (c > 0) { terms.push_back({keep(eb), Num(zero, cb)}); ++j; }
                else { terms.push_back({keep(ea), Num(ca, cb)}); ++i; ++j; }
            }
            fmpq_clear(ca);
            fmpq_clear(cb);
            fmpq_clear(zero);
        }
        bool any_shift = false;
        for (slong s : p.shift) any_shift |= s != 0;

        auto general = [&]() {
            std::vector<Expr> out;
            out.reserve(terms.size());
            for (auto& t : terms) {
                std::vector<Expr> f{number(ectx_, t.coef)};
                for (slong i = 0; i < ng_; ++i) {
                    slong k = (slong)exps_flat[t.off + i] - p.shift[i];
                    if (k) f.push_back(pow_si(gens_[i], k));
                }
                out.push_back(mul(ectx_, f));
            }
            return add(ectx_, out);
        };
        // General atoms (radicals, exponentials, 1/(sum)) may interact under
        // L0, so terms go through the builders.
        if (!simple_generators()) return general();
        // The reference build for the self-check, made before the fast path consumes the coefficients.
        Expr reference = poly_detail::verify_fast_build() ? general() : Expr();

        // gens_[i]^k, built once per (i, k): a short list, a hash map only for many distinct powers
        struct Power {
            slong i, k;
            Expr value;
        };
        SmallVector<Power, 16> powers;
        std::unordered_map<uint64_t, Expr> many;
        auto power_of = [&](slong i, slong k) -> Expr {
            for (const Power& q : powers)
                if (q.i == i && q.k == k) return q.value;
            if (powers.size() < 32) {
                Expr v = k == 1 ? gens_[i] : pow_si(gens_[i], k);
                powers.push_back(Power{i, k, v});
                return v;
            }
            uint64_t key = ((uint64_t)i << 40) ^ (uint64_t)(k + ((slong)1 << 39));
            auto it = many.find(key);
            if (it != many.end()) return it->second;
            return many.emplace(key, k == 1 ? gens_[i] : pow_si(gens_[i], k)).first->second;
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
                slong k = (slong)exps_flat[t.off + i] - p.shift[i];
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
        Expr r;
        if (rests.empty()) r = number(ectx_, constant);
        else if (rests.size() == 1 && constant.is_zero()) r = scale(coefs[0], rests[0]);
        else r = make_add_l0(ectx_, std::move(constant), std::move(coefs), std::move(rests));
        if (reference && r != reference)
            throw Error("InternalError", "E_INTERNAL", "expand: the fast build differs from the canonical build");
        return r;
    }

    Context* ectx_;
    const Budget& budget_;
    std::vector<Expr> gens_;
    static constexpr size_t kLinear = 8;
    ExprMap<slong> index_;   // only for more than kLinear generators
    slong ng_ = 0, nv_ = 1;
    // Shared contexts (flint_ctx.hpp), or own_/ownI_ beyond the cached number of variables.
    const fmpq_mpoly_ctx_struct* ctx_ = nullptr;
    const fmpq_mpoly_ctx_struct* ctxI_ = nullptr;
    fmpq_mpoly_ctx_t own_, ownI_;
    NodeMemo<GP> memo_;
};

}  // namespace

constexpr size_t kStreamGenerators = 128;

Expr expand(const Expr& e, const Budget& budget) {
    if (e.kind() == Kind::Number || e.kind() == Kind::Symbol || e.kind() == Kind::Constant) return e;
    check_exponents_fit(e);
    if (!needs_expansion(e)) return e;
    ExprSet gens;
    collect_gens(e, Mode::Laurent, gens);
    // Many generators: FLINT's dense exponent vectors cost a field per generator in every term (kilobytes per term
    // over thousands of atoms); term streams store each term's own atoms only. Measured crossover (open-items plan,
    // A2/A5; tests/benchmarks/b10_terms.py): from 128 generators streams use 2.6x to 65x less memory at 0.7x to 1.4x
    // the time; below it the dense kernels are faster. A term budget keeps the estimating dense path.
    if (gens.size() >= kStreamGenerators && budget.max_terms < 0) return stream::stream_expand(e);
    // Large sums: chunks of terms expand in parallel (expansion distributes over sums).
    if (Expr r = map_sum_parallel(e, [&](const Expr& part) { return expand(part, budget); }, 64)) return r;
    Expander x(e.ctx(), gens, budget);
    return x.run(e);
}

}  // namespace wolfsymb
