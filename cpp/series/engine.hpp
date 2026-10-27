// Internal: the lazy series engine (coefficient rings, nodes, Engine) shared by the driver
// (series.cpp) and the special-function rules (rules.cpp). Not a public header.
// Lazy series engine.
//
// Every subexpression becomes a node that computes its coefficients on demand
// (`ensure(N)`: all indices < N). Index k stands for t^(k/den) with
// t = x - a, or t = 1/x at infinity. Algebraic operations use online
// recurrences, so asking for more terms only computes the new ones, and a
// cancellation (a node whose leading terms vanish) simply makes its parent
// pull further coefficients from the children.
//
// Coefficients live in one of two rings: exact numbers in Q(i) (fast), or
// expressions (parameters, constants such as log 2 or zeta(3), and a symbol L
// standing for log t). A computation starts with numbers and is restarted with
// expressions as soon as a symbolic coefficient appears. Fractional exponents
// (Puiseux series) restart it with a finer denominator `den`.
#pragma once

#include "core/deadline.hpp"
#include "series/internal.hpp"
#include "series/series.hpp"
#include "eta/eta.hpp"
#include "numeric/zero_test.hpp"
#include "io/lower.hpp"
#include "polylog/rules.hpp"
#include "series/fast.hpp"
#include <algorithm>
#include <flint/arith.h>
#include <flint/fmpq_poly.h>
#include <functional>
#include <memory>
#include <numeric>
#include "expr/ops.hpp"
#include "numeric/eval.hpp"
#include "poly/poly.hpp"
#include "poly/rational.hpp"

namespace wolfsymb::series_detail {


struct NeedSymbolic {};
struct NeedRamification {
    long den;
};

// ---------------------------------------------------------------- coefficient rings

class NumRing {
public:
    using T = Num;
    static constexpr bool symbolic = false;
    explicit NumRing(Context* c) : ctx(c) {}
    Context* ctx;
    T zero() const { return Num(0); }
    T one() const { return Num(1); }
    T from_num(const Num& v) const { return v; }
    T add(const T& a, const T& b) const { return a + b; }
    T sum(const std::vector<T>& v) const {
        T s = zero();
        for (auto& x : v) s = s + x;
        return s;
    }
    T sub(const T& a, const T& b) const { return a - b; }
    T mul(const T& a, const T& b) const { return a * b; }
    T neg(const T& a) const { return -a; }
    T scale(const T& a, const Num& q) const { return a * q; }
    T div(const T& a, const T& b) const { return a / b; }
    bool is_zero(const T& a) const { return a.is_zero(); }
    bool is_obviously_zero(const T& a) const { return a.is_zero(); }
    T from_expr(const Expr& e) const {
        if (!is_number(e)) throw NeedSymbolic{};
        return num_of(e);
    }
    Expr to_expr(const T& a) const { return number(ctx, a); }
    T log_t() const { throw NeedSymbolic{}; }
};

// Zero test for a coefficient that together() calls nonzero but whose constant atoms
// (log 6 - log 2 - log 3, zeta(2) - pi^2/6, sqrt(17) - 4/cos(atan(1/4))) may still cancel (audit A2).
// True when an explicit imaginary number occurs (numbers, product and sum coefficients).
inline bool has_imaginary(const Expr& e) {
    for (const Expr& n : postorder(e)) {
        if (is_number(n) && !num_of(n).is_real()) return true;
        if (n.kind() == Kind::Mul && !as<MulNode>(n).coeff.is_real()) return true;
        if (n.kind() == Kind::Add) {
            auto& a = as<AddNode>(n);
            if (!a.constant.is_real()) return true;
            for (auto& c : a.coeffs)
                if (!c.is_real()) return true;
        }
    }
    return false;
}

inline bool has_closed_atoms(const Expr& a) {
    for (const Expr& n : postorder(a)) {
        if (n.kind() == Kind::Constant) return true;
        if ((n.kind() == Kind::Call || (n.kind() == Kind::Pow && !is_integer_number(as<PowNode>(n).exp))) &&
            free_symbols(n).empty())
            return true;
    }
    return false;
}

inline bool special_zero(const Expr& a) {
    if (!has_closed_atoms(a)) return false;
    std::optional<bool> z = constant_is_zero(a);
    if (!z) throw UnsupportedDomainError("series: cannot decide whether the coefficient " + print_text(a, "surface") + " is zero");
    return *z;
}

class ExprRing {
public:
    using T = Expr;
    static constexpr bool symbolic = true;
    ExprRing(Context* c, Expr logt) : ctx(c), L(std::move(logt)) {}
    Context* ctx;
    Expr L;  // the symbol standing for log t
    T zero() const { return ctx->zero(); }
    T one() const { return ctx->one(); }
    T from_num(const Num& v) const { return number(ctx, v); }
    T norm(const Expr& e) const { return is_number(e) ? e : expand(e); }
    T add(const T& a, const T& b) const {
        if (is_number(a) && is_number(b)) return number(ctx, num_of(a) + num_of(b));
        return norm(wolfsymb::add(a, b));
    }
    // One n-ary sum and one expansion: pairwise add() re-expands the growing sum each time.
    T sum(const std::vector<T>& v) const {
        if (v.empty()) return zero();
        if (v.size() == 1) return v[0];
        return norm(wolfsymb::add(ctx, v));
    }
    T sub(const T& a, const T& b) const {
        if (is_number(a) && is_number(b)) return number(ctx, num_of(a) - num_of(b));
        return norm(wolfsymb::sub(a, b));
    }
    T mul(const T& a, const T& b) const {
        if (is_number(a) && is_number(b)) return number(ctx, num_of(a) * num_of(b));
        if (wolfsymb::is_zero(a) || wolfsymb::is_zero(b)) return ctx->zero();
        return norm(wolfsymb::mul(a, b));
    }
    T neg(const T& a) const { return scale(a, Num(-1)); }
    T scale(const T& a, const Num& q) const {
        if (is_number(a)) return number(ctx, num_of(a) * q);
        return norm(wolfsymb::scale(q, a));
    }
    T div(const T& a, const T& b) const {
        if (is_number(b)) return scale(a, Num(1) / num_of(b));
        return norm(wolfsymb::mul(a, pow(b, ctx->minus_one())));
    }
    bool is_obviously_zero(const T& a) const { return wolfsymb::is_zero(a); }
    // Exact zero test: expanded form for polynomial coefficients, the
    // canonical rational form when denominators are present.
    bool is_zero(const T& a) const {
        if (is_number(a)) return num_of(a).is_zero();
        if (is_rational_in_symbols(a) && !has_negative_power(a)) return false;  // expanded and nonzero
        if (wolfsymb::is_zero(together(a))) return true;
        return special_zero(a);
    }
    T from_expr(const Expr& e) const { return norm(e); }
    Expr to_expr(const T& a) const { return a; }
    T log_t() const { return L; }

private:
    static bool has_negative_power(const Expr& e) {
        for (const Expr& n : postorder(e))
            if (n.kind() == Kind::Pow && is_number(as<PowNode>(n).exp) && num_of(as<PowNode>(n).exp).is_negative_real())
                return true;
        return false;
    }
};


// Rational functions of the input's atoms (parameters, constants, log t) as
// FLINT polynomials: coefficient arithmetic without building expressions.
// Values are immutable and shared; a null pointer is zero. An atom that is
// not among the input's (for example cos(a) from an expansion at a, or
// zeta(3) from Gamma) throws NeedExprRing, and the driver falls back to
// ExprRing.
struct NeedExprRing {};

class RFRing {
public:
    using RF = poly_detail::RF;
    using T = std::shared_ptr<const RF>;
    static constexpr bool symbolic = true;
    RFRing(Context* c, Expr logt, ExprSet atoms) : ctx(c), L(std::move(logt)) {
        for (const Expr& a : atoms)
            if (has_closed_atoms(a)) special_ = true;
        atoms.insert(L);
        space_ = std::make_shared<poly_detail::Space>(c, atoms);
        conv_ = std::make_shared<poly_detail::RationalConverter>(*space_);
    }
    Context* ctx;
    Expr L;
    bool special_ = false;  // the atoms include constants that together() cannot relate

    T zero() const { return nullptr; }
    T one() const { return make(RF{space_->one(), space_->one()}); }
    T from_num(const Num& v) const {
        if (v.is_zero()) return nullptr;
        return make(RF{space_->constant(v), space_->one()});
    }
    T add(const T& a, const T& b) const {
        if (!a) return b;
        if (!b) return a;
        return wrap(conv_->add(*a, *b));
    }
    T sum(const std::vector<T>& v) const {
        T s = zero();
        for (auto& x : v) s = add(s, x);
        return s;
    }
    T sub(const T& a, const T& b) const { return add(a, neg(b)); }
    T mul(const T& a, const T& b) const {
        if (!a || !b) return nullptr;
        return wrap(conv_->times(*a, *b));
    }
    T neg(const T& a) const {
        if (!a) return nullptr;
        return make(RF{a->n.neg(), a->d});
    }
    T scale(const T& a, const Num& q) const {
        if (!a || q.is_zero()) return nullptr;
        if (q.is_real()) {
            MP n = a->n;
            fmpq_mpoly_scalar_mul_fmpq(n.get(), n.get(), q.re(), space_->ctx());
            return make(RF{std::move(n), a->d});
        }
        return wrap(conv_->times(*a, RF{space_->constant(q), space_->one()}));
    }
    T div(const T& a, const T& b) const {
        if (!b) throw DivisionByZeroError("series: division by a zero coefficient");
        if (!a) return nullptr;
        return wrap(conv_->times(*a, conv_->power(*b, -1)));
    }
    bool is_zero(const T& a) const { return !a || (special_ && special_zero(to_expr(a))); }
    bool is_obviously_zero(const T& a) const { return !a; }
    T from_expr(const Expr& e) const {
        if (is_number(e)) return from_num(num_of(e));
        ExprSet gs;
        poly_detail::collect_gens(e, poly_detail::Mode::Rational, gs);
        for (const Expr& g : gs)
            if (!space_->has(g)) throw NeedExprRing{};
        return wrap(conv_->canonicalize(conv_->convert(e)));
    }
    Expr to_expr(const T& a) const {
        if (!a) return ctx->zero();
        Expr n = space_->to_expr(a->n);
        if (a->d.is_one()) return n;
        return wolfsymb::mul(n, pow(space_->to_expr(a->d), ctx->minus_one()));
    }
    T log_t() const { return make(RF{space_->gen(space_->index(L)), space_->one()}); }

private:
    using MP = poly_detail::MP;
    static T make(RF r) { return std::make_shared<const RF>(std::move(r)); }
    static T wrap(RF r) { return r.n.is_zero() ? nullptr : make(std::move(r)); }
    std::shared_ptr<poly_detail::Space> space_;
    std::shared_ptr<poly_detail::RationalConverter> conv_;
};

// Products and powers of prefactors: exponents of exp() are expanded so
// that exp(u log u) / exp(u log u - u) becomes exp(u).
inline thread_local int g_series_side = 1;


inline Expr combine_prefactors(const Expr& p) {
    auto fix = [](const Expr& f) -> Expr {
        auto [b, k] = split_power(f);
        if (f.kind() == Kind::Call && as<CallNode>(f).head->builtin == Builtin::Exp)
            return call(as<CallNode>(f).head, {expand(as<CallNode>(f).args[0])}, f.ctx());
        if (f.kind() == Kind::Pow && as<PowNode>(f).base.kind() == Kind::Call &&
            as<CallNode>(as<PowNode>(f).base).head->builtin == Builtin::Exp)
            return call(as<CallNode>(as<PowNode>(f).base).head,
                        {expand(mul(as<PowNode>(f).exp, as<CallNode>(as<PowNode>(f).base).args[0]))}, f.ctx());
        (void)b;
        (void)k;
        return f;
    };
    if (p.kind() == Kind::Mul) {
        std::vector<Expr> fs{number(p.ctx(), as<MulNode>(p).coeff)};
        for (const Expr& f : as<MulNode>(p).factors) fs.push_back(fix(f));
        return mul(p.ctx(), fs);
    }
    return fix(p);
}

// ---------------------------------------------------------------- engine and nodes

template <class R>
class Engine;

template <class R>
class Node {
public:
    using T = typename R::T;
    explicit Node(Engine<R>& e);
    virtual ~Node() = default;

    long lo = 0;        // every index below lo is zero (a lower bound, raised by trim)
    std::vector<T> c;   // coefficients of indices base(), base()+1, ...
    Expr pre;           // non-analytic prefactor (1 if none)

    // Storage is anchored at the initial lower bound: recurrence nodes index
    // their own history by position, so it never moves.
    long base() const {
        if (base_ == kUnset) base_ = lo;
        return base_;
    }
    long hi() const { return base() + (long)c.size(); }
    void ensure(long N) {
        if (N > hi()) {
            check_deadline();
            compute(N);
        }
    }
    T at(long k);
    long valuation();   // first index with a nonzero coefficient (bounded search)
    void trim(long k) {
        if (k > lo) lo = k;
    }

protected:
    virtual void compute(long N) = 0;
    Engine<R>& E;

private:
    static constexpr long kUnset = -(1L << 62);
    mutable long base_ = kUnset;
};

template <class R>
class Engine {
public:
    using T = typename R::T;
    using NodeP = Node<R>*;

    Engine(Context* ctx, R& r, Expr var, Expr point, bool inf, long den, long target)
        : ctx(ctx), r(r), var(std::move(var)), point(std::move(point)), inf(inf), den(den), target(target) {}

    Context* ctx;
    R& r;
    Expr var, point;
    bool inf;
    long den;
    long target;

    long search_limit(long from) const { return std::max(from, target) + 400 * den + 64; }

    template <class N, class... A>
    N* make(A&&... args) {
        auto p = std::make_unique<N>(*this, std::forward<A>(args)...);
        N* raw = p.get();
        pool_.push_back(std::move(p));
        return raw;
    }

    Expr t_expr() const {
        if (inf) return pow(var, ctx->minus_one());
        return is_zero(point) ? var : sub(var, point);
    }
    // t^(k/den) in terms of x.
    Expr t_power(long k) const {
        if (inf) return pow(var, number(ctx, Num(-k, (unsigned long)den)));
        return pow(t_expr(), number(ctx, Num(k, (unsigned long)den)));
    }
    Expr t_power_q(const Expr& q) const {  // t^q for an arbitrary exponent q
        if (inf) return pow(var, neg(q));
        return pow(t_expr(), q);
    }
    // Side of approach at a finite point: -1 means x < point, where L stands for log(point - x).
    int side = g_series_side;
    bool left() const { return !inf && side < 0; }
    Expr log_t() const {  // log t (log(point - x) on the left side) as an expression in the variable
        if (left()) return call(ctx->builtin(Builtin::Log), {sub(point, var)}, ctx);
        Expr lx = call(ctx->builtin(Builtin::Log), {inf || is_zero(point) ? var : sub(var, point)}, ctx);
        return inf ? neg(lx) : lx;
    }
    // Side of the negative real axis (the cut of log and of non-integer powers) on which a node
    // with a negative real effective leading coefficient approaches it: +1 on or above (the
    // principal value), -1 below. Decided by the first coefficient with a nonzero imaginary part,
    // a = |t|^va (lead + c_k s^k |t|^(k-va) + ...) with s the sign of t (audit A1); a symbolic
    // imaginary part is undecidable. Coefficients without an explicit i count as real.
    int cut_side(Node<R>* a, long va) {
        if (den != 1) return 1;
        int sgn_t = left() ? -1 : 1;
        for (long k = va + 1; k <= va + 40; ++k) {
            Expr c = r.to_expr(a->at(k));
            if (wolfsymb::is_zero(c)) continue;
            if (!is_number(c)) {
                if (has_imaginary(c))
                    throw UnsupportedDomainError("series: the side of the branch cut depends on the sign of the imaginary part of " +
                                                 print_text(c, "surface"));
                continue;
            }
            const Num& v = num_of(c);
            if (v.is_real()) continue;
            int im = fmpq_sgn(v.im());
            if (sgn_t < 0 && (k % 2)) im = -im;
            return im > 0 ? 1 : -1;
        }
        return 1;
    }
    // e^(i pi q): the phase of (x - a)^q = (a - x)^q e^(i pi q) for x < a.
    Expr half_turn(const Num& q) const {
        if (q.is_integer()) return q.get_si() % 2 ? ctx->minus_one() : ctx->one();
        return call(ctx->builtin(Builtin::Exp), {mul(ctx, {imaginary_unit(ctx), wolfsymb::constant(ctx, ConstantId::Pi), number(ctx, q)})}, ctx);
    }
    // True when the node has terms of negative index (it tends to infinity).
    bool infinite(Node<R>* a) {
        if (a->pre != ctx->one()) return false;
        a->ensure(1);
        for (long k = a->lo; k < 0; ++k)
            if (!r.is_zero(a->at(k))) return true;
        return false;
    }

    bool depends(const Expr& e) {
        auto it = dep_.find(e);
        if (it != dep_.end()) return it->second;
        bool d = e == var;
        if (!d)
            for (auto& k : children(e))
                if (depends(k)) { d = true; break; }
        dep_.emplace(e, d);
        return d;
    }

    NodeP build(const Expr& e);
    NodeP constant(const T& v);
    NodeP add_const(NodeP a, const T& k);
    NodeP scaled(NodeP a, const T& k);
    NodeP times(NodeP a, NodeP b);
    NodeP inverse(NodeP a);
    NodeP power(NodeP a, const Expr& alpha);
    NodeP exp_of(NodeP a);
    NodeP log_of(NodeP a);
    NodeP gamma_of(NodeP a);
    NodeP compose(NodeP a, std::function<Expr(long)> coeff);
    NodeP derivative(NodeP a);
    NodeP integral(NodeP g, const T& constant);

    // True when the constant term contains log t (only in the expression ring).
    bool log_singular_constant(NodeP a) {
        if constexpr (R::symbolic) {
            if (a->pre != ctx->one()) return false;
            a->ensure(1);
            return depends_on(r.to_expr(a->at(0)), r.L);
        }
        return false;
    }

    // Constant term of a node with no negative indices (error otherwise).
    T regular_constant(NodeP a, const char* what) {
        if (a->pre != ctx->one()) throw UnsupportedDomainError(std::string("series: ") + what + " of a non-analytic factor");
        a->ensure(1);
        for (long k = a->lo; k < 0; ++k)
            if (!r.is_zero(a->at(k)))
                throw UnsupportedDomainError(std::string("series: ") + what +
                                             " has an essential singularity at the expansion point");
        return a->at(0);
    }

private:
    NodeP build_call(const Expr& e);
    NodeP build_c6(const Expr& e);  // rules_c6.cpp: polylogarithms, inverse hyperbolics at infinity, LogGamma; nullptr = not handled
    std::vector<std::unique_ptr<Node<R>>> pool_;
    ExprMap<NodeP> memo_;
    ExprMap<bool> dep_;
};

template <class R>
Node<R>::Node(Engine<R>& e) : pre(e.ctx->one()), E(e) {}

template <class R>
typename Node<R>::T Node<R>::at(long k) {
    if (k < lo) return E.r.zero();
    ensure(k + 1);
    return c[k - base()];
}

template <class R>
long Node<R>::valuation() {
    long k = lo, step = 4;
    long limit = E.search_limit(lo);
    while (true) {
        if (k >= limit)
            throw UnsupportedDomainError(
                "series: no nonzero term found (the expression may vanish identically, or cancel to very high order)");
        ensure(std::min(limit, k + step));
        for (; k < hi(); ++k)
            if (!E.r.is_zero(c[k - base()])) {
                trim(k);
                return k;
            }
        step *= 2;
    }
}

// Fixed coefficients (constants, the variable x).
template <class R>
class SparseNode : public Node<R> {
public:
    using T = typename R::T;
    SparseNode(Engine<R>& e, std::vector<std::pair<long, T>> terms) : Node<R>(e), terms_(std::move(terms)) {
        this->lo = 0;
        for (auto& t : terms_) this->lo = std::min(this->lo, t.first);
    }

protected:
    void compute(long N) override {
        while (this->hi() < N) {
            long idx = this->hi();
            T v = this->E.r.zero();
            for (auto& t : terms_)
                if (t.first == idx) v = t.second;
            this->c.push_back(v);
        }
    }

private:
    std::vector<std::pair<long, T>> terms_;
};

template <class R>
class SumNode : public Node<R> {
public:
    using T = typename R::T;
    SumNode(Engine<R>& e, std::vector<std::pair<Node<R>*, T>> parts, T constant)
        : Node<R>(e), parts_(std::move(parts)), constant_(std::move(constant)) {
        long lo = this->E.r.is_obviously_zero(constant_) ? (1L << 40) : 0;
        bool first = true;
        for (auto& [n, k] : parts_) {
            lo = std::min(lo, n->lo);
            if (first) this->pre = n->pre;
            else if (n->pre != this->pre)
                throw MixedPrefactorError("series: sum of terms with different non-analytic factors");
            first = false;
        }
        if (!this->E.r.is_obviously_zero(constant_) && this->pre != this->E.ctx->one())
            throw MixedPrefactorError("series: sum of terms with different non-analytic factors");
        this->lo = lo == (1L << 40) ? 0 : lo;
    }

protected:
    void compute(long N) override {
        for (auto& [n, k] : parts_) n->ensure(N);
        auto& r = this->E.r;
        while (this->hi() < N) {
            long idx = this->hi();
            std::vector<T> terms;
            if (idx == 0 && !r.is_obviously_zero(constant_)) terms.push_back(constant_);
            for (auto& [n, k] : parts_) {
                T v = n->at(idx);
                if (!r.is_obviously_zero(v)) terms.push_back(r.mul(k, v));
            }
            this->c.push_back(r.sum(terms));
        }
    }

private:
    std::vector<std::pair<Node<R>*, T>> parts_;
    T constant_;
};

template <class R>
class ProductNode : public Node<R> {
public:
    using T = typename R::T;
    ProductNode(Engine<R>& e, Node<R>* a, Node<R>* b) : Node<R>(e), a_(a), b_(b) {
        this->lo = a->lo + b->lo;
        this->pre = combine_prefactors(mul(a->pre, b->pre));
    }

protected:
    void compute(long N) override {
        auto& r = this->E.r;
        long alo = a_->lo, blo = b_->lo;
        a_->ensure(N - blo);
        b_->ensure(N - alo);
        while (this->hi() < N) {
            long idx = this->hi();
            std::vector<T> terms;
            for (long i = alo; i <= idx - blo; ++i) {
                T x = a_->at(i);
                if (r.is_obviously_zero(x)) continue;
                T y = b_->at(idx - i);
                if (r.is_obviously_zero(y)) continue;
                terms.push_back(r.mul(x, y));
            }
            this->c.push_back(r.sum(terms));
        }
    }

private:
    Node<R>* a_;
    Node<R>* b_;
};

template <class R>
class InvNode : public Node<R> {
public:
    using T = typename R::T;
    InvNode(Engine<R>& e, Node<R>* a) : Node<R>(e), a_(a) {
        va_ = a->valuation();
        inv0_ = e.r.div(e.r.one(), a->at(va_));
        this->lo = -va_;
        this->pre = combine_prefactors(pow(a->pre, e.ctx->minus_one()));
    }

protected:
    void compute(long N) override {
        auto& r = this->E.r;
        while (this->hi() < N) {
            long n = (long)this->c.size();
            if (n == 0) { this->c.push_back(inv0_); continue; }
            T s = r.zero();
            for (long i = 1; i <= n; ++i) {
                T x = a_->at(va_ + i);
                if (r.is_obviously_zero(x)) continue;
                s = r.add(s, r.mul(x, this->c[n - i]));
            }
            this->c.push_back(r.neg(r.mul(inv0_, s)));
        }
    }

private:
    Node<R>* a_;
    long va_ = 0;
    T inv0_;
};

// a^alpha = a0^alpha t^(va*alpha) (1 + h)^alpha with the recurrence
// g_n = (1/n) sum_{k=1..n} ((alpha + 1) k - n) h_k g_{n-k}.
template <class R>
class PowerNode : public Node<R> {
public:
    using T = typename R::T;
    PowerNode(Engine<R>& e, Node<R>* a, const Expr& alpha) : Node<R>(e), a_(a) {
        auto& r = e.r;
        va_ = a->valuation();
        T a0 = a->at(va_);
        if (is_number(alpha) && num_of(alpha).is_real()) {
            Num idx = Num(va_) * num_of(alpha);
            if (!idx.is_integer()) {
                // t^(va alpha / den) needs a finer exponent denominator.
                const fmpz* d = fmpq_denref(idx.re());
                throw NeedRamification{e.den * (long)fmpz_get_si(d)};
            }
            this->lo = idx.get_si();
        } else {
            this->lo = 0;
            Expr qa = mul(number(e.ctx, Num(va_, (unsigned long)e.den)), alpha);
            if (va_ != 0) this->pre = e.left() ? pow(sub(e.point, e.var), qa) : e.t_power_q(qa);
        }
        Expr lead = r.to_expr(a0);
        // A non-integer power of a negative real lead approached from below: e^(-2 pi i alpha) times the principal value.
        Expr below_phase = e.ctx->one();
        {
            Expr le = (va_ != 0 && e.left()) ? mul(lead, e.half_turn(Num(va_, (unsigned long)e.den))) : lead;
            bool integer_alpha = is_integer_number(alpha);
            if (!integer_alpha && is_number(le) && num_of(le).is_negative_real() && e.cut_side(a, va_) < 0)
                below_phase = call(e.ctx->builtin(Builtin::Exp),
                                   {mul(e.ctx, {integer(e.ctx, -2), imaginary_unit(e.ctx), wolfsymb::constant(e.ctx, ConstantId::Pi), alpha})}, e.ctx);
        }
        if (va_ != 0 && e.left()) {
            // (a0 t^q)^alpha with t^q = (a - x)^q e^(i pi q) for x < a; a numeric alpha keeps the
            // powers of t = x - a, so (a - x)^(q alpha) = t^(q alpha) e^(-i pi q alpha) adds a phase.
            Num q(va_, (unsigned long)e.den);
            Expr l = pow(mul(lead, e.half_turn(q)), alpha);
            if (is_number(alpha) && num_of(alpha).is_real()) l = mul(l, e.half_turn(-(q * num_of(alpha))));
            lead_ = r.from_expr(mul(l, below_phase));
        } else {
            lead_ = r.from_expr(mul(pow(lead, alpha), below_phase));
        }
        inv_a0_ = r.div(r.one(), a0);
        alpha1_ = r.add(r.from_expr(alpha), r.one());
        if (a->pre != e.ctx->one()) this->pre = mul(this->pre, pow(a->pre, alpha));
        g_.push_back(r.one());
    }

protected:
    void compute(long N) override {
        auto& r = this->E.r;
        while (this->hi() < N) {
            long n = (long)this->c.size();
            if (n > 0) {
                while ((long)h_.size() < n + 1) h_.push_back(r.mul(a_->at(va_ + (long)h_.size()), inv_a0_));
                T s = r.zero();
                for (long k = 1; k <= n; ++k) {
                    if (r.is_obviously_zero(h_[k])) continue;
                    T w = r.sub(r.scale(alpha1_, Num(k)), r.from_num(Num(n)));
                    s = r.add(s, r.mul(r.mul(w, h_[k]), g_[n - k]));
                }
                g_.push_back(r.scale(s, Num(1, (unsigned long)n)));
            }
            this->c.push_back(r.mul(lead_, g_[n]));
        }
    }

private:
    Node<R>* a_;
    long va_ = 0;
    T lead_, inv_a0_, alpha1_;
    std::vector<T> g_, h_{typename R::T()};
};

// exp(a): a principal part becomes the prefactor exp(P), log t in the
// constant term becomes a power of t, and g_n = (1/n) sum k a_k g_{n-k}.
template <class R>
class ExpNode : public Node<R> {
public:
    using T = typename R::T;
    ExpNode(Engine<R>& e, Node<R>* a) : Node<R>(e), a_(a) {
        auto& r = e.r;
        if (a->pre != e.ctx->one()) throw UnsupportedDomainError("series: exp of a non-analytic factor");
        a->ensure(1);
        std::vector<Expr> principal;
        for (long k = a->lo; k < 0; ++k) {
            T v = a->at(k);
            if (r.is_zero(v)) continue;
            Expr ve = r.to_expr(v);
            // log t in the principal part (Stirling's u log u) stays in the
            // non-analytic prefactor, written in the variable.
            if constexpr (R::symbolic)
                if (depends_on(ve, r.L)) ve = expand(substitute(ve, ExprMap<Expr>{{r.L, e.log_t()}}));
            principal.push_back(mul(ve, e.t_power(k)));
        }
        if (!principal.empty()) this->pre = call(e.ctx->builtin(Builtin::Exp), {add(e.ctx, principal)}, e.ctx);
        Expr c0 = r.to_expr(a->at(0));
        this->lo = 0;
        if constexpr (R::symbolic) {
            // exp(q log t + rest) = t^q exp(rest)
            Expr q = coeff(c0, r.L);
            if (!wolfsymb::is_zero(q)) {
                if (depends_on(q, r.L)) throw UnsupportedDomainError("series: exp of a power of log t");
                c0 = expand(sub(c0, mul(q, r.L)));
                // exp(q L) = (a - x)^q on the left side = t^q e^(-i pi q).
                if (e.left() && is_number(q) && num_of(q).is_real())
                    c0 = expand(sub(c0, mul(e.ctx, {q, imaginary_unit(e.ctx), wolfsymb::constant(e.ctx, ConstantId::Pi)})));
                if (is_number(q) && num_of(q).is_real()) {
                    Num idx = num_of(q) * Num(e.den);
                    if (!idx.is_integer()) throw NeedRamification{e.den * (long)fmpz_get_si(fmpq_denref(idx.re()))};
                    this->lo = idx.get_si();
                } else {
                    this->pre = mul(this->pre, e.left() ? pow(sub(e.point, e.var), q) : e.t_power_q(q));
                }
            }
            if (depends_on(c0, r.L))  // e.g. exp(log(t)^2) grows faster than any power
                throw UnsupportedDomainError("series: exp of a power of log t is not a power series");
        }
        lead_ = r.from_expr(call(e.ctx->builtin(Builtin::Exp), {c0}, e.ctx));
        g_.push_back(r.one());
    }

protected:
    void compute(long N) override {
        auto& r = this->E.r;
        while (this->hi() < N) {
            long n = (long)this->c.size();
            if (n > 0) {
                T s = r.zero();
                for (long k = 1; k <= n; ++k) {
                    T ak = a_->at(k);
                    if (r.is_obviously_zero(ak)) continue;
                    s = r.add(s, r.mul(r.scale(ak, Num(k)), g_[n - k]));
                }
                g_.push_back(r.scale(s, Num(1, (unsigned long)n)));
            }
            this->c.push_back(r.mul(lead_, g_[n]));
        }
    }

private:
    Node<R>* a_;
    T lead_;
    std::vector<T> g_;
};

// log(a) = (va/den) log t + log(a0) + log(1 + h),
// g_n = h_n - (1/n) sum_{k=1..n-1} k g_k h_{n-k}.
template <class R>
class LogNode : public Node<R> {
public:
    using T = typename R::T;
    LogNode(Engine<R>& e, Node<R>* a) : Node<R>(e), a_(a) {
        auto& r = e.r;
        va_ = a->valuation();
        T a0 = a->at(va_);
        inv_a0_ = r.div(r.one(), a0);
        Num q(va_, (unsigned long)e.den);
        // a ~ a0 t^q: log a = log(a0) + q log t; on the left side t^q = (a - x)^q e^(i pi q).
        Expr lead = r.to_expr(a0);
        if (va_ != 0 && e.left()) lead = mul(lead, e.half_turn(q));
        constant_ = r.from_expr(call(e.ctx->builtin(Builtin::Log), {lead}, e.ctx));
        // On the cut from below: log = log|lead| - i pi instead of the principal + i pi.
        if (is_number(lead) && num_of(lead).is_negative_real() && e.cut_side(a, va_) < 0)
            constant_ = r.sub(constant_, r.from_expr(mul(e.ctx, {integer(e.ctx, 2), imaginary_unit(e.ctx),
                                                                  wolfsymb::constant(e.ctx, ConstantId::Pi)})));
        if (va_ != 0) constant_ = r.add(constant_, r.scale(r.log_t(), q));
        if (a->pre != e.ctx->one()) constant_ = r.add(constant_, log_of_prefactor(a->pre));
        this->lo = 0;
    }

protected:
    void compute(long N) override {
        auto& r = this->E.r;
        while (this->hi() < N) {
            long n = (long)this->c.size();
            if (n == 0) { this->c.push_back(constant_); continue; }
            while ((long)h_.size() < n + 1) h_.push_back(r.mul(a_->at(va_ + (long)h_.size()), inv_a0_));
            T s = r.zero();
            for (long k = 1; k < n; ++k) {
                if (r.is_obviously_zero(this->c[k]) || r.is_obviously_zero(h_[n - k])) continue;
                s = r.add(s, r.mul(r.scale(this->c[k], Num(k)), h_[n - k]));
            }
            this->c.push_back(r.sub(h_[n], r.scale(s, Num(1, (unsigned long)n))));
        }
    }

private:
    // log of x^b or t^b prefactors: b log x = -b log t at infinity, b log t at a finite point.
    T log_of_prefactor(const Expr& p) {
        auto& E = this->E;
        auto& r = E.r;
        if (p.kind() == Kind::Pow) {
            const Expr& base = as<PowNode>(p).base;
            const Expr& b = as<PowNode>(p).exp;
            if (E.inf && base == E.var) return r.mul(r.neg(r.from_expr(b)), r.log_t());
            if (!E.inf && base == E.t_expr()) {
                T lt = r.mul(r.from_expr(b), r.log_t());  // log(t^b) = b L (+ i pi b on the left side)
                if (E.left()) lt = r.add(lt, r.from_expr(mul(E.ctx, {b, imaginary_unit(E.ctx), wolfsymb::constant(E.ctx, ConstantId::Pi)})));
                return lt;
            }
        }
        throw UnsupportedDomainError("series: log of this non-analytic factor is not supported");
    }

    Node<R>* a_;
    long va_ = 0;
    T inv_a0_, constant_;
    std::vector<T> h_{typename R::T()};
};

enum class TrigKind { Sin, Cos, Sinh, Cosh };

// S = sin(h), C = cos(h) (or sinh, cosh) by S' = C h', C' = -/+ S h'.
template <class R>
class TrigNode : public Node<R> {
public:
    using T = typename R::T;
    TrigNode(Engine<R>& e, Node<R>* a, TrigKind kind) : Node<R>(e), a_(a), kind_(kind) {
        auto& r = e.r;
        T c0 = e.regular_constant(a, "a trigonometric function");
        Expr ce = r.to_expr(c0);
        bool hyp = kind == TrigKind::Sinh || kind == TrigKind::Cosh;
        s0_ = r.from_expr(call(e.ctx->builtin(hyp ? Builtin::Sinh : Builtin::Sin), {ce}, e.ctx));
        c0_ = r.from_expr(call(e.ctx->builtin(hyp ? Builtin::Cosh : Builtin::Cos), {ce}, e.ctx));
        S_.push_back(r.zero());
        C_.push_back(r.one());
        this->lo = 0;
    }

protected:
    void compute(long N) override {
        auto& r = this->E.r;
        bool hyp = kind_ == TrigKind::Sinh || kind_ == TrigKind::Cosh;
        while (this->hi() < N) {
            long n = (long)this->c.size();
            if (n > 0) {
                T s = r.zero(), cc = r.zero();
                for (long k = 1; k <= n; ++k) {
                    T hk = a_->at(k);
                    if (r.is_obviously_zero(hk)) continue;
                    T khk = r.scale(hk, Num(k));
                    s = r.add(s, r.mul(khk, C_[n - k]));
                    cc = r.add(cc, r.mul(khk, S_[n - k]));
                }
                S_.push_back(r.scale(s, Num(1, (unsigned long)n)));
                C_.push_back(r.scale(cc, Num(hyp ? 1 : -1, (unsigned long)n)));
            }
            T v;
            switch (kind_) {
                case TrigKind::Sin: case TrigKind::Sinh: v = r.add(r.mul(s0_, C_[n]), r.mul(c0_, S_[n])); break;
                case TrigKind::Cos: v = r.sub(r.mul(c0_, C_[n]), r.mul(s0_, S_[n])); break;
                case TrigKind::Cosh: v = r.add(r.mul(c0_, C_[n]), r.mul(s0_, S_[n])); break;
            }
            this->c.push_back(v);
        }
    }

private:
    Node<R>* a_;
    TrigKind kind_;
    T s0_, c0_;
    std::vector<T> S_, C_;
};

// Formal derivative d/ds (s = t^(1/den)); identities such as
// atan(a) = atan(a0) + int a'/(1 + a^2) hold for any derivation.
template <class R>
class DerivNode : public Node<R> {
public:
    DerivNode(Engine<R>& e, Node<R>* a) : Node<R>(e), a_(a) { this->lo = a->lo - 1; }

protected:
    void compute(long N) override {
        auto& r = this->E.r;
        while (this->hi() < N) {
            long idx = this->hi();
            this->c.push_back(r.scale(a_->at(idx + 1), Num(idx + 1)));
        }
    }

private:
    Node<R>* a_;
};

template <class R>
class IntegralNode : public Node<R> {
public:
    using T = typename R::T;
    IntegralNode(Engine<R>& e, Node<R>* g, T constant) : Node<R>(e), g_(g), constant_(std::move(constant)) {
        this->lo = std::min(0L, g->lo + 1);
    }

protected:
    void compute(long N) override {
        auto& r = this->E.r;
        while (this->hi() < N) {
            long idx = this->hi();
            if (idx == 0) {
                if (!r.is_zero(g_->at(-1))) throw UnsupportedDomainError("series: the integral produces a logarithm");
                this->c.push_back(constant_);
            } else {
                this->c.push_back(r.scale(g_->at(idx - 1), Num(1, 1) / Num(idx)));
            }
        }
    }

private:
    Node<R>* g_;
    T constant_;
};

// F(a) = sum_k f_k (a - a0)^k for a function known through its Taylor
// coefficients at a0 (user functions, zeta, polygamma, log Gamma).
template <class R>
class ComposeNode : public Node<R> {
public:
    using T = typename R::T;
    ComposeNode(Engine<R>& e, Node<R>* a, std::function<Expr(long)> coeff) : Node<R>(e), coeff_(std::move(coeff)) {
        auto& r = e.r;
        T a0 = e.regular_constant(a, "a function");
        h_ = e.add_const(a, r.neg(a0));
        powers_.push_back(nullptr);
        powers_.push_back(h_);
        vh_ = -1;
        this->lo = 0;
    }

protected:
    void compute(long N) override {
        auto& r = this->E.r;
        if (vh_ < 0) vh_ = h_->valuation();
        while (this->hi() < N) {
            long idx = this->hi();
            T s = idx == 0 ? f(0) : r.zero();
            for (long k = 1; k * vh_ <= idx; ++k) {
                T fk = f(k);
                if (r.is_obviously_zero(fk)) continue;
                while ((long)powers_.size() <= k) powers_.push_back(this->E.times(powers_.back(), h_));
                T v = powers_[k]->at(idx);
                if (!r.is_obviously_zero(v)) s = r.add(s, r.mul(fk, v));
            }
            this->c.push_back(s);
        }
    }

private:
    T f(long k) {
        while ((long)fcache_.size() <= k) fcache_.push_back(this->E.r.from_expr(coeff_((long)fcache_.size())));
        return fcache_[k];
    }
    std::function<Expr(long)> coeff_;
    Node<R>* h_;
    long vh_;
    std::vector<Node<R>*> powers_;
    std::vector<T> fcache_;
};

// ---------------------------------------------------------------- special values

inline Num factorial(long n) {
    fmpz_t f;
    fmpz_init(f);
    fmpz_fac_ui(f, (ulong)n);
    Num r(f);
    fmpz_clear(f);
    return r;
}

// polygamma(m, a0), in closed form at positive integers:
// psi(n) = -gamma + H_{n-1}, psi^(m)(n) = (-1)^(m+1) m! (zeta(m+1) - H_{n-1}^(m+1)).
inline Expr polygamma_value(Context* ctx, long m, const Expr& a0) {
    if (is_integer_number(a0) && num_of(a0).fits_si() && num_of(a0).get_si() >= 1) {
        long n = num_of(a0).get_si();
        Num h(0);
        for (long j = 1; j < n; ++j) h += Num(1) / Num(j).pow_si(m + 1);
        if (m == 0) return add(neg(constant(ctx, ConstantId::EulerGamma)), number(ctx, h));
        Expr z = call(ctx->builtin(Builtin::Zeta), {integer(ctx, m + 1)}, ctx);
        Num sign = (m % 2 == 1) ? Num(1) : Num(-1);  // (-1)^(m+1)
        return scale(sign * factorial(m), sub(z, number(ctx, h)));
    }
    return call(ctx->builtin(Builtin::PolyGamma), {integer(ctx, m), a0}, ctx);
}

// ---------------------------------------------------------------- engine construction

template <class R>
typename Engine<R>::NodeP Engine<R>::constant(const T& v) {
    return make<SparseNode<R>>(std::vector<std::pair<long, T>>{{0, v}});
}

template <class R>
typename Engine<R>::NodeP Engine<R>::add_const(NodeP a, const T& k) {
    return make<SumNode<R>>(std::vector<std::pair<NodeP, T>>{{a, r.one()}}, k);
}

template <class R>
typename Engine<R>::NodeP Engine<R>::scaled(NodeP a, const T& k) {
    return make<SumNode<R>>(std::vector<std::pair<NodeP, T>>{{a, k}}, r.zero());
}

template <class R>
typename Engine<R>::NodeP Engine<R>::times(NodeP a, NodeP b) { return make<ProductNode<R>>(a, b); }

template <class R>
typename Engine<R>::NodeP Engine<R>::inverse(NodeP a) { return make<InvNode<R>>(a); }

template <class R>
typename Engine<R>::NodeP Engine<R>::power(NodeP a, const Expr& alpha) {
    if (is_one(alpha)) return a;
    return make<PowerNode<R>>(a, alpha);
}

template <class R>
typename Engine<R>::NodeP Engine<R>::exp_of(NodeP a) { return make<ExpNode<R>>(a); }

template <class R>
typename Engine<R>::NodeP Engine<R>::log_of(NodeP a) { return make<LogNode<R>>(a); }

template <class R>
typename Engine<R>::NodeP Engine<R>::compose(NodeP a, std::function<Expr(long)> coeff) {
    return make<ComposeNode<R>>(a, std::move(coeff));
}

template <class R>
typename Engine<R>::NodeP Engine<R>::derivative(NodeP a) {
    if (a->pre != ctx->one()) throw UnsupportedDomainError("series: derivative of a non-analytic factor");
    return make<DerivNode<R>>(a);
}

template <class R>
typename Engine<R>::NodeP Engine<R>::integral(NodeP g, const T& c0) { return make<IntegralNode<R>>(g, c0); }

// Gamma(a): log Gamma(a0 + h) = log Gamma(a0) + sum_k psi^(k-1)(a0) h^k / k!;
// at non-positive integers Gamma(a) = Gamma(a + m + 1) / prod_{j=0..m} (a + j).
// Coefficients of Stirling's series in w = 1/a: log Gamma(a) = (a - 1/2) log a
// - a + log(2 pi)/2 + sum_k B_2k / (2k (2k - 1)) w^(2k - 1).
inline Expr stirling_coeff(Context* c, long k) {
    if (k <= 0 || k % 2 == 0) return c->zero();
    long n = (k + 1) / 2;  // w^(2n - 1)
    fmpq_t b;
    fmpq_init(b);
    arith_bernoulli_number(b, (ulong)(2 * n));
    Num v = Num(b, Num(0).im()) / Num(2 * n * (2 * n - 1));
    fmpq_clear(b);
    return number(c, v);
}

template <class R>
typename Engine<R>::NodeP Engine<R>::gamma_of(NodeP a) {
    if (infinite(a)) {
        // Stirling: the divergent part becomes the prefactor through exp.
        NodeP w = inverse(a);
        Context* c = ctx;
        NodeP rest = compose(w, [c](long k) { return stirling_coeff(c, k); });
        NodeP la = times(add_const(a, r.from_num(Num(-1, 2))), log_of(a));
        Expr sqrt_2pi = pow(mul(integer(ctx, 2), wolfsymb::constant(ctx, ConstantId::Pi)), ctx->half());
        std::vector<std::pair<NodeP, T>> parts{{la, r.one()}, {a, r.neg(r.one())}, {rest, r.one()}};
        NodeP lg = make<SumNode<R>>(parts, r.zero());
        return scaled(exp_of(lg), r.from_expr(sqrt_2pi));
    }
    T a0t = regular_constant(a, "Gamma");
    Expr a0 = r.to_expr(a0t);
    if (is_integer_number(a0) && num_of(a0).fits_si() && num_of(a0).get_si() <= 0) {
        long m = -num_of(a0).get_si();
        NodeP shifted = add_const(a, r.from_num(Num(m + 1)));
        NodeP den_prod = a;
        for (long j = 1; j <= m; ++j) den_prod = times(den_prod, add_const(a, r.from_num(Num(j))));
        return times(gamma_of(shifted), inverse(den_prod));
    }
    Context* c = ctx;
    NodeP lg = compose(a, [c, a0](long k) -> Expr {
        if (k == 0) return c->zero();
        return mul(polygamma_value(c, k - 1, a0), number(c, Num(1) / factorial(k)));
    });
    Expr g0 = call(ctx->builtin(Builtin::Gamma), {a0}, ctx);
    return scaled(exp_of(lg), r.from_expr(g0));
}

template <class R>
typename Engine<R>::NodeP Engine<R>::build(const Expr& e) {
    auto it = memo_.find(e);
    if (it != memo_.end()) return it->second;
    NodeP n = nullptr;
    if (!depends(e)) {
        n = constant(r.from_expr(e));
    } else {
        switch (e.kind()) {
            case Kind::Symbol:
                if (inf) n = make<SparseNode<R>>(std::vector<std::pair<long, T>>{{-den, r.one()}});
                else n = make<SparseNode<R>>(std::vector<std::pair<long, T>>{{0, r.from_expr(point)}, {den, r.one()}});
                break;
            case Kind::Add: {
                auto& s = as<AddNode>(e);
                std::vector<std::pair<NodeP, T>> parts;
                for (size_t i = 0; i < s.terms.size(); ++i) parts.push_back({build(s.terms[i]), r.from_num(s.coeffs[i])});
                n = make<SumNode<R>>(parts, r.from_num(s.constant));
                break;
            }
            case Kind::Mul: {
                auto& m = as<MulNode>(e);
                // Independent factors are one constant; dependent ones are multiplied.
                std::vector<Expr> indep{number(ctx, m.coeff)};
                NodeP acc = nullptr;
                for (auto& f : m.factors) {
                    if (!depends(f)) { indep.push_back(f); continue; }
                    NodeP fn = build(f);
                    acc = acc ? times(acc, fn) : fn;
                }
                Expr k = mul(ctx, indep);
                n = is_one(k) ? acc : scaled(acc, r.from_expr(k));
                break;
            }
            case Kind::Pow: {
                auto& p = as<PowNode>(e);
                if (!depends(p.exp)) n = power(build(p.base), p.exp);
                else n = exp_of(build(mul(p.exp, call(ctx->builtin(Builtin::Log), {p.base}, ctx))));
                break;
            }
            case Kind::Call:
                n = build_call(e);
                break;
            default:
                throw UnsupportedDomainError("series: unsupported expression");
        }
    }
    memo_.emplace(e, n);
    return n;
}


}  // namespace wolfsymb::series_detail
