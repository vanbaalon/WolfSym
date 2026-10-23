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
#include "core/deadline.hpp"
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

namespace wolfsymb {

namespace {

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
bool has_imaginary(const Expr& e) {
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

bool has_closed_atoms(const Expr& a) {
    for (const Expr& n : postorder(a)) {
        if (n.kind() == Kind::Constant) return true;
        if ((n.kind() == Kind::Call || (n.kind() == Kind::Pow && !is_integer_number(as<PowNode>(n).exp))) &&
            free_symbols(n).empty())
            return true;
    }
    return false;
}

bool special_zero(const Expr& a) {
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
thread_local int g_series_side = 1;


Expr combine_prefactors(const Expr& p) {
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

Num factorial(long n) {
    fmpz_t f;
    fmpz_init(f);
    fmpz_fac_ui(f, (ulong)n);
    Num r(f);
    fmpz_clear(f);
    return r;
}

// polygamma(m, a0), in closed form at positive integers:
// psi(n) = -gamma + H_{n-1}, psi^(m)(n) = (-1)^(m+1) m! (zeta(m+1) - H_{n-1}^(m+1)).
Expr polygamma_value(Context* ctx, long m, const Expr& a0) {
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
Expr stirling_coeff(Context* c, long k) {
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

template <class R>
typename Engine<R>::NodeP Engine<R>::build_call(const Expr& e) {
    auto& cn = as<CallNode>(e);
    const Head* h = cn.head;
    auto B = [&](Builtin b) { return ctx->builtin(b); };
    if (h->builtin != Builtin::None && !h->is_derivative()) {
        switch (h->builtin) {
            case Builtin::Exp: {
                NodeP a = build(cn.args[0]);
                if (a->pre != ctx->one()) {
                    // exp of a non-analytic argument (exp(exp(1/x))): the
                    // whole function is the prefactor, times exactly 1.
                    NodeP one = constant(r.one());
                    one->pre = e;
                    return one;
                }
                return exp_of(a);
            }
            case Builtin::Log: return log_of(build(cn.args[0]));
            case Builtin::Sin: return make<TrigNode<R>>(build(cn.args[0]), TrigKind::Sin);
            case Builtin::Cos: return make<TrigNode<R>>(build(cn.args[0]), TrigKind::Cos);
            case Builtin::Sinh: case Builtin::Cosh: {
                NodeP a = build(cn.args[0]);
                if (log_singular_constant(a)) {
                    // sinh(log x) grows like a power of x: go through exp, which
                    // turns exp(q log t) into t^q.
                    T half = r.from_num(Num(1, 2));
                    T sign = r.from_num(Num(h->builtin == Builtin::Sinh ? -1 : 1, 2));
                    std::vector<std::pair<NodeP, T>> parts{{exp_of(a), half},
                                                           {exp_of(scaled(a, r.neg(r.one()))), sign}};
                    return make<SumNode<R>>(parts, r.zero());
                }
                return make<TrigNode<R>>(a, h->builtin == Builtin::Sinh ? TrigKind::Sinh : TrigKind::Cosh);
            }
            case Builtin::Tan: case Builtin::Tanh: {
                NodeP a = build(cn.args[0]);
                bool hyp = h->builtin == Builtin::Tanh;
                if (hyp && log_singular_constant(a)) {
                    // tanh(a) = (e^a - e^-a)/(e^a + e^-a)
                    NodeP ep = exp_of(a), em = exp_of(scaled(a, r.neg(r.one())));
                    NodeP num = make<SumNode<R>>(std::vector<std::pair<NodeP, T>>{{ep, r.one()}, {em, r.neg(r.one())}}, r.zero());
                    NodeP den = make<SumNode<R>>(std::vector<std::pair<NodeP, T>>{{ep, r.one()}, {em, r.one()}}, r.zero());
                    return times(num, inverse(den));
                }
                NodeP s = make<TrigNode<R>>(a, hyp ? TrigKind::Sinh : TrigKind::Sin);
                NodeP c = make<TrigNode<R>>(a, hyp ? TrigKind::Cosh : TrigKind::Cos);
                return times(s, inverse(c));
            }
            case Builtin::ATan: case Builtin::ATanh: case Builtin::ASin: case Builtin::ACos:
            case Builtin::ASinh: case Builtin::ACosh: {
                NodeP a = build(cn.args[0]);
                Builtin b = h->builtin;
                if (b == Builtin::ATan && a->pre == ctx->one()) {
                    // atan(a) = +-pi/2 - atan(1/a) when a is singular at the point.
                    long va = a->valuation();
                    if (va < 0) {
                        Expr lead = r.to_expr(a->at(va));
                        if (!is_number(lead) || !num_of(lead).is_real())
                            throw UnsupportedDomainError("series: atan of a singular argument with a non-real leading term");
                        Expr half_pi = mul(ctx->half(), wolfsymb::constant(ctx, ConstantId::Pi));
                        Expr side = num_of(lead).is_positive_real() ? half_pi : neg(half_pi);
                        Expr inner = pow(cn.args[0], ctx->minus_one());
                        return add_const(scaled(build(call(B(Builtin::ATan), {inner}, ctx)), r.neg(r.one())),
                                         r.from_expr(side));
                    }
                }
                T a0 = regular_constant(a, "an inverse trigonometric function");
                Expr a0e = r.to_expr(a0);
                NodeP sq = times(a, a);
                NodeP integrand;
                Expr minus_half = number(ctx, Num(-1, 2));
                switch (b) {
                    case Builtin::ATan: integrand = inverse(add_const(sq, r.one())); break;
                    case Builtin::ATanh: integrand = inverse(add_const(scaled(sq, r.neg(r.one())), r.one())); break;
                    case Builtin::ASin: case Builtin::ACos:
                        integrand = power(add_const(scaled(sq, r.neg(r.one())), r.one()), minus_half); break;
                    case Builtin::ASinh: integrand = power(add_const(sq, r.one()), minus_half); break;
                    default: integrand = power(add_const(sq, r.neg(r.one())), minus_half); break;  // ACosh
                }
                Builtin base = b == Builtin::ACos ? Builtin::ASin : b;
                T c0 = r.from_expr(call(B(base), {a0e}, ctx));
                NodeP result = integral(times(derivative(a), integrand), c0);
                if (b == Builtin::ACos)  // acos = pi/2 - asin
                    return add_const(scaled(result, r.neg(r.one())),
                                     r.from_expr(mul(ctx->half(), wolfsymb::constant(ctx, ConstantId::Pi))));
                return result;
            }
            case Builtin::Gamma: return gamma_of(build(cn.args[0]));
            case Builtin::PolyGamma: {
                if (depends(cn.args[0])) throw UnsupportedDomainError("series: polygamma order must not depend on the variable");
                if (!is_integer_number(cn.args[0]) || num_of(cn.args[0]).is_negative_real())
                    throw UnsupportedDomainError("series: polygamma order must be a non-negative integer");
                long m = num_of(cn.args[0]).get_si();
                NodeP a = build(cn.args[1]);
                if (infinite(a)) {
                    // psi(a) = log a - 1/(2a) - sum B_2k/(2k) a^-2k;
                    // psi^(m)(a) = (-1)^(m+1) [(m-1)!/a^m + m!/(2 a^(m+1)) + sum B_2k (2k+m-1)!/(2k)! a^-(2k+m)].
                    Context* c = ctx;
                    NodeP w = inverse(a);
                    NodeP ser = compose(w, [c, m](long k) -> Expr {
                        if (k <= 0) return c->zero();
                        Num v(0);
                        if (m == 0) {
                            if (k == 1) v = Num(-1, 2);
                            else if (k % 2 == 0) {
                                fmpq_t b;
                                fmpq_init(b);
                                arith_bernoulli_number(b, (ulong)k);
                                v = -(Num(b, Num(0).im()) / Num(k));
                                fmpq_clear(b);
                            }
                        } else {
                            Num sign = (m % 2 == 1) ? Num(1) : Num(-1);  // (-1)^(m+1)
                            if (k == m) v = factorial(m - 1);
                            else if (k == m + 1) v = factorial(m) / Num(2);
                            else if (k > m + 1 && (k - m) % 2 == 0) {
                                long two_k = k - m;
                                fmpq_t b;
                                fmpq_init(b);
                                arith_bernoulli_number(b, (ulong)two_k);
                                v = Num(b, Num(0).im()) * factorial(two_k + m - 1) / factorial(two_k);
                                fmpq_clear(b);
                            }
                            v = sign * v;
                        }
                        return number(c, v);
                    });
                    if (m == 0) return make<SumNode<R>>(std::vector<std::pair<NodeP, T>>{{log_of(a), r.one()}, {ser, r.one()}}, r.zero());
                    return ser;
                }
                Expr a0 = r.to_expr(regular_constant(a, "polygamma"));
                if (is_integer_number(a0) && !num_of(a0).is_positive_real())
                    throw UnsupportedDomainError("series: polygamma at a pole is not supported yet");
                Context* c = ctx;
                return compose(a, [c, m, a0](long k) {
                    return mul(polygamma_value(c, m + k, a0), number(c, Num(1) / factorial(k)));
                });
            }
            case Builtin::Zeta: {
                NodeP a = build(cn.args[0]);
                Expr a0 = r.to_expr(regular_constant(a, "zeta"));
                if (is_one(a0)) {
                    // zeta(s) = 1/(s - 1) + sum_n (-1)^n gamma_n (s - 1)^n / n!  (Stieltjes constants)
                    NodeP h = add_const(a, r.from_num(Num(-1)));
                    Context* c = ctx;
                    NodeP reg = compose(h, [c](long k) -> Expr {
                        Expr g = call(c->builtin(Builtin::StieltjesGamma), {integer(c, k)}, c);
                        return mul(g, number(c, (k % 2 ? Num(-1) : Num(1)) / factorial(k)));
                    });
                    return make<SumNode<R>>(std::vector<std::pair<NodeP, T>>{{inverse(h), r.one()}, {reg, r.one()}}, r.zero());
                }
                Context* c = ctx;
                const Head* zh = h;
                return compose(a, [c, zh, a0](long k) -> Expr {
                    Expr v = k == 0 ? call(zh, {a0}, c) : call(c->derivative(zh, {(int)k}), {a0}, c);
                    return mul(v, number(c, Num(1) / factorial(k)));
                });
            }
            default:
                break;
        }
    }
    if (h->name == "eta" && h->arity < 0 && !h->is_derivative()) {
        // eta(a, s1, ..., sk) (ETA-1): asymptotic series at a -> oo, the shift
        // relation at the poles a -> -i n, Taylor coefficients elsewhere.
        EtaWord w = eta_indices(e, 1);
        for (size_t i = 1; i < cn.args.size(); ++i)
            if (depends(cn.args[i])) throw UnsupportedDomainError("series: eta indices must be constants");
        // A divergent word: polynomial in eta_1(a) = I polygamma(0, -I a) with convergent words
        // (used at infinity and at regular points; at a pole the shift relation comes first).
        auto divergent = [&]() {
            auto parts = eta_regularize(w);
            Expr e1 = mul(imaginary_unit(ctx), call(ctx->builtin(Builtin::PolyGamma),
                                                    {ctx->zero(), mul(neg(imaginary_unit(ctx)), cn.args[0])}, ctx));
            std::vector<Expr> terms;
            for (size_t k = 0; k < parts.size(); ++k)
                for (auto& [y, v] : parts[k])
                    terms.push_back(mul(ctx, {number(ctx, v), pow_si(e1, (long)k), eta_call(cn.args[0], y)}));
            return build(add(ctx, terms));
        };
        NodeP a = build(cn.args[0]);
        Context* c = ctx;
        if (infinite(a)) {
            if (w[0] == 1) return divergent();
            NodeP inv = inverse(a);
            eta_asymptotic(w, 1);
            return compose(inv, [c, w](long k) { return number(c, eta_asymptotic(w, k + 1)[k]); });
        }
        Expr a0 = r.to_expr(regular_constant(a, "eta"));
        if (is_number(a0) && fmpq_is_zero(num_of(a0).re()) && fmpz_is_one(fmpq_denref(num_of(a0).im())) &&
            fmpz_sgn(fmpq_numref(num_of(a0).im())) <= 0) {
            // eta_w(a) = Z_w eta_w(a + i) + Z_w' a^(-|s_k|) eta_{w'}(a + i), also for divergent words
            Expr ai = add(cn.args[0], imaginary_unit(ctx));
            EtaWord wp(w.begin(), w.end() - 1);
            return build(add(mul(integer(ctx, eta_twist(w)), eta_call(ai, w)),
                             mul(integer(ctx, eta_twist(wp)), mul(pow_si(cn.args[0], -eta_index(w.back())), eta_call(ai, wp)))));
        }
        // Lattice points i m (m >= 1): Taylor coefficients from regularised values, no products.
        bool lattice = is_number(a0) && fmpq_is_zero(num_of(a0).re()) && fmpz_is_one(fmpq_denref(num_of(a0).im()));
        if (w[0] == 1 && !lattice) return divergent();
        return compose(a, [c, w, a0](long k) { return eta_taylor_coeff(c, w, a0, k); });
    }
    if (h->name == "hpl" && h->arity < 0 && !h->is_derivative()) {
        // Harmonic polylogarithm H(w; a) (a-notation letters -1, 0, 1).
        std::vector<int> w;
        if (!polylog_indices(cn.args, 1, w)) throw UnsupportedDomainError("series: hpl letters must be -1, 0, 1");
        for (size_t i = 1; i < cn.args.size(); ++i)
            if (depends(cn.args[i])) throw UnsupportedDomainError("series: hpl letters must be constants");
        if (w.empty()) return constant(r.one());
        const Expr& arg = cn.args[0];
        if (w.back() == 0) {
            // Trailing zeros: H(u, 0^r) = H(0^r) H(u) - (the other shuffles of 0^r into u), recursively,
            // so only log(a) = H(0; a) and words without trailing zeros remain.
            size_t r0 = 0;
            while (r0 < w.size() && w[w.size() - 1 - r0] == 0) ++r0;
            std::vector<int> u(w.begin(), w.end() - (long)r0);
            Expr logs = mul(number(ctx, Num(1) / factorial((long)r0)),
                            pow_si(call(ctx->builtin(Builtin::Log), {arg}, ctx), (long)r0));
            if (u.empty()) return build(logs);
            auto hpl_of = [&](const std::vector<int>& v) {
                std::vector<Expr> a{arg};
                for (int x : v) a.push_back(integer(ctx, x));
                return call(h, a, ctx);
            };
            std::vector<Expr> parts{mul(logs, hpl_of(u))};
            // All interleavings of r0 zeros into u, except u followed by 0^r0.
            size_t n = u.size() + r0;
            std::vector<char> pick(n, 0);
            std::fill(pick.begin(), pick.begin() + (long)r0, 1);
            std::sort(pick.begin(), pick.end());
            do {
                std::vector<int> v(n);
                size_t i = 0;
                for (size_t k = 0; k < n; ++k) v[k] = pick[k] ? 0 : u[i++];
                if (v == w) continue;
                parts.push_back(neg(hpl_of(v)));
            } while (std::next_permutation(pick.begin(), pick.end()));
            return build(add(ctx, parts));
        }
        NodeP a = build(arg);
        if (infinite(a)) throw UnsupportedDomainError("series: hpl at an infinite argument is not supported yet");
        Expr a0 = r.to_expr(regular_constant(a, "hpl"));
        Context* c = ctx;
        if (is_zero(a0)) {
            // H(w; t) = sum_n c_n t^n from H(m, v; t) = int_0^t f_m H(v), f_0 = 1/s, f_(+-1) = 1/(1 -+ s).
            auto coeffs = std::make_shared<std::vector<std::vector<Num>>>();
            auto wc = w;
            auto extend = [coeffs, wc](long N) {
                auto& cs = *coeffs;  // cs[d]: series of the suffix of length d, indices 0..N
                if (!cs.empty() && (long)cs[0].size() > N) return;
                cs.assign(wc.size() + 1, std::vector<Num>(N + 1, Num(0)));
                cs[0][0] = Num(1);  // the empty word
                for (size_t d = 1; d <= wc.size(); ++d) {
                    int m = wc[wc.size() - d];
                    const auto& prev = cs[d - 1];
                    auto& cur = cs[d];
                    Num acc(0);
                    for (long n = 1; n <= N; ++n) {
                        // integrand coefficient of s^(n-1)
                        if (m == 0) acc = prev[n];  // (1/s) * sum prev_n s^n
                        else if (m == 1) acc = acc + prev[n - 1];
                        else acc = prev[n - 1] - acc;  // sum_j (-1)^(n-1-j) prev_j
                        cur[n] = acc / Num(n);
                    }
                }
            };
            return compose(a, [c, coeffs, extend, wc](long k) -> Expr {
                extend(std::max(k, 8L) * 2);
                return number(c, (*coeffs)[wc.size()][k]);
            });
        }
        if (is_number(a0) && num_of(a0) == Num(-1)) {
            // H(w; -x) = (-1)^(#nonzero letters) H(-w; x): reduce to the expansion at +1.
            int sign = 1;
            std::vector<Expr> args{neg(arg)};
            for (int x : w) {
                if (x) sign = -sign;
                args.push_back(integer(ctx, -x));
            }
            return build(mul(integer(ctx, sign), call(h, args, ctx)));
        }
        if (is_number(a0) && num_of(a0) == Num(1)) {
            // The expansion is real where the argument approaches 1 from below: 1 - a ~ d t^v must be
            // positive on the side of approach (t > 0 for side +1, t < 0 for side -1).
            NodeP gap = build(sub(ctx->one(), arg));
            long v = gap->valuation();
            Expr d = r.to_expr(gap->at(v));
            if (is_number(d) && num_of(d).is_real()) {
                bool odd = (v / den) % 2 != 0 && v % den == 0;
                bool positive = num_of(d).is_positive_real() != (left() && odd);
                if (!positive || (left() && v % den != 0))
                    throw UnsupportedDomainError("series: here the hpl argument approaches 1 from above; expand from the other side "
                                                 "(side=-1 for x < point, side=+1 for x > point), where the HPLs are real");
            }
        }
        if (is_number(a0) && num_of(a0) == Num(1)) {
            // x = 1 - t (letters 0 and 1; a letter -1 would need the letter 2):
            //   H(m w'; 1 - t) = H_reg(m w'; 1) - sum_v c_v H(mbar v; t),  mbar swaps 0 <-> 1,
            // with H(w'; 1 - t) = sum_v c_v H(v; t) and H_reg(.; 1) the shuffle-regularised value (H(1; 1) = 0).
            for (int x : w)
                if (x == -1) throw UnsupportedDomainError("series: hpl with letters 1 and -1 at x = 1 needs the letter 2 (not supported)");
            using Word = std::vector<int>;
            auto hpl_at = [&](const Expr& at, const Word& v) {
                std::vector<Expr> a{at};
                for (int x : v) a.push_back(integer(ctx, x));
                return call(h, a, ctx);
            };
            std::map<Word, Expr> reg_memo;
            std::function<Expr(const Word&)> hreg = [&](const Word& v) -> Expr {
                if (v.empty()) return ctx->one();
                if (v[0] != 1) return hpl_at(ctx->one(), v);
                auto it = reg_memo.find(v);
                if (it != reg_memo.end()) return it->second;
                size_t k = 0;
                while (k < v.size() && v[k] == 1) ++k;
                // H(1) H(rest) = k H(v) + (words with fewer leading 1s); H_reg(1) = 0.
                Word rest(v.begin() + 1, v.end());
                std::map<Word, long> sh;
                size_t n = rest.size() + 1;
                for (size_t pos = 0; pos < n; ++pos) {
                    Word x(rest.begin(), rest.begin() + (long)pos);
                    x.push_back(1);
                    x.insert(x.end(), rest.begin() + (long)pos, rest.end());
                    sh[x] += 1;
                }
                std::vector<Expr> parts;
                for (auto& [x, m] : sh)
                    if (x != v) parts.push_back(mul(integer(ctx, -m), hreg(x)));
                Expr r = mul(number(ctx, Num(1) / Num((long)k)), add(ctx, parts));
                reg_memo.emplace(v, r);
                return r;
            };
            std::map<Word, std::map<Word, Expr>> tmemo;
            std::function<std::map<Word, Expr>(const Word&)> T = [&](const Word& v) -> std::map<Word, Expr> {
                if (v.empty()) return {{Word{}, ctx->one()}};
                auto it = tmemo.find(v);
                if (it != tmemo.end()) return it->second;
                std::map<Word, Expr> out{{Word{}, hreg(v)}};
                int mbar = v[0] == 0 ? 1 : 0;
                for (auto& [x, c] : T(Word(v.begin() + 1, v.end()))) {
                    Word y{mbar};
                    y.insert(y.end(), x.begin(), x.end());
                    auto jt = out.find(y);
                    Expr t = neg(c);
                    if (jt == out.end()) out.emplace(y, t);
                    else jt->second = add(jt->second, t);
                }
                tmemo.emplace(v, out);
                return out;
            };
            Expr t = sub(ctx->one(), arg);
            std::vector<Expr> parts;
            for (auto& [x, c] : T(w)) parts.push_back(mul(c, x.empty() ? ctx->one() : hpl_at(t, x)));
            return build(add(ctx, parts));
        }
        // Taylor coefficients: H^(k)(m v; x) = sum_j C(k-1, j) f_m^(k-1-j)(x) H^(j)(v; x).
        auto memo = std::make_shared<std::map<std::pair<size_t, long>, Expr>>();
        const Head* hh = h;
        auto Dp = std::make_shared<std::function<Expr(size_t, long)>>();
        *Dp = [c, hh, w, a0, memo, Dp](size_t d, long k) -> Expr {  // d = suffix length
            auto key = std::make_pair(d, k);
            auto it = memo->find(key);
            if (it != memo->end()) return it->second;
            Expr out;
            if (d == 0) {
                out = k == 0 ? c->one() : c->zero();
            } else if (k == 0) {
                std::vector<Expr> args{a0};
                for (size_t i = w.size() - d; i < w.size(); ++i) args.push_back(integer(c, w[i]));
                out = call(hh, args, c);
            } else {
                int m = w[w.size() - d];
                std::vector<Expr> parts;
                for (long j = 0; j <= k - 1; ++j) {
                    long n = k - 1 - j;  // f_m^(n)(a0)
                    Expr fn;
                    Num nf = factorial(n);
                    if (m == 0) fn = mul(number(c, n % 2 ? -nf : nf), pow_si(a0, -(n + 1)));
                    else if (m == 1) fn = mul(number(c, nf), pow_si(sub(c->one(), a0), -(n + 1)));
                    else fn = mul(number(c, n % 2 ? -nf : nf), pow_si(add(c->one(), a0), -(n + 1)));
                    Num bin = factorial(k - 1) / (factorial(j) * factorial(k - 1 - j));
                    parts.push_back(mul(c, {number(c, bin), fn, (*Dp)(d - 1, j)}));
                }
                out = add(c, parts);
            }
            memo->emplace(key, out);
            return out;
        };
        return compose(a, [c, Dp, w](long k) { return mul((*Dp)(w.size(), k), number(c, Num(1) / factorial(k))); });
    }
    if (h->arity < 0) throw UnsupportedDomainError("series: unsupported function '" + h->name + "'");
    // User functions and derivative heads: Taylor expansion in the one
    // argument that depends on the variable.
    int dep_arg = -1;
    for (size_t i = 0; i < cn.args.size(); ++i)
        if (depends(cn.args[i])) {
            if (dep_arg >= 0) throw UnsupportedDomainError("series: functions of several expanding arguments are not supported");
            dep_arg = (int)i;
        }
    NodeP a = build(cn.args[dep_arg]);
    Expr a0 = r.to_expr(regular_constant(a, "a function"));
    std::vector<Expr> args0 = cn.args;
    args0[dep_arg] = a0;
    Context* c = ctx;
    return compose(a, [c, h, args0, dep_arg](long k) -> Expr {
        std::vector<int> orders(h->arity, 0);
        orders[dep_arg] = (int)k;
        const Head* dh = k == 0 ? h : c->derivative(h, orders);
        return mul(call(dh, args0, c), number(c, Num(1) / factorial(k)));
    });
}

// ---------------------------------------------------------------- driver

// A symbol named `base`, `base1`, ... that does not occur in e.
Expr fresh_symbol(Context* ctx, const Expr& e, const std::string& base) {
    std::vector<Expr> fs = free_symbols(e);
    for (int i = 0;; ++i) {
        std::string name = i == 0 ? base : base + std::to_string(i);
        bool taken = false;
        for (auto& s : fs) taken |= as<SymbolNode>(s).name == name;
        if (!taken) return symbol(ctx, name);
    }
}

bool numeric_eligible(const Expr& e, const Expr& var, const Expr& point, bool inf) {
    if (!inf && !is_number(point)) return false;
    for (const Expr& n : postorder(e)) {
        if (n.kind() == Kind::Symbol && n != var) return false;
        if (n.kind() == Kind::Constant) return false;
    }
    return true;
}

struct Raw {
    long den = 1;
    long lo = 0;
    std::vector<Expr> coeffs;  // indices lo .. lo + size - 1, may contain L
    Expr pre;
    Expr L;
    bool canonical = false;  // coefficients already in canonical rational form (RFRing)
};

// Runs `body(engine, root)` with the cheapest ring that works, refining the
// exponent denominator when a fractional power needs it.
template <class F>
Raw run_engine(const Expr& e, const Expr& var, const Expr& point, bool inf, long target_hint, F&& body) {
    Context* ctx = e.ctx();
    Expr L = fresh_symbol(ctx, e, "logt");
    long den = 1;
    bool try_numeric = numeric_eligible(e, var, point, inf);
    bool try_rf = true;
    for (int attempt = 0; attempt < 12; ++attempt) {
        try {
            if (try_numeric) {
                try {
                    NumRing r(ctx);
                    Engine<NumRing> E(ctx, r, var, point, inf, den, target_hint * den);
                    Raw out = body(E, E.build(e));
                    out.den = den;
                    out.L = L;
                    return out;
                } catch (NeedSymbolic&) {
                    try_numeric = false;
                }
            }
            if (try_rf) {
                try {
                    ExprSet atoms;
                    poly_detail::collect_gens(e, poly_detail::Mode::Rational, atoms);
                    if (!inf) poly_detail::collect_gens(point, poly_detail::Mode::Rational, atoms);
                    // Symbols and constants inside calls (a in exp(a*x)) become coefficients too.
                    for (const Expr& x : {e, point})
                        if (x)
                            for (const Expr& n : postorder(x))
                                if (n.kind() == Kind::Symbol || n.kind() == Kind::Constant) atoms.insert(n);
                    atoms.erase(var);
                    RFRing r(ctx, L, atoms);
                    Engine<RFRing> E(ctx, r, var, point, inf, den, target_hint * den);
                    Raw out = body(E, E.build(e));
                    out.den = den;
                    out.L = L;
                    out.canonical = true;
                    return out;
                } catch (NeedExprRing&) {
                    try_rf = false;
                }
            }
            ExprRing r(ctx, L);
            Engine<ExprRing> E(ctx, r, var, point, inf, den, target_hint * den);
            Raw out = body(E, E.build(e));
            out.den = den;
            out.L = L;
            return out;
        } catch (NeedRamification& nr) {
            den = std::lcm(den, nr.den);
        }
    }
    throw UnsupportedDomainError("series: exponent denominators grew too large");
}

Expr log_t_expr(Context* ctx, const Expr& var, const Expr& point, bool inf) {
    if (!inf && g_series_side < 0) return call(ctx->builtin(Builtin::Log), {sub(point, var)}, ctx);
    Expr logx = call(ctx->builtin(Builtin::Log), {var}, ctx);
    if (inf) return neg(logx);
    if (is_zero(point)) return logx;
    return call(ctx->builtin(Builtin::Log), {sub(var, point)}, ctx);
}

bool has_negative_power(const Expr& e) {
    for (const Expr& n : postorder(e))
        if (n.kind() == Kind::Pow && is_number(as<PowNode>(n).exp) && num_of(as<PowNode>(n).exp).is_negative_real())
            return true;
    return false;
}

Expr finish_coeff(const Expr& c, const Raw& raw, const Expr& logt) {
    // Coefficients are kept expanded; only denominators need the canonical
    // rational form.
    Expr v = raw.canonical ? (has_negative_power(c) ? c : expand(c)) : has_negative_power(c) ? together(c) : expand(c);
    if (depends_on(v, raw.L)) v = expand(substitute(v, ExprMap<Expr>{{raw.L, logt}}));
    return v;
}

SeriesResult make_result(const Raw& raw, const Expr& var, const Expr& point, bool inf, long end) {
    Context* ctx = var.ctx();
    SeriesResult s;
    s.var = var;
    s.point = inf ? Expr() : point;
    s.at_infinity = inf;
    s.den = raw.den;
    s.prefactor = raw.pre ? raw.pre : ctx->one();
    Expr logt = log_t_expr(ctx, var, point, inf);
    bool found = false;
    long first = end;
    std::vector<Expr> cs;
    for (size_t i = 0; i < raw.coeffs.size(); ++i) {
        long idx = raw.lo + (long)i;
        if (idx >= end) break;
        Expr v = finish_coeff(raw.coeffs[i], raw, logt);
        if (!found) {
            if (is_zero(v)) continue;
            found = true;
            first = idx;
        }
        cs.push_back(v);
    }
    s.start = first;
    s.end = end;
    s.coeffs = std::move(cs);
    return s;
}

long floor_index(const Num& order, long den) {
    Num q = order * Num(den);
    if (!q.is_real()) throw UnsupportedDomainError("series: the order must be a real number");
    fmpz_t f;
    fmpz_init(f);
    fmpz_fdiv_q(f, fmpq_numref(q.re()), fmpq_denref(q.re()));
    long r = fmpz_get_si(f);
    fmpz_clear(f);
    return r;
}

void check_args(const Expr& e, const Expr& var, const Expr& point, bool inf) {
    check_same_context(e, var);
    if (var.kind() != Kind::Symbol) throw UnsupportedDomainError("series: the variable must be a symbol");
    if (!inf) {
        check_same_context(e, point);
        if (depends_on(point, var)) throw UnsupportedDomainError("series: the point must not depend on the variable");
    }
}

}  // namespace

// ---------------------------------------------------------------- public API

// Orders from which numeric series use the FLINT fast path.
constexpr long kFastOrder = 24;

Expr SeriesResult::t_expr() const {
    Context* ctx = var.ctx();
    if (at_infinity) return pow(var, ctx->minus_one());
    return is_zero(point) ? var : sub(var, point);
}

Expr SeriesResult::term_power(long index) const {
    Context* ctx = var.ctx();
    if (at_infinity) return pow(var, number(ctx, Num(-index, (unsigned long)den)));
    return pow(t_expr(), number(ctx, Num(index, (unsigned long)den)));
}

Expr SeriesResult::truncate() const {
    Context* ctx = var.ctx();
    std::vector<Expr> terms;
    for (size_t i = 0; i < coeffs.size(); ++i)
        if (!is_zero(coeffs[i])) terms.push_back(mul(coeffs[i], term_power(start + (long)i)));
    return mul(prefactor, add(ctx, terms));
}

Expr SeriesResult::coefficient(const Num& exponent) const {
    Num idx = exponent * Num(den);
    if (!idx.is_integer()) return var.ctx()->zero();
    long k = idx.get_si();
    if (k >= end) throw UnsupportedDomainError("series: the coefficient lies beyond the computed order");
    if (k < start || k - start >= (long)coeffs.size()) return var.ctx()->zero();
    return coeffs[k - start];
}

long SeriesResult::valuation() const {
    for (size_t i = 0; i < coeffs.size(); ++i)
        if (!is_zero(coeffs[i])) return start + (long)i;
    return end;
}

SeriesSide::SeriesSide(int side) : previous_(g_series_side) { g_series_side = side < 0 ? -1 : 1; }
SeriesSide::~SeriesSide() { g_series_side = previous_; }
int SeriesSide::current() { return g_series_side; }

SeriesResult series(const Expr& e, const Expr& var, const Expr& point, bool at_infinity, const Num& order) {
    check_args(e, var, point, at_infinity);
    // High orders of numeric expressions: FLINT's quasi-linear series arithmetic.
    if (!at_infinity && order.is_integer() && order.fits_si() && order.get_si() >= kFastOrder) {
        if (auto fast = fast_numeric_series(e, var, point, order.get_si() + 1)) return *fast;
    }
    long hint = floor_index(order, 1) + 1;
    long end = 0;
    Raw raw = run_engine(e, var, point, at_infinity, hint, [&](auto& E, auto* root) {
        end = floor_index(order, E.den) + 1;
        root->ensure(end);
        Raw out;
        out.pre = root->pre;
        out.lo = root->lo;
        for (long k = root->lo; k < end; ++k) out.coeffs.push_back(E.r.to_expr(root->at(k)));
        return out;
    });
    return make_result(raw, var, point, at_infinity, end);
}

SeriesResult series_inverse(const SeriesResult& s, const Expr& var) {
    if (s.at_infinity || s.den != 1 || !is_one(s.prefactor) || s.start < 0)
        throw UnsupportedDomainError("inverse series: needs a Taylor series at a finite point");
    if (var.kind() != Kind::Symbol) throw UnsupportedDomainError("inverse series: the variable must be a symbol");
    Context* ctx = var.ctx();
    long N = s.end;  // coefficients known below index N
    if (N < 2) throw UnsupportedDomainError("inverse series: needs the linear term");
    auto c = [&](long k) { return (k < s.start || k - s.start >= (long)s.coeffs.size()) ? ctx->zero() : s.coeffs[k - s.start]; };
    Expr b0 = c(0), b1 = c(1);
    if (is_zero(b1)) throw UnsupportedDomainError("inverse series: the linear coefficient vanishes (no inverse series)");
    Expr a = s.point ? s.point : ctx->zero();
    Expr u = fresh_symbol(ctx, add(var, a), "invu");
    Expr g;
    bool numeric = true;
    for (long k = 1; k < N; ++k) numeric = numeric && is_number(c(k)) && num_of(c(k)).is_real();
    if (numeric) {
        fmpq_poly_t Q, R;
        fmpq_poly_init(Q);
        fmpq_poly_init(R);
        for (long k = 1; k < N; ++k) fmpq_poly_set_coeff_fmpq(Q, k, num_of(c(k)).re());
        fmpq_poly_revert_series(R, Q, N);
        std::vector<Expr> terms;
        fmpq_t q, zero;
        fmpq_init(q);
        fmpq_init(zero);
        for (long k = 1; k < N; ++k) {
            fmpq_poly_get_coeff_fmpq(q, R, k);
            if (!fmpq_is_zero(q)) terms.push_back(mul(number(ctx, Num(q, zero)), pow_si(u, k)));
        }
        fmpq_clear(q);
        fmpq_clear(zero);
        fmpq_poly_clear(Q);
        fmpq_poly_clear(R);
        g = add(ctx, terms);
    } else {
        // Fixed point g = (u - sum_{k>=2} b_k g^k) / b1, one more order per round.
        Num order(N - 1);
        g = div(u, b1);
        for (long it = 0; it < N + 2; ++it) {
            check_deadline();
            std::vector<Expr> rest{u};
            for (long k = 2; k < N; ++k)
                if (!is_zero(c(k))) rest.push_back(neg(mul(c(k), pow_si(g, k))));
            Expr next = series(div(add(ctx, rest), b1), u, ctx->zero(), false, order).truncate();
            if (next == g) break;
            g = next;
        }
    }
    // x = a + g(var - b0).
    Expr shifted = substitute(g, ExprMap<Expr>{{u, sub(var, b0)}});
    return series(add(a, shifted), var, b0, false, Num(N - 1));
}

std::vector<SeriesResult> series_parts(const Expr& e, const Expr& var, const Expr& point, bool at_infinity,
                                       const Num& order) {
    try {
        return {series(e, var, point, at_infinity, order)};
    } catch (const MixedPrefactorError&) {
        if (e.kind() != Kind::Add) throw;
    }
    // Expand each term (recursively) and add the parts that share a prefactor.
    auto& a = as<AddNode>(e);
    std::vector<SeriesResult> parts;
    auto absorb = [&](const SeriesResult& s) {
        for (auto& p : parts)
            if (p.prefactor == s.prefactor && p.den == s.den) {
                p = series_add(p, s);
                return;
            }
        parts.push_back(s);
    };
    if (!a.constant.is_zero()) absorb(series(number(e.ctx(), a.constant), var, point, at_infinity, order));
    for (size_t i = 0; i < a.terms.size(); ++i)
        for (const SeriesResult& s : series_parts(scale(a.coeffs[i], a.terms[i]), var, point, at_infinity, order))
            absorb(s);
    return parts;
}

SeriesResult series_terms(const Expr& e, const Expr& var, const Expr& point, bool at_infinity, long count) {
    check_args(e, var, point, at_infinity);
    if (count < 1) throw UnsupportedDomainError("series: count must be positive");
    long end = 0;
    Raw raw = run_engine(e, var, point, at_infinity, 8, [&](auto& E, auto* root) {
        Raw out;
        out.pre = root->pre;
        long k = root->valuation();
        out.lo = k;
        long found = 0, last = k;
        long limit = E.search_limit(k);
        for (; found < count && k < limit; ++k) {
            auto v = root->at(k);
            out.coeffs.push_back(E.r.to_expr(v));
            if (!E.r.is_zero(v)) { ++found; last = k; }
        }
        out.coeffs.resize(last - out.lo + 1);
        end = last + 1;
        return out;
    });
    return make_result(raw, var, point, at_infinity, end);
}

// ---------------------------------------------------------------- arithmetic on truncated series

namespace {

void check_compatible(const SeriesResult& a, const SeriesResult& b) {
    if (a.var != b.var || a.at_infinity != b.at_infinity || (!a.at_infinity && a.point != b.point))
        throw UnsupportedDomainError("series: operands are expansions at different points or in different variables");
}

// Re-index to a finer denominator.
SeriesResult refine(const SeriesResult& a, long den) {
    if (den == a.den) return a;
    long f = den / a.den;
    SeriesResult r = a;
    r.den = den;
    r.start = a.start * f;
    r.end = a.end * f;
    r.coeffs.assign((size_t)std::max<long>(0, (long)a.coeffs.size() * f - (f - 1)), a.var.ctx()->zero());
    for (size_t i = 0; i < a.coeffs.size(); ++i) r.coeffs[i * f] = a.coeffs[i];
    return r;
}

Expr coeff_at(const SeriesResult& a, long k) {
    if (k < a.start || k - a.start >= (long)a.coeffs.size()) return a.var.ctx()->zero();
    return a.coeffs[k - a.start];
}

SeriesResult with_coeffs(const SeriesResult& like, long start, long end, std::vector<Expr> cs, Expr pre) {
    SeriesResult r = like;
    r.prefactor = std::move(pre);
    r.end = end;
    // Drop leading zeros.
    size_t i = 0;
    while (i < cs.size() && is_zero(cs[i])) ++i;
    r.start = i < cs.size() ? start + (long)i : end;
    r.coeffs.assign(cs.begin() + (long)i, cs.end());
    return r;
}

}  // namespace

SeriesResult series_add(const SeriesResult& a0, const SeriesResult& b0) {
    check_compatible(a0, b0);
    long den = std::lcm(a0.den, b0.den);
    SeriesResult a = refine(a0, den), b = refine(b0, den);
    bool az = a.valuation() >= a.end, bz = b.valuation() >= b.end;
    if (a.prefactor != b.prefactor && !az && !bz)
        throw UnsupportedDomainError("series: sum of series with different non-analytic factors");
    Expr pre = az ? b.prefactor : a.prefactor;
    long start = std::min(a.start, b.start), end = std::min(a.end, b.end);
    std::vector<Expr> cs;
    for (long k = start; k < end; ++k) cs.push_back(together(add(coeff_at(a, k), coeff_at(b, k))));
    return with_coeffs(a, start, end, std::move(cs), pre);
}

SeriesResult series_neg(const SeriesResult& a) {
    SeriesResult r = a;
    for (auto& c : r.coeffs) c = neg(c);
    return r;
}

SeriesResult series_mul(const SeriesResult& a0, const SeriesResult& b0) {
    check_compatible(a0, b0);
    long den = std::lcm(a0.den, b0.den);
    SeriesResult a = refine(a0, den), b = refine(b0, den);
    long va = a.valuation(), vb = b.valuation();
    long end = std::min(a.end + vb, b.end + va);
    long start = va + vb;
    Context* ctx = a.var.ctx();
    std::vector<Expr> cs;
    for (long k = start; k < end; ++k) {
        std::vector<Expr> parts;
        for (long i = va; i <= k - vb; ++i) {
            Expr x = coeff_at(a, i), y = coeff_at(b, k - i);
            if (!is_zero(x) && !is_zero(y)) parts.push_back(mul(x, y));
        }
        cs.push_back(together(add(ctx, parts)));
    }
    return with_coeffs(a, start, end, std::move(cs), mul(a.prefactor, b.prefactor));
}

SeriesResult series_inv(const SeriesResult& a) {
    long va = a.valuation();
    if (va >= a.end) throw DivisionByZeroError("series: division by a series with no known nonzero term");
    Context* ctx = a.var.ctx();
    Expr a0 = coeff_at(a, va);
    Expr inv0 = together(pow(a0, ctx->minus_one()));
    long n_terms = a.end - va;  // relative precision
    std::vector<Expr> q{inv0};
    for (long n = 1; n < n_terms; ++n) {
        std::vector<Expr> parts;
        for (long i = 1; i <= n; ++i) {
            Expr x = coeff_at(a, va + i);
            if (!is_zero(x)) parts.push_back(mul(x, q[n - i]));
        }
        q.push_back(together(neg(mul(inv0, add(ctx, parts)))));
    }
    return with_coeffs(a, -va, -va + n_terms, std::move(q), pow(a.prefactor, ctx->minus_one()));
}

SeriesResult series_pow(const SeriesResult& a, long k) {
    if (k < 0) return series_inv(series_pow(a, -k));
    SeriesResult result = a;
    Context* ctx = a.var.ctx();
    result.prefactor = ctx->one();
    result.start = 0;
    result.coeffs = {ctx->one()};
    result.end = a.end - a.valuation();  // 1 is known to the relative precision of a
    result.den = a.den;
    SeriesResult base = a;
    bool first = true;
    while (k) {
        if (k & 1) {
            result = first ? base : series_mul(result, base);
            first = false;
        }
        k >>= 1;
        if (k) base = series_mul(base, base);
    }
    return result;
}

SeriesResult series_diff(const SeriesResult& a) {
    Context* ctx = a.var.ctx();
    if (a.prefactor != ctx->one()) {
        // d(P S) = P (S' + (P'/P) S)
        Expr g = together(div(diff(a.prefactor, a.var), a.prefactor));
        SeriesResult s = a;
        s.prefactor = ctx->one();
        SeriesResult gs = series_from_expr_like(g, s);
        SeriesResult r = series_add(series_diff(s), series_mul(gs, s));
        r.prefactor = a.prefactor;
        return r;
    }
    std::vector<Expr> cs;
    long shift = a.at_infinity ? a.den : -a.den;
    Expr t = a.t_expr();
    for (size_t i = 0; i < a.coeffs.size(); ++i) {
        long k = a.start + (long)i;
        Num q(k, (unsigned long)a.den);
        Expr dc = diff(a.coeffs[i], a.var);
        Expr v = a.at_infinity ? sub(mul(dc, a.var), scale(q, a.coeffs[i])) : add(mul(dc, t), scale(q, a.coeffs[i]));
        cs.push_back(together(v));
    }
    return with_coeffs(a, a.start + shift, a.end + shift, std::move(cs), ctx->one());
}

SeriesResult series_from_expr_like(const Expr& e, const SeriesResult& like) {
    Num order = Num(like.end - 1, (unsigned long)like.den);
    SeriesResult s = series(e, like.var, like.at_infinity ? like.var.ctx()->zero() : like.point, like.at_infinity,
                            order);
    return s;
}

// ---------------------------------------------------------------- limits

namespace {

struct Leading {
    long den = 1;
    long v = 0;     // index of the leading term
    Expr c;         // leading coefficient, may contain L
    Expr pre;
    Expr L;
};

Leading leading_term(const Expr& e, const Expr& var, const Expr& point, bool inf) {
    Leading out;
    Raw raw = run_engine(e, var, point, inf, 4, [&](auto& E, auto* root) {
        Raw r;
        r.pre = root->pre;
        long v = root->valuation();
        r.lo = v;
        r.coeffs.push_back(E.r.to_expr(root->at(v)));
        return r;
    });
    out.den = raw.den;
    out.v = raw.lo;
    out.c = together(raw.coeffs[0]);
    out.pre = raw.pre;
    out.L = raw.L;
    return out;
}

// Sign of a constant: +1, -1, 0 for "unknown", 2 for "not real".
int sign_of(const Expr& c) {
    if (is_number(c)) {
        const Num& v = num_of(c);
        if (!v.is_real()) return 2;
        return v.is_zero() ? 0 : (v.is_positive_real() ? 1 : -1);
    }
    if (!free_symbols(c).empty()) {
        if (c.kind() == Kind::Symbol) {
            uint32_t a = as<SymbolNode>(c).assumptions;
            if (a & kPositive) return 1;
            if (a & kNegative) return -1;
        }
        return 0;
    }
    try {
        BallResult b = evaluate_arb(c, 20);
        if (std::abs(b.imag_d) > 1e-15 && std::abs(b.imag_d) > 10 * b.radius) return 2;
        if (std::abs(b.real_d) > 10 * b.radius) return b.real_d > 0 ? 1 : -1;
    } catch (const Error&) {
    }
    return 0;
}

LimitResult infinite(int sign) {
    LimitResult r;
    r.kind = sign == 1 ? LimitKind::PlusInfinity : sign == -1 ? LimitKind::MinusInfinity
            : sign == 2 ? LimitKind::ComplexInfinity : LimitKind::Unknown;
    return r;
}

LimitResult one_sided(const Expr& e, const Expr& var, const Expr& point, bool inf);

// Limit as t -> 0+ from the leading term (with t = x - a or 1/x).
LimitResult from_leading(const Leading& lt, const Expr& var, const Expr& point, bool inf) {
    Context* ctx = var.ctx();
    LimitResult res;
    Expr c = lt.c;
    // Polynomial in L = log t (L -> -infinity).
    long d = 0;
    Expr lc = c;
    if (depends_on(c, lt.L)) {
        try {
            d = degree(c, lt.L);
        } catch (const Error&) {
            return res;
        }
        lc = coeff(c, d == 1 ? lt.L : pow(lt.L, integer(ctx, d)));
        if (depends_on(lc, lt.L)) return res;
    }
    auto sign_with_log = [&]() -> int {
        int s = sign_of(lc);
        if (s == 2 || s == 0) return s;
        return (d % 2 == 1) ? -s : s;  // L^d with L -> -infinity
    };
    if (lt.pre != ctx->one()) {
        // exp(P) prefactors: the exponent decides.
        if (lt.pre.kind() == Kind::Call && as<CallNode>(lt.pre).head->builtin == Builtin::Exp) {
            LimitResult p = one_sided(as<CallNode>(lt.pre).args[0], var, point, inf);
            if (p.kind == LimitKind::MinusInfinity) {
                res.kind = LimitKind::Finite;
                res.value = ctx->zero();
                return res;
            }
            if (p.kind == LimitKind::PlusInfinity) {
                int s = sign_with_log();
                return infinite(s == 0 ? 0 : s);
            }
        }
        return res;  // unknown
    }
    if (lt.v > 0) {
        res.kind = LimitKind::Finite;
        res.value = ctx->zero();
        return res;
    }
    if (lt.v == 0 && d == 0) {
        res.kind = LimitKind::Finite;
        res.value = c;
        return res;
    }
    int sgn = sign_with_log();
    if (sgn == 2) {
        // A non-real leading coefficient z * R (R real with a known sign):
        // the limit is infinite in the direction sign(R) z / |z|.
        Num z(1);
        std::vector<Expr> rest;
        if (is_number(lc)) z = num_of(lc);
        else if (lc.kind() == Kind::Mul) { z = as<MulNode>(lc).coeff; rest = as<MulNode>(lc).factors; }
        else rest.push_back(lc);
        int rs = rest.empty() ? 1 : sign_of(mul(ctx, rest));
        if ((rs == 1 || rs == -1) && !z.is_real()) {
            if (d % 2 == 1) rs = -rs;  // L^d with L -> -infinity
            res.kind = LimitKind::DirectedInfinity;
            res.value = mul(number(ctx, z * Num(rs)), pow(number(ctx, z.abs2()), number(ctx, Num(-1, 2))));
            return res;
        }
    }
    return infinite(sgn);
}

LimitResult series_limit(const Expr& e, const Expr& var, const Expr& point, bool inf) {
    if (!depends_on(e, var)) {
        LimitResult r;
        r.kind = LimitKind::Finite;
        r.value = e;
        return r;
    }
    try {
        Leading lt = leading_term(e, var, point, inf);
        return from_leading(lt, var, point, inf);
    } catch (const UnsupportedDomainError&) {
        return LimitResult{};
    }
}

// When the expansion fails (essential singularities such as sin(x) at
// infinity), a small and sound analysis of bounded and oscillating terms:
//   - sin, cos of an argument tending to +-infinity oscillate within [-1, 1];
//   - a non-constant analytic function of an oscillation still oscillates,
//     as does an oscillation plus, or times, terms with finite nonzero limits:
//     such a limit does not exist (Indeterminate);
//   - bounded + (-> +-infinity) -> +-infinity; bounded * (-> 0) -> 0.
// Anything else stays Unknown.
struct Behaviour {
    enum Kind { Limit, Oscillating, Unknown } kind = Unknown;
    LimitResult limit;
    bool bounded = false;
};

Behaviour behaviour(const Expr& e, const Expr& var, const Expr& point, bool inf, int depth) {
    Behaviour b;
    LimitResult r = series_limit(e, var, point, inf);
    if (r.kind != LimitKind::Unknown) {
        b.kind = Behaviour::Limit;
        b.limit = r;
        b.bounded = r.kind == LimitKind::Finite;
        return b;
    }
    if (depth > 12) return b;
    auto finite = [](const Behaviour& x) { return x.kind == Behaviour::Limit && x.limit.kind == LimitKind::Finite; };
    auto nonzero_finite = [&](const Behaviour& x) {
        if (!finite(x)) return false;
        auto z = is_rational_zero(x.limit.value);
        if (z) return !*z;
        return sign_of(x.limit.value) != 0;
    };
    auto oscillating = [](bool bounded) {
        Behaviour o;
        o.kind = Behaviour::Oscillating;
        o.bounded = bounded;
        return o;
    };
    switch (e.kind()) {
        case Kind::Add: {
            auto& a = as<AddNode>(e);
            int plus = 0, minus = 0, osc = 0, other = 0;
            bool osc_bounded = true, all_bounded_or_finite = true;
            for (size_t i = 0; i < a.terms.size(); ++i) {
                Behaviour t = behaviour(scale(a.coeffs[i], a.terms[i]), var, point, inf, depth + 1);
                if (t.kind == Behaviour::Limit && t.limit.kind == LimitKind::PlusInfinity) ++plus;
                else if (t.kind == Behaviour::Limit && t.limit.kind == LimitKind::MinusInfinity) ++minus;
                else if (t.kind == Behaviour::Oscillating) { ++osc; osc_bounded = osc_bounded && t.bounded; }
                else if (!finite(t)) ++other;
                if (!(finite(t) || t.bounded)) all_bounded_or_finite = false;
                (void)all_bounded_or_finite;
            }
            if (other) return b;
            if (plus && minus) {
                // Exponential growth (prefactor exp(P), P -> +oo) beats any power.
                int exp_plus = 0, exp_minus = 0;
                for (size_t i = 0; i < a.terms.size(); ++i) {
                    Expr t = scale(a.coeffs[i], a.terms[i]);
                    Behaviour tb = behaviour(t, var, point, inf, depth + 1);
                    if (tb.kind != Behaviour::Limit) continue;
                    bool up = tb.limit.kind == LimitKind::PlusInfinity, down = tb.limit.kind == LimitKind::MinusInfinity;
                    if (!up && !down) continue;
                    bool exponential = false;
                    try {
                        Leading lt = leading_term(t, var, point, inf);
                        if (lt.pre.kind() == Kind::Call && as<CallNode>(lt.pre).head->builtin == Builtin::Exp)
                            exponential = one_sided(as<CallNode>(lt.pre).args[0], var, point, inf).kind == LimitKind::PlusInfinity;
                    } catch (const UnsupportedDomainError&) {
                    }
                    if (exponential) (up ? exp_plus : exp_minus)++;
                }
                if ((exp_plus > 0) != (exp_minus > 0)) {
                    b.kind = Behaviour::Limit;
                    b.limit.kind = exp_plus ? LimitKind::PlusInfinity : LimitKind::MinusInfinity;
                    return b;
                }
                return b;
            }
            if (plus || minus) {
                if (osc && !osc_bounded) return b;
                b.kind = Behaviour::Limit;
                b.limit.kind = plus ? LimitKind::PlusInfinity : LimitKind::MinusInfinity;
                return b;
            }
            if (osc == 1) return oscillating(osc_bounded);
            return b;
        }
        case Kind::Mul: {
            auto& m = as<MulNode>(e);
            std::vector<Behaviour> fs;
            for (auto& f : m.factors) fs.push_back(behaviour(f, var, point, inf, depth + 1));
            bool has_zero = false, rest_bounded = true;
            int osc = 0;
            bool osc_bounded = true, others_nonzero_finite = true;
            for (auto& f : fs) {
                if (finite(f) && !nonzero_finite(f)) has_zero = true;
                if (f.kind == Behaviour::Oscillating) { ++osc; osc_bounded = osc_bounded && f.bounded; }
                else if (!nonzero_finite(f)) others_nonzero_finite = false;
            }
            for (auto& f : fs)
                if (!(finite(f) || f.bounded)) rest_bounded = false;
            if (has_zero && rest_bounded) {  // squeeze
                b.kind = Behaviour::Limit;
                b.limit.kind = LimitKind::Finite;
                b.limit.value = e.ctx()->zero();
                return b;
            }
            if (osc == 1 && others_nonzero_finite) return oscillating(osc_bounded);
            return b;
        }
        case Kind::Pow: {
            auto& p = as<PowNode>(e);
            if (depends_on(p.exp, var)) return b;
            Behaviour base = behaviour(p.base, var, point, inf, depth + 1);
            if (base.kind == Behaviour::Oscillating && is_number(p.exp) && num_of(p.exp).is_real())
                return oscillating(base.bounded && num_of(p.exp).is_positive_real());
            return b;
        }
        case Kind::Call: {
            auto& c = as<CallNode>(e);
            if (c.head->is_derivative() || c.args.size() != 1) return b;
            Behaviour a = behaviour(c.args[0], var, point, inf, depth + 1);
            bool to_inf = a.kind == Behaviour::Limit &&
                          (a.limit.kind == LimitKind::PlusInfinity || a.limit.kind == LimitKind::MinusInfinity);
            switch (c.head->builtin) {
                case Builtin::Sin: case Builtin::Cos:
                    if (to_inf || a.kind == Behaviour::Oscillating) return oscillating(true);
                    return b;
                case Builtin::Exp: case Builtin::Log: case Builtin::ATan: case Builtin::Tanh:
                case Builtin::Sinh: case Builtin::Cosh:
                    if (a.kind == Behaviour::Oscillating) {
                        Builtin f = c.head->builtin;
                        bool bounded = f == Builtin::ATan || f == Builtin::Tanh || (a.bounded && f != Builtin::Log);
                        return oscillating(bounded);
                    }
                    return b;
                default:
                    return b;
            }
        }
        default:
            return b;
    }
}

LimitResult one_sided(const Expr& e, const Expr& var, const Expr& point, bool inf) {
    Behaviour b = behaviour(e, var, point, inf, 0);
    if (b.kind == Behaviour::Limit) return b.limit;
    LimitResult r;
    if (b.kind == Behaviour::Oscillating) r.kind = LimitKind::Indeterminate;
    return r;
}

bool same_limit(const LimitResult& a, const LimitResult& b) {
    if (a.kind != b.kind) return false;
    if (a.kind != LimitKind::Finite && a.kind != LimitKind::DirectedInfinity) return true;
    if (a.value == b.value) return true;
    auto z = is_rational_zero(sub(a.value, b.value));
    return z && *z;
}

}  // namespace

LimitResult limit(const Expr& e, const Expr& var, const Expr& point, int infinity, int direction) {
    Context* ctx = var.ctx();
    check_args(e, var, point, infinity != 0);
    if (infinity == 1) return one_sided(e, var, ctx->zero(), true);
    if (infinity == -1) {
        Expr y = fresh_symbol(ctx, e, "limy");
        return one_sided(substitute(e, ExprMap<Expr>{{var, neg(y)}}), y, ctx->zero(), true);
    }
    // x = a + s (from above) and x = a - s (from below), s -> 0+.
    Expr s = fresh_symbol(ctx, add(e, point), "lims");
    auto side = [&](int sgn) {
        Expr shifted = substitute(e, ExprMap<Expr>{{var, add(point, sgn > 0 ? s : neg(s))}});
        return one_sided(shifted, s, ctx->zero(), false);
    };
    if (direction > 0) return side(1);
    if (direction < 0) return side(-1);
    LimitResult up = side(1), down = side(-1);
    if (up.kind == LimitKind::Unknown || down.kind == LimitKind::Unknown) return LimitResult{};
    if (same_limit(up, down)) return up;
    LimitResult r;
    r.kind = LimitKind::Indeterminate;
    return r;
}

}  // namespace wolfsymb
