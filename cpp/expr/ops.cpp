#include "core/deadline.hpp"
#include "core/pool.hpp"
#include "expr/ops.hpp"
#include "expr/small_vector.hpp"
#include "physics/special.hpp"

#include <exception>
#include <thread>

#include "core/threads.hpp"
#include "expr/traits.hpp"
#include "integrate/rational.hpp"
#include "hypergeom/heads.hpp"
#include "hypergeom/appell.hpp"

#include <algorithm>
#include <functional>

namespace wolfsymb {

namespace {

// The children of a node as children() lists them, without copying the list.
struct Kids {
    const Expr* a = nullptr;
    size_t n = 0;
    const Expr* b = nullptr;   // Pow: the exponent (the base is a[0])
    const Expr& operator[](size_t i) const { return (b && i == 1) ? *b : a[i]; }
};
inline Kids kids_of(const Node* p) {
    switch (p->kind) {
        case Kind::Call: {
            auto& v = static_cast<const CallNode*>(p)->args;
            return {v.data(), v.size(), nullptr};
        }
        case Kind::Pow: {
            auto* q = static_cast<const PowNode*>(p);
            return {&q->base, 2, &q->exp};
        }
        case Kind::Mul: {
            auto& v = static_cast<const MulNode*>(p)->factors;
            return {v.data(), v.size(), nullptr};
        }
        case Kind::Add: {
            auto& v = static_cast<const AddNode*>(p)->terms;
            return {v.data(), v.size(), nullptr};
        }
        default: return {};
    }
}

// Set of node pointers, open addressing (a traversal's "seen" set without a heap node per entry).
class PtrSet {
public:
    bool insert(const Node* p) {
        if ((n_ + 1) * 2 > cap_) grow();
        size_t i = slot(p);
        while (t_[i]) {
            if (t_[i] == p) return false;
            i = (i + 1) & (cap_ - 1);
        }
        t_[i] = p;
        ++n_;
        return true;
    }

private:
    size_t slot(const Node* p) const {
        uint64_t x = (uint64_t)(uintptr_t)p;
        x ^= x >> 29;
        x *= 0xbf58476d1ce4e5b9ULL;
        x ^= x >> 32;
        return (size_t)x & (cap_ - 1);
    }
    void grow() {
        std::vector<const Node*> old;
        old.swap(heap_);
        const Node** o = t_;
        size_t oc = cap_;
        cap_ = cap_ ? cap_ * 2 : 64;
        if (cap_ <= kInline) {
            t_ = inline_;
        } else {
            heap_.assign(cap_, nullptr);
            t_ = heap_.data();
        }
        if (t_ == inline_) std::fill(inline_, inline_ + cap_, nullptr);
        n_ = 0;
        for (size_t i = 0; i < oc; ++i)
            if (o[i]) {
                size_t j = slot(o[i]);
                while (t_[j]) j = (j + 1) & (cap_ - 1);
                t_[j] = o[i];
                ++n_;
            }
    }
    static constexpr size_t kInline = 64;
    const Node* inline_[kInline];
    std::vector<const Node*> heap_;
    const Node** t_ = nullptr;
    size_t cap_ = 0, n_ = 0;
};

// Depth-first post-order over the unique nodes (children left to right, each node after its children, a node
// visited once): visit(node) for every node, stopping when it returns false. The order of postorder().
template <class F>
bool walk_postorder(const Expr& root, F&& visit) {
    PtrSet seen;
    struct Frame {
        const Node* n;
        Kids k;
        size_t i;
    };
    std::vector<Frame> stack;
    stack.reserve(16);
    seen.insert(root.get());
    stack.push_back({root.get(), kids_of(root.get()), 0});
    while (!stack.empty()) {
        Frame& f = stack.back();
        if (f.i < f.k.n) {
            const Node* c = f.k[f.i++].get();
            if (seen.insert(c)) stack.push_back({c, kids_of(c), 0});
        } else {
            const Node* n = f.n;
            stack.pop_back();
            if (!visit(n)) return false;
        }
    }
    return true;
}

}  // namespace

std::vector<Expr> postorder(const Expr& root) {
    std::vector<Expr> out;
    walk_postorder(root, [&](const Node* n) {
        out.emplace_back(n);
        return true;
    });
    return out;
}

namespace {

// Node -> derivative memo of one differentiation: open addressing on the (hash-consed) node pointer, so a
// lookup is a pointer comparison and no entry allocates (an ExprMap allocated once per node). The first kInline
// slots live in the object itself, so differentiating an expression of up to kInline/2 nodes allocates nothing
// here. The keys are nodes of the expression being differentiated, which the caller keeps alive.
class DiffMemo {
public:
    DiffMemo() = default;
    DiffMemo(const DiffMemo&) = delete;
    DiffMemo& operator=(const DiffMemo&) = delete;

    void reserve(size_t n) {
        size_t cap = kInline;
        while (cap < 2 * n) cap <<= 1;
        if (cap > cap_) rehash(cap);
    }
    const Expr* find(const Expr& k) const {
        for (size_t h = slot(k.get()); keys_[h]; h = (h + 1) & mask_)
            if (keys_[h] == k.get()) return &vals_[h];
        return nullptr;
    }
    const Expr& at(const Expr& k) const {
        const Expr* v = find(k);
        if (!v) throw std::out_of_range("diff: node not visited");
        return *v;
    }
    void emplace(const Expr& k, Expr v) {
        if (2 * (used_ + 1) > cap_) rehash(2 * cap_);
        size_t h = slot(k.get());
        while (keys_[h]) {
            if (keys_[h] == k.get()) return;
            h = (h + 1) & mask_;
        }
        keys_[h] = k.get();
        vals_[h] = std::move(v);
        ++used_;
    }

private:
    static constexpr size_t kInline = 64;
    size_t slot(const Node* p) const {
        auto u = (uint64_t)(uintptr_t)p;
        u ^= u >> 17;
        u *= 0x9E3779B97F4A7C15ull;
        return (size_t)(u >> 29) & mask_;
    }
    void rehash(size_t cap) {
        std::vector<const Node*> keys(cap, nullptr);
        std::vector<Expr> vals(cap);
        const Node** old_keys = keys_;
        Expr* old_vals = vals_;
        size_t old_cap = cap_;
        mask_ = cap - 1;
        for (size_t i = 0; i < old_cap; ++i) {
            if (!old_keys[i]) continue;
            size_t h = slot(old_keys[i]);
            while (keys[h]) h = (h + 1) & mask_;
            keys[h] = old_keys[i];
            vals[h] = std::move(old_vals[i]);
        }
        heap_keys_.swap(keys);
        heap_vals_.swap(vals);
        keys_ = heap_keys_.data();
        vals_ = heap_vals_.data();
        cap_ = cap;
    }
    const Node* inline_keys_[kInline] = {};
    Expr inline_vals_[kInline];
    std::vector<const Node*> heap_keys_;
    std::vector<Expr> heap_vals_;
    const Node** keys_ = inline_keys_;
    Expr* vals_ = inline_vals_;
    size_t cap_ = kInline, mask_ = kInline - 1, used_ = 0;
};

}  // namespace

// Bottom-up memoised map: f(node, new_children) -> new node (post-order, as postorder()).
Expr map_bottom_up(const Expr& root, const std::function<Expr(const Expr&, std::vector<Expr>&)>& f) {
    DiffMemo memo;
    std::vector<Expr> kids;
    walk_postorder(root, [&](const Node* p) {
        check_deadline();
        Expr n(p);
        Kids k = kids_of(p);
        kids.clear();
        for (size_t i = 0; i < k.n; ++i) kids.push_back(memo.at(k[i]));
        memo.emplace(n, f(n, kids));
        return true;
    });
    return memo.at(root);
}

namespace {
// rootSum(p, form, t) binds its symbol t (integrate/rational.hpp)
bool binds_symbol(const Expr& n) {
    return n.kind() == Kind::Call && as<CallNode>(n).head->builtin == Builtin::RootSum &&
           !as<CallNode>(n).head->is_derivative();
}
}  // namespace

std::vector<Expr> free_symbols(const Expr& e) {
    std::vector<Expr> out;
    bool bound = false;
    walk_postorder(e, [&](const Node* p) {
        if (p->kind == Kind::Symbol) out.emplace_back(p);
        else if (p->kind == Kind::Call && !bound) {
            const Head* h = static_cast<const CallNode*>(p)->head;
            bound = h->builtin == Builtin::RootSum && !h->is_derivative();   // binds_symbol
        }
        return true;
    });
    if (bound) {  // free symbols node by node, without the bound ones
        ExprMap<ExprSet> fs;
        for (const Expr& n : postorder(e)) {
            ExprSet s;
            if (n.kind() == Kind::Symbol) s.insert(n);
            std::vector<Expr> kids = children(n);
            if (binds_symbol(n)) kids.pop_back();
            for (const Expr& k : kids) {
                const ExprSet& ks = fs.at(k);
                s.insert(ks.begin(), ks.end());
            }
            if (binds_symbol(n)) s.erase(as<CallNode>(n).args[2]);
            fs.emplace(n, std::move(s));
        }
        out.assign(fs.at(e).begin(), fs.at(e).end());
    }
    std::sort(out.begin(), out.end(), [](const Expr& a, const Expr& b) { return compare(a, b) < 0; });
    return out;
}

bool depends_on(const Expr& e, const Expr& sym) {
    if (e == sym) return true;
    const Node* s = sym.get();
    return !walk_postorder(e, [&](const Node* p) { return p != s; });
}

bool has_kind(const Expr& e, Kind k) {
    return !walk_postorder(e, [&](const Node* p) { return p->kind != k; });
}

Expr substitute(const Expr& e, const ExprMap<Expr>& mapping) {
    for (auto& [k, v] : mapping) {
        if (k.kind() != Kind::Symbol)
            throw UnsupportedDomainError("substitute replaces symbols only; use replace for subtrees");
        check_same_context(e, k);
        check_same_context(e, v);
    }
    return map_bottom_up(e, [&](const Expr& n, std::vector<Expr>& kids) -> Expr {
        if (n.kind() == Kind::Symbol) {
            auto it = mapping.find(n);
            return it == mapping.end() ? n : it->second;
        }
        if (binds_symbol(n) && mapping.count(as<CallNode>(n).args[2])) {  // the bound symbol is not replaced
            auto& a = as<CallNode>(n).args;
            ExprMap<Expr> inner = mapping;
            inner.erase(a[2]);
            return rebuild(n, {substitute(a[0], inner), substitute(a[1], inner), a[2]});
        }
        return kids.empty() ? n : rebuild(n, kids);
    });
}

Expr replace(const Expr& e, const Expr& old_sub, const Expr& new_sub) {
    check_same_context(e, old_sub);
    check_same_context(e, new_sub);
    return map_bottom_up(e, [&](const Expr& n, std::vector<Expr>& kids) -> Expr {
        if (n == old_sub) return new_sub;
        return kids.empty() ? n : rebuild(n, kids);
    });
}

Expr canonical(const Expr& e) {
    return map_bottom_up(e, [](const Expr& n, std::vector<Expr>& kids) -> Expr {
        return kids.empty() ? n : rebuild(n, kids);
    });
}

// ---------------------------------------------------------------- diff

namespace {

// Partial derivative of a built-in head with respect to argument k.
// Partial derivatives of the variadic heads eta(u, s1, ..., sk) and mzv(s...):
// d eta_w(u)/du = -sum_j s_j eta_{w + e_j}(u) (ETA-1 §1); the indices are constants.
// hpl and mpl: polylog/rules.cpp.
Expr variadic_partial(const CallNode& c, size_t k, Context* ctx) {
    if (const HeadTraits* t = head_traits(c.head->special); t && t->partial) return t->partial(c, k, ctx);
    throw UnsupportedDomainError("diff: '" + c.head->name + "' has no derivative rule");
}

// Partial derivatives of the incomplete elliptic integrals and Carlson's forms (generic formulas, as
// Mathematica's D for distinct arguments; DLMF 19.4, 19.18).
Expr elliptic_partial(const CallNode& c, size_t k, Context* ctx) {
    const auto& a = c.args;
    auto one = ctx->one();
    auto half = ctx->half();
    auto inv = [&](const Expr& e) { return pow(e, ctx->minus_one()); };
    auto q = [&](long p, long r) { return number(ctx, Num(p, r)); };
    auto B = [&](Builtin b, std::vector<Expr> args) { return call(ctx->builtin(b), std::move(args), ctx); };
    auto sin2 = [&](const Expr& phi) { return pow_si(B(Builtin::Sin, {phi}), 2); };
    auto sin2phi = [&](const Expr& phi) { return B(Builtin::Sin, {mul(integer(ctx, 2), phi)}); };
    auto rd = [&](const Expr& u, const Expr& v, const Expr& w) { return B(Builtin::CarlsonRD, {u, v, w}); };
    switch (c.head->builtin) {
        case Builtin::EllipticF: case Builtin::EllipticEInc: {
            const Expr &phi = a[0], &m = a[1];
            Expr delta = sub(one, mul(m, sin2(phi)));
            Expr F = B(Builtin::EllipticF, {phi, m}), E = B(Builtin::EllipticEInc, {phi, m});
            if (c.head->builtin == Builtin::EllipticEInc)
                return k == 0 ? pow(delta, half) : mul(sub(E, F), inv(mul(integer(ctx, 2), m)));
            if (k == 0) return pow(delta, number(ctx, Num(-1, 2)));
            Expr m1 = sub(m, one);
            return add(ctx, {neg(mul(E, inv(mul(ctx, {integer(ctx, 2), m1, m})))), neg(mul(F, inv(mul(integer(ctx, 2), m)))),
                             mul(sin2phi(phi), inv(mul(ctx, {integer(ctx, 4), m1, pow(delta, half)})))});
        }
        case Builtin::EllipticPi: case Builtin::EllipticPiInc: {
            bool inc = c.head->builtin == Builtin::EllipticPiInc;
            const Expr& n = a[0];
            const Expr& m = a.back();
            Expr E = inc ? B(Builtin::EllipticEInc, {a[1], m}) : B(Builtin::EllipticE, {m});
            Expr F = inc ? B(Builtin::EllipticF, {a[1], m}) : B(Builtin::EllipticK, {m});
            Expr P = call(c.head, a, ctx);
            Expr delta = inc ? sub(one, mul(m, sin2(a[1]))) : one;
            Expr nd = inc ? sub(one, mul(n, sin2(a[1]))) : one;
            if (k == 0) {
                std::vector<Expr> s = {E, mul(sub(m, n), mul(F, inv(n))), mul(sub(pow_si(n, 2), m), mul(P, inv(n)))};
                if (inc) s.push_back(neg(mul(ctx, {n, pow(delta, half), sin2phi(a[1]), inv(mul(integer(ctx, 2), nd))})));
                return mul(add(ctx, s), inv(mul(ctx, {integer(ctx, 2), sub(m, n), sub(n, one)})));
            }
            if (inc && k == 1) return inv(mul(pow(delta, half), nd));
            std::vector<Expr> s = {mul(E, inv(sub(m, one))), P};
            if (inc) s.push_back(neg(mul(ctx, {m, sin2phi(a[1]), inv(mul(ctx, {integer(ctx, 2), sub(m, one), pow(delta, half)}))})));
            return mul(add(ctx, s), inv(mul(integer(ctx, 2), sub(n, m))));
        }
        case Builtin::CarlsonRF: {  // d/dx_k R_F = -R_D(others, x_k)/6
            std::vector<Expr> o;
            for (size_t i = 0; i < 3; ++i)
                if (i != k) o.push_back(a[i]);
            return mul(q(-1, 6), rd(o[0], o[1], a[k]));
        }
        case Builtin::CarlsonRG: {  // d/dx_k R_G = (3 R_F - x_k R_D(others, x_k))/12
            std::vector<Expr> o;
            for (size_t i = 0; i < 3; ++i)
                if (i != k) o.push_back(a[i]);
            return mul(q(1, 12), sub(mul(integer(ctx, 3), B(Builtin::CarlsonRF, {a[0], a[1], a[2]})),
                                     mul(a[k], rd(o[0], o[1], a[k]))));
        }
        case Builtin::CarlsonRD: {
            const Expr &x = a[0], &y = a[1], &z = a[2];
            Expr D = call(c.head, a, ctx);
            if (k < 2) {  // (R_D(other, z, x_k) - R_D)/(2 (x_k - z))
                const Expr& o = a[1 - k];
                return mul(sub(rd(o, z, a[k]), D), inv(mul(integer(ctx, 2), sub(a[k], z))));
            }
            Expr zx = sub(z, x), zy = sub(z, y);
            return add(ctx, {neg(mul(ctx, {q(3, 2), pow(x, half), pow(y, half), pow(z, q(-3, 2)), inv(zx), inv(zy)})),
                             neg(mul(add(inv(zx), inv(zy)), D)),
                             mul(ctx, {q(3, 2), B(Builtin::CarlsonRF, {x, y, z}), inv(zx), inv(zy)})});
        }
        case Builtin::CarlsonRJ: {
            const Expr &x = a[0], &y = a[1], &z = a[2], &p = a[3];
            Expr J = call(c.head, a, ctx);
            if (k < 3) {  // (R_J - R_D(others, x_k))/(2 (p - x_k))
                std::vector<Expr> o;
                for (size_t i = 0; i < 3; ++i)
                    if (i != k) o.push_back(a[i]);
                return mul(sub(J, rd(o[0], o[1], a[k])), inv(mul(integer(ctx, 2), sub(p, a[k]))));
            }
            Expr px = sub(p, x), py = sub(p, y), pz = sub(p, z);
            Expr t = mul(ctx, {integer(ctx, 3),
                               add(ctx, {mul(ctx, {pow(x, half), pow(y, half), pow(z, half), inv(p)}),
                                         mul(p, B(Builtin::CarlsonRF, {x, y, z})),
                                         mul(integer(ctx, -2), B(Builtin::CarlsonRG, {x, y, z}))}),
                               inv(px), inv(py), inv(pz)});
            return mul(half, sub(t, mul(add(ctx, {inv(px), inv(py), inv(pz)}), J)));
        }
        case Builtin::CarlsonRC: {  // dx: (1/sqrt x - R_C)/(2 (x - y)), dy: (R_C - sqrt(x)/y)/(2 (x - y))
            const Expr &x = a[0], &y = a[1];
            Expr C = call(c.head, a, ctx);
            Expr d = inv(mul(integer(ctx, 2), sub(x, y)));
            return k == 0 ? mul(sub(pow(x, number(ctx, Num(-1, 2))), C), d) : mul(sub(C, mul(pow(x, half), inv(y))), d);
        }
        default:
            break;
    }
    throw UnsupportedDomainError("diff: '" + c.head->name + "' has no derivative rule");
}

// Jacobi functions: d/du sn = cn dn, cn' = -sn dn, dn' = -m sn cn, am' = dn; in m (Mathematica's D, with
// E(am(u|m)|m) for JacobiEpsilon).
Expr jacobi_partial(const CallNode& c, size_t k, Context* ctx) {
    const Expr &u = c.args[0], &m = c.args[1];
    auto J = [&](Builtin b) { return call(ctx->builtin(b), {u, m}, ctx); };
    auto inv = [&](const Expr& e) { return pow(e, ctx->minus_one()); };
    Expr sn = J(Builtin::JacobiSN), cn = J(Builtin::JacobiCN), dn = J(Builtin::JacobiDN);
    Builtin b = c.head->builtin;
    if (k == 0) {
        if (b == Builtin::JacobiSN) return mul(cn, dn);
        if (b == Builtin::JacobiCN) return neg(mul(sn, dn));
        if (b == Builtin::JacobiDN) return neg(mul(ctx, {m, sn, cn}));
        return dn;
    }
    Expr one = ctx->one(), m1 = sub(m, one);
    Expr eps = call(ctx->builtin(Builtin::EllipticEInc), {J(Builtin::JacobiAmplitude), m}, ctx);
    Expr base = add(mul(m1, u), eps);  // (m - 1) u + E(am|m)
    Expr den = inv(mul(ctx, {integer(ctx, 2), sub(one, m), m}));
    switch (b) {
        case Builtin::JacobiSN:  // cn dn ((1 - m) u - eps + m cd sn) / (2 (1 - m) m)
            return mul(ctx, {cn, dn, sub(mul(ctx, {m, cn, inv(dn), sn}), base), den});
        case Builtin::JacobiCN:
            return mul(ctx, {dn, sn, sub(base, mul(ctx, {m, cn, inv(dn), sn})), den});
        case Builtin::JacobiDN:  // cn sn (base - dn sc) / (2 (1 - m))
            return mul(ctx, {cn, sn, sub(base, mul(ctx, {dn, sn, inv(cn)})), inv(mul(integer(ctx, 2), sub(one, m)))});
        default:                 // (dn base - m cn sn) / (2 (m - 1) m)
            return mul(sub(mul(dn, base), mul(ctx, {m, cn, sn})), inv(mul(ctx, {integer(ctx, 2), m1, m})));
    }
}

Expr builtin_partial(const CallNode& c, size_t k, Context* ctx) {
    if (physics::is_special(c.head)) if (Expr v = physics::partial(c, k, ctx)) return v;
    const Expr& x = c.args[0];
    auto B = [&](Builtin b, const Expr& a) { return call(ctx->builtin(b), {a}, ctx); };
    const Expr& one = ctx->one();
    const Expr& half = ctx->half();
    auto mhalf = [ctx] { return number(ctx, Num(-1, 2)); };  // interned only where a rule needs it
    switch (c.head->builtin) {
        case Builtin::Exp: return B(Builtin::Exp, x);
        case Builtin::Log: return pow(x, ctx->minus_one());
        case Builtin::Sin: return B(Builtin::Cos, x);
        case Builtin::Cos: return neg(B(Builtin::Sin, x));
        case Builtin::Tan: return pow(B(Builtin::Cos, x), integer(ctx, -2));
        case Builtin::Sinh: return B(Builtin::Cosh, x);
        case Builtin::Cosh: return B(Builtin::Sinh, x);
        case Builtin::Tanh: return pow(B(Builtin::Cosh, x), integer(ctx, -2));
        case Builtin::Sec: return mul(B(Builtin::Sec, x), B(Builtin::Tan, x));            // sec' = sec tan
        case Builtin::Csc: return neg(mul(B(Builtin::Csc, x), B(Builtin::Cot, x)));       // csc' = -csc cot
        case Builtin::Cot: return neg(pow(B(Builtin::Csc, x), integer(ctx, 2)));          // cot' = -csc^2
        case Builtin::Sech: return neg(mul(B(Builtin::Sech, x), B(Builtin::Tanh, x)));    // sech' = -sech tanh
        case Builtin::Csch: return neg(mul(B(Builtin::Csch, x), B(Builtin::Coth, x)));    // csch' = -csch coth
        case Builtin::Coth: return neg(pow(B(Builtin::Csch, x), integer(ctx, 2)));        // coth' = -csch^2
        case Builtin::ASin: return pow(sub(one, pow_si(x, 2)), mhalf());
        case Builtin::ACos: return neg(pow(sub(one, pow_si(x, 2)), mhalf()));
        case Builtin::ATan: return pow(add(one, pow_si(x, 2)), ctx->minus_one());
        case Builtin::ASinh: return pow(add(pow_si(x, 2), one), mhalf());
        case Builtin::ACosh: return mul(ctx, {pow(sub(x, one), mhalf()), pow(add(x, one), mhalf())});
        case Builtin::ATanh: return pow(sub(one, pow_si(x, 2)), ctx->minus_one());
        case Builtin::Gamma:
            return mul(B(Builtin::Gamma, x), call(ctx->builtin(Builtin::PolyGamma), {ctx->zero(), x}, ctx));
        case Builtin::PolyGamma:
            if (k == 1) return call(c.head, {add(c.args[0], one), c.args[1]}, ctx);
            break;
        case Builtin::Erf: case Builtin::Erfc: {  // erf' = 2/sqrt(pi) exp(-x^2)
            Expr d = mul(ctx, {integer(ctx, 2), pow(constant(ctx, ConstantId::Pi), mhalf()), B(Builtin::Exp, neg(pow_si(x, 2)))});
            return c.head->builtin == Builtin::Erf ? d : neg(d);
        }
        case Builtin::BesselJ: case Builtin::BesselY: case Builtin::BesselI: case Builtin::BesselK: {
            if (k == 0) break;  // the order: a derivative head
            // J' = (J_{nu-1} - J_{nu+1})/2 (also Y), I' = (I_{nu-1} + I_{nu+1})/2, K' = -(K_{nu-1} + K_{nu+1})/2
            Expr lo = call(c.head, {sub(x, one), c.args[1]}, ctx), hi = call(c.head, {add(x, one), c.args[1]}, ctx);
            Builtin b = c.head->builtin;
            if (b == Builtin::BesselI) return mul(half, add(lo, hi));
            if (b == Builtin::BesselK) return mul(number(ctx, Num(-1, 2)), add(lo, hi));
            return mul(half, sub(lo, hi));
        }
        case Builtin::AiryAi: return B(Builtin::AiryAiPrime, x);
        case Builtin::AiryBi: return B(Builtin::AiryBiPrime, x);
        case Builtin::AiryAiPrime: return mul(x, B(Builtin::AiryAi, x));
        case Builtin::AiryBiPrime: return mul(x, B(Builtin::AiryBi, x));
        case Builtin::EllipticK:  // K'(m) = (E - (1 - m) K) / (2 m (1 - m))
            return mul(sub(B(Builtin::EllipticE, x), mul(sub(one, x), B(Builtin::EllipticK, x))),
                       pow(mul(ctx, {integer(ctx, 2), x, sub(one, x)}), ctx->minus_one()));
        case Builtin::EllipticE:  // E'(m) = (E - K) / (2 m)
            return mul(sub(B(Builtin::EllipticE, x), B(Builtin::EllipticK, x)), pow(mul(integer(ctx, 2), x), ctx->minus_one()));
        case Builtin::ExpIntegralEi: return mul(B(Builtin::Exp, x), pow(x, ctx->minus_one()));
        case Builtin::SinIntegral: return mul(B(Builtin::Sin, x), pow(x, ctx->minus_one()));
        case Builtin::CosIntegral: return mul(B(Builtin::Cos, x), pow(x, ctx->minus_one()));
        case Builtin::SinhIntegral: return mul(B(Builtin::Sinh, x), pow(x, ctx->minus_one()));
        case Builtin::CoshIntegral: return mul(B(Builtin::Cosh, x), pow(x, ctx->minus_one()));
        case Builtin::LogIntegral: return pow(B(Builtin::Log, x), ctx->minus_one());
        case Builtin::Erfi:  // erfi' = 2/sqrt(pi) exp(x^2)
            return mul(ctx, {integer(ctx, 2), pow(constant(ctx, ConstantId::Pi), mhalf()), B(Builtin::Exp, pow_si(x, 2))});
        case Builtin::FresnelS: case Builtin::FresnelC: {  // S' = sin(pi x^2/2), C' = cos(pi x^2/2)
            Expr a = mul(ctx, {half, constant(ctx, ConstantId::Pi), pow_si(x, 2)});
            return B(c.head->builtin == Builtin::FresnelS ? Builtin::Sin : Builtin::Cos, a);
        }
        case Builtin::PolyLog:  // d/dz Li_s(z) = Li_{s-1}(z)/z; the order: a derivative head
            if (k == 1)
                return mul(call(c.head, {sub(x, one), c.args[1]}, ctx), pow(c.args[1], ctx->minus_one()));
            break;
        case Builtin::EllipticF: case Builtin::EllipticEInc: case Builtin::EllipticPi: case Builtin::EllipticPiInc:
        case Builtin::CarlsonRF: case Builtin::CarlsonRD: case Builtin::CarlsonRJ: case Builtin::CarlsonRC:
        case Builtin::CarlsonRG:
            return elliptic_partial(c, k, ctx);
        case Builtin::JacobiSN: case Builtin::JacobiCN: case Builtin::JacobiDN: case Builtin::JacobiAmplitude:
            return jacobi_partial(c, k, ctx);
        case Builtin::WeierstrassP: case Builtin::WeierstrassPPrime: case Builtin::WeierstrassZeta:
        case Builtin::WeierstrassSigma: {
            if (k != 0) break;  // in the invariants: a derivative head
            auto W = [&](Builtin b) { return call(ctx->builtin(b), c.args, ctx); };
            switch (c.head->builtin) {
                case Builtin::WeierstrassP: return W(Builtin::WeierstrassPPrime);
                case Builtin::WeierstrassPPrime:  // p'' = 6 p^2 - g2/2
                    return sub(mul(integer(ctx, 6), pow_si(W(Builtin::WeierstrassP), 2)), mul(half, c.args[1]));
                case Builtin::WeierstrassZeta: return neg(W(Builtin::WeierstrassP));
                default: return mul(W(Builtin::WeierstrassZeta), W(Builtin::WeierstrassSigma));
            }
        }
        case Builtin::Hypergeometric0F1: case Builtin::Hypergeometric0F1Regularized: case Builtin::Hypergeometric1F1:
        case Builtin::Hypergeometric1F1Regularized: case Builtin::HypergeometricU: case Builtin::Hypergeometric2F1:
        case Builtin::Hypergeometric2F1Regularized:  // d/dz (hypergeom/heads.cpp); parameters: a derivative head
            if (k + 1 == c.args.size()) return hypergeom::z_derivative(c, ctx);
            break;
        case Builtin::AppellF1: case Builtin::AppellF2: case Builtin::AppellF3: case Builtin::AppellF4:
            if (Expr d = hypergeom::appell_partial(c, k, ctx)) return d;  // x, y; parameters: a derivative head
            break;
        case Builtin::LegendreP: case Builtin::LegendreP3: case Builtin::LegendreP4: case Builtin::LegendreQ:
        case Builtin::LegendreQ3: case Builtin::LegendreQ4: {
            // (x^2 - 1) dF/dx = nu x F_nu - (nu + mu) F_(nu-1) for P and Q of every type (DLMF 14.10.4-5);
            // the degree, order and type: derivative heads / constants.
            if (k + 1 != c.args.size()) break;
            std::vector<Expr> lower = c.args;
            lower[0] = sub(c.args[0], one);
            Expr mu = c.args.size() >= 3 ? c.args[1] : ctx->zero();
            const Expr& z = c.args.back();
            Expr num = sub(mul(ctx, {c.args[0], z, call(c.head, c.args, ctx)}),
                           mul(add(c.args[0], mu), call(c.head, lower, ctx)));
            return mul(num, pow(sub(pow_si(z, 2), one), ctx->minus_one()));
        }
        case Builtin::ParabolicCylinderD:  // d/dz D_nu(z) = z/2 D_nu(z) - D_(nu+1)(z) (DLMF 12.8.3); nu: a derivative head
            if (k == 1)
                return sub(mul(ctx, {half, c.args[1], call(c.head, c.args, ctx)}), call(c.head, {add(c.args[0], one), c.args[1]}, ctx));
            break;
        case Builtin::GammaUpper: case Builtin::GammaRegularized:  // d/dz Gamma(a, z) = -z^(a-1) exp(-z) (and / Gamma(a)); d/da: a derivative head
            if (k == 1) {
                Expr d = neg(mul(pow(c.args[1], sub(x, one)), B(Builtin::Exp, neg(c.args[1]))));
                return c.head->builtin == Builtin::GammaUpper ? d : mul(d, pow(B(Builtin::Gamma, x), ctx->minus_one()));
            }
            break;
        case Builtin::ProductLog: case Builtin::ProductLog2: {  // W' = W / (z (1 + W)); the branch: discrete
            if (k + 1 != c.args.size()) throw UnsupportedDomainError("diff: the branch of productLog is discrete");
            Expr w = call(c.head, c.args, ctx);
            return mul(w, pow(mul(c.args.back(), add(one, w)), ctx->minus_one()));
        }
        case Builtin::ExpIntegralE:  // d/dz E_n(z) = -E_{n-1}(z)
            if (k == 1) return neg(call(c.head, {sub(x, one), c.args[1]}, ctx));
            break;
        case Builtin::ATan2: {  // d atan2(y, x) = (x dy - y dx) / (x^2 + y^2)
            const Expr& y = c.args[0];
            const Expr& xx = c.args[1];
            Expr r2 = pow(add(pow_si(xx, 2), pow_si(y, 2)), ctx->minus_one());
            return k == 0 ? mul(xx, r2) : neg(mul(y, r2));
        }
        default:
            break;
    }
    (void)half;
    // No closed form (e.g. zeta, polygamma in its order): a derivative head.
    std::vector<int> orders(c.args.size(), 0);
    orders[k] = 1;
    return call(ctx->derivative(c.head, orders), c.args, ctx);
}

size_t kid_count(const Expr& n) {
    switch (n.kind()) {
        case Kind::Call: return as<CallNode>(n).args.size();
        case Kind::Pow: return 2;
        case Kind::Mul: return as<MulNode>(n).factors.size();
        case Kind::Add: return as<AddNode>(n).terms.size();
        default: return 0;
    }
}

const Expr& kid(const Expr& n, size_t i) {
    switch (n.kind()) {
        case Kind::Call: return as<CallNode>(n).args[i];
        case Kind::Pow: return i == 0 ? as<PowNode>(n).base : as<PowNode>(n).exp;
        case Kind::Mul: return as<MulNode>(n).factors[i];
        default: return as<AddNode>(n).terms[i];
    }
}

// A canonical expression p with add({p}) == p: everything except sums and a numeric multiple of one sum
// (which add distributes).
bool add_identity(const Expr& p) {
    if (p.kind() == Kind::Add) return false;
    if (p.kind() == Kind::Mul) {
        auto& m = as<MulNode>(p);
        return !(m.factors.size() == 1 && m.factors[0].kind() == Kind::Add);
    }
    return true;
}

class Differentiator {
public:
    Differentiator(const Expr& var) : x_(var), ctx_(var.ctx()) {}

    // Post-order traversal fused with the memo (children left to right, as postorder()).
    Expr d(const Expr& root) {
        if (is_boolean(root) && depends_on(root, x_))
            throw UnsupportedDomainError("diff: a predicate depending on the variable is a step function "
                                         "without a derivative here; write the expression with piecewise");
        SmallVector<std::pair<const Expr*, size_t>, 32> stack;
        stack.push_back({&root, 0});
        while (!stack.empty()) {
            auto& [n, i] = stack.back();
            if (i < kid_count(*n)) {
                const Expr& k = kid(*n, i++);
                if (!memo_.find(k)) stack.push_back({&k, 0});
                continue;
            }
            const Expr& node = *n;
            stack.pop_back();
            if (memo_.find(node)) continue;  // shared child reached twice on the stack
            check_deadline();
            memo_.emplace(node, step(node));
        }
        return memo_.at(root);
    }

    // With the post-order of root precomputed (shared between variables).
    Expr d(const Expr& root, const std::vector<Expr>& order) {
        if (is_boolean(root) && depends_on(root, x_))
            throw UnsupportedDomainError("diff: a predicate depending on the variable is a step function "
                                         "without a derivative here; write the expression with piecewise");
        memo_.reserve(order.size());
        for (const Expr& n : order) {
            check_deadline();
            memo_.emplace(n, step(n));
        }
        return memo_.at(root);
    }

private:
    // A visited node depends on x exactly when its derivative is nonzero
    // (L0 never folds a dependent expression to a constant).
    bool dep(const Expr& n) const {
        const Expr& d = memo_.at(n);
        return !(d.kind() == Kind::Number && num_of(d).is_zero());
    }

    bool any_child_dep(const Expr& n) const {
        switch (n.kind()) {
            case Kind::Add:
                for (auto& t : as<AddNode>(n).terms)
                    if (dep(t)) return true;
                return false;
            case Kind::Mul:
                for (auto& f : as<MulNode>(n).factors)
                    if (dep(f)) return true;
                return false;
            case Kind::Pow:
                return dep(as<PowNode>(n).base) || dep(as<PowNode>(n).exp);
            case Kind::Call:
                for (auto& a : as<CallNode>(n).args)
                    if (dep(a)) return true;
                return false;
            default:
                return false;
        }
    }

    static bool is_boolean(const Expr& n) {
        if (n.kind() != Kind::Call) return false;
        const Head* h = as<CallNode>(n).head;
        if (h->is_derivative()) return false;
        if (h->special == Special::And || h->special == Special::Or) return true;
        switch (h->builtin) {
            case Builtin::Lt: case Builtin::Le: case Builtin::Eq: case Builtin::Ne: case Builtin::Not:
            case Builtin::True: case Builtin::False: return true;
            default: return false;
        }
    }

    Expr step(const Expr& n) {
        if (n.kind() == Kind::Symbol) return n == x_ ? ctx_->one() : ctx_->zero();
        // Predicates are only differentiated as conditions of piecewise, where they are kept; as a value
        // (a step function) they have no derivative here.
        if (is_boolean(n)) return ctx_->zero();
        if (n.kind() == Kind::Call && as<CallNode>(n).head->special == Special::Piecewise) {
            // piecewise(v1, c1, ..., d)' = piecewise(v1', c1, ..., d') (undefined on the boundaries)
            auto& a = as<CallNode>(n).args;
            std::vector<Expr> out;
            for (size_t i = 0; i + 1 < a.size(); i += 2) {
                out.push_back(memo_.at(a[i]));
                out.push_back(a[i + 1]);
            }
            out.push_back(memo_.at(a.back()));
            return call(as<CallNode>(n).head, out, ctx_);
        }
        if (n.kind() == Kind::Call && (as<CallNode>(n).head->special == Special::Min ||
                                       as<CallNode>(n).head->special == Special::Max)) {
            // min(a1, ..., ak)' = piecewise(a1', a1 <= a2 && ... && a1 <= ak, a2', ..., ak') (undefined where
            // two arguments meet with different slopes); max with >=.
            auto& a = as<CallNode>(n).args;
            bool is_min = as<CallNode>(n).head->special == Special::Min;
            const Head* le = ctx_->builtin(Builtin::Le);
            std::vector<Expr> out;
            for (size_t i = 0; i + 1 < a.size(); ++i) {
                std::vector<Expr> conds;
                for (size_t j = i + 1; j < a.size(); ++j)
                    conds.push_back(is_min ? call(le, {a[i], a[j]}, ctx_) : call(le, {a[j], a[i]}, ctx_));
                out.push_back(memo_.at(a[i]));
                out.push_back(call(ctx_->function("and", -1), conds, ctx_));
            }
            out.push_back(memo_.at(a.back()));
            return call(ctx_->function("piecewise", -1), out, ctx_);
        }
        for (size_t i = 0, nk = kid_count(n); i < nk; ++i)
            if (const Expr& k = kid(n, i); is_boolean(k) && depends_on(k, x_))
                throw UnsupportedDomainError("diff: a predicate depending on the variable is a step function "
                                             "without a derivative here; write the expression with piecewise");
        if (!any_child_dep(n)) return ctx_->zero();
        if (binds_symbol(n)) return ratint::root_sum_diff(n, x_);
        switch (n.kind()) {
            case Kind::Add: {
                auto& a = as<AddNode>(n);
                std::vector<Expr> parts;
                parts.reserve(a.terms.size());
                for (size_t i = 0; i < a.terms.size(); ++i) parts.push_back(scale(a.coeffs[i], memo_.at(a.terms[i])));
                return add(ctx_, parts);
            }
            case Kind::Mul: {
                auto& m = as<MulNode>(n);
                std::vector<Expr> parts;
                parts.reserve(m.factors.size());
                // the coefficient as a leading factor (a unit coefficient is left out: mul ignores it)
                std::vector<Expr> prod;
                prod.reserve(m.factors.size() + 1);
                if (!m.coeff.is_one()) prod.push_back(number(ctx_, m.coeff));
                const size_t lead = prod.size();
                for (size_t i = 0; i < m.factors.size(); ++i) {
                    if (!dep(m.factors[i])) continue;
                    prod.resize(lead);
                    for (size_t j = 0; j < m.factors.size(); ++j)
                        prod.push_back(j == i ? memo_.at(m.factors[i]) : m.factors[j]);
                    parts.push_back(mul(ctx_, prod));
                }
                return sum(parts);
            }
            case Kind::Pow: {
                auto& p = as<PowNode>(n);
                const Expr& b = p.base;
                const Expr& e = p.exp;
                if (!dep(e))  // e b^(e-1) b'
                    return mul(ctx_, {e, pow(b, is_number(e) ? number(ctx_, num_of(e) - Num(1)) : sub(e, ctx_->one())),
                                      memo_.at(b)});
                // b^e (e' log b + e b'/b)
                Expr logb = call(ctx_->builtin(Builtin::Log), {b}, ctx_);
                Expr inner = add(mul(memo_.at(e), logb), mul(ctx_, {e, memo_.at(b), pow(b, ctx_->minus_one())}));
                return mul(n, inner);
            }
            case Kind::Call: {
                auto& c = as<CallNode>(n);
                std::vector<Expr> parts;
                if (c.head->special == Special::NCMul) {
                    // Ordered (noncommutative) product rule: replace one factor at a time.
                    for (size_t k = 0; k < c.args.size(); ++k) {
                        if (!dep(c.args[k])) continue;
                        std::vector<Expr> a = c.args;
                        a[k] = memo_.at(c.args[k]);
                        parts.push_back(call(c.head, a, ctx_));
                    }
                    return add(ctx_, parts);
                }
                if (!c.head->is_derivative() && x_.kind() == Kind::Symbol &&
                    (as<SymbolNode>(x_).assumptions & kReal)) {
                    // Projections are not holomorphic: with respect to a real variable,
                    // d re(f) = re(f'), d |f| = re(conj(f) f')/|f|, d arg(f) = im(f'/f). For a variable
                    // not known to be real the derivative stays unevaluated (as Mathematica's Abs'[x]).
                    const Expr& f = c.args[0];
                    auto B = [&](Builtin b, const Expr& a) { return call(ctx_->builtin(b), {a}, ctx_); };
                    switch (c.head->builtin) {
                        case Builtin::Re: return B(Builtin::Re, memo_.at(f));
                        case Builtin::Im: return B(Builtin::Im, memo_.at(f));
                        case Builtin::Conjugate: return B(Builtin::Conjugate, memo_.at(f));
                        case Builtin::Abs:
                            return mul(B(Builtin::Re, mul(B(Builtin::Conjugate, f), memo_.at(f))),
                                       pow(n, ctx_->minus_one()));
                        case Builtin::Arg: return B(Builtin::Im, mul(memo_.at(f), pow(f, ctx_->minus_one())));
                        default: break;
                    }
                }
                for (size_t k = 0; k < c.args.size(); ++k) {
                    if (!dep(c.args[k])) continue;
                    Expr partial;
                    if (c.head->arity < 0) {
                        partial = variadic_partial(c, k, ctx_);
                    } else if (c.head->builtin != Builtin::None && !c.head->is_derivative()) {
                        partial = builtin_partial(c, k, ctx_);
                    } else {
                        std::vector<int> orders(c.args.size(), 0);
                        orders[k] = 1;
                        partial = call(ctx_->derivative(c.head, orders), c.args, ctx_);
                    }
                    const Expr& da = memo_.at(c.args[k]);
                    parts.push_back(is_one(da) ? partial : mul(partial, da));  // mul(p, 1) is p (canonical)
                }
                return sum(parts);
            }
            default:
                return ctx_->zero();
        }
    }

    // add(parts) without the accumulator when there is a single part that add would return unchanged.
    Expr sum(std::vector<Expr>& parts) {
        if (parts.size() == 1 && add_identity(parts[0])) return std::move(parts[0]);
        return add(ctx_, parts);
    }

    Expr x_;
    Context* ctx_;
    DiffMemo memo_;
};

}  // namespace

std::vector<Expr> gradient(const Expr& f, const std::vector<Expr>& vars) {
    for (const Expr& v : vars)
        if (v.kind() != Kind::Symbol) throw UnsupportedDomainError("gradient: variables must be symbols");
    Context* ctx = f.ctx();
    std::vector<Expr> order = postorder(f);  // children before parents
    // Nodes that depend on some variable: only they carry adjoints.
    ExprSet wanted(vars.begin(), vars.end());
    ExprMap<bool> dep;
    for (const Expr& n : order) {
        bool d = n.kind() == Kind::Symbol && wanted.count(n);
        if (!d)
            for (const Expr& k : children(n))
                if (dep[k]) { d = true; break; }
        dep[n] = d;
    }
    ExprMap<std::vector<Expr>> contrib;  // adjoint contributions, summed once per node
    contrib[f].push_back(ctx->one());
    ExprMap<Expr> adj;
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        check_deadline();
        const Expr& n = *it;
        auto ci = contrib.find(n);
        if (ci == contrib.end() || !dep[n]) continue;
        Expr a = add(ctx, ci->second);
        contrib.erase(ci);
        adj[n] = a;
        if (is_zero(a)) continue;
        auto push = [&](const Expr& c, const Expr& partial) {
            if (dep[c]) contrib[c].push_back(mul(a, partial));
        };
        switch (n.kind()) {
            case Kind::Add: {
                auto& s = as<AddNode>(n);
                for (size_t i = 0; i < s.terms.size(); ++i) push(s.terms[i], number(ctx, s.coeffs[i]));
                break;
            }
            case Kind::Mul: {
                auto& m = as<MulNode>(n);
                for (size_t i = 0; i < m.factors.size(); ++i) {
                    if (!dep[m.factors[i]]) continue;
                    std::vector<Expr> others{number(ctx, m.coeff)};
                    for (size_t j = 0; j < m.factors.size(); ++j)
                        if (j != i) others.push_back(m.factors[j]);
                    push(m.factors[i], mul(ctx, others));
                }
                break;
            }
            case Kind::Pow: {
                auto& p = as<PowNode>(n);
                if (dep[p.base]) push(p.base, mul(p.exp, pow(p.base, sub(p.exp, ctx->one()))));
                if (dep[p.exp]) push(p.exp, mul(n, call(ctx->builtin(Builtin::Log), {p.base}, ctx)));
                break;
            }
            case Kind::Call: {
                auto& c = as<CallNode>(n);
                if (binds_symbol(n)) throw UnsupportedDomainError("gradient: rootSum needs diff");
                if (c.head->special == Special::NCMul) {  // the forward rule keeps the order
                    for (size_t k = 0; k < c.args.size(); ++k)
                        if (dep[c.args[k]])
                            throw UnsupportedDomainError("gradient: noncommutative products need diff");
                    break;
                }
                for (size_t k = 0; k < c.args.size(); ++k) {
                    if (!dep[c.args[k]]) continue;
                    Expr partial;
                    if (c.head->arity < 0) {
                        partial = variadic_partial(c, k, ctx);
                    } else if (c.head->builtin != Builtin::None && !c.head->is_derivative()) {
                        partial = builtin_partial(c, k, ctx);
                    } else {
                        std::vector<int> orders(c.args.size(), 0);
                        orders[k] = 1;
                        partial = call(ctx->derivative(c.head, orders), c.args, ctx);
                    }
                    push(c.args[k], partial);
                }
                break;
            }
            default:
                break;
        }
    }
    std::vector<Expr> out;
    out.reserve(vars.size());
    for (const Expr& v : vars) {
        auto it = adj.find(v);
        out.push_back(it == adj.end() ? ctx->zero() : it->second);
    }
    return out;
}

std::vector<std::vector<Expr>> hessian(const Expr& f, const std::vector<Expr>& vars) {
    std::vector<Expr> g = gradient(f, vars);
    size_t n = vars.size();
    std::vector<std::vector<Expr>> h(n, std::vector<Expr>(n));
    for (size_t i = 0; i < n; ++i) {
        std::vector<Expr> rest(vars.begin() + (long)i, vars.end());
        std::vector<Expr> gi = gradient(g[i], rest);
        for (size_t j = i; j < n; ++j) h[i][j] = h[j][i] = gi[j - i];
    }
    return h;
}

std::vector<std::vector<Expr>> jacobian(const std::vector<Expr>& fs, const std::vector<Expr>& vars) {
    for (const Expr& v : vars)
        if (v.kind() != Kind::Symbol) throw UnsupportedDomainError("jacobian: variables must be symbols");
    std::vector<std::vector<Expr>> out(fs.size());
    auto rows = [&](size_t lo, size_t hi) {
        for (size_t i = lo; i < hi; ++i) {
            const Expr& f = fs[i];
            std::vector<Expr> order = postorder(f);
            ExprSet present;
            for (const Expr& n : order)
                if (n.kind() == Kind::Symbol) present.insert(n);
            std::vector<Expr> row(vars.size(), f.ctx()->zero());
            for (size_t j = 0; j < vars.size(); ++j)
                if (present.count(vars[j])) row[j] = Differentiator(vars[j]).d(f, order);
            out[i] = std::move(row);
        }
    };
    // Rows are independent and interning is thread-safe: split large
    // matrices over the worker threads (the result does not depend on it).
    // Small matrices stay serial: shared reference counts make threads slower.
    size_t workers = fs.size() * vars.size() < 100000 ? 1 : std::min<size_t>((size_t)get_threads(), fs.size() / 16);
    if (workers <= 1) {
        rows(0, fs.size());
        return out;
    }
    size_t chunk = (fs.size() + workers - 1) / workers;
    parallel_for((int)workers, [&](int w) { rows((size_t)w * chunk, std::min(fs.size(), ((size_t)w + 1) * chunk)); });
    return out;
}

namespace {

// All derivatives d^k e / dx^k for k = 0..n at once, bottom-up over the DAG:
// Leibniz' rule for products, and for b^e, exp, log, sin and cos the
// recurrences that follow from their first-order differential equations
// (b h' = e b' h, h' = u' h, u h' = u', s' = u' c, c' = -u' s). The results
// are compact (like Mathematica's D[f, {x, n}]); other nodes fall back to
// repeated first derivatives.
class SeqDifferentiator {
public:
    SeqDifferentiator(const Expr& var, int n) : x_(var), n_(n), ctx_(var.ctx()) {
        binom_.assign(n + 2, std::vector<Num>(n + 2, Num(0)));
        for (int i = 0; i <= n + 1; ++i) {
            binom_[i][0] = Num(1);
            for (int j = 1; j <= i; ++j) binom_[i][j] = binom_[i - 1][j - 1] + (j < i ? binom_[i - 1][j] : Num(0));
        }
    }

    Expr d(const Expr& root) {
        for (const Expr& n : postorder(root)) {
            check_deadline();
            memo_.emplace(n, seq(n));
        }
        return memo_.at(root)[n_];
    }

private:
    using Seq = std::vector<Expr>;

    bool constant(const Seq& s) const {
        for (int k = 1; k <= n_; ++k)
            if (!(s[k].kind() == Kind::Number && num_of(s[k]).is_zero())) return false;
        return true;
    }
    Seq constant_seq(const Expr& e) const {
        Seq s(n_ + 1, ctx_->zero());
        s[0] = e;
        return s;
    }
    // sum_j C(k, j) a[j + sa] b[k - j + sb] for j = j0..k
    Expr conv(const Seq& a, int sa, const Seq& b, int sb, int k, int j0 = 0) const {
        std::vector<Expr> parts;
        for (int j = j0; j <= k; ++j) {
            const Expr &x = a[j + sa], &y = b[k - j + sb];
            if (is_zero(x) || is_zero(y)) continue;
            parts.push_back(scale(binom_[k][j], mul(x, y)));
        }
        return add(ctx_, parts);
    }

    Seq seq(const Expr& n) {
        switch (n.kind()) {
            case Kind::Symbol: {
                Seq s = constant_seq(n);
                if (n == x_ && n_ >= 1) s[1] = ctx_->one();
                return s;
            }
            case Kind::Number: case Kind::Constant:
                return constant_seq(n);
            default: break;
        }
        bool dependent = false;
        for (const Expr& c : children(n))
            if (!constant(memo_.at(c))) { dependent = true; break; }
        if (!dependent) return constant_seq(n);
        switch (n.kind()) {
            case Kind::Add: {
                auto& a = as<AddNode>(n);
                Seq s(n_ + 1);
                for (int k = 0; k <= n_; ++k) {
                    std::vector<Expr> parts;
                    if (k == 0) parts.push_back(number(ctx_, a.constant));
                    for (size_t i = 0; i < a.terms.size(); ++i) parts.push_back(scale(a.coeffs[i], memo_.at(a.terms[i])[k]));
                    s[k] = add(ctx_, parts);
                }
                s[0] = n;
                return s;
            }
            case Kind::Mul: {
                auto& m = as<MulNode>(n);
                Seq acc = memo_.at(m.factors[0]);
                for (size_t i = 1; i < m.factors.size(); ++i) {
                    const Seq& b = memo_.at(m.factors[i]);
                    Seq next(n_ + 1);
                    for (int k = 0; k <= n_; ++k) next[k] = conv(acc, 0, b, 0, k);
                    acc = std::move(next);
                }
                for (int k = 0; k <= n_; ++k) acc[k] = scale(m.coeff, acc[k]);
                acc[0] = n;
                return acc;
            }
            case Kind::Pow: {
                auto& p = as<PowNode>(n);
                const Seq& b = memo_.at(p.base);
                if (!constant(memo_.at(p.exp))) break;
                // b h' = e b' h: h^(k+1) = (e sum_j C(k,j) b^(j+1) h^(k-j) - sum_{j>=1} C(k,j) b^(j) h^(k+1-j)) / b
                Seq h(n_ + 1, ctx_->zero());
                h[0] = n;
                Expr inv_b = pow(p.base, ctx_->minus_one());
                for (int k = 0; k < n_; ++k) {
                    Expr t1 = mul(p.exp, conv(b, 1, h, 0, k));
                    std::vector<Expr> parts{t1};
                    for (int j = 1; j <= k; ++j)
                        if (!is_zero(b[j]) && !is_zero(h[k + 1 - j]))
                            parts.push_back(neg(scale(binom_[k][j], mul(b[j], h[k + 1 - j]))));
                    h[k + 1] = mul(add(ctx_, parts), inv_b);
                }
                return h;
            }
            case Kind::Call: {
                auto& c = as<CallNode>(n);
                if (c.args.size() != 1 || c.head->is_derivative()) break;
                const Seq& u = memo_.at(c.args[0]);
                Builtin b = c.head->builtin;
                if (b == Builtin::Exp) {
                    Seq h(n_ + 1, ctx_->zero());
                    h[0] = n;
                    for (int k = 0; k < n_; ++k) h[k + 1] = conv(u, 1, h, 0, k);
                    return h;
                }
                if (b == Builtin::Log) {
                    Seq h(n_ + 1, ctx_->zero());
                    h[0] = n;
                    Expr inv_u = pow(c.args[0], ctx_->minus_one());
                    for (int k = 0; k < n_; ++k) {
                        std::vector<Expr> parts{u[k + 1]};
                        for (int j = 1; j <= k; ++j)
                            if (!is_zero(u[j]) && !is_zero(h[k + 1 - j]))
                                parts.push_back(neg(scale(binom_[k][j], mul(u[j], h[k + 1 - j]))));
                        h[k + 1] = mul(add(ctx_, parts), inv_u);
                    }
                    return h;
                }
                if (b == Builtin::Sin || b == Builtin::Cos) {
                    Expr sn = call(ctx_->builtin(Builtin::Sin), {c.args[0]}, ctx_);
                    Expr cs = call(ctx_->builtin(Builtin::Cos), {c.args[0]}, ctx_);
                    Seq S(n_ + 1, ctx_->zero()), Cq(n_ + 1, ctx_->zero());
                    S[0] = sn;
                    Cq[0] = cs;
                    for (int k = 0; k < n_; ++k) {
                        S[k + 1] = conv(u, 1, Cq, 0, k);
                        Cq[k + 1] = neg(conv(u, 1, S, 0, k));
                    }
                    return b == Builtin::Sin ? S : Cq;
                }
                break;
            }
            default: break;
        }
        // Fallback: repeated first derivatives of this node.
        Seq h(n_ + 1, ctx_->zero());
        h[0] = n;
        for (int k = 1; k <= n_; ++k) h[k] = Differentiator(x_).d(h[k - 1]);
        return h;
    }

    Expr x_;
    int n_;
    Context* ctx_;
    std::vector<std::vector<Num>> binom_;
    ExprMap<Seq> memo_;
};

}  // namespace

Expr diff(const Expr& e, const Expr& var, int n) {
    check_same_context(e, var);
    if (var.kind() != Kind::Symbol) throw UnsupportedDomainError("diff: the variable must be a symbol");
    if (n < 0) throw UnsupportedDomainError("diff: the order must be non-negative");
    if (n == 0) return e;
    if (n == 1) return Differentiator(var).d(e);
    return SeqDifferentiator(var, n).d(e);
}

NodeStats node_stats(const Expr& e) {
    NodeStats s;
    ExprMap<std::pair<double, size_t>> memo;  // tree size, depth
    for (const Expr& n : postorder(e)) {
        double size = 1;
        size_t depth = 0;
        for (auto& k : children(n)) {
            auto& [ks, kd] = memo.at(k);
            size += ks;
            depth = std::max(depth, kd + 1);
        }
        memo.emplace(n, std::make_pair(size, depth));
        ++s.unique_nodes;
    }
    s.tree_size = memo.at(e).first;
    s.depth = memo.at(e).second;
    return s;
}

}  // namespace wolfsymb
