#include "core/deadline.hpp"
#include "expr/ops.hpp"

#include <algorithm>
#include <functional>

namespace wolfsymb {

std::vector<Expr> postorder(const Expr& root) {
    std::vector<Expr> out;
    ExprSet seen;
    // Iterative DFS: (node, next child index).
    std::vector<std::pair<Expr, size_t>> stack;
    std::vector<std::vector<Expr>> kids_stack;
    stack.push_back({root, 0});
    kids_stack.push_back(children(root));
    seen.insert(root);
    while (!stack.empty()) {
        auto& [node, i] = stack.back();
        auto& kids = kids_stack.back();
        if (i < kids.size()) {
            Expr k = kids[i++];
            if (seen.insert(k).second) {
                std::vector<Expr> kk = children(k);
                stack.push_back({k, 0});
                kids_stack.push_back(std::move(kk));
            }
        } else {
            out.push_back(node);
            stack.pop_back();
            kids_stack.pop_back();
        }
    }
    return out;
}

// Bottom-up memoised map: f(node, new_children) -> new node.
static Expr map_bottom_up(const Expr& root, const std::function<Expr(const Expr&, std::vector<Expr>&)>& f) {
    ExprMap<Expr> memo;
    for (const Expr& n : postorder(root)) {
        check_deadline();
        std::vector<Expr> kids = children(n);
        for (auto& k : kids) k = memo.at(k);
        memo.emplace(n, f(n, kids));
    }
    return memo.at(root);
}

std::vector<Expr> free_symbols(const Expr& e) {
    std::vector<Expr> out;
    for (const Expr& n : postorder(e))
        if (n.kind() == Kind::Symbol) out.push_back(n);
    std::sort(out.begin(), out.end(), [](const Expr& a, const Expr& b) { return compare(a, b) < 0; });
    return out;
}

bool depends_on(const Expr& e, const Expr& sym) {
    if (e == sym) return true;
    for (const Expr& n : postorder(e))
        if (n == sym) return true;
    return false;
}

bool has_kind(const Expr& e, Kind k) {
    for (const Expr& n : postorder(e))
        if (n.kind() == k) return true;
    return false;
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
Expr builtin_partial(const CallNode& c, size_t k, Context* ctx) {
    const Expr& x = c.args[0];
    auto B = [&](Builtin b, const Expr& a) { return call(ctx->builtin(b), {a}, ctx); };
    auto one = ctx->one();
    auto half = ctx->half();
    auto mhalf = number(ctx, Num(-1, 2));
    switch (c.head->builtin) {
        case Builtin::Exp: return B(Builtin::Exp, x);
        case Builtin::Log: return pow(x, ctx->minus_one());
        case Builtin::Sin: return B(Builtin::Cos, x);
        case Builtin::Cos: return neg(B(Builtin::Sin, x));
        case Builtin::Tan: return pow(B(Builtin::Cos, x), integer(ctx, -2));
        case Builtin::Sinh: return B(Builtin::Cosh, x);
        case Builtin::Cosh: return B(Builtin::Sinh, x);
        case Builtin::Tanh: return pow(B(Builtin::Cosh, x), integer(ctx, -2));
        case Builtin::ASin: return pow(sub(one, pow_si(x, 2)), mhalf);
        case Builtin::ACos: return neg(pow(sub(one, pow_si(x, 2)), mhalf));
        case Builtin::ATan: return pow(add(one, pow_si(x, 2)), ctx->minus_one());
        case Builtin::ASinh: return pow(add(pow_si(x, 2), one), mhalf);
        case Builtin::ACosh: return mul(ctx, {pow(sub(x, one), mhalf), pow(add(x, one), mhalf)});
        case Builtin::ATanh: return pow(sub(one, pow_si(x, 2)), ctx->minus_one());
        case Builtin::Gamma:
            return mul(B(Builtin::Gamma, x), call(ctx->builtin(Builtin::PolyGamma), {ctx->zero(), x}, ctx));
        case Builtin::PolyGamma:
            if (k == 1) return call(c.head, {add(c.args[0], one), c.args[1]}, ctx);
            break;
        default:
            break;
    }
    (void)half;
    // No closed form (e.g. zeta, polygamma in its order): a derivative head.
    std::vector<int> orders(c.args.size(), 0);
    orders[k] = 1;
    return call(ctx->derivative(c.head, orders), c.args, ctx);
}

class Differentiator {
public:
    Differentiator(const Expr& var) : x_(var), ctx_(var.ctx()) {}

    Expr d(const Expr& root) {
        for (const Expr& n : postorder(root)) {
            check_deadline();
            memo_.emplace(n, step(n));
        }
        return memo_.at(root);
    }

private:
    bool dep(const Expr& n) {
        auto it = dep_.find(n);
        if (it != dep_.end()) return it->second;
        bool r = n == x_;
        if (!r)
            for (auto& k : children(n))
                if (dep(k)) { r = true; break; }
        dep_.emplace(n, r);
        return r;
    }

    Expr step(const Expr& n) {
        if (!dep(n)) return ctx_->zero();
        switch (n.kind()) {
            case Kind::Symbol:
                return ctx_->one();  // n == x_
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
                for (size_t i = 0; i < m.factors.size(); ++i) {
                    if (!dep(m.factors[i])) continue;
                    std::vector<Expr> prod;
                    prod.reserve(m.factors.size() + 1);
                    prod.push_back(number(ctx_, m.coeff));
                    for (size_t j = 0; j < m.factors.size(); ++j)
                        prod.push_back(j == i ? memo_.at(m.factors[i]) : m.factors[j]);
                    parts.push_back(mul(ctx_, prod));
                }
                return add(ctx_, parts);
            }
            case Kind::Pow: {
                auto& p = as<PowNode>(n);
                const Expr& b = p.base;
                const Expr& e = p.exp;
                if (!dep(e))  // e b^(e-1) b'
                    return mul(ctx_, {e, pow(b, sub(e, ctx_->one())), memo_.at(b)});
                // b^e (e' log b + e b'/b)
                Expr logb = call(ctx_->builtin(Builtin::Log), {b}, ctx_);
                Expr inner = add(mul(memo_.at(e), logb), mul(ctx_, {e, memo_.at(b), pow(b, ctx_->minus_one())}));
                return mul(n, inner);
            }
            case Kind::Call: {
                auto& c = as<CallNode>(n);
                std::vector<Expr> parts;
                for (size_t k = 0; k < c.args.size(); ++k) {
                    if (!dep(c.args[k])) continue;
                    Expr partial;
                    if (c.head->builtin != Builtin::None && !c.head->is_derivative()) {
                        partial = builtin_partial(c, k, ctx_);
                    } else {
                        std::vector<int> orders(c.args.size(), 0);
                        orders[k] = 1;
                        partial = call(ctx_->derivative(c.head, orders), c.args, ctx_);
                    }
                    parts.push_back(mul(partial, memo_.at(c.args[k])));
                }
                return add(ctx_, parts);
            }
            default:
                return ctx_->zero();
        }
    }

    Expr x_;
    Context* ctx_;
    ExprMap<Expr> memo_;
    ExprMap<bool> dep_;
};

}  // namespace

Expr diff(const Expr& e, const Expr& var, int n) {
    check_same_context(e, var);
    if (var.kind() != Kind::Symbol) throw UnsupportedDomainError("diff: the variable must be a symbol");
    if (n < 0) throw UnsupportedDomainError("diff: the order must be non-negative");
    Expr r = e;
    for (int i = 0; i < n; ++i) r = Differentiator(var).d(r);
    return r;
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
