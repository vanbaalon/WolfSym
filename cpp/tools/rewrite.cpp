#include "tools/rewrite.hpp"

#include "expr/ops.hpp"
#include "poly/poly.hpp"

namespace wolfsymb {

namespace {

bool is_call(const Expr& e, Builtin b) {
    return e.kind() == Kind::Call && as<CallNode>(e).head->builtin == b && !as<CallNode>(e).head->is_derivative();
}

int num_sign(const Num& v) {
    if (!v.is_real()) return 0;
    return v.is_positive_real() ? 1 : v.is_negative_real() ? -1 : 0;
}

// Rebuild bottom-up, applying f to every rebuilt node.
template <class F>
Expr bottom_up(const Expr& e, F&& f) {
    ExprMap<Expr> done;
    for (const Expr& n : postorder(e)) {
        std::vector<Expr> kids = children(n);
        Expr r = n;
        if (!kids.empty()) {
            bool changed = false;
            for (auto& k : kids) {
                const Expr& m = done.at(k);
                if (m != k) changed = true;
                k = m;
            }
            if (changed) r = rebuild(n, kids);
        }
        done.emplace(n, f(r));
    }
    return done.at(e);
}

}  // namespace

bool known_real(const Expr& e) {
    switch (e.kind()) {
        case Kind::Number: return num_of(e).is_real();
        case Kind::Constant: return true;
        case Kind::Symbol: return (as<SymbolNode>(e).assumptions & kReal) != 0;
        case Kind::Add: {
            auto& a = as<AddNode>(e);
            if (!a.constant.is_real()) return false;
            for (size_t i = 0; i < a.terms.size(); ++i)
                if (!a.coeffs[i].is_real() || !known_real(a.terms[i])) return false;
            return true;
        }
        case Kind::Mul: {
            auto& m = as<MulNode>(e);
            if (!m.coeff.is_real()) return false;
            for (auto& f : m.factors)
                if (!known_real(f)) return false;
            return true;
        }
        case Kind::Pow: {
            auto& p = as<PowNode>(e);
            if (is_integer_number(p.exp)) return known_real(p.base);
            return known_sign(p.base) > 0 && known_real(p.exp);
        }
        case Kind::Call: {
            auto& c = as<CallNode>(e);
            if (c.head->is_derivative() || c.args.size() != 1) return false;
            switch (c.head->builtin) {
                case Builtin::Exp: case Builtin::Sin: case Builtin::Cos: case Builtin::Tan: case Builtin::Sinh:
                case Builtin::Cosh: case Builtin::Tanh: case Builtin::ATan: case Builtin::ASinh:
                case Builtin::Sec: case Builtin::Csc: case Builtin::Cot: case Builtin::Sech: case Builtin::Csch:
                case Builtin::Coth:
                    return known_real(c.args[0]);
                case Builtin::Log: return known_sign(c.args[0]) > 0;
                default: return false;
            }
        }
        default: return false;
    }
}

int known_sign(const Expr& e) {
    switch (e.kind()) {
        case Kind::Number: return num_sign(num_of(e));
        case Kind::Constant: return 1;  // pi, e, EulerGamma
        case Kind::Symbol: {
            uint32_t b = as<SymbolNode>(e).assumptions;
            return (b & kPositive) ? 1 : (b & kNegative) ? -1 : 0;
        }
        case Kind::Mul: {
            auto& m = as<MulNode>(e);
            int s = num_sign(m.coeff);
            for (auto& f : m.factors) s *= known_sign(f);
            return s;
        }
        case Kind::Pow: {
            auto& p = as<PowNode>(e);
            int sb = known_sign(p.base);
            if (sb > 0 && known_real(p.exp)) return 1;
            if (sb != 0 && is_integer_number(p.exp)) {
                long k = num_of(p.exp).fits_si() ? num_of(p.exp).get_si() : 0;
                return (k % 2 == 0) ? 1 : sb;
            }
            return 0;
        }
        case Kind::Add: {
            auto& a = as<AddNode>(e);
            int s = num_sign(a.constant);
            bool any = !a.constant.is_zero();
            for (size_t i = 0; i < a.terms.size(); ++i) {
                int t = num_sign(a.coeffs[i]) * known_sign(a.terms[i]);
                if (t == 0) return 0;
                if (any && s != t) return 0;
                s = t;
                any = true;
            }
            return s;
        }
        case Kind::Call: {
            auto& c = as<CallNode>(e);
            if (!c.head->is_derivative() && c.head->builtin == Builtin::Exp && known_real(c.args[0])) return 1;
            if (!c.head->is_derivative() && c.head->builtin == Builtin::Cosh && known_real(c.args[0])) return 1;
            return 0;
        }
        default: return 0;
    }
}

Expr apply_assumptions(const Expr& e) {
    Context* ctx = e.ctx();
    return bottom_up(e, [&](const Expr& n) -> Expr {
        if (n.kind() == Kind::Pow) {
            auto& p = as<PowNode>(n);
            // (b^m)^q
            if (p.base.kind() == Kind::Pow && !is_integer_number(p.exp)) {
                auto& inner = as<PowNode>(p.base);
                int sb = known_sign(inner.base);
                if (sb > 0 && known_real(inner.exp)) return pow(inner.base, mul(inner.exp, p.exp));
                if (sb < 0 && is_integer_number(inner.exp) && num_of(inner.exp).fits_si() && num_of(inner.exp).get_si() % 2 == 0)
                    return pow(neg(inner.base), mul(inner.exp, p.exp));
            }
            // (a b)^q with positive factors
            if (p.base.kind() == Kind::Mul && !is_integer_number(p.exp) && known_sign(p.base) > 0) {
                auto& m = as<MulNode>(p.base);
                bool all = num_sign(m.coeff) > 0;
                for (auto& f : m.factors) all = all && known_sign(f) > 0;
                if (all) {
                    std::vector<Expr> fs{pow(number(ctx, m.coeff), p.exp)};
                    for (auto& f : m.factors) fs.push_back(pow(f, p.exp));
                    return mul(ctx, fs);
                }
            }
        }
        if (is_call(n, Builtin::Log)) {
            const Expr& a = as<CallNode>(n).args[0];
            if (is_call(a, Builtin::Exp) && known_real(as<CallNode>(a).args[0])) return as<CallNode>(a).args[0];
            if (a.kind() == Kind::Pow && known_sign(as<PowNode>(a).base) > 0 && known_real(as<PowNode>(a).exp))
                return mul(as<PowNode>(a).exp, call(ctx->builtin(Builtin::Log), {as<PowNode>(a).base}, ctx));
            if (a.kind() == Kind::Mul) {
                auto& m = as<MulNode>(a);
                bool all = num_sign(m.coeff) > 0;
                for (auto& f : m.factors) all = all && known_sign(f) > 0;
                if (all) {
                    std::vector<Expr> parts;
                    if (!m.coeff.is_one()) parts.push_back(call(ctx->builtin(Builtin::Log), {number(ctx, m.coeff)}, ctx));
                    for (auto& f : m.factors) parts.push_back(call(ctx->builtin(Builtin::Log), {f}, ctx));
                    return add(ctx, parts);
                }
            }
        }
        if (is_call(n, Builtin::Exp) && is_call(as<CallNode>(n).args[0], Builtin::Log))
            return as<CallNode>(as<CallNode>(n).args[0]).args[0];  // exp(log z) = z
        return n;
    });
}

std::optional<Expr> pythagoras_try(const Expr& e, const std::string& to) {
    Context* ctx = e.ctx();
    Builtin from, other;
    int sgn;  // from^2 = 1 + sgn other^2... cos^2 = 1 - sin^2, sin^2 = 1 - cos^2, cosh^2 = 1 + sinh^2, sinh^2 = cosh^2 - 1
    if (to == "sin") { from = Builtin::Cos; other = Builtin::Sin; sgn = -1; }
    else if (to == "cos") { from = Builtin::Sin; other = Builtin::Cos; sgn = -1; }
    else if (to == "sinh") { from = Builtin::Cosh; other = Builtin::Sinh; sgn = 1; }
    else if (to == "cosh") { from = Builtin::Sinh; other = Builtin::Cosh; sgn = 1; }
    else throw UnsupportedDomainError("pythagoras: unknown target '" + to + "'");
    bool changed = false;
    Expr r = bottom_up(e, [&](const Expr& n) -> Expr {
        if (n.kind() != Kind::Pow || !is_call(as<PowNode>(n).base, from) || !is_integer_number(as<PowNode>(n).exp)) return n;
        if (!num_of(as<PowNode>(n).exp).fits_si()) return n;
        long k = num_of(as<PowNode>(n).exp).get_si();
        if (k < 2) return n;
        const Expr& u = as<CallNode>(as<PowNode>(n).base).args[0];
        Expr o2 = pow_si(call(ctx->builtin(other), {u}, ctx), 2);
        // from^2 = 1 + sgn o^2 (trig), = o^2 + 1 / o^2 - 1 (hyperbolic)
        Expr sq = (from == Builtin::Sinh) ? sub(o2, ctx->one()) : add(ctx->one(), mul(integer(ctx, sgn), o2));
        changed = true;
        Expr base = pow_si(sq, k / 2);
        return k % 2 ? mul(base, as<PowNode>(n).base) : base;
    });
    if (!changed) return std::nullopt;
    return expand(r);
}

Expr pythagoras(const Expr& e, const std::string& to) {
    std::optional<Expr> r = pythagoras_try(e, to);
    if (!r) throw UnsupportedDomainError("pythagoras: nothing to rewrite");
    return *r;
}

}  // namespace wolfsymb
