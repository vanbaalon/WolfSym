// Limits: from the leading term of the series, with one-sided limits, oscillation and
// behaviour classification at essential singularities.
#include "core/deadline.hpp"
#include "core/error.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "numeric/zero_test.hpp"
#include "poly/poly.hpp"
#include "numeric/eval.hpp"
#include "series/internal.hpp"
#include "series/series.hpp"

#include <algorithm>
#include <functional>
#include <vector>

namespace wolfsymb {

using namespace series_detail;

// ---------------------------------------------------------------- limits

namespace {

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
    // Rational function in L = log t (L -> -infinity): leading behaviour lc * L^d, d = deg(numerator) - deg(denominator).
    long d = 0;
    Expr lc = c;
    if (depends_on(c, lt.L)) {
        auto lead = [&](const Expr& p, long& deg_out, Expr& lc_out) -> bool {
            Expr q = expand(p);
            if (!depends_on(q, lt.L)) { deg_out = 0; lc_out = q; return true; }
            try {
                deg_out = degree(q, lt.L);
                lc_out = coeff(q, deg_out == 1 ? lt.L : pow(lt.L, integer(ctx, deg_out)));
            } catch (const Error&) {
                return false;
            }
            return !depends_on(lc_out, lt.L);
        };
        Expr tc = together(c);
        std::vector<Expr> nf, df;
        auto place = [&](const Expr& f) {
            if (f.kind() == Kind::Pow && is_integer_number(as<PowNode>(f).exp) && num_of(as<PowNode>(f).exp).is_negative_real())
                df.push_back(pow(as<PowNode>(f).base, neg(as<PowNode>(f).exp)));
            else
                nf.push_back(f);
        };
        if (tc.kind() == Kind::Mul) {
            nf.push_back(number(ctx, as<MulNode>(tc).coeff));
            for (auto& f : as<MulNode>(tc).factors) place(f);
        } else {
            place(tc);
        }
        long dn = 0, dd = 0;
        Expr ln, ld;
        if (!lead(mul(ctx, nf.empty() ? std::vector<Expr>{ctx->one()} : nf), dn, ln) ||
            !lead(mul(ctx, df.empty() ? std::vector<Expr>{ctx->one()} : df), dd, ld))
            return res;
        d = dn - dd;
        lc = df.empty() ? ln : div(ln, ld);
    }
    auto sign_with_log = [&]() -> int {
        int s = sign_of(lc);
        if (s == 2 || s == 0) return s;
        return (d % 2 != 0) ? -s : s;  // L^d with L -> -infinity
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
        res.value = lc;
        return res;
    }
    if (lt.v == 0 && d < 0) {  // c ~ L^d -> 0
        res.kind = LimitKind::Finite;
        res.value = ctx->zero();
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
            if (d % 2 != 0) rs = -rs;  // L^d with L -> -infinity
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
                case Builtin::SinIntegral:
                    // Si(+-oo) = +-pi/2, Ci(+oo) = 0; li(x) -> 0 as x -> 0
                    if (to_inf) {
                        Behaviour o;
                        o.kind = Behaviour::Limit;
                        o.limit.kind = LimitKind::Finite;
                        Expr hp = mul(var.ctx()->half(), wolfsymb::constant(var.ctx(), ConstantId::Pi));
                        o.limit.value = a.limit.kind == LimitKind::PlusInfinity ? hp : neg(hp);
                        o.bounded = true;
                        return o;
                    }
                    return b;
                case Builtin::LogIntegral:
                    // li(x) -> 0 as x -> 0, li(x) -> +oo as x -> +oo
                    if (a.kind == Behaviour::Limit && a.limit.kind == LimitKind::Finite) {
                        auto z = is_rational_zero(a.limit.value);
                        if (z && *z) {
                            Behaviour o;
                            o.kind = Behaviour::Limit;
                            o.limit.kind = LimitKind::Finite;
                            o.limit.value = var.ctx()->zero();
                            o.bounded = true;
                            return o;
                        }
                    }
                    if (a.kind == Behaviour::Limit && a.limit.kind == LimitKind::PlusInfinity) {
                        Behaviour o;
                        o.kind = Behaviour::Limit;
                        o.limit.kind = LimitKind::PlusInfinity;
                        return o;
                    }
                    return b;
                case Builtin::CosIntegral:
                    if (a.kind == Behaviour::Limit && a.limit.kind == LimitKind::PlusInfinity) {
                        Behaviour o;
                        o.kind = Behaviour::Limit;
                        o.limit.kind = LimitKind::Finite;
                        o.limit.value = var.ctx()->zero();
                        o.bounded = true;
                        return o;
                    }
                    return b;
                case Builtin::Sec: case Builtin::Csc: case Builtin::Cot:
                    if (to_inf || a.kind == Behaviour::Oscillating) return oscillating(false);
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
