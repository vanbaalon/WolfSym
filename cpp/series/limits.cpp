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

bool real_var(const Expr& e, const Expr& var, const Expr& point, bool inf);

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
                // A complex P (log(-x), sqrt(-x) or i inside) has an unbounded imaginary part: exp(P) grows while it
                // turns, so only |f| -> oo is known: ComplexInfinity, not +-oo ((2 x)^(1/x) at 0- was oo).
                if (!real_var(as<CallNode>(lt.pre).args[0], var, point, inf)) return infinite(2);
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
        if (!closed_constant_finite(e)) return r;  // atan(I), tan(pi/2): unevaluated singular values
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

// Structural realness for a positive variable (the limit variable is s > 0 small or x > 0 large here): real numbers
// and constants, the variable, sums, products, integer powers, real powers and logs of positive terms, and
// exp/sin/cos/atan/tanh/sinh/cosh of real terms. sin(g) is bounded by 1 only for a real g: sin(x + i log x) grows
// like x / 2, so sin(x + i log x)/x has no limit (it was taken for 0 by the squeeze below).
LimitResult series_limit(const Expr& e, const Expr& var, const Expr& point, bool inf);
bool positive_var(const Expr& e, const Expr& var, const Expr& point, bool inf);

bool real_var(const Expr& e, const Expr& var, const Expr& point, bool inf) {
    if (!depends_on(e, var)) {
        if (is_number(e)) return num_of(e).is_real();
        if (!free_symbols(e).empty()) return false;
        for (const Expr& n : postorder(e)) {
            if (is_number(n) && !num_of(n).is_real()) return false;
            if (n.kind() == Kind::Mul && !as<MulNode>(n).coeff.is_real()) return false;
        }
        try {
            BallResult b = evaluate_arb(e, 20);
            return b.imag_d == 0;
        } catch (const Error&) {
            return false;
        }
    }
    switch (e.kind()) {
        case Kind::Symbol: return e == var;
        case Kind::Add: {
            auto& a = as<AddNode>(e);
            if (!a.constant.is_real()) return false;
            for (size_t i = 0; i < a.terms.size(); ++i)
                if (!a.coeffs[i].is_real() || !real_var(a.terms[i], var, point, inf)) return false;
            return true;
        }
        case Kind::Mul: {
            auto& m = as<MulNode>(e);
            if (!m.coeff.is_real()) return false;
            for (auto& f : m.factors)
                if (!real_var(f, var, point, inf)) return false;
            return true;
        }
        case Kind::Pow: {
            auto& p = as<PowNode>(e);
            if (!real_var(p.base, var, point, inf) || !real_var(p.exp, var, point, inf)) return false;
            return is_integer_number(p.exp) || positive_var(p.base, var, point, inf);
        }
        case Kind::Call: {
            auto& c = as<CallNode>(e);
            if (c.args.size() != 1 || !real_var(c.args[0], var, point, inf)) return false;
            switch (c.head->builtin) {
                case Builtin::Exp: case Builtin::Sin: case Builtin::Cos: case Builtin::ATan: case Builtin::Tanh:
                case Builtin::Sinh: case Builtin::Cosh:
                    return true;
                case Builtin::Log: return positive_var(c.args[0], var, point, inf);
                default: return false;
            }
        }
        default: return false;
    }
}

bool positive_var(const Expr& e, const Expr& var, const Expr& point, bool inf) {
    if (!depends_on(e, var)) return real_var(e, var, point, inf) && sign_of(e) == 1;
    if (e == var) return true;
    switch (e.kind()) {
        case Kind::Mul: {
            auto& m = as<MulNode>(e);
            bool ok = m.coeff.is_positive_real();
            for (auto& f : m.factors) ok = ok && positive_var(f, var, point, inf);
            if (ok) return true;
            break;
        }
        case Kind::Add: {
            auto& a = as<AddNode>(e);
            bool ok = a.constant.is_real() && !a.constant.is_negative_real();
            for (size_t i = 0; i < a.terms.size() && ok; ++i)
                ok = a.coeffs[i].is_positive_real() && positive_var(a.terms[i], var, point, inf);
            if (ok) return true;
            break;
        }
        case Kind::Pow:
            if (positive_var(as<PowNode>(e).base, var, point, inf) && real_var(as<PowNode>(e).exp, var, point, inf)) return true;
            break;
        case Kind::Call:
            if (as<CallNode>(e).head->builtin == Builtin::Exp && real_var(as<CallNode>(e).args[0], var, point, inf)) return true;
            break;
        default: break;
    }
    // A real term with a positive limit (or +oo) is eventually positive: x - 1 at +oo, 2 + sin(s) at 0.
    if (!real_var(e, var, point, inf)) return false;
    LimitResult r = series_limit(e, var, point, inf);
    return r.kind == LimitKind::PlusInfinity || (r.kind == LimitKind::Finite && sign_of(r.value) == 1);
}

// The imaginary part of g stays bounded: g is real, or its expansion up to the constant term (the part that does not
// tend to 0) is real up to an additive constant: log(-s) = log s + i pi from below a point.
bool bounded_imag(const Expr& g, const Expr& var, const Expr& point, bool inf) {
    if (real_var(g, var, point, inf)) return true;
    try {
        SeriesResult sr = series(g, var, point, inf, Num(0));
        if (!is_one(sr.prefactor)) return false;
        Expr tr = sr.truncate();
        std::vector<Expr> terms;
        if (tr.kind() == Kind::Add) {
            auto& a = as<AddNode>(tr);
            for (size_t i = 0; i < a.terms.size(); ++i) terms.push_back(scale(a.coeffs[i], a.terms[i]));
        } else {
            terms.push_back(tr);
        }
        for (const Expr& t : terms)
            if (depends_on(t, var) && !real_var(t, var, point, inf)) return false;
        return true;
    } catch (const Error&) {
        return false;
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

// b^p with p -> +-oo (real) and b -> c, a real constant c > 0, c != 1: exp(p log b) -> 0 or +oo without expanding
// p log b (x^15 log(1 + exp(exp(atan(2 x)))) took 0.7 s and 700 MB of symbolic coefficients).
bool power_to_infinity(const Expr& e, const Expr& var, const Expr& point, bool inf, LimitResult& out) {
    if (e.kind() != Kind::Pow) return false;
    const Expr& base = as<PowNode>(e).base;
    const Expr& p = as<PowNode>(e).exp;
    if (!depends_on(p, var) || !depends_on(base, var) || !real_var(p, var, point, inf) || !real_var(base, var, point, inf))
        return false;
    // Cheap screen (it only decides whether to try the rule): a base numerically close to 1 near the point is the
    // 1^oo form, which needs the full expansion anyway.
    try {
        // e^(+-14) ~ 10^(+-6), transcendental so that 3^x stays a symbolic power (an exact 3^1000000 cost 1.5 ms)
        Expr near = call(var.ctx()->builtin(Builtin::Exp), {integer(var.ctx(), inf ? 14 : -14)}, var.ctx());
        BallResult v = evaluate_arb(substitute(base, ExprMap<Expr>{{var, near}}), 5);
        if (std::abs(v.real_d - 1) < 0.01 && std::abs(v.imag_d) < 0.01) return false;
    } catch (const Error&) {
    }
    LimitResult lp = series_limit(p, var, point, inf);
    if (lp.kind != LimitKind::PlusInfinity && lp.kind != LimitKind::MinusInfinity) return false;
    LimitResult lb = series_limit(base, var, point, inf);
    if (lb.kind != LimitKind::Finite || sign_of(lb.value) != 1) return false;
    int s = sign_of(sub(lb.value, var.ctx()->one()));
    if (s != 1 && s != -1) return false;
    if (lp.kind == LimitKind::MinusInfinity) s = -s;
    out = LimitResult{};
    if (s > 0) {
        out.kind = LimitKind::PlusInfinity;
    } else {
        out.kind = LimitKind::Finite;
        out.value = var.ctx()->zero();
    }
    return true;
}

// A polynomial in var with exact real coefficients.
bool real_polynomial(const Expr& e, const Expr& var) {
    if (e == var) return true;
    if (!depends_on(e, var)) return is_number(e) && num_of(e).is_real();
    switch (e.kind()) {
        case Kind::Add: {
            auto& a = as<AddNode>(e);
            if (!a.constant.is_real()) return false;
            for (size_t i = 0; i < a.terms.size(); ++i)
                if (!a.coeffs[i].is_real() || !real_polynomial(a.terms[i], var)) return false;
            return true;
        }
        case Kind::Mul: {
            auto& m = as<MulNode>(e);
            if (!m.coeff.is_real()) return false;
            for (auto& f : m.factors)
                if (!real_polynomial(f, var)) return false;
            return true;
        }
        case Kind::Pow: {
            auto& p = as<PowNode>(e);
            return is_integer_number(p.exp) && num_of(p.exp).is_positive_real() && real_polynomial(p.base, var);
        }
        default: return false;
    }
}

// var -> +oo: exp(h) times powers b^p, with h a real polynomial tending to -oo, b a real polynomial tending to +oo and
// p any constant (free of var, possibly complex or symbolic): |b^p| = b^(Re p) <= b^K for a fixed K (b > 0 is real, so
// |exp(i Im p log b)| = 1) and exp(h) b^K -> 0 for every K since h <= -var eventually. So the product tends to 0
// (z^a exp(-z) for a symbolic a); constant factors are finite.
bool exp_decay_beats_powers(const MulNode& m, const Expr& var, const Expr& point, bool inf) {
    if (!inf) return false;
    int decays = 0;
    for (const Expr& f : m.factors) {
        if (!depends_on(f, var)) continue;
        if (f == var) continue;
        if (f.kind() == Kind::Pow) {
            auto& p = as<PowNode>(f);
            if (depends_on(p.exp, var) || !real_polynomial(p.base, var)) return false;
            if (series_limit(p.base, var, point, inf).kind != LimitKind::PlusInfinity) return false;
            continue;
        }
        if (f.kind() == Kind::Call && as<CallNode>(f).head->builtin == Builtin::Exp && as<CallNode>(f).args.size() == 1) {
            const Expr& h = as<CallNode>(f).args[0];
            if (!real_polynomial(h, var) || series_limit(h, var, point, inf).kind != LimitKind::MinusInfinity) return false;
            ++decays;
            continue;
        }
        return false;
    }
    return decays == 1;
}

Behaviour behaviour(const Expr& e, const Expr& var, const Expr& point, bool inf, int depth) {
    Behaviour b;
    LimitResult r;
    if (!power_to_infinity(e, var, point, inf, r)) r = series_limit(e, var, point, inf);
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
            if (exp_decay_beats_powers(m, var, point, inf)) {
                b.kind = Behaviour::Limit;
                b.limit.kind = LimitKind::Finite;
                b.limit.value = e.ctx()->zero();
                b.bounded = true;
                return b;
            }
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
            if (!c.head->is_derivative() && c.args.size() == 2 &&
                (c.head->builtin == Builtin::GammaUpper || c.head->builtin == Builtin::GammaRegularized)) {
                // Gamma(a, z) and Q(a, z) tend to 0 as the real z -> +oo (a free of the variable): z^(a-1) exp(-z)
                Behaviour z = behaviour(c.args[1], var, point, inf, depth + 1);
                if (!depends_on(c.args[0], var) && z.kind == Behaviour::Limit && z.limit.kind == LimitKind::PlusInfinity &&
                    real_var(c.args[1], var, point, inf)) {
                    Behaviour o;
                    o.kind = Behaviour::Limit;
                    o.limit.kind = LimitKind::Finite;
                    o.limit.value = var.ctx()->zero();
                    o.bounded = true;
                    return o;
                }
                return b;
            }
            if (c.head->is_derivative() || c.args.size() != 1) return b;
            Behaviour a = behaviour(c.args[0], var, point, inf, depth + 1);
            if (a.kind == Behaviour::Oscillating && !real_var(c.args[0], var, point, inf)) return b;  // complex oscillation
            bool to_inf = a.kind == Behaviour::Limit &&
                          (a.limit.kind == LimitKind::PlusInfinity || a.limit.kind == LimitKind::MinusInfinity);
            switch (c.head->builtin) {
                case Builtin::Sin: case Builtin::Cos:
                    if ((to_inf || a.kind == Behaviour::Oscillating) && bounded_imag(c.args[0], var, point, inf)) return oscillating(true);
                    return b;
                case Builtin::SinIntegral:
                    // Si(+-oo) = +-pi/2, Ci(+oo) = 0; li(x) -> 0 as x -> 0 (real arguments: Si(x + i log x) - pi/2
                    // ~ -cos(x + i log x)/x does not tend to 0)
                    if (to_inf && real_var(c.args[0], var, point, inf)) {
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
                    if (a.kind == Behaviour::Limit && a.limit.kind == LimitKind::PlusInfinity && real_var(c.args[0], var, point, inf)) {
                        Behaviour o;
                        o.kind = Behaviour::Limit;
                        o.limit.kind = LimitKind::PlusInfinity;
                        return o;
                    }
                    return b;
                case Builtin::CosIntegral:
                    if (a.kind == Behaviour::Limit && a.limit.kind == LimitKind::PlusInfinity && real_var(c.args[0], var, point, inf)) {
                        Behaviour o;
                        o.kind = Behaviour::Limit;
                        o.limit.kind = LimitKind::Finite;
                        o.limit.value = var.ctx()->zero();
                        o.bounded = true;
                        return o;
                    }
                    return b;
                case Builtin::Sec: case Builtin::Csc: case Builtin::Cot:
                    if ((to_inf || a.kind == Behaviour::Oscillating) && real_var(c.args[0], var, point, inf)) return oscillating(false);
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

LimitResult one_sided(const Expr& e0, const Expr& var, const Expr& point, bool inf) {
    // 0^p with p -> a positive value or +oo is exactly 0 for the variable near its limit (the series engine refuses
    // a variable power of 0: exp(p log 0) is no expansion).
    Expr e = e0;
    ExprMap<Expr> zeros;
    for (const Expr& m : postorder(e0)) {
        if (m.kind() != Kind::Pow || !is_number(as<PowNode>(m).base) || !num_of(as<PowNode>(m).base).is_zero() ||
            !depends_on(as<PowNode>(m).exp, var) || zeros.count(m))
            continue;
        const Expr& p = as<PowNode>(m).exp;
        LimitResult pe = one_sided(p, var, point, inf);
        bool positive = pe.kind == LimitKind::PlusInfinity || (pe.kind == LimitKind::Finite && sign_of(pe.value) == 1);
        if (!positive && pe.kind == LimitKind::Finite && is_zero(pe.value)) {
            try {  // p -> 0+: the sign of its leading term c t^v (0^(1/x) at +oo, 0^x at 0+)
                Leading lt = leading_term(p, var, point, inf);
                positive = is_one(lt.pre) && !depends_on(lt.c, lt.L) && sign_of(lt.c) == 1;
            } catch (const Error&) {
            }
        }
        if (positive) zeros.emplace(m, var.ctx()->zero());
    }
    for (auto& [k, v] : zeros) e = replace(e, k, v);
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
