// Gruntz's algorithm (MRV sets, rewriting in w, leading terms by the series engine, recursion) and the sequence
// rewrites of limitprep (dominant exponential, Stirling), ported from python/wolfsymb/gruntz.py and limitprep.py
// (core plan C6, wave 10, W10-4). The Python modules stay the reference: every function below is the function of the
// same name there, step for step (same kernel operations in the same order, the same fresh symbols), so that both
// paths give byte-identical values. Comments explain only where C++ differs (exception classes, memoised walks).
//
// D. Gruntz, "On computing limits in a symbolic manipulation system", PhD thesis, ETH Zurich 1996; B. Salvy and
// J. Shackell, "Symbolic asymptotics: multiseries of inverse functions", J. Symbolic Comput. 27 (1999); J. van der
// Hoeven, "Transseries and real differential algebra", LNM 1888 (2006); Stirling's series: Abramowitz and Stegun
// 6.1.37, G. Nemes, "On the coefficients of the asymptotic expansion of n!", J. Integer Seq. 13 (2010).
#include "series/gruntz.hpp"
#include "series/internal.hpp"

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>

#include <flint/acb.h>
#include <flint/fmpq.h>

#include "core/deadline.hpp"
#include "core/error.hpp"
#include "expr/ops.hpp"
#include "numeric/eval.hpp"
#include "numeric/zero_test.hpp"
#include "poly/poly.hpp"
#include "tools/tools.hpp"

namespace wolfsymb::gruntz {

namespace {

Hooks g_hooks;
bool g_hooks_set = false;

// ------------------------------------------------------------------------------------------- exception classes
// The Python reference catches exceptions by class; kernel errors and errors coming back from the hooks carry the
// Python class name (Error::cls), so the same classes are caught here.

bool cls_unsupported(const std::string& c) {
    return c == "UnsupportedDomainError" || c == "NonElementaryError" || c == "BranchRequired" ||
           c == "ResonanceNeedsLimit" || c == "SingularShiftOperator" || c == "NoStableRecurrence" ||
           c == "NoCertifiedMethod" || c == "InsufficientBoundaryData";
}
bool cls_arith(const std::string& c) {
    return c == "NumericalPrecisionError" || c == "UndefinedValueError" || c == "ParameterPole" ||
           c == "DivisionByZeroError" || c == "ArithmeticError";
}
// (_Fail,) RecursionError, UnsupportedDomainError, ArithmeticError, ZeroDivisionError
bool cls_main(const std::string& c) { return cls_unsupported(c) || cls_arith(c) || c == "RecursionError"; }
bool cls_value(const std::string& c) {
    return cls_unsupported(c) || c == "ParseError" || c == "DeserializationError" || c == "DeclarationConflictError" ||
           c == "AssumptionError" || c == "ContextMismatchError" || c == "UnsupportedInterchangeError" ||
           c == "ConventionRequiredError" || c == "ValueError";
}
bool cls_type(const std::string& c) {
    return c == "ArityError" || c == "UsageError" || c == "ExactnessError" || c == "TypeError";
}

[[noreturn]] void fail(const char* why) { throw GruntzFail(why); }

// ------------------------------------------------------------------------------------------- small helpers

thread_local Stats t_stats;

inline bool is_atom(const Expr& e) {
    Kind k = e.kind();
    return k == Kind::Number || k == Kind::Symbol || k == Kind::Constant;
}
inline bool is_call(const Expr& e) { return e.kind() == Kind::Call; }
inline const std::string& head_name(const Expr& e) { return as<CallNode>(e).head->name; }
inline bool is_call(const Expr& e, const char* name) { return is_call(e) && head_name(e) == name; }
inline const std::vector<Expr>& call_args(const Expr& e) { return as<CallNode>(e).args; }
inline const Expr& base_of(const Expr& e) { return as<PowNode>(e).base; }
inline const Expr& exp_of(const Expr& e) { return as<PowNode>(e).exp; }
inline bool dep(const Expr& e, const Expr& x) { return depends_on(e, x); }

inline Expr num(Context* c, long v) { return integer(c, v); }
inline Expr numq(Context* c, const Num& q) { return number(c, q); }
inline Expr fexp(const Expr& a) { Context* c = a.ctx(); return call(c->builtin(Builtin::Exp), {a}, c); }
inline Expr flog(const Expr& a) { Context* c = a.ctx(); return call(c->builtin(Builtin::Log), {a}, c); }
inline Expr half(Context* c) { return c->half(); }

// Python's `e.args`: the argument view of tools.hpp.
inline std::vector<Expr> args(const Expr& e) { return args_view(e); }
inline std::vector<Expr> terms_of(const Expr& e) { return e.kind() == Kind::Add ? args(e) : std::vector<Expr>{e}; }

// The real rational value of a number, as Python's Fraction(e.to_python()); a non-real number is the TypeError
// that to_python raises (ExactnessError is a TypeError in Python).
const Num& real_value(const Expr& e) {
    const Num& v = num_of(e);
    if (!v.is_real()) throw ExactnessError("not a real number");
    return v;
}
inline int num_sign(const Num& v) { return fmpq_sgn(v.re()); }
inline double num_double(const Num& v) { return fmpq_get_d(v.re()); }

// Ball midpoint strings that Python's _ball_sign treats as missing.
inline bool bad_mid(const std::string& s) { return s == "nan" || s == "inf" || s == "-inf"; }

bool any_in(const std::vector<Expr>& syms, const std::vector<std::pair<Expr, Expr>>& osc) {
    for (const Expr& s : syms)
        for (const auto& [p, n] : osc)
            if (p == s) return true;
    return false;
}

// Bottom-up rebuild, fn(node with new children) -> node (gruntz._walk). Memoised per node: fn is deterministic for a
// given node within one walk (its side effects, fresh oscillation parameters, are idempotent), so the result is the
// same as the reference's repeated visits of shared subtrees.
template <class F>
Expr walk_rec(const Expr& e, F& fn, ExprMap<Expr>& memo) {
    auto it = memo.find(e);
    if (it != memo.end()) return it->second;
    Expr r;
    if (is_atom(e)) {
        r = fn(e);
    } else {
        std::vector<Expr> a = args(e);
        std::vector<Expr> nw;
        nw.reserve(a.size());
        bool changed = false;
        for (const Expr& c : a) {
            nw.push_back(walk_rec(c, fn, memo));
            if (nw.back() != c) changed = true;
        }
        r = fn(changed ? from_args(e, nw) : e);
    }
    memo.emplace(e, r);
    return r;
}
template <class F>
Expr walk(const Expr& e, F fn) {
    check_deadline();
    ExprMap<Expr> memo;
    return walk_rec(e, fn, memo);
}

// ------------------------------------------------------------------------------------------- hooks

std::optional<bool> hook_zero_test(const Expr& e) {
    if (!g_hooks.zero_test) throw UnsupportedDomainError("gruntz: zero test hook not set");
    ++t_stats.zero_test_calls;
    return g_hooks.zero_test(e);
}
bool hook_is_zero(const Expr& e) {
    if (!g_hooks.is_zero) throw UnsupportedDomainError("gruntz: zero test hook not set");
    ++t_stats.is_zero_calls;
    return g_hooks.is_zero(e);
}

// ------------------------------------------------------------------------------------------- constants

// A cheap certified enclosure at 96 bits (no precision loop). The reference's 30- and 40-digit evaluations reach the
// same conclusions whenever this one is conclusive (a ball that excludes 0 stays so at higher precision), so it only
// saves time.
struct QuickBall {
    bool ok = false;
    bool real_exact = false;  // imaginary part exactly 0
    int sign = 0;             // sign of the real part when its ball excludes 0
    bool nonzero = false;     // max(|re|, |im|) clearly above the radius (the reference's criterion)
};
QuickBall quick_ball(const Expr& e) {
    QuickBall q;
    acb_t z;
    acb_init(z);
    try {
        evaluate_acb_at(e, z, 96);
        if (acb_is_finite(z)) {
            q.ok = true;
            q.real_exact = arb_is_zero(acb_imagref(z));
            q.sign = arb_is_positive(acb_realref(z)) ? 1 : arb_is_negative(acb_realref(z)) ? -1 : 0;
            double mag = std::max(std::fabs(arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR)),
                                  std::fabs(arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR)));
            double rad = std::max(mag_get_d(arb_radref(acb_realref(z))), mag_get_d(arb_radref(acb_imagref(z))));
            q.nonzero = std::isfinite(mag) && mag > 4 * rad + 1e-300 &&
                        (arb_is_nonzero(acb_realref(z)) || arb_is_nonzero(acb_imagref(z)));
        }
    } catch (const std::exception&) {
    }
    acb_clear(z);
    return q;
}

// _ball_sign: the sign of a closed real constant by a certified enclosure, else by the zero test; GruntzFail if
// unknown.
int ball_sign(const Expr& c) {
    if (is_number(c)) return num_sign(real_value(c));
    {
        QuickBall q = quick_ball(c);
        if (q.ok && q.real_exact && q.sign) return q.sign;
    }
    try {
        for (long digits : {30L, 120L}) {
            BallResult b = evaluate_arb(c, digits);
            if (bad_mid(b.real)) break;
            double re = std::fabs(b.real_d);
            if (std::isinf(b.radius)) break;
            double rad = b.radius;
            double im = std::fabs(b.imag_d);
            if (im > rad) fail("complex constant");
            if (re > rad) return b.real_d > 0 ? 1 : -1;
        }
    } catch (const GruntzFail&) {
        throw;
    } catch (const std::exception&) {
    }
    if (hook_is_zero(c)) return 0;
    fail("sign of a constant");
}

// _const_nonzero: 1 provably nonzero, 0 provably zero, -1 not decided.
int const_nonzero(const Expr& c) {
    if (is_number(c)) return num_of(c).is_zero() ? 0 : 1;
    std::optional<bool> z;
    try {
        z = series_detail::constant_zero_decided(c);
    } catch (const std::exception&) {
        return -1;
    }
    if (!z) return -1;
    return *z ? 0 : 1;
}

// _ball_real: a real approximation of an exponent (for ordering).
double ball_real(const Expr& e) {
    if (is_number(e)) return num_double(real_value(e));
    BallResult b = evaluate_arb(e, 30);
    return b.real_d;
}

// ------------------------------------------------------------------------------------------- the context

enum class VK : uint8_t { Finite, Plus, Minus };
struct Val {
    VK k = VK::Finite;
    Expr v;
    bool infinite() const { return k != VK::Finite; }
};
// (value, sign) of the reference; has_sign false for its None.
struct LimR {
    Val val;
    int sign = 0;
    bool has_sign = false;
};

struct Memo {
    bool failed = false;
    std::string why;
    Expr unbounded;
    LimR r;
};

struct Ctx {
    Expr x;
    Context* c;
    std::vector<std::pair<Expr, Expr>> osc;  // parameter symbol -> the oscillating expression it stands for
    int depth = 0;
    bool vanish = false;  // the last prep left a negative integer power of a base that may vanish
    ExprMap<Memo> memo;
    ExprSet active;
    int count = 0;

    explicit Ctx(const Expr& xv) : x(xv), c(xv.ctx()) {}
    Expr fresh(const char* base) {
        ++count;
        return symbol(c, std::string(base) + std::to_string(count));
    }
    bool is_osc(const Expr& s) const {
        for (const auto& [p, n] : osc)
            if (p == s) return true;
        return false;
    }
    bool has_osc(const Expr& e) const { return !osc.empty() && any_in(free_symbols(e), osc); }
};

LimR lim(const Expr& e, Ctx& ctx);

// ------------------------------------------------------------------------------------------- normal forms

// _split_logs: exp(h) -> product of g^k for terms k*log(g) of h (k a rational) times exp(rest).
Expr split_logs(const Expr& h) {
    Context* c = h.ctx();
    Expr out = c->one();
    std::vector<Expr> rest;
    for (const Expr& t : terms_of(h)) {
        bool have = false;
        Num k;
        Expr g;
        if (is_call(t, "log")) {
            have = true;
            k = Num(1);
            g = call_args(t)[0];
        } else if (t.kind() == Kind::Mul) {
            std::vector<Expr> ta = args(t);
            if (ta.size() == 2 && is_number(ta[0]) && is_call(ta[1], "log")) {
                if (num_of(ta[0]).is_real()) {  // Fraction(to_python()) fails for a non-real coefficient
                    have = true;
                    k = num_of(ta[0]);
                    g = call_args(ta[1])[0];
                }
            }
        }
        if (have)
            out = mul(out, pow(g, numq(c, k)));
        else
            rest.push_back(t);
    }
    if (is_one(out)) return Expr();
    Expr r = c->zero();
    for (const Expr& t : rest) r = add(r, t);
    return mul(out, rest.empty() ? c->one() : fexp(r));
}

Expr cancel_explog(const Expr& n) {
    if (is_call(n) && !call_args(n).empty()) {
        const std::string& nm = head_name(n);
        if (nm == "log" || nm == "exp") {
            const Expr& a = call_args(n)[0];
            if (nm == "log" && is_call(a, "exp")) return call_args(a)[0];
            if (nm == "exp" && is_call(a, "log")) return call_args(a)[0];
        }
    }
    return n;
}

Expr osc_params(const Expr& e, Ctx& ctx);

// _prep: exp-log normal form.
Expr prep(const Expr& e0, Ctx& ctx) {
    const Expr& x = ctx.x;
    Context* c = ctx.c;
    auto f = [&](const Expr& n) -> Expr {
        if (n.kind() == Kind::Pow) {
            const Expr& b = base_of(n);
            const Expr& p = exp_of(n);
            if (dep(p, x)) {
                if (!dep(b, x) && const_nonzero(b) != 1) fail("variable power of zero or of an undecided constant");
                if (is_call(b, "exp")) {
                    // exp(h)^p = exp(p h): h is real here (callers check); exp(k log g + r) = g^k exp(r)
                    Expr a = expand(mul(p, call_args(b)[0]));
                    Expr r = split_logs(a);
                    return r ? r : fexp(a);
                }
                return fexp(mul(p, flog(b)));
            }
            return n;
        }
        if (!is_call(n) || !dep(n, x)) return n;
        const std::string& name = head_name(n);
        if (call_args(n).empty()) return n;
        const Expr& a = call_args(n)[0];
        if (name == "exp") {
            if (is_call(a, "log")) return call_args(a)[0];
            Expr r = split_logs(a);
            return r ? r : n;
        }
        if (name == "log") {
            if (is_call(a, "exp")) return call_args(a)[0];
            return n;
        }
        if (name == "sinh") return div(sub(fexp(a), fexp(neg(a))), num(c, 2));
        if (name == "cosh") return div(add(fexp(a), fexp(neg(a))), num(c, 2));
        if (name == "tanh") return div(sub(fexp(a), fexp(neg(a))), add(fexp(a), fexp(neg(a))));
        if (name == "coth") return div(add(fexp(a), fexp(neg(a))), sub(fexp(a), fexp(neg(a))));
        if (name == "asinh") return flog(add(a, pow(add(pow(a, num(c, 2)), c->one()), half(c))));
        if (name == "acosh") return flog(add(a, pow(sub(pow(a, num(c, 2)), c->one()), half(c))));
        if (name == "atanh") return div(flog(div(add(c->one(), a), sub(c->one(), a))), num(c, 2));
        return n;
    };
    Expr e = walk(e0, f);
    return osc_params(e, ctx);
}

const char* const kOscSafe[] = {"exp", "sin", "cos", "atan", "tanh", "sinh", "cosh", "abs"};

// _check_osc_vanishing: a factor that depends on an oscillation parameter and may vanish (1/(sin x - 1/2), log(cos x))
// makes the expansion non-uniform in the parameter; every base of a negative or fractional power and every log argument
// that depends on a parameter needs a proved eventual sign, and parameters sit only inside bounded calls.
//
// A negative integer power 1/g^k of a base that may vanish is not an error by itself (see the reference): ctx.vanish
// makes lim_core refuse the limit 0 and a leading value free of the parameters; an oscillating leading coefficient of
// both signs (x/sin(x)) is still Indeterminate.
void check_osc_vanishing(const Expr& e, Ctx& ctx) {
    bool vanish = false;
    ctx.vanish = false;
    if (ctx.osc.empty()) return;
    auto has = [&](const Expr& n) { return any_in(free_symbols(n), ctx.osc); };
    ExprSet seen;
    std::vector<Expr> stack = {e};
    while (!stack.empty()) {
        Expr n = stack.back();
        stack.pop_back();
        if (is_atom(n) || seen.count(n)) continue;
        seen.insert(n);
        if (!has(n)) continue;
        Expr b;
        bool integer = false;
        if (n.kind() == Kind::Pow) {
            const Expr& p = exp_of(n);
            if (!(is_number(p) && num_of(p).is_integer() && num_sign(num_of(p)) >= 0)) {
                b = base_of(n);
                integer = is_number(p) && num_of(p).is_integer();
            }
        } else if (n.kind() == Kind::Call) {
            const CallNode& cn = as<CallNode>(n);
            const std::string& nm = cn.head->name;
            if (nm == "log" && cn.head->builtin != Builtin::None && cn.args.size() == 1)
                b = cn.args[0];
            else if (!std::any_of(std::begin(kOscSafe), std::end(kOscSafe), [&](const char* s) { return nm == s; }) ||
                     cn.head->builtin == Builtin::None)
                fail("oscillation parameter inside a singular function");
        }
        if (b && has(b)) {
            bool ok = false;
            try {
                LimR r = lim(b, ctx);
                ok = r.has_sign && r.sign != 0;
            } catch (const GruntzFail&) {
            }
            if (!ok) {
                if (!integer) fail("a factor that depends on an oscillation may vanish");
                vanish = true;
            }
        }
        for (const Expr& a : args(n)) stack.push_back(a);
    }
    ctx.vanish = vanish;  // after the nested lim calls (their prep overwrote it)
}

// _osc_params: sin(g), cos(g) whose argument has no finite limit become parameters s, |s| <= 1.
Expr osc_params(const Expr& e, Ctx& ctx) {
    const Expr& x = ctx.x;
    Context* c = ctx.c;
    auto param = [&](const Expr& n) -> Expr {
        for (const auto& [s, orig] : ctx.osc)
            if (orig == n) return s;
        Expr s = ctx.fresh("wsOsc");
        ctx.osc.emplace_back(s, n);
        return s;
    };
    auto f = [&](const Expr& n) -> Expr {
        if (is_call(n) && (head_name(n) == "sin" || head_name(n) == "cos") && dep(n, x)) {
            const Expr& a = call_args(n)[0];
            bool none = false, inf = false;
            try {
                LimR r = lim(a, ctx);
                inf = r.val.infinite();
            } catch (const GruntzFail&) {
                none = true;
            }
            if (none || inf) {
                // sin(g + c) = sin(g) cos(c) + cos(g) sin(c) for a constant c: one oscillating argument g
                if (a.kind() == Kind::Add) {
                    std::vector<Expr> consts;
                    for (const Expr& t : args(a))
                        if (!dep(t, x)) consts.push_back(t);
                    if (!consts.empty()) {
                        Expr cc = add(c, consts);
                        if (!is_zero(cc)) {
                            Expr g = expand(sub(a, cc));
                            Expr sg = param(call(c->builtin(Builtin::Sin), {g}, c));
                            Expr cg = param(call(c->builtin(Builtin::Cos), {g}, c));
                            Expr sc = call(c->builtin(Builtin::Sin), {cc}, c);
                            Expr ccos = call(c->builtin(Builtin::Cos), {cc}, c);
                            if (head_name(n) == "sin") return add(mul(sg, ccos), mul(cg, sc));
                            return sub(mul(cg, ccos), mul(sg, sc));
                        }
                    }
                }
                return param(n);
            }
        }
        return n;
    };
    Expr out = walk(e, f);
    check_osc_vanishing(out, ctx);
    return out;
}

// ------------------------------------------------------------------------------------------- MRV set

bool linear_in_x(const Expr& h, const Expr& x) {
    if (h == x) return true;
    if (h.kind() == Kind::Pow && base_of(h) == x && is_number(exp_of(h)))
        return ball_sign(sub(exp_of(h), h.ctx()->one())) >= 0;
    if (h.kind() == Kind::Mul) {
        std::vector<Expr> ha = args(h);
        std::vector<Expr> rest;
        for (const Expr& a : ha)
            if (dep(a, x)) rest.push_back(a);
        if (rest.size() != 1 || !linear_in_x(rest[0], x)) return false;
        for (const Expr& a : ha)
            if (is_call(a) && dep(a, x)) return false;
        return true;
    }
    return false;
}

// _compare: '>', '<' or '~' for two members of an MRV set (exp(...) or x itself).
char compare_mrv(const Expr& f, const Expr& g, Ctx& ctx) {
    const Expr& x = ctx.x;
    if (f == g) return '~';
    if (g == x && f != x && linear_in_x(call_args(f)[0], x)) return '>';
    if (f == x && g != x && linear_in_x(call_args(g)[0], x)) return '<';
    Expr a = f == x ? flog(x) : call_args(f)[0];
    Expr b = g == x ? flog(x) : call_args(g)[0];
    LimR r = lim(div(a, b), ctx);
    if (r.val.infinite()) return '>';
    int s = ball_sign(r.val.v);
    return s == 0 ? '<' : '~';
}

std::vector<Expr> mrv_max(const std::vector<Expr>& S, const std::vector<Expr>& T, Ctx& ctx) {
    if (S.empty()) return T;
    if (T.empty()) return S;
    char cmp = compare_mrv(S[0], T[0], ctx);
    if (cmp == '>') return S;
    if (cmp == '<') return T;
    std::vector<Expr> out = S;
    for (const Expr& t : T)
        if (std::find(out.begin(), out.end(), t) == out.end()) out.push_back(t);
    return out;
}

std::vector<Expr> mrv(const Expr& e, Ctx& ctx) {
    const Expr& x = ctx.x;
    if (!dep(e, x)) return {};
    if (e == x) return {x};
    Kind k = e.kind();
    if (k == Kind::Add || k == Kind::Mul) {
        std::vector<Expr> out;
        for (const Expr& a : args(e)) out = mrv_max(out, mrv(a, ctx), ctx);
        return out;
    }
    if (k == Kind::Pow) {
        if (dep(exp_of(e), x)) fail("variable exponent after normalisation");
        return mrv(base_of(e), ctx);
    }
    if (k == Kind::Call) {
        if (head_name(e) == "exp") {
            const Expr& h = call_args(e)[0];
            LimR v = lim(h, ctx);
            std::vector<Expr> m = mrv(h, ctx);
            if (v.val.infinite()) return mrv_max({e}, m, ctx);
            return m;
        }
        std::vector<Expr> out;
        for (const Expr& a : call_args(e)) out = mrv_max(out, mrv(a, ctx), ctx);
        return out;
    }
    fail("unsupported node");
}

// ------------------------------------------------------------------------------------------- rewriting

// _w_exponent: pref = w^alpha * rest with rest free of w.
std::pair<Expr, Expr> w_exponent(const Expr& pref, const Expr& w, const Expr& A, Ctx& ctx) {
    Context* c = ctx.c;
    Expr alpha = c->zero(), rest = c->one();
    std::vector<Expr> fs = pref.kind() == Kind::Mul ? args(pref) : std::vector<Expr>{pref};
    for (const Expr& f : fs) {
        if (f == w) {
            alpha = add(alpha, c->one());
        } else if (f.kind() == Kind::Pow && base_of(f) == w && !dep(exp_of(f), w)) {
            const Expr& beta = exp_of(f);
            if (dep(beta, ctx.x)) {
                LimR b0 = lim(beta, ctx);
                if (b0.val.infinite()) fail("exponent of w tends to infinity");
                alpha = add(alpha, b0.val.v);
                rest = mul(rest, fexp(mul(neg(sub(beta, b0.val.v)), A)));
            } else {
                alpha = add(alpha, beta);
            }
        } else if (dep(f, w)) {
            fail("prefactor depends on w");
        } else {
            rest = mul(rest, f);
        }
    }
    return {alpha, rest};
}

bool is_zero_coef(const Expr& co, Ctx& ctx);

bool same_exponent(const Expr& e1, const Expr& e2, double f1, double f2) {
    if (std::fabs(f1 - f2) > 1e-9) return false;
    return ball_sign(sub(e1, e2)) == 0;
}

// _leading: (exponent constant, coefficient expression in x) of the lowest term of the w-expansion of E.
// leading_first: the lowest term of a one-prefactor expansion alone, when it lies at or below order 2 and is decided
// nonzero. The order-2 expansion also computes the next coefficient, which can be huge (log(tanh(x^(x + I)))/(x - 1/2)
// at 1/2: a 1 MB second coefficient for a 500 character leading one); its lowest nonzero term is this one.
std::optional<std::pair<Expr, Expr>> leading_first(const Expr& E, const Expr& w, const Expr& A, const Expr& Lw,
                                                   Ctx& ctx) {
    Context* c = ctx.c;
    SeriesResult p;
    try {
        p = series_terms(E, w, c->zero(), false, 1);
    } catch (const MixedPrefactorError&) {
        return std::nullopt;
    }
    if (p.coeffs.empty() || p.start > 2L * p.den || is_zero(p.coeffs[0])) return std::nullopt;
    auto [alpha, rest] = w_exponent(p.prefactor, w, A, ctx);
    Expr co = mul(p.coeffs[0], rest);
    Expr logw = neg(A);
    if (dep(co, w)) co = replace(co, flog(w), logw);
    co = replace(co, Lw, logw);
    if (dep(co, w)) return std::nullopt;
    try {
        if (is_zero_coef(co, ctx)) return std::nullopt;
    } catch (const GruntzFail&) {
        return std::nullopt;
    }
    return std::make_pair(add(alpha, numq(c, Num(p.start, (unsigned long)p.den))), co);
}

std::pair<Expr, Expr> leading(const Expr& E, const Expr& w, const Expr& A, const Expr& Lw, Ctx& ctx) {
    Context* c = ctx.c;
    if (auto q = leading_first(E, w, A, Lw, ctx)) return *q;
    Expr logw = neg(A);
    for (long order : {2L, 4L, 7L, 12L}) {
        std::vector<SeriesResult> parts = series_parts(E, w, c->zero(), false, Num(order));
        struct Cand {
            Expr ex, co;
            double fv = 0;
        };
        std::vector<Cand> cands;
        for (const SeriesResult& p : parts) {
            auto [alpha, rest] = w_exponent(p.prefactor, w, A, ctx);
            for (size_t i = 0; i < p.coeffs.size(); ++i) {
                if (is_zero(p.coeffs[i])) continue;
                Expr co = mul(p.coeffs[i], rest);
                cands.push_back({add(alpha, numq(c, Num(p.start + (long)i, (unsigned long)p.den))), co, 0});
            }
        }
        if (cands.empty()) continue;
        Expr Lw_log = flog(w);
        for (Cand& k : cands) {
            if (dep(k.co, w)) k.co = replace(k.co, Lw_log, logw);
            k.co = replace(k.co, Lw, logw);
            if (dep(k.co, w)) fail("coefficient depends on w");
            k.fv = ball_real(k.ex);
        }
        std::stable_sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) { return a.fv < b.fv; });
        std::vector<Cand> merged;
        for (const Cand& k : cands) {
            if (!merged.empty() && same_exponent(merged.back().ex, k.ex, merged.back().fv, k.fv))
                merged.back().co = add(merged.back().co, k.co);
            else
                merged.push_back(k);
        }
        for (const Cand& k : merged) {
            if (is_zero_coef(k.co, ctx)) continue;
            return {k.ex, k.co};
        }
    }
    fail("leading term not found");
}

// Certified nonzero at a sample point (the reference's criterion: max(|re|, |im|) > radius at 40 digits).
// 1: nonzero; 0: not proved (the evaluation failed or the ball contains 0).
int sample_nonzero(const Expr& co, const Expr& x, const std::vector<Expr>& syms, long xv, long sv) {
    Context* c = co.ctx();
    try {
        ExprMap<Expr> sub;
        for (const Expr& s : syms)
            if (s != x) sub[s] = numq(c, Num(1, (unsigned long)sv));
        sub[x] = num(c, xv);
        Expr v = substitute(co, sub); 
        if (quick_ball(v).nonzero) return 1;
        BallResult b = evaluate_arb(v, 40);
        double mag = std::max(std::fabs(b.real_d), std::fabs(b.imag_d));
        return mag > b.radius ? 1 : 0;
    } catch (const std::exception&) {
        return 0;
    }
}

// _is_zero_coef. The reference asks calculus.zero_test (simplify-based, in Python) first and then screens
// numerically at x = 7, 31, 101. Here a coefficient that is certified nonzero at all three sample points is taken as
// nonzero without the zero test (a nonzero number directly): the zero test could only disagree for a function that
// vanishes for large x but not at these points, i.e. with a branch point or a kink beyond x = 101 (constants of that
// size do not occur in the limits handled here) -- see the W10-4 report.
// True when a power in e has an exponent that depends on a symbol: the exact substitution of sample points then
// builds rationals with millions of digits ((x + 1/x)^(2 (x + 1/x)^3) at x = 101), where the zero test decides at once.
bool has_log_of_sum(const Expr& e) {
    if (is_atom(e)) return false;
    if (is_call(e, "log") && call_args(e)[0].kind() == Kind::Add) return true;
    for (const Expr& a : args(e))
        if (has_log_of_sum(a)) return true;
    return false;
}
bool has_var_exponent(const Expr& e, ExprSet& seen) {
    if (is_atom(e) || !seen.insert(e).second) return false;
    if (e.kind() == Kind::Pow && !free_symbols(exp_of(e)).empty()) return true;
    if (is_call(e, "exp") && has_log_of_sum(call_args(e)[0])) return true;   // exp(k log(a)) collapses to a^k exactly
    for (const Expr& a : args(e))
        if (has_var_exponent(a, seen)) return true;
    return false;
}

bool is_zero_coef(const Expr& co, Ctx& ctx) {
    if (is_zero(co)) return true;
    if (is_number(co)) return false;
    std::vector<Expr> syms = free_symbols(co);
    static const long pts[3][2] = {{7, 3}, {31, 5}, {101, 7}};
    {
        ExprSet seen;
        if (has_var_exponent(co, seen)) {
            // The reference's order: zero test first, then the sample points one by one until one proves the
            // coefficient nonzero (the exact substitution at x = 101 of such a coefficient has millions of digits).
            std::optional<bool> decided = hook_zero_test(co);
            if (decided) return *decided;
            for (int i = 0; i < 3; ++i)
                if (sample_nonzero(co, ctx.x, syms, pts[i][0], pts[i][1])) return false;
            fail("zero test of a coefficient undecided");
        }
    }
    int nz[3];
    bool all = true;
    for (int i = 0; i < 3; ++i) {
        nz[i] = sample_nonzero(co, ctx.x, syms, pts[i][0], pts[i][1]);
        if (!nz[i]) all = false;
    }
    if (all) return false;
    std::optional<bool> decided = hook_zero_test(co);
    if (decided) return *decided;
    for (int i = 0; i < 3; ++i)
        if (nz[i]) return false;
    fail("zero test of a coefficient undecided");
}

// _w_valuation: the rational exponent k of the leading term c w^k of a, or none.
std::optional<Expr> w_valuation(const Expr& a, const Expr& w, const Expr& A, Ctx& ctx) {
    Context* c = ctx.c;
    try {
        SeriesResult s = series_terms(a, w, c->zero(), false, 1);
        auto [alpha, rest] = w_exponent(s.prefactor, w, A, ctx);
        (void)rest;
        long first = -1;
        for (size_t i = 0; i < s.coeffs.size(); ++i)
            if (!is_zero(s.coeffs[i])) {
                first = (long)i;
                break;
            }
        if (first < 0 || !is_number(alpha)) return std::nullopt;
        Expr k = add(alpha, numq(c, Num(s.start + first, (unsigned long)s.den)));
        if (!is_number(k)) return std::nullopt;
        const Num& kv = real_value(k);
        // Fraction(k).denominator < 10**6
        if (fmpz_cmp_si(fmpq_denref(kv.re()), 1000000) >= 0) return std::nullopt;
        return k;
    } catch (const GruntzFail&) {
        return std::nullopt;
    } catch (const Error& e) {
        if (cls_unsupported(e.cls()) || cls_arith(e.cls()) || cls_value(e.cls()) || cls_type(e.cls()))
            return std::nullopt;
        throw;
    }
}

struct Rewritten {
    Expr E, w, A, Lw;
};

// _rewrite: e in terms of w = exp(-A).
Rewritten rewrite(const Expr& e, const std::vector<Expr>& Omega, Ctx& ctx) {
    Context* c = ctx.c;
    ExprMap<long> lc;
    auto size = [&](const Expr& n) { return leaf_count_cached(n, lc); };
    Expr g = Omega[0];
    long gs = size(g);
    for (size_t i = 1; i < Omega.size(); ++i) {
        long s = size(Omega[i]);
        if (s < gs) g = Omega[i], gs = s;
    }
    const Expr& ag = call_args(g)[0];
    LimR v = lim(ag, ctx);
    Expr A = v.val.k == VK::Plus ? ag : neg(ag);
    Expr w = ctx.fresh("wsGW");
    std::vector<Expr> members = Omega;
    std::stable_sort(members.begin(), members.end(), [&](const Expr& a, const Expr& b) { return size(a) < size(b); });
    std::vector<std::pair<Expr, Expr>> table;

    std::function<Expr(const Expr&, ExprMap<Expr>&)> sub_rec = [&](const Expr& node, ExprMap<Expr>& memo) -> Expr {
        for (const auto& [k, val] : table)
            if (node == k) return val;
        if (is_atom(node)) return node;
        auto it = memo.find(node);
        if (it != memo.end()) return it->second;
        std::vector<Expr> a = args(node);
        std::vector<Expr> nw;
        nw.reserve(a.size());
        bool changed = false;
        for (const Expr& ch : a) {
            nw.push_back(sub_rec(ch, memo));
            if (nw.back() != ch) changed = true;
        }
        Expr r = changed ? from_args(node, nw) : node;
        memo.emplace(node, r);
        return r;
    };
    auto subst = [&](const Expr& n) {
        ExprMap<Expr> memo;
        return sub_rec(n, memo);
    };

    for (const Expr& f : members) {
        const Expr& h = call_args(f)[0];
        LimR cr = lim(div(h, A), ctx);
        if (cr.val.infinite() || ball_sign(cr.val.v) == 0) fail("members of one class must have a finite nonzero ratio");
        const Expr& cc = cr.val.v;
        Expr rem = expand(sub(h, mul(cc, A)));
        table.emplace_back(f, mul(fexp(subst(rem)), pow(w, neg(cc))));
    }
    Expr Lw = ctx.fresh("wsGL");

    auto split_log = [&](const Expr& n) -> Expr {
        if (is_call(n, "log")) {
            const Expr& a = call_args(n)[0];
            std::vector<Expr> fs = a.kind() == Kind::Mul ? args(a) : std::vector<Expr>{a};
            Expr cc = c->zero(), rest = c->one();
            for (const Expr& f : fs) {
                if (f == w)
                    cc = add(cc, c->one());
                else if (f.kind() == Kind::Pow && base_of(f) == w && !dep(exp_of(f), w))
                    cc = add(cc, exp_of(f));
                else
                    rest = mul(rest, f);
            }
            if (dep(rest, w)) {
                std::optional<Expr> k = w_valuation(rest, w, A, ctx);
                if (k && !is_zero(*k)) {
                    cc = add(cc, *k);
                    rest = mul(rest, pow(w, neg(*k)));
                }
            }
            if (!is_zero(cc)) return add(mul(cc, Lw), is_one(rest) ? c->zero() : flog(rest));
        }
        return n;
    };
    Expr E = walk(walk(subst(e), cancel_explog), split_log);
    return {E, w, A, Lw};
}

// ------------------------------------------------------------------------------------------- eventual reality

const char* const kRealOfReal[] = {"exp", "sin", "cos", "atan", "tanh", "sinh", "cosh", "coth", "asinh", "abs"};

// is_eventually_real: true when e is provably real for all large real x.
class Reality {
public:
    Reality(const Expr& x, Ctx* ctx, const ExprSet* positive) : x_(x), ctx_(ctx), positive_(positive) {}

    bool real(const Expr& e) {
        auto it = memo_.find(e);
        if (it != memo_.end()) return it->second;
        bool r = false;
        switch (e.kind()) {
            case Kind::Number: r = num_of(e).is_real(); break;
            case Kind::Constant: r = true; break;
            case Kind::Symbol: r = e == x_ || (ctx_ && ctx_->is_osc(e)); break;
            case Kind::Add:
            case Kind::Mul: {
                r = true;
                for (const Expr& a : args(e))
                    if (!real(a)) {
                        r = false;
                        break;
                    }
                break;
            }
            case Kind::Pow: {
                const Expr& b = base_of(e);
                const Expr& p = exp_of(e);
                if (!(real(b) && real(p)))
                    r = false;
                else if (is_number(p) && num_of(p).is_integer())
                    r = true;
                else
                    r = pos(b);
                break;
            }
            case Kind::Call: {
                const CallNode& cn = as<CallNode>(e);
                const std::string& nm = cn.head->name;
                if (cn.args.size() != 1 || cn.head->builtin == Builtin::None || !real(cn.args[0])) {
                    r = false;
                } else if (std::any_of(std::begin(kRealOfReal), std::end(kRealOfReal),
                                       [&](const char* s) { return nm == s; })) {
                    r = true;
                } else if (nm == "log") {
                    r = pos(cn.args[0]);
                } else if (nm == "tan") {
                    r = true;
                } else if ((nm == "acosh" || nm == "atanh" || nm == "asin" || nm == "acos") && ctx_) {
                    r = inside(nm, cn.args[0]);
                } else {
                    r = false;
                }
                break;
            }
            default: r = false;
        }
        memo_.emplace(e, r);
        return r;
    }

private:
    bool pos(const Expr& b) {
        switch (b.kind()) {
            case Kind::Number: return num_of(b).is_positive_real();
            case Kind::Constant: {
                ConstantId id = as<ConstantNode>(b).id;  // str(b) in ("pi", "EulerGamma", "catalan", "e")
                return id == ConstantId::Pi || id == ConstantId::EulerGamma;
            }
            default: break;
        }
        if (b == x_) return true;
        if (positive_ && positive_->count(b)) return true;
        if (is_call(b, "exp")) return real(call_args(b)[0]);
        if (b.kind() == Kind::Mul || b.kind() == Kind::Add) {
            bool all = true;
            for (const Expr& a : args(b))
                if (!pos(a)) {
                    all = false;
                    break;
                }
            if (all) return true;
        }
        if (b.kind() == Kind::Pow && pos(base_of(b)) && real(exp_of(b))) return true;
        if (!ctx_ || !real(b)) return false;
        try {
            if (!dep(b, x_)) return ball_sign(b) > 0;
            LimR r = lim(b, *ctx_);
            return r.has_sign && r.sign == 1;
        } catch (const GruntzFail&) {
            return false;
        } catch (const Error& e) {
            if (cls_main(e.cls())) return false;
            throw;
        }
    }

    bool inside(const std::string& nm, const Expr& a) {
        try {
            Val v;
            if (dep(a, x_))
                v = lim(a, *ctx_).val;
            else
                v.v = a;
            if (v.k == VK::Plus) return nm == "acosh";
            if (v.k == VK::Minus) return false;
            Context* c = a.ctx();
            if (nm == "acosh") return ball_sign(sub(v.v, c->one())) > 0;
            return ball_sign(sub(c->one(), v.v)) > 0 && ball_sign(add(v.v, c->one())) > 0;
        } catch (const GruntzFail&) {
            return false;
        } catch (const Error& e) {
            if (cls_main(e.cls())) return false;
            throw;
        }
    }

    Expr x_;
    Ctx* ctx_;
    const ExprSet* positive_;
    ExprMap<bool> memo_;
};

bool is_eventually_real(const Expr& e, const Expr& x, Ctx* ctx, const ExprSet* positive = nullptr) {
    Reality r(x, ctx, positive);
    return r.real(e);
}

// ------------------------------------------------------------------------------------------- the limit

// _check_lower: the leading coefficient lies in a strictly lower comparability class than w.
void check_lower(const Expr& co, const std::vector<Expr>& Omega, Ctx& ctx) {
    if (!dep(co, ctx.x)) return;
    std::vector<Expr> m = mrv(prep(co, ctx), ctx);
    if (!m.empty() && compare_mrv(m[0], Omega[0], ctx) != '<') fail("leading coefficient in the class of w");
}

// ------------------------------------------------------------------------------------------- interval signs

// Interval [lo, hi] with ball endpoints (the interval is [lower bound of lo, upper bound of hi]): the reference's
// mpmath.iv arithmetic at 30 digits, with the same tight images of sin, cos, exp, log.
constexpr slong kIvPrec = 128;
struct Iv {
    arb_t lo, hi;
    Iv() { arb_init(lo), arb_init(hi); }
    Iv(const Iv& o) : Iv() { arb_set(lo, o.lo), arb_set(hi, o.hi); }
    Iv& operator=(const Iv& o) {
        arb_set(lo, o.lo), arb_set(hi, o.hi);
        return *this;
    }
    ~Iv() { arb_clear(lo), arb_clear(hi); }
    bool pos() const { return arb_is_positive(lo); }          // a > 0
    bool neg() const { return arb_is_negative(hi); }          // b < 0
    bool nonneg() const { return arb_is_nonnegative(lo); }    // a >= 0
    bool nonpos() const { return arb_is_nonpositive(hi); }    // b <= 0
};
struct IvFail {};

Iv iv_point(const arb_t v) {
    Iv r;
    arb_set(r.lo, v), arb_set(r.hi, v);
    return r;
}
Iv iv_add(const Iv& a, const Iv& b) {
    Iv r;
    arb_add(r.lo, a.lo, b.lo, kIvPrec), arb_add(r.hi, a.hi, b.hi, kIvPrec);
    return r;
}
Iv iv_mul(const Iv& a, const Iv& b) {
    arb_t p[4];
    for (auto& q : p) arb_init(q);
    arb_mul(p[0], a.lo, b.lo, kIvPrec), arb_mul(p[1], a.lo, b.hi, kIvPrec);
    arb_mul(p[2], a.hi, b.lo, kIvPrec), arb_mul(p[3], a.hi, b.hi, kIvPrec);
    Iv r;
    arb_set(r.lo, p[0]), arb_set(r.hi, p[0]);
    for (int i = 1; i < 4; ++i) arb_min(r.lo, r.lo, p[i], kIvPrec), arb_max(r.hi, r.hi, p[i], kIvPrec);
    for (auto& q : p) arb_clear(q);
    return r;
}
Iv iv_inv(const Iv& a) {  // a excludes 0
    Iv r;
    arb_inv(r.lo, a.hi, kIvPrec), arb_inv(r.hi, a.lo, kIvPrec);
    return r;
}
template <class F>
Iv iv_monotone(const Iv& a, F f) {
    Iv r;
    f(r.lo, a.lo), f(r.hi, a.hi);
    return r;
}
// Is there an integer k with lo <= c + 2 pi k <= hi (conservatively: yes when undecided)?
bool iv_hits(const Iv& a, const arb_t c) {
    arb_t t, twopi;
    arb_init(t), arb_init(twopi);
    arb_const_pi(twopi, kIvPrec);
    arb_mul_2exp_si(twopi, twopi, 1);
    arf_t L, U;
    arf_init(L), arf_init(U);
    arb_sub(t, a.lo, c, kIvPrec), arb_div(t, t, twopi, kIvPrec), arb_get_lbound_arf(L, t, kIvPrec);
    arb_sub(t, a.hi, c, kIvPrec), arb_div(t, t, twopi, kIvPrec), arb_get_ubound_arf(U, t, kIvPrec);
    arf_ceil(L, L), arf_floor(U, U);
    bool r = arf_cmp(L, U) <= 0;
    arf_clear(L), arf_clear(U), arb_clear(t), arb_clear(twopi);
    return r;
}
Iv iv_sin(const Iv& a, bool cosine) {
    Iv r;
    arb_t sa, sb, w, c;
    arb_init(sa), arb_init(sb), arb_init(w), arb_init(c);
    arb_sub(w, a.hi, a.lo, kIvPrec);
    arb_const_pi(c, kIvPrec);
    arb_mul_2exp_si(c, c, 1);
    if (!arb_lt(w, c)) {
        arb_set_si(r.lo, -1), arb_set_si(r.hi, 1);
    } else {
        if (cosine) arb_cos(sa, a.lo, kIvPrec), arb_cos(sb, a.hi, kIvPrec);
        else arb_sin(sa, a.lo, kIvPrec), arb_sin(sb, a.hi, kIvPrec);
        arb_min(r.lo, sa, sb, kIvPrec), arb_max(r.hi, sa, sb, kIvPrec);
        // maxima at pi/2 (sin) or 0 (cos), minima at -pi/2 (sin) or pi (cos), modulo 2 pi
        arb_const_pi(c, kIvPrec);
        arb_mul_2exp_si(c, c, -1);
        if (cosine) arb_zero(c);
        if (iv_hits(a, c)) arb_set_si(r.hi, 1);
        arb_const_pi(c, kIvPrec);
        if (!cosine) arb_mul_2exp_si(c, c, -1), arb_neg(c, c);
        if (iv_hits(a, c)) arb_set_si(r.lo, -1);
    }
    arb_clear(sa), arb_clear(sb), arb_clear(w), arb_clear(c);
    return r;
}

Iv iv_eval(const Expr& e, const Ctx& ctx);

Iv iv_number(const Num& v) {
    if (!v.is_real()) throw IvFail{};
    arb_t t;
    arb_init(t);
    arb_set_fmpq(t, v.re(), kIvPrec);
    Iv r = iv_point(t);
    arb_clear(t);
    return r;
}

Iv iv_eval(const Expr& e, const Ctx& ctx) {
    switch (e.kind()) {
        case Kind::Symbol: {
            Iv r;
            arb_set_si(r.lo, -1), arb_set_si(r.hi, 1);
            return r;
        }
        case Kind::Number: return iv_number(num_of(e));
        case Kind::Constant: {
            if (as<ConstantNode>(e).id != ConstantId::Pi) throw IvFail{};
            arb_t t;
            arb_init(t);
            arb_const_pi(t, kIvPrec);
            Iv r = iv_point(t);
            arb_clear(t);
            return r;
        }
        case Kind::Add: {
            arb_t z;
            arb_init(z);
            Iv r = iv_point(z);
            arb_clear(z);
            for (const Expr& a : args(e)) r = iv_add(r, iv_eval(a, ctx));
            return r;
        }
        case Kind::Mul: {
            arb_t o;
            arb_init(o);
            arb_one(o);
            Iv r = iv_point(o);
            arb_clear(o);
            for (const Expr& a : args(e)) r = iv_mul(r, iv_eval(a, ctx));
            return r;
        }
        case Kind::Pow: {
            const Expr& b = base_of(e);
            const Expr& p = exp_of(e);
            if (is_number(p) && num_of(p).is_real()) {
                const Num& f = num_of(p);
                Iv vb = iv_eval(b, ctx);
                if (f.is_integer()) {
                    if (!f.fits_si()) throw IvFail{};
                    long n = f.get_si();
                    if (n >= 0) {
                        arb_t o;
                        arb_init(o);
                        arb_one(o);
                        Iv r = iv_point(o);
                        arb_clear(o);
                        for (long i = 0; i < n; ++i) r = iv_mul(r, vb);
                        if (n % 2 || vb.nonneg() || vb.nonpos()) return r;
                        // [0, max(|a|, |b|)^n]
                        Iv q;
                        arb_zero(q.lo);
                        arb_t aa, bb;
                        arb_init(aa), arb_init(bb);
                        arb_abs(aa, vb.lo), arb_abs(bb, vb.hi);
                        arb_max(aa, aa, bb, kIvPrec);
                        arb_pow_ui(q.hi, aa, (ulong)n, kIvPrec);
                        arb_clear(aa), arb_clear(bb);
                        return q;
                    }
                    if (vb.pos() || vb.neg()) return iv_inv(iv_eval(pow(b, neg(p)), ctx));
                    throw IvFail{};
                }
                if (vb.pos()) {
                    Iv lg = iv_monotone(vb, [](arb_t z, const arb_t a) { arb_log(z, a, kIvPrec); });
                    Iv q = iv_mul(lg, iv_number(f));
                    return iv_monotone(q, [](arb_t z, const arb_t a) { arb_exp(z, a, kIvPrec); });
                }
            }
            throw IvFail{};
        }
        case Kind::Call: {
            const CallNode& cn = as<CallNode>(e);
            if (cn.args.size() != 1 || cn.head->builtin == Builtin::None) throw IvFail{};
            const std::string& nm = cn.head->name;
            if (nm != "sin" && nm != "cos" && nm != "exp" && nm != "log") throw IvFail{};
            Iv a = iv_eval(cn.args[0], ctx);
            if (nm == "log" && !a.pos()) throw IvFail{};
            if (nm == "sin") return iv_sin(a, false);
            if (nm == "cos") return iv_sin(a, true);
            if (nm == "exp") return iv_monotone(a, [](arb_t z, const arb_t x) { arb_exp(z, x, kIvPrec); });
            return iv_monotone(a, [](arb_t z, const arb_t x) { arb_log(z, x, kIvPrec); });
        }
        default: throw IvFail{};
    }
}

// _box_sign: the sign of V(s) when interval arithmetic with every oscillation parameter in [-1, 1] keeps it away
// from 0; 2 when not decided (the reference's None).
// _circle_sign: V = a + sum_g (b_g sin g + c_g cos g) with rational a, b_g, c_g; the parameters of one argument g lie on
// the unit circle, so |b sin g + c cos g| <= sqrt(b^2 + c^2) and V has the sign of a when |a| > sum_g sqrt(b_g^2 + c_g^2).
// The square roots are bounded above by integer square roots at scale 2^-40 (exact; a tie or a miss within 2^-40 is
// not decided). 2 when V is not of this form or not decided.
struct Lin {
    Num a;
    std::vector<std::pair<Expr, Num>> d;  // parameter -> coefficient
};
Lin circle_lin(const Expr& e, const Ctx& ctx) {
    Lin r;
    switch (e.kind()) {
        case Kind::Number:
            if (!num_of(e).is_real()) throw IvFail{};
            r.a = num_of(e);
            return r;
        case Kind::Symbol:
            if (!ctx.is_osc(e)) throw IvFail{};
            r.d.emplace_back(e, Num(1));
            return r;
        case Kind::Add:
            for (const Expr& t : args(e)) {
                Lin q = circle_lin(t, ctx);
                r.a = r.a + q.a;
                for (auto& [sy, v] : q.d) {
                    bool found = false;
                    for (auto& [sy2, v2] : r.d)
                        if (sy2 == sy) v2 = v2 + v, found = true;
                    if (!found) r.d.emplace_back(sy, v);
                }
            }
            return r;
        case Kind::Mul: {
            Num f(1);
            bool have = false;
            Lin var;
            for (const Expr& t : args(e)) {
                Lin q = circle_lin(t, ctx);
                if (!q.d.empty()) {
                    if (have) throw IvFail{};
                    have = true;
                    var = std::move(q);
                } else {
                    f = f * q.a;
                }
            }
            if (!have) {
                r.a = f;
                return r;
            }
            r.a = f * var.a;
            for (auto& [sy, v] : var.d) r.d.emplace_back(sy, f * v);
            return r;
        }
        default: throw IvFail{};
    }
}

int circle_sign(const Expr& c, const Ctx& ctx) {
    try {
        Lin l = circle_lin(c, ctx);
        if (l.d.empty()) return 2;
        struct Group {
            Expr arg;
            Num bs, cs;
        };
        std::vector<Group> groups;
        for (auto& [sy, v] : l.d) {
            const Expr* orig = nullptr;
            for (const auto& [p, n] : ctx.osc)
                if (p == sy) orig = &n;
            if (!orig) return 2;
            const Expr& g = call_args(*orig)[0];
            Group* gr = nullptr;
            for (auto& q : groups)
                if (q.arg == g) gr = &q;
            if (!gr) {
                groups.push_back(Group{g, Num(0), Num(0)});
                gr = &groups.back();
            }
            if (head_name(*orig) == "sin") gr->bs = gr->bs + v;
            else gr->cs = gr->cs + v;
        }
        fmpq_t total, t, q;
        fmpz_t m;
        fmpq_init(total), fmpq_init(t), fmpq_init(q);
        fmpz_init(m);
        for (auto& g : groups) {
            Num qq = g.bs * g.bs + g.cs * g.cs;
            fmpq_mul_2exp(q, qq.re(), 80);
            fmpz_fdiv_q(m, fmpq_numref(q), fmpq_denref(q));  // floor(q 2^80)
            fmpz_sqrt(m, m);
            fmpz_add_ui(m, m, 1);
            fmpz_set(fmpq_numref(t), m);
            fmpz_one(fmpq_denref(t));
            fmpq_div_2exp(t, t, 40);
            fmpq_add(total, total, t);
        }
        fmpq_t av;
        fmpq_init(av);
        fmpq_abs(av, l.a.re());
        int res = fmpq_cmp(av, total) > 0 ? fmpq_sgn(l.a.re()) : 2;
        fmpq_clear(total), fmpq_clear(t), fmpq_clear(q), fmpq_clear(av);
        fmpz_clear(m);
        return res;
    } catch (const IvFail&) {
    }
    return 2;
}

int box_sign(const Expr& c, const Ctx& ctx) {
    for (const Expr& s : free_symbols(c))
        if (!ctx.is_osc(s)) return 2;
    try {
        Iv r = iv_eval(c, ctx);
        if (r.pos()) return 1;
        if (r.neg()) return -1;
    } catch (const IvFail&) {
    } catch (const Error& e) {
        if (!(cls_value(e.cls()) || cls_arith(e.cls()) || cls_type(e.cls()))) throw;
    }
    return circle_sign(c, ctx);
}

LimR const_result(const Expr& c, Ctx& ctx) {
    LimR r;
    r.val.v = c;
    if (ctx.has_osc(c)) {
        int s = box_sign(c, ctx);
        if (s != 2) r.sign = s, r.has_sign = true;
        return r;
    }
    r.sign = ball_sign(c);
    r.has_sign = true;
    return r;
}

LimR plus_infinity() {
    LimR r;
    r.val.k = VK::Plus;
    r.sign = 1;
    r.has_sign = true;
    return r;
}

LimR lim_core(const Expr& e0, Ctx& ctx) {
    const Expr& x = ctx.x;
    Context* c = ctx.c;
    if (!dep(e0, x)) return const_result(e0, ctx);
    if (e0 == x) return plus_infinity();
    Expr e = prep(e0, ctx);
    const bool van = ctx.vanish;
    if (!dep(e, x)) return const_result(e, ctx);
    if (e == x) return plus_infinity();
    std::vector<Expr> Omega = mrv(e, ctx);
    if (Omega.empty()) fail("empty MRV set");
    if (std::find(Omega.begin(), Omega.end(), x) != Omega.end()) {
        ExprMap<Expr> m;
        m[x] = fexp(x);
        Expr e2 = substitute(e, m);  // no log(exp) cancellation: exp(x) must stay visible
        Omega = mrv(e2, ctx);
        if (Omega.empty() || std::find(Omega.begin(), Omega.end(), x) != Omega.end())
            fail("x did not leave the MRV set");
        e = e2;
    }
    Rewritten rw = rewrite(e, Omega, ctx);
    auto [ex, co] = leading(rw.E, rw.w, rw.A, rw.Lw, ctx);
    check_lower(co, Omega, ctx);
    int s = ball_sign(ex);
    if (s > 0) {
        if (van) fail("a factor that depends on an oscillation may vanish");
        LimR r;
        r.val.v = c->zero();
        try {  // the limit is 0 whatever the oscillation parameters in co; its sign may be unknown
            LimR q = lim(co, ctx);
            r.sign = q.sign;
            r.has_sign = q.has_sign;
        } catch (const GruntzFail&) {
            r.has_sign = false;
        }
        return r;
    }
    if (s < 0) {
        LimR q = lim(co, ctx);
        if (!q.has_sign || q.sign == 0) {
            GruntzFail f("sign of the leading coefficient");
            // |f| ~ |V(s)| w^ex: one() may prove Indeterminate (V takes both signs)
            if (ctx.depth == 1 && !q.val.infinite()) f.unbounded = q.val.v;
            throw f;
        }
        LimR r;
        r.val.k = q.sign > 0 ? VK::Plus : VK::Minus;
        r.sign = q.sign;
        r.has_sign = true;
        return r;
    }
    LimR r = lim(co, ctx);
    // the terms dropped after co are unbounded near the zeros of the vanishing base (1 + exp(-x)/sin(x))
    if (van && (r.val.infinite() || !ctx.has_osc(r.val.v))) fail("a factor that depends on an oscillation may vanish");
    return r;
}

LimR lim(const Expr& e, Ctx& ctx) {
    check_deadline();
    auto it = ctx.memo.find(e);
    if (it != ctx.memo.end()) {
        if (it->second.failed) {
            GruntzFail f(it->second.why);
            f.unbounded = it->second.unbounded;
            throw f;
        }
        return it->second.r;
    }
    if (ctx.active.count(e)) fail("cyclic comparison");
    ctx.active.insert(e);
    ctx.depth += 1;
    struct Leave {
        Ctx& c;
        const Expr& k;
        ~Leave() {
            c.depth -= 1;
            c.active.erase(k);
        }
    } leave{ctx, e};
    LimR r;
    try {
        if (ctx.depth > 40) fail("too deep");
        r = lim_core(e, ctx);
    } catch (const GruntzFail& ex) {
        Memo m;
        m.failed = true;
        m.why = ex.what();
        m.unbounded = ex.unbounded;
        ctx.memo[e] = std::move(m);
        throw;
    }
    Memo m;
    m.r = r;
    ctx.memo[e] = std::move(m);
    return r;
}

// ------------------------------------------------------------------------------------------- results

LimitResult unknown() { return LimitResult{}; }
LimitResult finite(const Expr& v) {
    LimitResult r;
    r.kind = LimitKind::Finite;
    r.value = v;
    return r;
}
LimitResult infinity(VK k) {
    LimitResult r;
    r.kind = k == VK::Plus ? LimitKind::PlusInfinity : LimitKind::MinusInfinity;
    return r;
}

LimitResult finish(const Val& v, Ctx& ctx) {
    if (v.infinite()) return infinity(v.k);
    if (ctx.has_osc(v.v)) fail("limit depends on an oscillating factor");
    return finite(v.v);
}

// gruntz_complex._indeterminate (the real path's use): a finite value V(s) that depends on oscillation parameters
// standing for sin/cos of one argument g -> +-oo is Indeterminate when V differs at two angles (certified); with
// `signs`, when V takes both signs at two angles (f ~ V w^e, e < 0). Else GruntzFail.
LimitResult indeterminate(const Expr& value, Ctx& ctx, bool signs) {
    Context* c = ctx.c;
    std::vector<Expr> syms;
    for (const Expr& s : free_symbols(value))
        if (ctx.is_osc(s)) syms.push_back(s);
    if (syms.empty()) fail("no parameter");
    Expr g;
    std::vector<bool> is_sin;
    for (const Expr& s : syms) {
        Expr n;
        for (const auto& [p, o] : ctx.osc)
            if (p == s) n = o;
        if (!(is_call(n) && (head_name(n) == "sin" || head_name(n) == "cos") && call_args(n).size() == 1))
            fail("parameter is not sin/cos");
        const Expr& a = call_args(n)[0];
        if (!g)
            g = a;
        else if (a != g)
            fail("several oscillating arguments");
        is_sin.push_back(head_name(n) == "sin");
    }
    LimR r;
    try {
        r = lim(g, ctx);
    } catch (const GruntzFail&) {
        fail("argument of the oscillation");
    }
    if (!r.val.infinite()) fail("argument of the oscillation is bounded");
    Expr third = numq(c, Num(1, 3)), pi = constant(c, ConstantId::Pi);
    std::vector<Expr> ts = {third, add(third, mul(pi, numq(c, Num(2, 3)))), add(third, mul(pi, numq(c, Num(4, 3)))),
                            add(third, pi)};
    std::vector<Expr> vals;
    for (const Expr& t : ts) {
        ExprMap<Expr> m;
        for (size_t i = 0; i < syms.size(); ++i)
            m[syms[i]] = call(c->builtin(is_sin[i] ? Builtin::Sin : Builtin::Cos), {t}, c);
        vals.push_back(substitute(value, m));
    }
    LimitResult ind;
    ind.kind = LimitKind::Indeterminate;
    if (signs) {
        bool p = false, n = false;
        for (const Expr& v : vals) {
            int sg = 0;
            try {
                sg = ball_sign(v);
            } catch (const GruntzFail&) {
                sg = 0;
            }
            p = p || sg == 1;
            n = n || sg == -1;
        }
        if (p && n) return ind;
        fail("leading coefficient of one sign at the sample angles");
    }
    for (size_t i = 0; i < vals.size(); ++i)
        for (size_t j = i + 1; j < vals.size(); ++j) {
            try {
                BallResult b = evaluate_arb(sub(vals[i], vals[j]), 30);
                double mag = std::max(std::fabs(b.real_d), std::fabs(b.imag_d));
                if (mag > 10 * b.radius && mag > 1e-20) return ind;
            } catch (const std::exception&) {
            }
        }
    fail("value does not visibly depend on the parameters");
}

const char* const kScale[] = {"exp", "log", "sin", "cos", "tan", "sinh", "cosh", "tanh", "coth", "asinh", "acosh",
                              "atanh", "atan", "asin", "acos", "abs"};

// A function outside the exp-log scale, or a user function that shares a name (acot, gamma).
bool outside_scale(const Expr& e) {
    for (const Expr& n : postorder(e)) {
        if (n.kind() != Kind::Call) continue;
        const Head* h = as<CallNode>(n).head;
        if (!std::any_of(std::begin(kScale), std::end(kScale), [&](const char* s) { return h->name == s; })) return true;
        if (h->builtin == Builtin::None) return true;
    }
    return false;
}

LimitResult rewrite_limit(const Expr& expr, const Expr& x);

// ------------------------------------------------------------------------------------------- leading terms

Expr tidy(const Expr& e) {
    auto f = [](const Expr& n) -> Expr {
        if (is_call(n, "exp")) {
            const Expr& a = call_args(n)[0];
            if (is_call(a, "log")) return call_args(a)[0];
            Expr r = split_logs(a);
            return r ? r : n;
        }
        return cancel_explog(n);
    };
    return walk(e, f);
}

Expr leadterm(const Expr& e0, Ctx& ctx) {
    const Expr& x = ctx.x;
    if (!dep(e0, x)) return e0;
    if (e0 == x) return e0;
    Expr e = prep(e0, ctx);
    if (!dep(e, x)) return e;
    if (e == x) return e;
    std::vector<Expr> Omega = mrv(e, ctx);
    if (Omega.empty()) fail("empty MRV set");
    if (std::find(Omega.begin(), Omega.end(), x) != Omega.end()) {
        ExprMap<Expr> m;
        m[x] = fexp(x);
        Expr t = leadterm(substitute(e, m), ctx);
        ExprMap<Expr> back;
        back[x] = flog(x);
        return tidy(substitute(t, back));
    }
    Rewritten rw = rewrite(e, Omega, ctx);
    auto [ex, co] = leading(rw.E, rw.w, rw.A, rw.Lw, ctx);
    check_lower(co, Omega, ctx);
    Expr t = leadterm(co, ctx);
    if (ball_sign(ex) != 0) t = mul(t, fexp(mul(neg(ex), rw.A)));
    return tidy(t);
}

// ------------------------------------------------------------------------------------------- limitprep

const long kStirling[8][2] = {{1, 1}, {1, 12}, {1, 288}, {-139, 51840}, {-571, 2488320}, {163879, 209018880},
                              {5246819, 75246796800}, {-534703531, 902961561600}};

thread_local bool t_active = false;
// Series factors 1 + 1/(12 z) + ... of Stirling rewrites (> 0 for large z); grows like the reference's _POSITIVE.
ExprSet& positive_set() {
    static thread_local ExprSet s;
    return s;
}

std::optional<Num> rat(const Expr& e) {
    if (is_number(e) && num_of(e).is_real()) return num_of(e);
    return std::nullopt;
}

// _linear: (a, b) with h = a x + b, a a nonzero rational and b free of x.
std::optional<std::pair<Num, Expr>> linear(const Expr& h, const Expr& x) {
    if (!dep(h, x)) return std::nullopt;
    std::vector<std::pair<std::vector<long>, Expr>> d;
    try {
        d = coefficients(expand(h), {x});
    } catch (const std::exception&) {
        return std::nullopt;
    }
    Expr c1, c0;
    for (const auto& [k, v] : d) {
        if (k[0] == 1)
            c1 = v;
        else if (k[0] == 0)
            c0 = v;
        else
            return std::nullopt;
    }
    if (!c1) return std::nullopt;
    std::optional<Num> a = rat(c1);
    if (!a || a->is_zero()) return std::nullopt;
    return std::make_pair(*a, c0 ? c0 : h.ctx()->zero());
}

struct ExpTerm {
    Num c, B, a;
    Expr b;
};

std::optional<ExpTerm> exp_term(const Expr& t, const Expr& x) {
    Context* ctx = t.ctx();
    Expr coef = ctx->one(), pw;
    for (const Expr& g : t.kind() == Kind::Mul ? args(t) : std::vector<Expr>{t}) {
        if (g.kind() == Kind::Pow && dep(exp_of(g), x) && !dep(base_of(g), x)) {
            if (pw) return std::nullopt;
            pw = g;
        } else if (!dep(g, x)) {
            coef = mul(coef, g);
        } else {
            return std::nullopt;
        }
    }
    if (!pw) return std::nullopt;
    std::optional<Num> B = rat(base_of(pw));
    auto lin = linear(exp_of(pw), x);
    if (!B || num_sign(*B) <= 0 || B->is_one() || !lin) return std::nullopt;
    std::optional<Num> cq = rat(coef);
    if (!cq || num_sign(*cq) <= 0) return std::nullopt;
    return ExpTerm{*cq, *B, lin->first, lin->second};
}

double rate(const Num& B, const Num& a) { return num_double(a) * std::log(num_double(B)); }

LimitResult full_limit(const Expr& e, const Expr& x);

bool finite_limit(const Expr& e, const Expr& x) {
    if (!dep(e, x)) return true;
    LimitResult v = full_limit(e, x);
    return v.kind == LimitKind::Finite && free_symbols(v.value).empty();
}

bool tends_to_zero(const Expr& R, const Expr& x) {
    for (const Expr& t : terms_of(R)) {
        LimitResult v = full_limit(t, x);
        if (!(v.kind == LimitKind::Finite && is_number(v.value) && num_of(v.value).is_zero())) return false;
    }
    return true;
}

struct SplitSum {
    Expr Mt, R;
};

const char* const kSumFunctions[] = {"log", "exp", "sin", "cos", "sqrt"};

std::optional<SplitSum> split_sum(const Expr& S, const Expr& x) {
    if (S.kind() != Kind::Add) return std::nullopt;
    std::vector<Expr> sa = args(S);
    struct Info {
        double r;
        Expr t;
    };
    std::vector<Info> rates;
    for (const Expr& t : sa) {
        auto e = exp_term(t, x);
        if (e) rates.push_back({rate(e->B, e->a), t});
    }
    if (rates.empty()) return std::nullopt;
    std::stable_sort(rates.begin(), rates.end(), [](const Info& a, const Info& b) { return -a.r < -b.r; });
    const Info& top = rates[0];
    if (top.r <= 1e-9) return std::nullopt;
    if (rates.size() > 1 && std::fabs(rates[0].r - rates[1].r) < 1e-9) return std::nullopt;
    for (const Expr& t : sa) {
        if (t == top.t) continue;
        if (!exp_term(t, x) && dep(t, x)) {
            std::vector<Expr> po = postorder(t);
            for (const Expr& n : po)
                if (n.kind() == Kind::Call) {
                    const std::string& nm = head_name(n);
                    if (!std::any_of(std::begin(kSumFunctions), std::end(kSumFunctions),
                                     [&](const char* s) { return nm == s; }))
                        return std::nullopt;
                }
            for (const Expr& n : po)
                if (n.kind() == Kind::Pow && dep(exp_of(n), x)) return std::nullopt;
        }
    }
    Context* c = S.ctx();
    Expr R = c->zero();
    for (const Expr& t : sa)
        if (t != top.t) R = add(R, div(t, top.t));
    return SplitSum{top.t, R};
}

std::optional<Expr> dominant_exponential(const Expr& expr, const Expr& x) {
    bool changed = false;
    Context* c = expr.ctx();
    auto fn = [&](const Expr& n) -> Expr {
        if (n.kind() == Kind::Pow && dep(base_of(n), x)) {
            auto sp = split_sum(base_of(n), x);
            if (sp) {
                const Expr& e = exp_of(n);
                changed = true;
                if (tends_to_zero(sp->R, x) && finite_limit(e, x)) return pow(sp->Mt, e);
                return mul(pow(sp->Mt, e), pow(add(c->one(), sp->R), e));
            }
        }
        if (is_call(n, "log") && dep(call_args(n)[0], x)) {
            auto sp = split_sum(call_args(n)[0], x);
            if (sp) {
                changed = true;
                return add(flog(sp->Mt), flog(add(c->one(), sp->R)));
            }
        }
        return n;
    };
    Expr out = walk(expr, fn);
    if (!changed) return std::nullopt;
    return out;
}

Expr stirling(const Expr& z, int K) {
    Context* c = z.ctx();
    Expr pi = constant(c, ConstantId::Pi);
    Expr s = mul(pow(mul(num(c, 2), pi), half(c)), fexp(sub(mul(sub(z, half(c)), flog(z)), z)));
    Expr ser = c->one();
    for (int k = 1; k <= K; ++k)
        ser = add(ser, div(numq(c, Num(kStirling[k][0], (unsigned long)kStirling[k][1])), pow(z, num(c, k))));
    positive_set().insert(ser);
    return mul(s, ser);
}

bool positive(const Expr& f, const Expr& x) {
    if (is_number(f)) {
        auto q = rat(f);
        return q && num_sign(*q) > 0;
    }
    if (f.kind() == Kind::Constant) return as<ConstantNode>(f).id == ConstantId::Pi;  // str(f) in ("pi", "e")
    if (f == x || positive_set().count(f)) return true;
    if (is_call(f, "exp")) return is_eventually_real(call_args(f)[0], x, nullptr, &positive_set());
    if (f.kind() == Kind::Mul) {
        for (const Expr& a : args(f))
            if (!positive(a, x)) return false;
        return true;
    }
    if (f.kind() == Kind::Pow) return positive(base_of(f), x);
    return false;
}

Expr mulall(const std::vector<Expr>& fs, Context* c) {
    Expr out = c->one();
    for (const Expr& f : fs) out = mul(out, f);
    return out;
}

std::optional<Expr> pow_split(const Expr& base, const Expr& e, const Expr& x) {
    Context* c = base.ctx();
    if (is_call(base, "exp")) return fexp(mul(call_args(base)[0], e));
    if (base.kind() == Kind::Mul) {
        std::vector<Expr> ba = args(base);
        bool all = true;
        for (const Expr& a : ba)
            if (!positive(a, x)) {
                all = false;
                break;
            }
        if (all) {
            std::vector<std::optional<Expr>> parts;
            for (const Expr& a : ba) parts.push_back(pow_split(a, e, x));
            std::vector<Expr> fs;
            for (size_t i = 0; i < ba.size(); ++i) fs.push_back(parts[i] ? *parts[i] : pow(ba[i], e));
            return mul(c->one(), mulall(fs, c));
        }
    }
    if (base.kind() == Kind::Pow && positive(base_of(base), x)) {
        auto inner = pow_split(base_of(base), mul(exp_of(base), e), x);
        return inner ? *inner : pow(base_of(base), mul(exp_of(base), e));
    }
    return std::nullopt;
}

Expr normalise_powers(const Expr& expr, const Expr& x) {
    auto fn = [&](const Expr& n) -> Expr {
        if (n.kind() == Kind::Pow && dep(exp_of(n), x) && positive(base_of(n), x) &&
            base_of(n).kind() != Kind::Symbol) {
            auto r = pow_split(base_of(n), exp_of(n), x);
            if (r) return *r;
        }
        return n;
    };
    return walk(expr, fn);
}

std::optional<Expr> stirling_rewrite(const Expr& expr, const Expr& x, int K) {
    bool changed = false, bad = false;
    Context* c = expr.ctx();
    auto G = [&](const Expr& z) -> Expr {
        auto lin = linear(z, x);
        if (!lin || num_sign(lin->first) <= 0) {
            if (dep(z, x)) bad = true;
            return call(c->builtin(Builtin::Gamma), {z}, c);
        }
        changed = true;
        return stirling(z, K);
    };
    auto fn = [&](const Expr& n) -> Expr {
        if (!is_call(n)) return n;
        const CallNode& cn = as<CallNode>(n);
        const std::string& nm = cn.head->name;
        const auto& a = cn.args;
        if (nm == "Gamma" && cn.head->builtin != Builtin::None && a.size() == 1 && dep(a[0], x)) return G(a[0]);
        if (nm == "factorial" && a.size() == 1 && dep(a[0], x)) return G(add(a[0], c->one()));
        if (nm == "pochhammer" && a.size() == 2 && (dep(a[0], x) || dep(a[1], x))) {
            Expr num_ = G(add(a[0], a[1]));  // the reference's evaluation order
            return div(num_, G(a[0]));
        }
        if (nm == "binomial" && a.size() == 2 && (dep(a[0], x) || dep(a[1], x))) {
            const Expr& p = a[0];
            const Expr& q = a[1];
            Expr gp = G(add(p, c->one()));
            Expr gq = G(add(q, c->one()));
            Expr gpq = G(add(sub(p, q), c->one()));
            return div(gp, mul(gq, gpq));
        }
        return n;
    };
    Expr out = walk(expr, fn);
    if (bad || !changed) return std::nullopt;
    return out;
}

// _sane: the value agrees with e evaluated at large x (x = 10^5, 10^6). The reference evaluates with mpmath at 40
// digits; here Arb balls (their midpoints when the requested accuracy is not reached, as mpmath gives its value).
bool sane(const LimitResult& v, const Expr& e, const Expr& x) {
    try {
        Context* c = e.ctx();
        std::vector<std::vector<Expr>> pts = {{num(c, 100000)}, {num(c, 1000000)}};
        auto rows = evaluate_batch({e}, {x}, pts, 20);
        double re[2], im[2];
        for (int i = 0; i < 2; ++i) {
            const BatchValue& b = rows[i][0];
            if (b.status != BatchStatus::Finite && b.status != BatchStatus::PrecisionExhausted) return false;
            re[i] = b.ball.real_d;
            im[i] = b.ball.imag_d;
            if (!std::isfinite(re[i]) || !std::isfinite(im[i])) return false;
        }
        if (v.kind == LimitKind::PlusInfinity || v.kind == LimitKind::MinusInfinity) {
            double sgn = v.kind == LimitKind::PlusInfinity ? 1 : -1;
            return sgn * re[0] > 100 && sgn * re[1] > 100 && sgn * re[1] > sgn * re[0];
        }
        if (v.kind != LimitKind::Finite) return false;
        BallResult b = evaluate_arb(v.value, 30);
        double Lr = b.real_d, Li = b.imag_d;
        double tol = 1e-3 * std::max(1.0, std::hypot(Lr, Li));
        double d1 = std::hypot(re[1] - Lr, im[1] - Li), d0 = std::hypot(re[0] - Lr, im[0] - Li);
        return d1 < tol && d1 <= d0 + 1e-12;
    } catch (const std::exception&) {
        return false;
    }
}

bool decided(const LimitResult& v) { return v.kind != LimitKind::Unknown; }

LimitResult dominant(const Expr& expr, const Expr& x) {
    auto nw = dominant_exponential(expr, x);
    if (!nw) return unknown();
    Expr n = normalise_powers(*nw, x);
    LimitResult v = full_limit(n, x);
    return decided(v) && sane(v, n, x) ? v : unknown();
}

LimitResult stirling_both(const Expr& expr, const Expr& x) {
    auto a = stirling_rewrite(expr, x, 4);
    if (!a) return unknown();
    auto b = stirling_rewrite(expr, x, 7);
    Expr na = normalise_powers(*a, x), nb = normalise_powers(*b, x);
    LimitResult va = full_limit(na, x);
    if (!decided(va)) return unknown();
    LimitResult vb = full_limit(nb, x);
    if (!decided(vb)) return unknown();
    bool same = false;
    if (va.kind == vb.kind && va.kind != LimitKind::Finite && va.kind != LimitKind::DirectedInfinity) {
        same = true;  // `va is vb` for the singletons oo, -oo, zoo, Indeterminate
    } else if (va.kind == LimitKind::Finite && vb.kind == LimitKind::Finite) {
        if (!g_hooks.equivalent) throw UnsupportedDomainError("gruntz: equivalent hook not set");
        ++t_stats.equivalent_calls;
        std::optional<bool> eq = g_hooks.equivalent(va.value, vb.value);
        same = eq && *eq;
    }
    if (same && sane(va, nb, x)) return va;
    return unknown();
}

LimitResult rewrite_limit(const Expr& expr, const Expr& x) {
    if (t_active) return unknown();
    t_active = true;
    struct Reset {
        ~Reset() { t_active = false; }
    } reset;
    for (int k = 0; k < 2; ++k) {
        LimitResult v;
        try {
            v = k == 0 ? dominant(expr, x) : stirling_both(expr, x);
        } catch (const std::exception&) {
            v = unknown();
        }
        if (decided(v)) return v;
    }
    return unknown();
}

// gruntz._one
LimitResult one(const Expr& expr, const Expr& x) {
    Ctx ctx(x);
    SeriesSide side(1);  // the reference calls the series engine from Python, always on the default side
    try {
        if (outside_scale(expr)) fail("a function outside the exp-log scale");
        if (!is_eventually_real(expr, x, &ctx)) {
            // complex values: real and imaginary parts with tracked branches (wolfsymb.gruntz_complex, Python)
            if (!g_hooks.complex_limit) fail("complex limit hook not set");
            ++t_stats.complex_calls;
            return g_hooks.complex_limit(expr, x);
        }
        LimR v;
        try {
            v = lim(expr, ctx);
        } catch (const GruntzFail& ex) {
            if (!ex.unbounded) throw;
            Expr u = ex.unbounded;
            return indeterminate(u, ctx, true);
        }
        try {
            return finish(v.val, ctx);
        } catch (const GruntzFail&) {
            // the value depends on oscillation parameters: Indeterminate when that is proved (one argument)
            return indeterminate(v.val.v, ctx, false);
        }
    } catch (const GruntzFail&) {
    } catch (const Error& e) {
        if (!cls_main(e.cls())) throw;
    }
    return rewrite_limit(expr, x);
}

LimitResult full_limit(const Expr& e, const Expr& x) {
    Context* c = x.ctx();
    LimitResult v = limit(e, x, c->zero(), 1, 0);
    if (v.kind == LimitKind::Unknown) {
        for (const Expr& n : postorder(e))
            if (n.kind() == Kind::Call && head_name(n) == "rootSum") {
                if (!g_hooks.full_limit) throw UnsupportedDomainError("gruntz: limit hook not set");
                ++t_stats.full_limit_calls;
                return g_hooks.full_limit(e, x);
            }
        LimitResult r = one(e, x);
        if (r.kind != LimitKind::Unknown) return r;
    }
    return v;
}

}  // namespace

void set_hooks(Hooks h) {
    g_hooks = std::move(h);
    g_hooks_set = true;
}

bool hooks_ready() { return g_hooks_set; }

Stats& stats() { return t_stats; }

LimitResult limit_at_infinity(const Expr& e, const Expr& x) { return one(e, x); }

LimitResult limit_plus_infinity(const Expr& e, const Expr& x) { return full_limit(e, x); }

std::optional<std::vector<Expr>> asymptotic_terms(const Expr& expr, const Expr& x, long n) {
    Ctx ctx(x);
    SeriesSide side(1);
    std::vector<Expr> terms;
    Expr r = expr;
    try {
        for (long i = 0; i < n; ++i) {
            Expr t = leadterm(r, ctx);
            if (ctx.has_osc(t)) return std::nullopt;
            terms.push_back(t);
            r = sub(r, t);
            if (is_zero(r)) break;
            ctx.memo.clear();
        }
        return terms;
    } catch (const GruntzFail&) {
    } catch (const Error& e) {
        if (!cls_main(e.cls())) throw;
    }
    if (terms.empty()) return std::nullopt;
    return terms;
}

}  // namespace wolfsymb::gruntz
