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
#include "series/engine.hpp"
#include "series/internal.hpp"
#include "series/series.hpp"

#include "eta/eta.hpp"
#include "numeric/zero_test.hpp"
#include "zerotest/zerotest.hpp"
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

using namespace series_detail;

namespace {

// ---------------------------------------------------------------- driver

// A symbol named `base`, `base1`, ... that does not occur in e.

bool numeric_eligible(const Expr& e, const Expr& var, const Expr& point, bool inf) {
    if (!inf && !is_number(point)) return false;
    for (const Expr& n : postorder(e)) {
        if (n.kind() == Kind::Symbol && n != var) return false;
        if (n.kind() == Kind::Constant) return false;
    }
    return true;
}

// An atom whose call arguments and radicands are already in together() form: the rational-function ring leaves it
// as it is, so coefficients agree term for term with the expression ring's (which never rewrites inside calls).
bool canonical_atom(const Expr& g) {
    for (const Expr& n : postorder(g)) {
        if (n.kind() == Kind::Call) {
            for (const Expr& a : as<CallNode>(n).args)
                if (together(a) != a) return false;
        } else if (n.kind() == Kind::Pow && !is_integer_number(as<PowNode>(n).exp)) {
            if (together(as<PowNode>(n).base) != as<PowNode>(n).base) return false;
        }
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

struct NoSplit {};  // the parameter-linear path does not apply: take the general one

// Runs `body(engine, roots)` (one root per expression of `es`, sharing their common subexpressions) with the
// cheapest ring that works, refining the exponent denominator when a fractional power needs it. `all` supplies the
// names that are taken. With `split` the generic expression ring is not tried (NoSplit instead).
template <class F>
Raw run_engine_many(const std::vector<Expr>& es, const Expr& all, const Expr& var, const Expr& point, bool inf,
                    long target_hint, F&& body, bool learn_atoms, bool split) {
    Context* ctx = var.ctx();
    Expr L = fresh_symbol(ctx, all, "logt");
    long den = 1;
    bool try_numeric = true;
    for (const Expr& e : es) try_numeric = try_numeric && numeric_eligible(e, var, point, inf);
    auto build = [](auto& E, const std::vector<Expr>& xs) {
        std::vector<decltype(E.build(xs[0]))> roots;
        for (const Expr& x : xs) roots.push_back(E.build(x));
        return roots;
    };
    bool try_rf = true;
    ExprSet learned;  // atoms met during RFRing attempts (cos(1) from sin(1 + t)), added to the next one
    int rf_rounds = 0;
    for (int attempt = 0; attempt < 12; ++attempt) {
        try {
            if (try_numeric) {
                try {
                    NumRing r(ctx);
                    Engine<NumRing> E(ctx, r, var, point, inf, den, target_hint * den);
                    Raw out = body(E, build(E, es));
                    out.den = den;
                    out.L = L;
                    out.canonical = split;
                    return out;
                } catch (NeedSymbolic&) {
                    try_numeric = false;
                }
            }
            if (try_rf) {
                try {
                    // Radicals of parameters (a^(7/2), also inside exp(...)) through the exact lift
                    // a = u^q as in together: the coefficients stay rational functions of u.
                    ExprMap<Expr> down;
                    std::vector<Expr> le;
                    for (const Expr& e : es) le.push_back(lift_symbol_radicals(e, down, var));
                    if (split && !down.empty()) throw NoSplit{};  // a = u^q must be the same in every part
                    Expr lp = !inf && point && !down.empty() ? lift_symbol_radicals(point, down, var) : point;
                    ExprSet atoms;
                    for (const Expr& x : le) poly_detail::collect_gens(x, poly_detail::Mode::Rational, atoms);
                    if (!inf) poly_detail::collect_gens(lp, poly_detail::Mode::Rational, atoms);
                    // Symbols and constants inside calls (a in exp(a*x)) become coefficients too.
                    auto leaves = [&](const Expr& x) {
                        for (const Expr& n : postorder(x))
                            if (n.kind() == Kind::Symbol || n.kind() == Kind::Constant) atoms.insert(n);
                    };
                    for (const Expr& x : le) leaves(x);
                    if (lp) leaves(lp);
                    atoms.erase(var);
                    for (const Expr& g : learned) atoms.insert(g);
                    RFRing r(ctx, L, atoms);
                    r.strict = !learned.empty();
                    Engine<RFRing> E(ctx, r, var, lp, inf, den, target_hint * den);
                    Raw out = body(E, build(E, le));
                    if (!down.empty()) {
                        for (Expr& c : out.coeffs) c = substitute(c, down);
                        if (out.pre) out.pre = substitute(out.pre, down);
                    }
                    out.den = den;
                    out.L = L;
                    out.canonical = true;
                    return out;
                } catch (NeedExprRing& need) {
                    size_t before = learned.size();
                    bool stable = true;
                    for (const Expr& g : need.missing) {
                        if (!canonical_atom(g)) stable = false;
                        learned.insert(g);
                    }
                    if (!stable) learned.clear(), before = 0;  // the ExprRing forms differ: keep the fallback
                    // Retry with the new atoms while that stays cheap; the restart repeats the engine run.
                    if (!learn_atoms || !stable || learned.size() == before || learned.size() > 24 || ++rf_rounds > 16) try_rf = false;
                    else { --attempt; continue; }
                }
            }
            if (split) throw NoSplit{};
            ExprRing r(ctx, L);
            Engine<ExprRing> E(ctx, r, var, point, inf, den, target_hint * den);
            Raw out = body(E, build(E, es));
            out.den = den;
            out.L = L;
            return out;
        } catch (NeedRamification& nr) {
            den = std::lcm(den, nr.den);
        }
    }
    throw UnsupportedDomainError("series: exponent denominators grew too large");
}

template <class F>
Raw run_engine(const Expr& e, const Expr& var, const Expr& point, bool inf, long target_hint, F&& body,
               bool learn_atoms = false) {
    return run_engine_many({e}, e, var, point, inf, target_hint,
                           [&](auto& E, auto roots) { return body(E, roots[0]); }, learn_atoms, false);
}

// ---------------------------------------------------------------- parameters that enter polynomially

// e = sum_m m h_m: the m are distinct monomials in parameters (symbols, or undefined functions such as c[3]) that
// occur only as polynomial factors, never under a denominator, a power of a sum or a function. An ansatz with
// hundreds of unknowns then needs a coefficient ring in the few remaining symbols only.
constexpr size_t kSplitParameters = 4;  // fewer parameters go through the common ring

class ParameterSplit {
public:
    ParameterSplit(const Expr& e, const Expr& var, const Expr& point) : ctx_(e.ctx()) {
        ExprSet gens;
        poly_detail::collect_gens(e, poly_detail::Mode::Rational, gens);
        for (const Expr& g : gens) {
            bool plain = g.kind() == Kind::Symbol ||
                         (g.kind() == Kind::Call && as<CallNode>(g).head->builtin == Builtin::None &&
                          !as<CallNode>(g).head->is_derivative());
            if (plain && !depends_on(g, var)) params_.insert(g);
        }
        if (params_.size() < kSplitParameters) return;
        // Not inside another atom (exp(a x), a^(1/2), f(a)) nor in the expansion point.
        for (const Expr& g : gens)
            for (const Expr& n : postorder(g))
                if (n != g) params_.erase(n);
        if (point)
            for (const Expr& n : postorder(point)) params_.erase(n);
        if (params_.size() < kSplitParameters) return;
        std::vector<Expr> nodes = postorder(e);
        for (const Expr& n : nodes) {
            if (params_.count(n)) continue;
            if (n.kind() == Kind::Pow) {
                if (!monomial(n)) demote(n);
            } else if (n.kind() == Kind::Mul) {
                // At most one factor may be a sum in the parameters: keep the one with the most of them.
                std::vector<std::pair<long, Expr>> sums;
                for (const Expr& f : as<MulNode>(n).factors)
                    if (!monomial(f))
                        if (long c = count(f)) sums.push_back({c, f});
                if (sums.size() < 2) continue;
                auto keep = std::max_element(sums.begin(), sums.end(),
                                             [](auto& a, auto& b) { return a.first < b.first; });
                for (auto it = sums.begin(); it != sums.end(); ++it)
                    if (it != keep) demote(it->second);
            }
        }
        dep_.clear();
        if (params_.size() < kSplitParameters) return;
        collect(e, ctx_->one(), ctx_->one());
        ok_ = parts_.size() >= kSplitParameters;
    }
    explicit operator bool() const { return ok_; }
    std::vector<std::pair<Expr, Expr>> parts() const {  // (monomial, cofactor)
        std::vector<std::pair<Expr, Expr>> out;
        for (const Expr& m : order_) out.push_back({m, add(ctx_, parts_.at(m))});
        return out;
    }

private:
    // a parameter or a positive integer power of one
    bool monomial(const Expr& f) const {
        if (params_.count(f)) return true;
        if (f.kind() != Kind::Pow) return false;
        auto& p = as<PowNode>(f);
        return params_.count(p.base) && is_integer_number(p.exp) && num_of(p.exp).is_positive_real();
    }
    long count(const Expr& e) const {
        long c = 0;
        for (const Expr& n : postorder(e)) c += params_.count(n);
        return c;
    }
    void demote(const Expr& e) {
        for (const Expr& n : postorder(e)) params_.erase(n);
    }
    bool depends(const Expr& e) {
        auto it = dep_.find(e);
        if (it != dep_.end()) return it->second;
        bool d = params_.count(e) > 0;
        if (!d && (e.kind() == Kind::Add || e.kind() == Kind::Mul || e.kind() == Kind::Pow))
            for (const Expr& k : children(e))
                if (depends(k)) { d = true; break; }
        dep_.emplace(e, d);
        return d;
    }
    // Adds m * h * e, where m is a monomial in the parameters and h is free of them.
    void collect(const Expr& e, const Expr& m, const Expr& h) {
        check_deadline();
        if (!depends(e)) return put(m, mul(h, e));
        if (monomial(e)) return put(mul(m, e), h);
        if (e.kind() == Kind::Add) {
            auto& a = as<AddNode>(e);
            if (!a.constant.is_zero()) put(m, scale(a.constant, h));
            for (size_t i = 0; i < a.terms.size(); ++i)
                collect(a.terms[i], m, a.coeffs[i].is_one() ? h : scale(a.coeffs[i], h));
            return;
        }
        if (e.kind() != Kind::Mul) throw NoSplit{};
        auto& p = as<MulNode>(e);
        std::vector<Expr> ms{m}, hs{number(ctx_, p.coeff), h};
        Expr sum;
        for (const Expr& f : p.factors) {
            if (!depends(f)) hs.push_back(f);
            else if (monomial(f)) ms.push_back(f);
            else if (sum) throw NoSplit{};
            else sum = f;
        }
        Expr mm = mul(ctx_, ms), hh = mul(ctx_, hs);
        if (sum) collect(sum, mm, hh);
        else put(mm, hh);
    }
    void put(const Expr& m, const Expr& h) {
        auto [it, fresh] = parts_.try_emplace(m);
        if (fresh) order_.push_back(m);
        it->second.push_back(h);
    }

    Context* ctx_;
    ExprSet params_;
    ExprMap<bool> dep_;
    ExprMap<std::vector<Expr>> parts_;
    std::vector<Expr> order_;
    bool ok_ = false;
};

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


}  // namespace

namespace series_detail {

// Singular closed values stay unevaluated (log(0), atan(I), tan(pi/2), Gamma(0), zeta(1)): false when a closed
// constant made of built-in functions has no finite enclosure and is not provably 0 (log 6 - log 2 - log 3 has no
// relative accuracy). Constants with parameters or user functions count as finite.
bool closed_constant_finite(const Expr& e) {
    if (e.kind() == Kind::Number || !free_symbols(e).empty()) return true;
    bool calls = false;
    for (const Expr& m : postorder(e)) {
        if (m.kind() == Kind::Call) {
            if (as<CallNode>(m).head->builtin == Builtin::None) return true;
            calls = true;
        }
        if (m.kind() == Kind::Pow && is_number(as<PowNode>(m).base) && num_of(as<PowNode>(m).base).is_zero()) return false;
    }
    if (!calls) return true;
    try {
        BallResult b = evaluate_arb(e, 15);
        auto bad = [](const std::string& v) { return v.find("nan") != std::string::npos || v.find("inf") != std::string::npos; };
        return !bad(b.real) && !bad(b.imag);
    } catch (const Error&) {
        std::optional<bool> z = constant_is_zero(e);
        return z && *z;
    }
}

std::optional<bool> constant_zero_decided(const Expr& e) {
    std::optional<bool> z = constant_is_zero(e);
    if (z) return z;
    // The ladder treats log(0) or tan(pi/2) as values (log(0) tanh(I pi) "= 0"): every closed built-in call must have a
    // finite enclosure first.
    for (const Expr& m : postorder(e)) {
        if (m.kind() != Kind::Call || as<CallNode>(m).head->builtin == Builtin::None || !free_symbols(m).empty()) continue;
        try {
            BallResult b = evaluate_arb(m, 15);
            auto bad = [](const std::string& v) { return v.find("nan") != std::string::npos || v.find("inf") != std::string::npos; };
            if (bad(b.real) || bad(b.imag)) return std::nullopt;
        } catch (const Error&) {
            return std::nullopt;
        }
    }
    // Constants that vanish through relations the canonical form does not know (cos(4) - 2 cos(2)^2 + 1,
    // sin(2)^2 + cos(2)^2 - 1): the Python ladder's verdicts, only proofs.
    try {
        zt::ZeroVerdict v = zt::zero_test(e, 3.0);
        if (v.value == zt::Tri::True) return true;
        if (v.value == zt::Tri::False) return false;
    } catch (const zt::Fallback&) {
    }
    return std::nullopt;
}

Expr fresh_symbol(Context* ctx, const Expr& e, const std::string& base) {
    std::vector<Expr> fs = free_symbols(e);
    for (int i = 0;; ++i) {
        std::string name = i == 0 ? base : base + std::to_string(i);
        bool taken = false;
        for (auto& s : fs) taken |= as<SymbolNode>(s).name == name;
        if (!taken) return symbol(ctx, name);
    }
}

void check_args(const Expr& e, const Expr& var, const Expr& point, bool inf) {
    check_same_context(e, var);
    if (var.kind() != Kind::Symbol) throw UnsupportedDomainError("series: the variable must be a symbol");
    if (!inf) {
        check_same_context(e, point);
        if (depends_on(point, var)) throw UnsupportedDomainError("series: the point must not depend on the variable");
    }
}

Leading leading_term(const Expr& e, const Expr& var, const Expr& point, bool inf) {
    struct Strict {
        bool prev = g_limit_strict;
        Strict() { g_limit_strict = true; }
        ~Strict() { g_limit_strict = prev; }
    } strict;
    Leading out;
    Raw raw = run_engine(e, var, point, inf, 4, [&](auto& E, auto* root) {
        Raw r;
        r.pre = root->pre;
        long v = root->valuation();
        r.lo = v;
        auto cv = root->at(v);
        E.r.finalizing = true;
        r.coeffs.push_back(E.r.to_expr(cv));
        return r;
    });
    out.den = raw.den;
    out.v = raw.lo;
    out.c = together(raw.coeffs[0]);
    out.pre = raw.pre;
    out.L = raw.L;
    return out;
}

}  // namespace series_detail

using namespace series_detail;

// ---------------------------------------------------------------- public API

// Orders from which numeric series use the FLINT fast path.
constexpr long kFastOrder = 0;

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
    return series_impl(e, var, point, at_infinity, order, true);
}

SeriesResult series_lazy(const Expr& e, const Expr& var, const Expr& point, bool at_infinity, const Num& order) {
    return series_impl(e, var, point, at_infinity, order, false);
}

SeriesResult series_impl(const Expr& e, const Expr& var, const Expr& point, bool at_infinity, const Num& order,
                         bool fast_path) {
    check_args(e, var, point, at_infinity);
    // Numeric expressions: FLINT's truncated series arithmetic.
    if (fast_path && !at_infinity && order.is_integer() && order.fits_si() && order.get_si() >= kFastOrder) {
        if (auto fast = fast_numeric_series(e, var, point, order.get_si() + 1)) return *fast;
    }
    long hint = floor_index(order, 1) + 1;
    long end = 0;
    if (fast_path) {
        try {
            if (ParameterSplit split{e, var, at_infinity ? Expr() : point}) {
                auto parts = split.parts();
                std::vector<Expr> hs;
                for (auto& p : parts) hs.push_back(p.second);
                Raw raw = run_engine_many(hs, e, var, point, at_infinity, hint, [&](auto& E, auto roots) -> Raw {
                    using T = typename std::decay_t<decltype(E)>::T;
                    using Ring = std::decay_t<decltype(E.r)>;
                    if constexpr (std::is_same_v<Ring, ExprRing>) {
                        throw NoSplit{};
                    } else {
                        end = floor_index(order, E.den) + 1;
                        Raw out;
                        out.lo = end;
                        for (auto* root : roots) {
                            if (!is_one(root->pre)) throw NoSplit{};
                            root->ensure(end);
                            out.lo = std::min(out.lo, root->lo);
                        }
                        E.r.finalizing = true;
                        for (long k = out.lo; k < end; ++k) {
                            std::vector<std::pair<Expr, T>> vals;
                            for (size_t i = 0; i < roots.size(); ++i) vals.push_back({parts[i].first, roots[i]->at(k)});
                            out.coeffs.push_back(E.r.combine(vals));
                        }
                        return out;
                    }
                }, true, true);
                return make_result(raw, var, point, at_infinity, end);
            }
        } catch (const NoSplit&) {
        } catch (const TimeBudgetExceeded&) {
            throw;
        } catch (const OperationAborted&) {
            throw;
        } catch (const Error&) {  // the general path gives the result or the error message
        }
    }
    Raw raw = run_engine(e, var, point, at_infinity, hint, [&](auto& E, auto* root) {
        end = floor_index(order, E.den) + 1;
        root->ensure(end);
        Raw out;
        out.pre = root->pre;
        out.lo = root->lo;
        std::vector<typename std::decay_t<decltype(E)>::T> vals;
        for (long k = root->lo; k < end; ++k) vals.push_back(root->at(k));
        E.r.finalizing = true;
        for (auto& v : vals) out.coeffs.push_back(E.r.to_expr(v));
        return out;
    }, true);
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
            E.r.finalizing = true;
            out.coeffs.push_back(E.r.to_expr(v));
            E.r.finalizing = false;
            if (!E.r.is_zero(v)) { ++found; last = k; }
        }
        out.coeffs.resize(last - out.lo + 1);
        end = last + 1;
        return out;
    });
    return make_result(raw, var, point, at_infinity, end);
}

}  // namespace wolfsymb
