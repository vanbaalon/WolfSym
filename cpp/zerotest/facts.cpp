// The sign / interval oracle (see facts.hpp): Assumptions.real, .interval, .ask, ._sign and simprules.holds in C++.
#include "zerotest/facts.hpp"

#include <flint/fmpq.h>

#include "expr/ops.hpp"
#include "poly/poly.hpp"

namespace wolfsymb::zt {

namespace {

// ------------------------------------------------------------------------------------------------ Python numbers

ExtQ nan_q() { ExtQ r; r.k = ExtQ::NaN; return r; }
ExtQ zero_q(bool is_int = false) { return ExtQ::fin(Num(0), is_int); }

// -1, 0, 1, or 2 when unordered (nan)
int cmp(const ExtQ& a, const ExtQ& b) {
    if (a.k == ExtQ::NaN || b.k == ExtQ::NaN) return 2;
    auto rank = [](const ExtQ& x) { return x.k == ExtQ::NInf ? -1 : x.k == ExtQ::PInf ? 1 : 0; };
    int ra = rank(a), rb = rank(b);
    if (ra != rb) return ra < rb ? -1 : 1;
    if (ra != 0) return 0;
    int c = fmpq_cmp(a.q.re(), b.q.re());
    return c < 0 ? -1 : c > 0 ? 1 : 0;
}
bool lt(const ExtQ& a, const ExtQ& b) { return cmp(a, b) == -1; }
bool gt(const ExtQ& a, const ExtQ& b) { return cmp(a, b) == 1; }
bool le(const ExtQ& a, const ExtQ& b) { int c = cmp(a, b); return c == -1 || c == 0; }
bool ge(const ExtQ& a, const ExtQ& b) { int c = cmp(a, b); return c == 1 || c == 0; }
bool eq(const ExtQ& a, const ExtQ& b) { return cmp(a, b) == 0; }
bool is0(const ExtQ& a) { return a.k == ExtQ::Fin && a.q.is_zero(); }

ExtQ q_add(const ExtQ& a, const ExtQ& b) {
    if (a.k == ExtQ::NaN || b.k == ExtQ::NaN) return nan_q();
    if (!a.finite() && !b.finite()) return a.k == b.k ? a : nan_q();
    if (!a.finite()) return a;
    if (!b.finite()) return b;
    return ExtQ::fin(a.q + b.q, a.pyint && b.pyint);
}

ExtQ q_mul(const ExtQ& a, const ExtQ& b) {
    if (a.k == ExtQ::NaN || b.k == ExtQ::NaN) return nan_q();
    if (!a.finite() || !b.finite()) {
        if (is0(a) || is0(b)) return nan_q();
        auto sgn = [](const ExtQ& x) {
            return x.k == ExtQ::PInf ? 1 : x.k == ExtQ::NInf ? -1 : fmpq_sgn(x.q.re());
        };
        return ExtQ::inf(sgn(a) * sgn(b) > 0);
    }
    return ExtQ::fin(a.q * b.q, a.pyint && b.pyint);
}

ExtQ q_pow(const ExtQ& a, long n) {
    if (a.k == ExtQ::NaN) return a;
    if (a.k == ExtQ::PInf) return a;
    if (a.k == ExtQ::NInf) return (n % 2) ? a : ExtQ::inf(true);
    return ExtQ::fin(a.q.pow_si(n), a.pyint);
}

bool excluded_has(const std::vector<Num>& ex, const ExtQ& v) {
    if (!v.finite()) return false;
    for (auto& x : ex)
        if (x == v.q) return true;
    return false;
}

// Python's math.ceil / math.floor of a Fraction (an int)
ExtQ q_ceil(const ExtQ& a) {
    fmpz_t t;
    fmpz_init(t);
    fmpz_cdiv_q(t, fmpq_numref(a.q.re()), fmpq_denref(a.q.re()));
    ExtQ r = ExtQ::fin(Num(t), true);
    fmpz_clear(t);
    return r;
}
ExtQ q_floor(const ExtQ& a) {
    fmpz_t t;
    fmpz_init(t);
    fmpz_fdiv_q(t, fmpq_numref(a.q.re()), fmpq_denref(a.q.re()));
    ExtQ r = ExtQ::fin(Num(t), true);
    fmpz_clear(t);
    return r;
}

// _rational(e): the Fraction of a real number node
bool rational_of(const Expr& e, Num& out) {
    if (!is_number(e) || !num_of(e).is_real()) return false;
    out = num_of(e);
    return true;
}

Context* ctx_of(const Expr& e) { return e.ctx(); }
Expr pred2(Builtin b, const Expr& x, const Expr& y) {
    Context* c = ctx_of(x);
    return call(c->builtin(b), {x, y}, c);
}
Expr not_of(const Expr& p) {
    Context* c = p.ctx();
    return call(c->builtin(Builtin::Not), {p}, c);
}
Expr truth(Context* c, bool v) {
    if (c == Context::default_context()) {   // the two nullary predicates, built once per thread
        thread_local Expr t = call(c->builtin(Builtin::True), {}, c), f = call(c->builtin(Builtin::False), {}, c);
        return v ? t : f;
    }
    return call(c->builtin(v ? Builtin::True : Builtin::False), {}, c);
}
bool contains(const std::vector<Expr>& xs, const Expr& x) {
    for (auto& y : xs)
        if (y == x) return true;
    return false;
}
// the head name of a symbol or call (Python's .name; anything else raises TypeError)
const std::string& name_of(const Expr& e) {
    if (e.kind() == Kind::Symbol) return as<SymbolNode>(e).name;
    if (e.kind() == Kind::Call) return head_name(e);
    throw Fallback(".name of an expression that is neither a symbol nor a call");
}

void conditions(const Expr& v, const Expr& T, std::vector<Expr>& out) {
    if (v == T) return;
    if (is_call_named(v, "and")) {
        for (auto& a : as<CallNode>(v).args) conditions(a, T, out);
        return;
    }
    out.push_back(v);
}

bool has_im(const Expr& e) {
    std::vector<Expr> stack{e};
    while (!stack.empty()) {
        Expr x = stack.back();
        stack.pop_back();
        if (is_call_named(x, "im")) return true;
        for (auto& a : pargs(x)) stack.push_back(a);
    }
    return false;
}
bool is_pi(const Expr& e) { return e.kind() == Kind::Constant && as<ConstantNode>(e).id == ConstantId::Pi; }
bool has_pi(const Expr& e) {
    std::vector<Expr> stack{e};
    while (!stack.empty()) {
        Expr x = stack.back();
        stack.pop_back();
        if (is_pi(x)) return true;
        for (auto& a : pargs(x)) stack.push_back(a);
    }
    return false;
}

}  // namespace

const char* sign_name(Sign s) {
    switch (s) {
        case Sign::Pos: return "pos";
        case Sign::Neg: return "neg";
        case Sign::NonNeg: return "nonneg";
        case Sign::NonPos: return "nonpos";
        case Sign::Zero: return "zero";
        default: return nullptr;
    }
}

// ------------------------------------------------------------------------------------------------ facts

Fact Facts::declared(const Expr& s) {
    uint32_t bits = as<SymbolNode>(s).assumptions;
    Fact f;
    f.real = bits & 1;
    f.integer = bits & 32;
    f.lo = (bits & (2 | 8)) ? zero_q() : ExtQ::inf(false);
    f.hi = (bits & 4) ? zero_q() : ExtQ::inf(true);
    f.lo_closed = (bits & 8) && !(bits & 2);
    f.hi_closed = false;
    if (bits & 16) f.excluded.push_back(Num(0));
    return f;
}

Fact Facts::fact(const Expr& s) const {
    auto it = table.find(s);
    return it != table.end() ? it->second : declared(s);
}

bool Facts::real(const Expr& e) const {
    Num q;
    if (rational_of(e, q)) return true;
    switch (e.kind()) {
        case Kind::Symbol: return fact(e).real;
        case Kind::Constant: return true;
        case Kind::Add:
        case Kind::Mul:
            for (auto& a : pargs(e))
                if (!real(a)) return false;
            return true;
        case Kind::Pow: {
            const Expr& b = as<PowNode>(e).base;
            const Expr& n = as<PowNode>(e).exp;
            if (!real(b)) return false;
            Num nq;
            if (rational_of(n, nq) && nq.is_integer()) return true;
            return ask(pred2(Builtin::Lt, integer(b.ctx(), 0), b)) == Tri::True;
        }
        case Kind::Call: {
            const std::string& n = head_name(e);
            auto& args = as<CallNode>(e).args;
            if (n == "re" || n == "im" || n == "abs") return true;
            if (n == "exp" || n == "sin" || n == "cos" || n == "sinh" || n == "cosh" || n == "conjugate") {
                for (auto& a : args)
                    if (!real(a)) return false;
                return true;
            }
            if (n == "log") {
                if (args.empty()) throw Fallback("log()");
                return ask(pred2(Builtin::Lt, integer(e.ctx(), 0), args[0])) == Tri::True;
            }
            return false;
        }
        default:
            return false;
    }
}

std::optional<Interval> Facts::interval(const Expr& e) const {
    Num q;
    if (rational_of(e, q)) return Interval{ExtQ::fin(q), ExtQ::fin(q), true, true};
    switch (e.kind()) {
        case Kind::Symbol: {
            Fact f = fact(e);
            ExtQ lo = f.lo, hi = f.hi;
            bool lc = f.lo_closed && !excluded_has(f.excluded, lo);
            bool hc = f.hi_closed && !excluded_has(f.excluded, hi);
            if (f.integer) {
                if (lo.finite()) {
                    ExtQ c = q_ceil(lo);
                    bool bump = eq(lo, c) && !lc;
                    lo = bump ? q_add(c, ExtQ::fin(Num(1), true)) : c;
                    while (excluded_has(f.excluded, lo)) lo = q_add(lo, ExtQ::fin(Num(1), true));
                    lc = true;
                }
                if (hi.finite()) {
                    ExtQ c = q_floor(hi);
                    bool bump = eq(hi, c) && !hc;
                    hi = bump ? q_add(c, ExtQ::fin(Num(-1), true)) : c;
                    while (excluded_has(f.excluded, hi)) hi = q_add(hi, ExtQ::fin(Num(-1), true));
                    hc = true;
                }
            }
            if (!f.real) return std::nullopt;
            return Interval{lo, hi, lc, hc};
        }
        case Kind::Add: {
            std::vector<Interval> ranges;
            for (auto& a : pargs(e)) {
                auto r = interval(a);
                if (!r) return std::nullopt;
                ranges.push_back(*r);
            }
            Interval out{ExtQ::fin(Num(0), true), ExtQ::fin(Num(0), true), true, true};
            for (auto& r : ranges) {
                out.lo = q_add(out.lo, r.lo);
                out.hi = q_add(out.hi, r.hi);
                out.lc = out.lc && r.lc;
                out.hc = out.hc && r.hc;
            }
            return out;
        }
        case Kind::Mul: {
            Interval result{ExtQ::fin(Num(1)), ExtQ::fin(Num(1)), true, true};
            auto has_zero = [](const Interval& v) {
                ExtQ z = zero_q();
                return (lt(v.lo, z) && lt(z, v.hi)) || (eq(v.lo, z) && v.lc) || (eq(v.hi, z) && v.hc);
            };
            for (auto& a : pargs(e)) {
                auto r = interval(a);
                if (!r) return std::nullopt;
                ExtQ vals[4] = {q_mul(result.lo, r->lo), q_mul(result.lo, r->hi), q_mul(result.hi, r->lo),
                                q_mul(result.hi, r->hi)};
                bool closed[4] = {result.lc && r->lc, result.lc && r->hc, result.hc && r->lc, result.hc && r->hc};
                for (auto& v : vals)
                    if (v.k == ExtQ::NaN) v = zero_q();
                ExtQ low = vals[0], high = vals[0];
                for (int i = 1; i < 4; ++i) {
                    if (lt(vals[i], low)) low = vals[i];
                    if (gt(vals[i], high)) high = vals[i];
                }
                bool zero_closed = has_zero(result) || has_zero(*r);
                bool lc = false, hc = false;
                if (is0(low)) lc = zero_closed;
                else
                    for (int i = 0; i < 4; ++i) lc = lc || (eq(vals[i], low) && closed[i]);
                if (is0(high)) hc = zero_closed;
                else
                    for (int i = 0; i < 4; ++i) hc = hc || (eq(vals[i], high) && closed[i]);
                result = Interval{low, high, lc && low.finite(), hc && high.finite()};
            }
            return result;
        }
        case Kind::Pow: {
            const Expr& base = as<PowNode>(e).base;
            const Expr& ex = as<PowNode>(e).exp;
            Num qq;
            bool has_q = rational_of(ex, qq);
            auto r = interval(base);
            if (has_q && qq.is_integer() && r) {
                if (!qq.fits_si()) return std::nullopt;
                long n = qq.get_si();
                if (n >= -128 && n < 0) {
                    auto p = interval(pow(base, integer(base.ctx(), -n)));
                    ExtQ z = zero_q();
                    if (p && (gt(p->lo, z) || (eq(p->lo, z) && !p->lc) || lt(p->hi, z) || (eq(p->hi, z) && !p->hc))) {
                        ExtQ lo = eq(p->hi, z) ? ExtQ::inf(false)
                                  : !p->hi.finite() ? zero_q()
                                                    : ExtQ::fin(Num(1) / p->hi.q);
                        ExtQ hi = eq(p->lo, z) ? ExtQ::inf(true)
                                  : !p->lo.finite() ? zero_q()
                                                    : ExtQ::fin(Num(1) / p->lo.q);
                        return Interval{lo, hi, p->hc && p->hi.finite(), p->lc && p->lo.finite()};
                    }
                }
                if (n > 0 && n <= 128) {
                    ExtQ z = zero_q();
                    if (n % 2) return Interval{q_pow(r->lo, n), q_pow(r->hi, n), r->lc, r->hc};
                    if (ge(r->lo, z)) return Interval{q_pow(r->lo, n), q_pow(r->hi, n), r->lc, r->hc};
                    if (le(r->hi, z)) return Interval{q_pow(r->hi, n), q_pow(r->lo, n), r->hc, r->lc};
                    ExtQ a = q_pow(r->lo, n), b = q_pow(r->hi, n);
                    return Interval{zero_q(), gt(b, a) ? b : a, true, r->lc || r->hc};
                }
            }
            return std::nullopt;
        }
        case Kind::Call: {
            const std::string& n = head_name(e);
            if (n == "abs") return Interval{zero_q(), ExtQ::inf(true), true, false};
            if (n == "exp") {
                auto& args = as<CallNode>(e).args;
                if (args.empty()) throw Fallback("exp()");
                if (real(args[0])) return Interval{zero_q(), ExtQ::inf(true), false, false};
            }
            return std::nullopt;
        }
        default:
            return std::nullopt;
    }
}

// ------------------------------------------------------------------------------------------------ ask

Tri Facts::ask(const Expr& predicate) const {
    Context* c = predicate.ctx();
    if (!is_call_named(predicate, "and")) {     // the common case: one condition
        if (predicate == truth(c, true)) return Tri::True;
        return ask_one(predicate);
    }
    std::vector<Expr> ps;
    conditions(predicate, truth(c, true), ps);
    if (ps.empty()) return Tri::True;
    if (ps.size() > 1) {
        std::vector<Tri> answers;
        for (auto& p : ps) answers.push_back(ask(p));
        bool all_true = true;
        for (Tri a : answers) {
            if (a == Tri::False) return Tri::False;
            all_true = all_true && a == Tri::True;
        }
        return all_true ? Tri::True : Tri::None;
    }
    return ask_one(ps[0]);
}

Tri Facts::ask_one(const Expr& p) const {
    Context* c = p.ctx();
    if (p == truth(c, false)) return Tri::False;
    if (contains(predicates, p)) return Tri::True;
    if (!predicates.empty() && contains(predicates, not_of(p))) return Tri::False;
    if (!is_call(p)) return Tri::None;
    const std::string& h = head_name(p);
    auto& a = as<CallNode>(p).args;
    if (h == "not") {
        if (a.empty()) throw Fallback("not()");
        Tri v = ask(a[0]);
        return v == Tri::None ? Tri::None : (v == Tri::True ? Tri::False : Tri::True);
    }
    if (h == "or") {
        std::vector<Tri> vs;
        for (auto& x : a) vs.push_back(ask(x));
        bool all_false = true;
        for (Tri v : vs) {
            if (v == Tri::True) return Tri::True;
            all_false = all_false && v == Tri::False;
        }
        return all_false ? Tri::False : Tri::None;
    }
    if (h == "element") {
        if (a.size() < 2) throw Fallback("element arity");
        const std::string& dom = name_of(a[1]);
        if (dom == "complexes") return Tri::True;
        if (dom == "reals" && real(a[0])) return Tri::True;
        Num q;
        if ((dom == "reals" || dom == "integers") && is_number(a[0]) && !rational_of(a[0], q)) return Tri::False;
        if (dom == "integers") {
            if (rational_of(a[0], q)) return q.is_integer() ? Tri::True : Tri::False;
            if (a[0].kind() == Kind::Symbol && fact(a[0]).integer) return Tri::True;
        }
    }
    if (h != "lt" && h != "le" && h != "eq" && h != "ne") return Tri::None;
    if (a.size() < 2) throw Fallback("comparison arity");
    Expr delta;   // expand(a[0] - a[1]), computed when first needed (a pure function)
    auto get_delta = [&]() -> const Expr& {
        if (!delta) delta = expand(sub(a[0], a[1]));
        return delta;
    };
    for (auto& known : predicates) {
        if (!is_call(known)) continue;
        const std::string& kn = head_name(known);
        if (kn != "lt" && kn != "le") continue;
        auto& ka = as<CallNode>(known).args;
        Expr difference = expand(sub(ka[0], ka[1]));
        bool same = get_delta() == difference, opposite = delta == expand(neg(difference));
        if (same && h == "le") return Tri::True;
        if (kn == "lt") {
            if (same && h == "lt") return Tri::True;
            if (opposite && (h == "lt" || h == "le")) return Tri::False;
            if ((same || opposite) && (h == "eq" || h == "ne")) return h == "ne" ? Tri::True : Tri::False;
        }
    }
    if (h == "eq" || h == "ne") {
        const Expr* pairs[2][2] = {{&a[0], &a[1]}, {&a[1], &a[0]}};
        for (auto& pr : pairs) {
            const Expr& s = *pr[0];
            Num q;
            if (s.kind() == Kind::Symbol && rational_of(*pr[1], q)) {
                Fact f = fact(s);
                for (auto& x : f.excluded)
                    if (x == q) return h == "ne" ? Tri::True : Tri::False;
            }
        }
    }
    std::optional<Interval> r = interval(sub(a[0], a[1]));
    if ((!r || (h != "eq" && h != "ne" && lt(r->lo, zero_q()) && lt(zero_q(), r->hi))) && get_delta().kind() == Kind::Add &&
        (!r || (h != "eq" && h != "ne" && lt(r->lo, zero_q()) && lt(zero_q(), r->hi)))) {
        Sign s = sign(delta, 0);
        if (s != Sign::None) {
            switch (s) {
                case Sign::Pos: r = Interval{zero_q(), ExtQ::inf(true), false, false}; break;
                case Sign::Neg: r = Interval{ExtQ::inf(false), zero_q(), false, false}; break;
                case Sign::NonNeg: r = Interval{zero_q(), ExtQ::inf(true), true, false}; break;
                case Sign::NonPos: r = Interval{ExtQ::inf(false), zero_q(), false, true}; break;
                default: r = Interval{zero_q(), zero_q(), true, true}; break;
            }
        }
    }
    if (!r) return Tri::None;
    const ExtQ& lo = r->lo;
    const ExtQ& hi = r->hi;
    ExtQ z = zero_q();
    if (h == "lt") {
        if (lt(hi, z) || (eq(hi, z) && !r->hc)) return Tri::True;
        return ge(lo, z) ? Tri::False : Tri::None;
    }
    if (h == "le") {
        if (le(hi, z)) return Tri::True;
        return (gt(lo, z) || (eq(lo, z) && !r->lc)) ? Tri::False : Tri::None;
    }
    Tri zero = Tri::None;
    if (eq(lo, hi) && eq(hi, z)) zero = Tri::True;
    else if (gt(lo, z) || lt(hi, z) || (eq(lo, z) && !r->lc) || (eq(hi, z) && !r->hc)) zero = Tri::False;
    if (h == "eq" || zero == Tri::None) return zero;
    return zero == Tri::True ? Tri::False : Tri::True;
}

// ------------------------------------------------------------------------------------------------ sign

namespace {

Sign sign_mul(Sign a, Sign b) {
    auto key = [](Sign x, Sign y, Sign p, Sign q) { return (x == p && y == q) || (x == q && y == p); };
    using S = Sign;
    if (key(a, b, S::Pos, S::Pos)) return S::Pos;
    if (key(a, b, S::Pos, S::Neg)) return S::Neg;
    if (key(a, b, S::Neg, S::Neg)) return S::Pos;
    if (key(a, b, S::Pos, S::NonNeg)) return S::NonNeg;
    if (key(a, b, S::Pos, S::NonPos)) return S::NonPos;
    if (key(a, b, S::Neg, S::NonNeg)) return S::NonPos;
    if (key(a, b, S::Neg, S::NonPos)) return S::NonNeg;
    if (key(a, b, S::NonNeg, S::NonNeg)) return S::NonNeg;
    if (key(a, b, S::NonNeg, S::NonPos)) return S::NonPos;
    if (key(a, b, S::NonPos, S::NonPos)) return S::NonNeg;
    return S::None;
}

}  // namespace

Sign Facts::sign(const Expr& e, int depth) const {
    if (auto r = interval(e)) {
        ExtQ z = zero_q();
        if (eq(r->lo, r->hi) && eq(r->hi, z)) return Sign::Zero;
        if (gt(r->lo, z) || (eq(r->lo, z) && !r->lc)) return Sign::Pos;
        if (lt(r->hi, z) || (eq(r->hi, z) && !r->hc)) return Sign::Neg;
        if (eq(r->lo, z)) return Sign::NonNeg;
        if (eq(r->hi, z)) return Sign::NonPos;
    }
    for (auto& known : predicates) {
        if (!is_call(known)) continue;
        const std::string& kn = head_name(known);
        if (kn != "lt" && kn != "le") continue;
        auto& ka = as<CallNode>(known).args;
        Expr difference = expand(sub(ka[1], ka[0]));
        if (e == difference) return kn == "lt" ? Sign::Pos : Sign::NonNeg;
        if (e == expand(neg(difference))) return kn == "lt" ? Sign::Neg : Sign::NonPos;
    }
    if (depth > 3) return Sign::None;
    switch (e.kind()) {
        case Kind::Mul: {
            Sign out = Sign::Pos;
            for (auto& f : pargs(e)) {
                Sign s = sign(f, depth + 1);
                if (s == Sign::None) return Sign::None;
                if (s == Sign::Zero) return Sign::Zero;
                out = sign_mul(out, s);
            }
            return out;
        }
        case Kind::Pow: {
            Num q;
            if (rational_of(as<PowNode>(e).exp, q) && q.is_integer()) {
                Sign s = sign(as<PowNode>(e).base, depth + 1);
                int qs = fmpq_sgn(q.re());
                if (s == Sign::Pos || s == Sign::Zero || s == Sign::None)
                    return (qs > 0 || s == Sign::Pos) ? s : Sign::None;
                bool even = fmpz_is_even(fmpq_numref(q.re()));
                if (even) return s == Sign::Neg ? Sign::Pos : Sign::NonNeg;
                if (qs < 0 && (s == Sign::NonNeg || s == Sign::NonPos)) return Sign::None;
                return s;
            }
            return Sign::None;
        }
        case Kind::Add: {
            std::vector<Sign> signs;
            for (auto& t : pargs(e)) signs.push_back(sign(t, depth + 1));
            bool nonneg = true, nonpos = true, pos = false, negv = false;
            for (Sign s : signs) {
                nonneg = nonneg && (s == Sign::Pos || s == Sign::NonNeg || s == Sign::Zero);
                nonpos = nonpos && (s == Sign::Neg || s == Sign::NonPos || s == Sign::Zero);
                pos = pos || s == Sign::Pos;
                negv = negv || s == Sign::Neg;
            }
            if (nonneg) return pos ? Sign::Pos : Sign::NonNeg;
            if (nonpos) return negv ? Sign::Neg : Sign::NonPos;
            if (depth <= 2) {
                std::vector<Expr> syms = free_symbols(e);
                ExprSet uniq(syms.begin(), syms.end());
                bool all_real = uniq.size() >= 2;
                if (all_real)
                    for (auto& x : uniq)
                        if (!real(x)) { all_real = false; break; }
                if (all_real) {
                    Expr t = together(e);
                    if (t.kind() == Kind::Mul || (t.kind() == Kind::Pow && t != e)) return sign(t, depth + 1);
                    Expr f = factor(t, false);
                    if (f != t && (f.kind() == Kind::Mul || f.kind() == Kind::Pow)) return sign(f, depth + 1);
                }
            }
            return Sign::None;
        }
        default:
            return Sign::None;
    }
}

// ------------------------------------------------------------------------------------------------ holds

namespace {

const fmpq* pi_lo() {
    static fmpq_t v;
    static bool init = [] {
        fmpq_init(v);
        fmpz_set_str(fmpq_numref(v), "314159265358979", 10);
        fmpz_set_str(fmpq_denref(v), "100000000000000", 10);
        fmpq_canonicalise(v);
        return true;
    }();
    (void)init;
    return v;
}
const fmpq* pi_hi() {
    static fmpq_t v;
    static bool init = [] {
        fmpq_init(v);
        fmpz_set_str(fmpq_numref(v), "314159265358980", 10);
        fmpz_set_str(fmpq_denref(v), "100000000000000", 10);
        fmpq_canonicalise(v);
        return true;
    }();
    (void)init;
    return v;
}

}  // namespace

Expr Facts::imag_part(const Expr& e0) const {
    Expr e = expand(e0);
    Context* c = e.ctx();
    Expr I = imaginary_unit(c);
    std::vector<Expr> total;
    std::vector<Expr> terms = e.kind() == Kind::Add ? pargs(e) : std::vector<Expr>{e};
    for (auto& t : terms) {
        if (real(t)) continue;
        if (t.kind() == Kind::Mul) {
            auto targs = pargs(t);
            if (contains(targs, I)) {
                std::vector<Expr> rest;
                for (auto& x : targs)
                    if (x != I) rest.push_back(x);
                Expr r = rest.empty() ? integer(c, 1) : mul(c, rest);
                if (real(r)) {
                    total.push_back(r);
                    continue;
                }
            }
        }
        return Expr();
    }
    return total.empty() ? integer(c, 0) : add(c, total);
}

Expr Facts::eliminate_im(const Expr& e) const {
    if (is_call_named(e, "im")) {
        auto& args = as<CallNode>(e).args;
        if (args.empty()) throw Fallback("im()");
        return imag_part(args[0]);
    }
    auto kids = pargs(e);
    if (kids.empty() || !has_im(e)) return e;
    std::vector<Expr> out;
    bool missing = false;
    for (auto& a : kids) {
        Expr x = eliminate_im(a);
        if (!x) missing = true;
        out.push_back(x);
    }
    if (missing) return Expr();
    return from_args(e, out);
}

std::optional<Interval> Facts::difference_interval(const Expr& d) const {
    Expr c0;
    Num c1(0);
    if (has_pi(d)) {
        Expr x = expand(d);
        std::vector<Expr> rest;
        std::vector<Expr> terms = x.kind() == Kind::Add ? pargs(x) : std::vector<Expr>{x};
        for (auto& t : terms) {
            if (is_pi(t)) {
                c1 = c1 + Num(1);
            } else if (t.kind() == Kind::Mul && [&] { for (auto& a : pargs(t)) if (is_pi(a)) return true; return false; }()) {
                auto targs = pargs(t);
                std::vector<Expr> others;
                for (auto& a : targs)
                    if (!is_pi(a)) others.push_back(a);
                Num q;
                if (targs.size() - others.size() != 1 || others.size() != 1 || !rational_of(others[0], q))
                    return std::nullopt;
                c1 = c1 + q;
            } else if (has_pi(t)) {
                return std::nullopt;
            } else {
                rest.push_back(t);
            }
        }
        c0 = rest.empty() ? integer(x.ctx(), 0) : add(rest[0].ctx(), rest);
    } else {
        c0 = d;
    }
    auto r = interval(c0);
    if (!r) return std::nullopt;
    if (c1.is_zero()) return r;
    fmpq_t zero;
    fmpq_init(zero);
    Num lo(pi_lo(), zero), hi(pi_hi(), zero);
    fmpq_clear(zero);
    Num a = c1 * lo, b = c1 * hi;
    if (fmpq_cmp(b.re(), a.re()) < 0) std::swap(a, b);
    return Interval{q_add(r->lo, ExtQ::fin(a)), q_add(r->hi, ExtQ::fin(b)), false, false};
}

bool Facts::compare(bool strict, const Expr& a, const Expr& b) const {
    Builtin op = strict ? Builtin::Lt : Builtin::Le;
    if (ask(pred2(op, a, b)) == Tri::True) return true;
    Expr d = sub(a, b);
    if (has_im(d)) {
        d = eliminate_im(d);
        if (!d) return false;
        if (ask(pred2(op, d, integer(d.ctx(), 0))) == Tri::True) return true;
    }
    auto r = difference_interval(d);
    if (!r) return false;
    ExtQ z = zero_q();
    if (strict) return lt(r->hi, z) || (eq(r->hi, z) && !r->hc);
    return le(r->hi, z);
}

bool Facts::holds(const Expr& pred) const {
    Context* c = pred.ctx();
    if (pred == truth(c, true)) return true;
    if (!is_call(pred)) return false;
    const std::string& h = head_name(pred);
    auto& a = as<CallNode>(pred).args;
    if (h == "and") {
        for (auto& p : a)
            if (!holds(p)) return false;
        return true;
    }
    if (h == "or") {
        for (auto& p : a)
            if (holds(p)) return true;
        return false;
    }
    if ((h == "lt" || h == "le") && a.size() == 2) return compare(h == "lt", a[0], a[1]);
    if (h == "element") return ask(pred) == Tri::True;
    if (h == "eq" || h == "ne") {
        if (ask(pred) == Tri::True) return true;
        if (h == "ne") {
            if (a.size() < 2) throw Fallback("ne arity");
            return compare(true, a[0], a[1]) || compare(true, a[1], a[0]);
        }
        return false;
    }
    return ask(pred) == Tri::True;
}

}  // namespace wolfsymb::zt
