// L0 constructors (PLAN-V4 §3.2, docs_external/semantics.md §4). Every builder returns
// an interned node in L0 normal form; the rules are cheap, terminating and
// idempotent. Nothing here expands products or evaluates functions beyond
// trivial exact values.
#include <algorithm>

#include <flint/fmpz_factor.h>

#include "expr/expr.hpp"
#include "polylog/rules.hpp"

namespace wolfsymb {

namespace {

Expr raw_pow(const Expr& b, const Expr& e) {
    return b.ctx()->intern(std::make_unique<PowNode>(b, e));
}

Expr raw_mul(Context* ctx, Num c, std::vector<Expr> f) {
    return ctx->intern(std::make_unique<MulNode>(std::move(c), std::move(f)));
}

Expr raw_call(Context* ctx, const Head* h, std::vector<Expr> args) {
    return ctx->intern(std::make_unique<CallNode>(h, std::move(args)));
}

// Protected names: FacetIR reserves I and pi (v3 spec §5) and inf (infinity,
// as in 0..inf); EulerGamma is WolfSymb's constant gamma_E.
bool is_reserved_symbol_name(const std::string& n) {
    return n == "I" || n == "pi" || n == "inf" || n == "EulerGamma";
}

// floor of a rational, and the remainder in [0, 1).
void split_rational(const fmpq_t r, fmpz_t fl, fmpq_t frac) {
    fmpz_fdiv_q(fl, fmpq_numref(r), fmpq_denref(r));
    fmpq_t t;
    fmpq_init(t);
    fmpq_set_fmpz(t, fl);
    fmpq_sub(frac, r, t);
    fmpq_clear(t);
}

// Canonical form of N^r for an integer N >= 1 and a rational r: an exact
// coefficient times primes raised to exponents in (0, 1). Multiplies the
// coefficient into `coeff` and appends prime-power factors to `factors`.
void radical_part(Context* ctx, const fmpz_t N, const fmpq_t r, Num& coeff, std::vector<Expr>& factors) {
    if (fmpz_is_one(N)) return;
    fmpz_t fl;
    fmpq_t frac, t;
    fmpz_init(fl);
    fmpq_init(frac);
    fmpq_init(t);
    if (fmpz_bits(N) > 128) {
        // Too large to factor cheaply: keep N unsplit (documented limitation).
        split_rational(r, fl, frac);
        coeff = coeff * Num(N).pow(fl);
        if (!fmpq_is_zero(frac)) {
            Num fr(frac, Num(0).im());
            factors.push_back(raw_pow(number(ctx, Num(N)), number(ctx, fr)));
        }
    } else {
        fmpz_factor_t fac;
        fmpz_factor_init(fac);
        fmpz_factor(fac, N);
        for (slong i = 0; i < fac->num; ++i) {
            fmpq_set_si(t, (slong)fac->exp[i], 1);
            fmpq_mul(t, t, r);
            split_rational(t, fl, frac);
            Num p(fac->p + i);
            coeff = coeff * p.pow(fl);
            if (!fmpq_is_zero(frac)) {
                Num fr(frac, Num(0).im());
                factors.push_back(raw_pow(number(ctx, p), number(ctx, fr)));
            }
        }
        fmpz_factor_clear(fac);
    }
    fmpz_clear(fl);
    fmpq_clear(frac);
    fmpq_clear(t);
}

// b^r for a nonzero rational b and a non-integer rational r. A negative base
// splits as (-1)^r |b|^r (principal branch, arg b = pi), and (-1)^r is reduced
// to r in (-1, 1]: (-1)^(1/2) = I, (-1)^(3/2) = -I.
Expr radical(Context* ctx, const Num& b, const Num& r) {
    Num coeff(1);
    std::vector<Expr> factors;
    fmpq_t mr, s, t;
    fmpq_init(mr);
    fmpq_init(s);
    fmpq_init(t);
    if (b.is_negative_real()) {
        // s = r - 2 floor((r + 1)/2) lies in [-1, 1); move -1 to 1.
        fmpz_t fl;
        fmpz_init(fl);
        fmpq_add_si(t, r.re(), 1);
        fmpq_div_2exp(t, t, 1);
        fmpz_fdiv_q(fl, fmpq_numref(t), fmpq_denref(t));
        fmpz_mul_si(fl, fl, 2);
        fmpq_sub_fmpz(s, r.re(), fl);
        if (fmpq_equal_si(s, -1)) fmpq_set_si(s, 1, 1);
        fmpz_clear(fl);
        if (fmpq_equal_si(s, 1)) coeff = -coeff;
        else if (fmpz_equal_si(fmpq_denref(s), 2)) coeff = coeff * (fmpq_sgn(s) > 0 ? Num::imaginary_unit() : -Num::imaginary_unit());
        else if (!fmpq_is_zero(s)) factors.push_back(raw_pow(ctx->minus_one(), number(ctx, Num(s, Num(0).im()))));
    }
    fmpq_neg(mr, r.re());
    fmpz_t absnum;
    fmpz_init(absnum);
    fmpz_abs(absnum, fmpq_numref(b.re()));
    radical_part(ctx, absnum, r.re(), coeff, factors);
    radical_part(ctx, fmpq_denref(b.re()), mr, coeff, factors);
    fmpz_clear(absnum);
    fmpq_clear(mr);
    fmpq_clear(s);
    fmpq_clear(t);
    std::sort(factors.begin(), factors.end(),
              [](const Expr& x, const Expr& y) { return compare_factors(x, y) < 0; });
    if (factors.empty()) return number(ctx, coeff);
    if (factors.size() == 1 && coeff.is_one()) return factors[0];
    return raw_mul(ctx, coeff, std::move(factors));
}

bool rational_in_half_open_unit(const Expr& a) {  // a in (-1, 1]
    if (!is_number(a) || !num_of(a).is_real()) return false;
    const fmpq* q = num_of(a).re();
    return fmpq_cmp_si(q, -1) > 0 && fmpq_cmp_si(q, 1) <= 0;
}

}  // namespace

// ---------------------------------------------------------------- atoms

Expr number(Context* ctx, Num v) { return ctx->intern(std::make_unique<NumberNode>(std::move(v))); }
Expr integer(Context* ctx, long v) { return number(ctx, Num(v)); }
Expr imaginary_unit(Context* ctx) { return number(ctx, Num::imaginary_unit()); }
// The constant e is represented as exp(1) (FacetIR has no `E` constant). A
// ConstantNode E exists only as the internal base key under which Mul combines
// exponentials: exp(a)*exp(b) -> E^(a+b) -> exp(a+b). It never leaves the builders.
static Expr e_base(Context* ctx) { return ctx->intern(std::make_unique<ConstantNode>(ConstantId::E)); }

Expr constant(Context* ctx, ConstantId id) {
    if (id == ConstantId::E) return call(ctx->builtin(Builtin::Exp), {ctx->one()}, ctx);
    return ctx->intern(std::make_unique<ConstantNode>(id));
}

bool valid_identifier(const std::string& name) {
    bool ok = !name.empty() && std::isalpha((unsigned char)name[0]);
    for (char c : name) ok = ok && std::isalnum((unsigned char)c);
    return ok;
}

Expr symbol(Context* ctx, const std::string& name, uint32_t assumptions) {
    if (!valid_identifier(name))
        throw DeclarationConflictError("invalid symbol name '" + name +
                                       "': use letters and digits, starting with a letter "
                                       "('_' marks an index in FacetIR)");
    if (is_reserved_symbol_name(name))
        throw DeclarationConflictError("'" + name + "' is reserved for a built-in constant");
    return ctx->intern(std::make_unique<SymbolNode>(name, normalize_assumptions(assumptions)));
}

// ---------------------------------------------------------------- helpers

bool is_integer_number(const Expr& e) { return is_number(e) && num_of(e).is_integer(); }
bool is_zero(const Expr& e) { return is_number(e) && num_of(e).is_zero(); }
bool is_one(const Expr& e) { return is_number(e) && num_of(e).is_one(); }

std::pair<Expr, Expr> split_power(const Expr& f) {
    if (f.kind() == Kind::Pow) {
        auto& p = as<PowNode>(f);
        return {p.base, p.exp};
    }
    if (f.kind() == Kind::Call && as<CallNode>(f).head->builtin == Builtin::Exp)
        return {e_base(f.ctx()), as<CallNode>(f).args[0]};
    return {f, f.ctx()->one()};
}

std::pair<Num, Expr> split_coeff(const Expr& t) {
    if (t.kind() == Kind::Mul) {
        auto& m = as<MulNode>(t);
        if (!m.coeff.is_one()) {
            if (m.factors.size() == 1) return {m.coeff, m.factors[0]};
            return {m.coeff, raw_mul(t.ctx(), Num(1), m.factors)};
        }
    }
    return {Num(1), t};
}

Expr scale(const Num& c, const Expr& e) {
    Context* ctx = e.ctx();
    if (c.is_zero()) return ctx->zero();
    if (c.is_one()) return e;
    switch (e.kind()) {
        case Kind::Number:
            return number(ctx, c * num_of(e));
        case Kind::Mul: {
            auto& m = as<MulNode>(e);
            Num nc = c * m.coeff;
            if (nc.is_one() && m.factors.size() == 1) return m.factors[0];
            return raw_mul(ctx, std::move(nc), m.factors);
        }
        default:
            return raw_mul(ctx, c, {e});
    }
}

// ---------------------------------------------------------------- Add

Expr add(Context* ctx, const std::vector<Expr>& args) {
    Num constant(0);
    ExprMap<size_t> index;
    std::vector<Expr> rests;
    std::vector<Num> coefs;
    auto push = [&](const Num& c, const Expr& rest) {
        auto it = index.find(rest);
        if (it == index.end()) {
            index.emplace(rest, rests.size());
            rests.push_back(rest);
            coefs.push_back(c);
        } else {
            coefs[it->second] += c;
        }
    };
    for (const Expr& a : args) {
        if (a.ctx() != ctx) throw ContextMismatchError("expressions from different contexts cannot be combined; use wolfsymb.import_");
        switch (a.kind()) {
            case Kind::Number:
                constant += num_of(a);
                break;
            case Kind::Add: {
                auto& s = as<AddNode>(a);
                constant += s.constant;
                for (size_t i = 0; i < s.terms.size(); ++i) push(s.coeffs[i], s.terms[i]);
                break;
            }
            case Kind::Mul: {
                // A numeric multiple of a sum is flattened into the sum.
                auto& m = as<MulNode>(a);
                if (m.factors.size() == 1 && m.factors[0].kind() == Kind::Add) {
                    auto& s = as<AddNode>(m.factors[0]);
                    constant += m.coeff * s.constant;
                    for (size_t i = 0; i < s.terms.size(); ++i) push(m.coeff * s.coeffs[i], s.terms[i]);
                    break;
                }
                auto [c, rest] = split_coeff(a);
                push(c, rest);
                break;
            }
            default: {
                auto [c, rest] = split_coeff(a);
                push(c, rest);
            }
        }
    }
    std::vector<size_t> keep;
    for (size_t i = 0; i < rests.size(); ++i)
        if (!coefs[i].is_zero()) keep.push_back(i);
    if (keep.empty()) return number(ctx, constant);
    if (keep.size() == 1 && constant.is_zero()) return scale(coefs[keep[0]], rests[keep[0]]);
    std::sort(keep.begin(), keep.end(),
              [&](size_t i, size_t j) { return compare_terms(rests[i], rests[j]) < 0; });
    std::vector<Num> k;
    std::vector<Expr> t;
    k.reserve(keep.size());
    t.reserve(keep.size());
    for (size_t i : keep) {
        k.push_back(std::move(coefs[i]));
        t.push_back(rests[i]);
    }
    return ctx->intern(std::make_unique<AddNode>(std::move(constant), std::move(k), std::move(t)));
}

// ---------------------------------------------------------------- Mul

static Expr mul_impl(Context* ctx, const std::vector<Expr>& args, int depth) {
    Num coeff(1);
    std::vector<Expr> work(args.rbegin(), args.rend());
    ExprMap<size_t> index;
    std::vector<Expr> bases, exps;
    while (!work.empty()) {
        Expr f = std::move(work.back());
        work.pop_back();
        if (f.ctx() != ctx) throw ContextMismatchError("expressions from different contexts cannot be combined; use wolfsymb.import_");
        switch (f.kind()) {
            case Kind::Number:
                coeff *= num_of(f);
                break;
            case Kind::Mul: {
                auto& m = as<MulNode>(f);
                coeff *= m.coeff;
                for (auto it = m.factors.rbegin(); it != m.factors.rend(); ++it) work.push_back(*it);
                break;
            }
            default: {
                auto [b, e] = split_power(f);
                auto it = index.find(b);
                if (it == index.end()) {
                    index.emplace(b, bases.size());
                    bases.push_back(b);
                    exps.push_back(e);
                } else {
                    exps[it->second] = add(exps[it->second], e);
                }
            }
        }
    }
    if (coeff.is_zero()) return ctx->zero();
    std::vector<Expr> factors, again;
    for (size_t i = 0; i < bases.size(); ++i) {
        Expr r = pow(bases[i], exps[i]);
        switch (r.kind()) {
            case Kind::Number:
                coeff *= num_of(r);
                break;
            case Kind::Mul: {
                auto& m = as<MulNode>(r);
                coeff *= m.coeff;
                for (auto& g : m.factors) {
                    if (split_power(g).first == bases[i]) factors.push_back(g);
                    else again.push_back(g);
                }
                break;
            }
            default:
                factors.push_back(r);
        }
    }
    if (!again.empty() && depth < 16) {
        std::vector<Expr> next;
        next.reserve(factors.size() + again.size() + 1);
        next.push_back(number(ctx, coeff));
        next.insert(next.end(), factors.begin(), factors.end());
        next.insert(next.end(), again.begin(), again.end());
        return mul_impl(ctx, next, depth + 1);
    }
    factors.insert(factors.end(), again.begin(), again.end());
    if (coeff.is_zero()) return ctx->zero();
    if (factors.empty()) return number(ctx, coeff);
    std::sort(factors.begin(), factors.end(),
              [](const Expr& x, const Expr& y) { return compare_factors(x, y) < 0; });
    if (factors.size() == 1 && coeff.is_one()) return factors[0];
    return raw_mul(ctx, std::move(coeff), std::move(factors));
}

Expr mul(Context* ctx, const std::vector<Expr>& args) { return mul_impl(ctx, args, 0); }

// ---------------------------------------------------------------- Pow

Expr pow(const Expr& b, const Expr& e) {
    check_same_context(b, e);
    Context* ctx = b.ctx();
    // The internal E base must never escape: E^a is exp(a), including a = 1.
    if (b.kind() == Kind::Constant && as<ConstantNode>(b).id == ConstantId::E)
        return call(ctx->builtin(Builtin::Exp), {e}, ctx);
    if (is_number(e)) {
        const Num& ev = num_of(e);
        if (ev.is_zero()) return ctx->one();  // includes 0^0 = 1 (documented)
        if (ev.is_one()) return b;
    }
    switch (b.kind()) {
        case Kind::Number: {
            const Num& bv = num_of(b);
            if (bv.is_one()) return ctx->one();
            if (!is_number(e)) return raw_pow(b, e);
            const Num& ev = num_of(e);
            if (ev.is_integer()) return number(ctx, bv.pow(fmpq_numref(ev.re())));
            if (bv.is_zero()) {
                if (!ev.is_real()) return raw_pow(b, e);
                if (fmpq_sgn(ev.re()) > 0) return ctx->zero();
                throw DivisionByZeroError("0 raised to a negative power");
            }
            if (ev.is_real() && bv.is_real()) return radical(ctx, bv, ev);
            return raw_pow(b, e);
        }
        case Kind::Constant:
            return raw_pow(b, e);
        case Kind::Pow: {
            auto& p = as<PowNode>(b);
            // (x^a)^n = x^(a n) for integer n, and for any n when -1 < a <= 1.
            if (is_integer_number(e) || rational_in_half_open_unit(p.exp)) return pow(p.base, mul(p.exp, e));
            return raw_pow(b, e);
        }
        case Kind::Call: {
            auto& c = as<CallNode>(b);
            // exp(a)^n = exp(n a) for integer n; for any exponent when a is a
            // real number (positive real base, principal branch).
            if (c.head->builtin == Builtin::Exp &&
                (is_integer_number(e) || (is_number(c.args[0]) && num_of(c.args[0]).is_real())))
                return call(c.head, {mul(e, c.args[0])}, ctx);
            return raw_pow(b, e);
        }
        case Kind::Mul: {
            auto& m = as<MulNode>(b);
            if (is_integer_number(e)) {
                std::vector<Expr> parts;
                parts.reserve(m.factors.size() + 1);
                parts.push_back(number(ctx, m.coeff.pow(fmpq_numref(num_of(e).re()))));
                for (auto& f : m.factors) parts.push_back(pow(f, e));
                return mul(ctx, parts);
            }
            if (m.coeff.is_positive_real() && !m.coeff.is_one()) {
                Expr rest = m.factors.size() == 1 ? m.factors[0] : raw_mul(ctx, Num(1), m.factors);
                return mul(pow(number(ctx, m.coeff), e), pow(rest, e));
            }
            return raw_pow(b, e);
        }
        default:
            return raw_pow(b, e);
    }
}

// ---------------------------------------------------------------- Call

// q when u = q*pi for a rational q.
static bool pi_multiple(const Expr& u, Num& q) {
    if (u.kind() == Kind::Constant && as<ConstantNode>(u).id == ConstantId::Pi) { q = Num(1); return true; }
    if (u.kind() == Kind::Mul) {
        auto& m = as<MulNode>(u);
        if (m.factors.size() == 1 && m.factors[0].kind() == Kind::Constant &&
            as<ConstantNode>(m.factors[0]).id == ConstantId::Pi) {
            q = m.coeff;
            return true;
        }
    }
    return false;
}

// sin(q*pi) for rational q with denominator 1, 2, 3, 4 or 6 (exact values).
static bool sin_pi_multiple(Context* ctx, const Num& q, Expr& out) {
    if (!q.is_real()) return false;
    // r = q mod 2 in [0, 2), as a fraction n/d
    fmpq_t r;
    fmpq_init(r);
    fmpz_t fl;
    fmpz_init(fl);
    fmpq_div_2exp(r, q.re(), 1);
    fmpz_fdiv_q(fl, fmpq_numref(r), fmpq_denref(r));
    fmpq_sub_fmpz(r, r, fl);
    fmpq_mul_2exp(r, r, 1);
    long d = fmpz_fits_si(fmpq_denref(r)) ? fmpz_get_si(fmpq_denref(r)) : 0;
    long n = fmpz_get_si(fmpq_numref(r));
    fmpq_clear(r);
    fmpz_clear(fl);
    if (d != 1 && d != 2 && d != 3 && d != 4 && d != 6) return false;
    // Work in twelfths of pi: k in [0, 24).
    long k = n * (12 / d);
    int sign = 1;
    if (k >= 12) { sign = -1; k -= 12; }  // sin(x + pi) = -sin(x)
    if (k > 6) k = 12 - k;                // sin(pi - x) = sin(x)
    Expr v;
    switch (k) {
        case 0: v = ctx->zero(); break;
        case 2: v = ctx->half(); break;                                                   // pi/6
        case 3: v = mul(ctx->half(), pow(integer(ctx, 2), ctx->half())); break;           // pi/4
        case 4: v = mul(ctx->half(), pow(integer(ctx, 3), ctx->half())); break;           // pi/3
        case 6: v = ctx->one(); break;                                                    // pi/2
        default: return false;
    }
    out = sign > 0 ? v : neg(v);
    return true;
}

// -u with a sum negated term by term (neg() of a sum is the product -1*(sum)).
static Expr negated(const Expr& u) {
    return u.kind() == Kind::Add ? add(u.ctx(), {neg(u)}) : neg(u);
}

// Deterministic sign convention for odd/even normalisation: a number is
// negative by the sign of its real part (or of its imaginary part when the
// real part is 0); a product by its coefficient; a sum by the coefficient of
// its leading term. Negation always flips it, so f(-u) and f(u) normalise
// to the same representative.
bool looks_negative(const Expr& u) {
    switch (u.kind()) {
        case Kind::Number: return num_of(u).print_sign() < 0;
        case Kind::Mul: return as<MulNode>(u).coeff.print_sign() < 0;
        case Kind::Add: {
            auto& a = as<AddNode>(u);
            return a.coeffs.empty() ? a.constant.print_sign() < 0 : a.coeffs[0].print_sign() < 0;
        }
        default: return false;
    }
}

Expr call(const Head* head, const std::vector<Expr>& args, Context* ctx) {
    if (head->arity >= 0 && (int)args.size() != head->arity)
        throw ArityError("'" + head->name + "' takes " + std::to_string(head->arity) + " argument(s), got " +
                         std::to_string(args.size()));
    for (auto& a : args)
        if (a.ctx() != ctx) throw ContextMismatchError("expressions from different contexts cannot be combined; use wolfsymb.import_");
    if (head->arity < 0 && head->name != "ncmul") {
        // eta(u, s1, ..., sk) and mzv(s1, ..., sk): eta(u) = 1, mzv(s) = zeta(s),
        // eta(I, s...) = I^(-|s|) zeta(s...) (ETA-1 §1; indices are positive integers).
        if (args.empty()) throw ArityError("'" + head->name + "' needs at least one argument");
        if (head->name == "hpl" || head->name == "mpl") {  // polylogarithms: polylog/rules.cpp
            Expr v = polylog_l0(ctx, head, args);
            return v ? v : raw_call(ctx, head, args);
        }
        bool indices = true;
        long weight = 0, twist = 1;
        for (size_t i = head->name == "eta" ? 1 : 0; i < args.size(); ++i) {
            const Expr& s = args[i];
            if (!is_integer_number(s) || !num_of(s).fits_si() || num_of(s).get_si() == 0) { indices = false; break; }
            long v = num_of(s).get_si();  // negative: twist -1 (alternating) in that slot
            weight += v < 0 ? -v : v;
            if (v < 0) twist = -twist;
        }
        if (head->name == "eta") {
            if (args.size() == 1) return ctx->one();
            // (Words starting with 1 diverge; their regularised values are not zeta values.)
            if (indices && !is_one(args[1]) && is_number(args[0]) && num_of(args[0]) == Num::imaginary_unit()) {
                std::vector<Expr> w(args.begin() + 1, args.end());
                bool riemann = w.size() == 1 && num_of(w[0]).is_positive_real();
                Expr z = riemann ? call(ctx->builtin(Builtin::Zeta), w, ctx) : call(ctx->function("mzv", -1), w, ctx);
                return mul(integer(ctx, twist), mul(pow_si(imaginary_unit(ctx), -weight), z));
            }
        } else if (args.size() == 1 && !(is_number(args[0]) && num_of(args[0]).is_negative_real())) {
            return call(ctx->builtin(Builtin::Zeta), args, ctx);  // (zeta(-s) with one index is alternating: kept)
        }
        return raw_call(ctx, head, args);
    }
    if (head->arity < 0) {
        // ncmul (noncommutative product): flatten nested products and pull
        // numeric factors out; the order of the other factors is kept.
        Num c(1);
        std::vector<Expr> flat;
        std::vector<Expr> stack(args.rbegin(), args.rend());
        while (!stack.empty()) {
            Expr a = stack.back();
            stack.pop_back();
            if (a.kind() == Kind::Number) { c = c * num_of(a); continue; }
            if (a.kind() == Kind::Mul && !as<MulNode>(a).coeff.is_one()) {
                c = c * as<MulNode>(a).coeff;
                a = make_mul_l0(ctx, Num(1), as<MulNode>(a).factors);
                if (as<MulNode>(a).factors.size() == 1) a = as<MulNode>(a).factors[0];
            }
            if (a.kind() == Kind::Call && as<CallNode>(a).head == head) {
                auto& inner = as<CallNode>(a).args;
                for (auto it = inner.rbegin(); it != inner.rend(); ++it) stack.push_back(*it);
                continue;
            }
            flat.push_back(a);
        }
        if (c.is_zero()) return ctx->zero();
        Expr body = flat.empty() ? ctx->one() : flat.size() == 1 ? flat[0] : raw_call(ctx, head, flat);
        return c.is_one() ? body : scale(c, body);
    }
    if (head->is_derivative() || head->builtin == Builtin::None) return raw_call(ctx, head, args);
    const Expr& x = args[0];
    switch (head->builtin) {
        // Odd functions: f(-u) = -f(u); even functions: f(-u) = f(u). Valid on
        // all of C with the principal branches.
        case Builtin::Sin: case Builtin::Tan: case Builtin::Sinh: case Builtin::Tanh:
        case Builtin::ASin: case Builtin::ATan: case Builtin::ASinh: case Builtin::ATanh:
            if (looks_negative(x)) return neg(call(head, {negated(x)}, ctx));
            break;
        case Builtin::Cos: case Builtin::Cosh:
            if (looks_negative(x)) return call(head, {negated(x)}, ctx);
            break;
        case Builtin::Exp: {
            // exp(i q pi) for integer and half-integer q: +-1, +-i.
            if (x.kind() == Kind::Mul) {
                auto& m = as<MulNode>(x);
                if (m.factors.size() == 1 && m.factors[0].kind() == Kind::Constant &&
                    as<ConstantNode>(m.factors[0]).id == ConstantId::Pi && fmpq_is_zero(m.coeff.re())) {
                    Num q(m.coeff.im(), Num(0).im());
                    Expr sv, cv;
                    if ((q * Num(2)).is_integer() && sin_pi_multiple(ctx, q, sv) &&
                        sin_pi_multiple(ctx, q + Num(1, 2), cv))
                        return add(cv, mul(imaginary_unit(ctx), sv));
                }
            }
            break;
        }
        case Builtin::Log:
            // log(r) = -log(1/r) for a rational 0 < r < 1.
            if (is_number(x) && num_of(x).is_positive_real() && fmpq_cmp_si(num_of(x).re(), 1) < 0)
                return neg(call(head, {number(ctx, Num(1) / num_of(x))}, ctx));
            break;
        default:
            break;
    }
    auto at = [&](long v) { return is_number(x) && num_of(x) == Num(v); };
    Num q;
    if ((head->builtin == Builtin::Sin || head->builtin == Builtin::Cos || head->builtin == Builtin::Tan) &&
        pi_multiple(x, q)) {
        Expr sv, cv;
        bool have_s = sin_pi_multiple(ctx, q, sv);
        bool have_c = sin_pi_multiple(ctx, q + Num(1, 2), cv);  // cos(x) = sin(x + pi/2)
        if (head->builtin == Builtin::Sin && have_s) return sv;
        if (head->builtin == Builtin::Cos && have_c) return cv;
        if (head->builtin == Builtin::Tan && have_s && have_c && !is_zero(cv)) return div(sv, cv);
    }
    switch (head->builtin) {
        case Builtin::Exp: {
            if (at(0)) return ctx->one();
            if (x.kind() == Kind::Call && as<CallNode>(x).head->builtin == Builtin::Log)
                return as<CallNode>(x).args[0];
            // exp(q log z + rest) = z^q exp(rest) for rational q: the
            // principal power is defined as z^q = exp(q log z).
            auto log_term = [](const Expr& t, Num& q) -> const Expr* {
                if (t.kind() == Kind::Call && as<CallNode>(t).head->builtin == Builtin::Log) {
                    q = Num(1);
                    return &as<CallNode>(t).args[0];
                }
                return nullptr;
            };
            if (x.kind() == Kind::Mul) {
                auto& m = as<MulNode>(x);
                Num q;
                if (m.factors.size() == 1 && m.coeff.is_real() && log_term(m.factors[0], q))
                    return pow(as<CallNode>(m.factors[0]).args[0], number(ctx, m.coeff));
            }
            if (x.kind() == Kind::Add) {
                auto& a = as<AddNode>(x);
                std::vector<Expr> powers, rest{number(ctx, a.constant)};
                for (size_t i = 0; i < a.terms.size(); ++i) {
                    Num q;
                    if (a.coeffs[i].is_real() && log_term(a.terms[i], q))
                        powers.push_back(pow(as<CallNode>(a.terms[i]).args[0], number(ctx, a.coeffs[i])));
                    else
                        rest.push_back(scale(a.coeffs[i], a.terms[i]));
                }
                if (!powers.empty()) {
                    powers.push_back(call(head, {add(ctx, rest)}, ctx));
                    return mul(ctx, powers);
                }
            }
            break;
        }
        case Builtin::Log:
            if (at(1)) return ctx->zero();
            if (x.kind() == Kind::Constant && as<ConstantNode>(x).id == ConstantId::E) return ctx->one();
            // log(exp(r)) = r for real rational r (E is exp(1)); not for complex r (branch).
            if (x.kind() == Kind::Call && as<CallNode>(x).head->builtin == Builtin::Exp && !as<CallNode>(x).head->is_derivative() &&
                is_number(as<CallNode>(x).args[0]) && num_of(as<CallNode>(x).args[0]).is_real())
                return as<CallNode>(x).args[0];
            if (is_number(x) && fmpq_is_zero(num_of(x).re()) && fmpq_is_one(num_of(x).im()))  // log(I) = I pi/2
                return mul(number(ctx, Num(1, 2) * Num::imaginary_unit()), constant(ctx, ConstantId::Pi));
            if (is_number(x) && fmpq_is_zero(num_of(x).re()) && num_of(x) == -Num::imaginary_unit())  // log(-I) = -I pi/2
                return mul(number(ctx, Num(-1, 2) * Num::imaginary_unit()), constant(ctx, ConstantId::Pi));
            if (at(-1)) return mul(imaginary_unit(ctx), constant(ctx, ConstantId::Pi));  // principal branch, as Mathematica
            break;
        case Builtin::Sin: case Builtin::Tan: case Builtin::Sinh: case Builtin::Tanh:
        case Builtin::ASin: case Builtin::ATan: case Builtin::ASinh: case Builtin::ATanh:
            if (at(0)) return ctx->zero();
            break;
        case Builtin::Cos: case Builtin::Cosh:
            if (at(0)) return ctx->one();
            break;
        case Builtin::ACos: case Builtin::ACosh:
            if (at(1)) return ctx->zero();
            break;
        case Builtin::StieltjesGamma:
            if (at(0)) return constant(ctx, ConstantId::EulerGamma);  // gamma_0 = EulerGamma
            break;
        case Builtin::Gamma:
            if (is_integer_number(x) && num_of(x).fits_si()) {
                long n = num_of(x).get_si();
                if (n >= 1 && n <= 1000) {
                    fmpz_t f;
                    fmpz_init(f);
                    fmpz_fac_ui(f, (ulong)(n - 1));
                    Expr r = number(ctx, Num(f));
                    fmpz_clear(f);
                    return r;
                }
            }
            break;
        default:
            break;
    }
    return raw_call(ctx, head, args);
}

// ---------------------------------------------------------------- binary helpers

Expr add(const Expr& a, const Expr& b) { check_same_context(a, b); return add(a.ctx(), {a, b}); }
Expr sub(const Expr& a, const Expr& b) { check_same_context(a, b); return add(a.ctx(), {a, scale(Num(-1), b)}); }
Expr mul(const Expr& a, const Expr& b) { check_same_context(a, b); return mul(a.ctx(), {a, b}); }
Expr div(const Expr& a, const Expr& b) {
    check_same_context(a, b);
    if (is_zero(b)) throw DivisionByZeroError("division by zero");
    return mul(a.ctx(), {a, pow(b, a.ctx()->minus_one())});
}
Expr neg(const Expr& a) { return scale(Num(-1), a); }
Expr pow_si(const Expr& b, long e) { return pow(b, integer(b.ctx(), e)); }

Expr make_mul_l0(Context* ctx, Num coeff, std::vector<Expr> factors) {
    return ctx->intern(std::make_unique<MulNode>(std::move(coeff), std::move(factors)));
}

Expr make_add_l0(Context* ctx, Num constant, std::vector<Num> coeffs, std::vector<Expr> terms) {
    return ctx->intern(std::make_unique<AddNode>(std::move(constant), std::move(coeffs), std::move(terms)));
}

// ---------------------------------------------------------------- generic traversal

std::vector<Expr> children(const Expr& e) {
    switch (e.kind()) {
        case Kind::Call: return as<CallNode>(e).args;
        case Kind::Pow: return {as<PowNode>(e).base, as<PowNode>(e).exp};
        case Kind::Mul: return as<MulNode>(e).factors;
        case Kind::Add: return as<AddNode>(e).terms;
        default: return {};
    }
}

Expr rebuild(const Expr& e, const std::vector<Expr>& kids) {
    Context* ctx = e.ctx();
    switch (e.kind()) {
        case Kind::Call: return call(as<CallNode>(e).head, kids, ctx);
        case Kind::Pow: return pow(kids[0], kids[1]);
        case Kind::Mul: {
            std::vector<Expr> args;
            args.reserve(kids.size() + 1);
            args.push_back(number(ctx, as<MulNode>(e).coeff));
            args.insert(args.end(), kids.begin(), kids.end());
            return mul(ctx, args);
        }
        case Kind::Add: {
            auto& a = as<AddNode>(e);
            std::vector<Expr> args;
            args.reserve(kids.size() + 1);
            args.push_back(number(ctx, a.constant));
            for (size_t i = 0; i < kids.size(); ++i) args.push_back(scale(a.coeffs[i], kids[i]));
            return add(ctx, args);
        }
        default: return e;
    }
}

}  // namespace wolfsymb
