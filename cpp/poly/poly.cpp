#include "core/deadline.hpp"
#include "poly/poly.hpp"

#include <algorithm>
#include <atomic>
#include <map>
#include <numeric>
#include <unordered_map>

#include <flint/fmpq_mpoly.h>
#include <flint/fmpq_mpoly_factor.h>

#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "poly/factor_product.hpp"
#include "poly/factor_q.hpp"
#include "poly/mpoly.hpp"
#include "poly/gaussian.hpp"
#include "poly/rational.hpp"
#include "poly/univariate.hpp"

namespace wolfsymb {

namespace {

using namespace poly_detail;

struct Canonical {
    std::unique_ptr<Space> space;
    RF rf;
    // Back-conversions, made on first use: together(e) and fraction(e).
    Expr together, num, den;
};
using CanonicalPtr = std::shared_ptr<Canonical>;

CanonicalPtr canonical_from(const Expr& e, const ExprSet& gens) {
    auto space = std::make_unique<Space>(e.ctx(), gens);
    RationalConverter conv(*space);
    RF r = conv.canonicalize(conv.convert(e));
    return std::make_shared<Canonical>(Canonical{std::move(space), std::move(r), Expr(), Expr(), Expr()});
}

// The canonical forms of the expressions converted last on this thread (W8-1). together, fraction, factor,
// numerator and denominator of one expression all start from the same canonical form, and the simplify search
// and the Python stages ask for several of them on the same nodes: one direct-mapped slot per node hash, holding
// the node (so the slot cannot be confused with a later node at the same address). Only small forms are kept.
// The table is per thread and deliberately never freed (thread-local destructors may run after the node
// disposal queue they would need).
// clear_poly_memo() empties every thread's table (lazily: a table from an older generation is cleared on its next
// use), so benchmarks can time fresh inputs cold.
std::atomic<uint64_t> g_memo_generation{0};
struct CanonicalMemo {
    static constexpr size_t kSlots = 64;
    struct Slot {
        Expr key;
        CanonicalPtr value;
    };
    Slot slots[kSlots];
    uint64_t generation = 0;
    Slot& slot(const Expr& e) {
        uint64_t h = e.hash();
        return slots[(h ^ (h >> 29)) & (kSlots - 1)];
    }
};
CanonicalMemo& canonical_memo() {
    thread_local CanonicalMemo* m = new CanonicalMemo;
    uint64_t g = g_memo_generation.load(std::memory_order_relaxed);
    if (m->generation != g) {
        for (auto& s : m->slots) s = CanonicalMemo::Slot{};
        m->generation = g;
    }
    return *m;
}
bool memo_worthy(const Canonical& c) { return c.rf.n.length() + c.rf.d.length() <= 256 && c.space->nv() <= 17; }

// The canonical form of e; gens, when given, is collect_gens(e, Mode::Rational) (check_exponents_fit done).
CanonicalPtr canonical_rf(const Expr& e, const ExprSet* gens = nullptr) {
    CanonicalMemo::Slot& slot = canonical_memo().slot(e);
    if (slot.value && slot.key == e) return slot.value;
    CanonicalPtr c;
    if (gens) {
        c = canonical_from(e, *gens);
    } else {
        check_exponents_fit(e);
        ExprSet g;
        collect_gens(e, Mode::Rational, g);
        c = canonical_from(e, g);
    }
    if (memo_worthy(*c)) {
        CanonicalMemo::Slot& again = canonical_memo().slot(e);   // the conversion may have used the slot
        again.key = e;
        again.value = c;
    }
    return c;
}

Expr together_of(Canonical& c) {
    if (!c.together) {
        const Space& s = *c.space;
        Expr num = s.to_expr(c.rf.n);
        c.together = c.rf.d.is_one() ? num : mul(num, pow(s.to_expr(c.rf.d), s.ectx()->minus_one()));
    }
    return c.together;
}

}  // namespace

// ---------------------------------------------------------------- public API

namespace {

Expr together_core(const Expr& e) { return together_of(*canonical_rf(e)); }

// Symbols occurring with rational non-integer exponents, with the lcm of the denominators; every
// such power is a generator of the rational-function space, so the generators are enough.
ExprMap<long> symbol_radicals(const ExprSet& gens) {
    ExprMap<long> out;
    for (const Expr& n : gens) {
        if (n.kind() != Kind::Pow) continue;
        auto& p = as<PowNode>(n);
        if (p.base.kind() != Kind::Symbol || !is_number(p.exp)) continue;
        const Num& r = num_of(p.exp);
        if (!r.is_real() || r.is_integer()) continue;
        long q = fmpz_get_si(fmpq_denref(r.re()));
        auto it = out.find(p.base);
        out[p.base] = it == out.end() ? q : std::lcm(it->second, q);
    }
    return out;
}

Expr lift_with(const Expr& e, const ExprMap<long>& rad, ExprMap<Expr>& down) {
    Context* ctx = e.ctx();
    ExprMap<Expr> root;
    for (auto& [s, q] : rad) {
        Expr u = symbol(ctx, "wsRoot" + as<SymbolNode>(s).name + "Q" + std::to_string(q));
        root.emplace(s, u);
        down.emplace(u, pow(s, number(ctx, Num(1, (unsigned long)q))));
    }
    return map_bottom_up(e, [&](const Expr& n, std::vector<Expr>& kids) -> Expr {
        if (n.kind() == Kind::Symbol) {
            auto it = root.find(n);
            return it == root.end() ? n : pow(it->second, number(ctx, Num(rad.at(n), 1)));
        }
        if (n.kind() == Kind::Pow) {
            auto& p = as<PowNode>(n);
            auto it = root.find(p.base);
            if (it != root.end() && is_number(p.exp) && num_of(p.exp).is_real())
                return pow(it->second, number(ctx, num_of(p.exp) * Num(rad.at(p.base), 1)));
        }
        return kids.empty() ? n : rebuild(n, kids);
    });
}

}  // namespace

namespace {

// An expanded polynomial over Q in plain atoms (symbols, pi and the other constants except e, calls other than exp):
// a sum of rational multiples of products of positive integer powers of distinct atoms. Its canonical rational form
// is itself with denominator 1, and Space::to_expr_fast writes that polynomial back in L0's canonical term order,
// so together(e) is e itself (the L0 form of an expanded polynomial is unique) -- no conversion needed.
bool plain_atom(const Expr& a) {
    switch (a.kind()) {
        case Kind::Symbol: return true;
        case Kind::Constant: return as<ConstantNode>(a).id != ConstantId::E;
        case Kind::Call: return as<CallNode>(a).head->builtin != Builtin::Exp;
        default: return false;
    }
}
bool plain_power(const Expr& f) {
    if (plain_atom(f)) return true;
    if (f.kind() != Kind::Pow) return false;
    auto& p = as<PowNode>(f);
    if (!plain_atom(p.base) || !is_integer_number(p.exp)) return false;
    const Num& k = num_of(p.exp);
    return k.is_positive_real() && k.fits_si();
}
bool expanded_plain_polynomial(const Expr& e) {
    if (e.kind() != Kind::Add) return false;
    auto& a = as<AddNode>(e);
    if (!a.constant.is_real()) return false;
    for (size_t i = 0; i < a.terms.size(); ++i) {
        if (!a.coeffs[i].is_real()) return false;
        const Expr& t = a.terms[i];
        if (t.kind() == Kind::Mul) {
            auto& m = as<MulNode>(t);
            if (!m.coeff.is_one()) return false;
            for (const Expr& f : m.factors)
                if (!plain_power(f)) return false;
        } else if (!plain_power(t)) {
            return false;
        }
    }
    return true;
}

}  // namespace

// Radicals of symbols (x^(1/2), x^(7/2), ...) are computed with through the exact lift x = u^q,
// x^(p/q) = u^p for u = x^(1/q) (u^k = exp(k/q log x) = x^(k/q) on the principal branch, the rule
// L0 already uses): the rational-function kernel then knows (x^(1/2))^2 = x, which makes the result
// canonical and keeps gcds in fewer generators of lower degree.
Expr together(const Expr& e) {
    if (e.kind() == Kind::Number || e.kind() == Kind::Symbol || e.kind() == Kind::Constant) return e;
    if (expanded_plain_polynomial(e)) return e;
    {
        CanonicalMemo::Slot& slot = canonical_memo().slot(e);
        if (slot.value && slot.key == e && slot.value->together) return slot.value->together;
    }
    check_exponents_fit(e);
    ExprSet gens;
    collect_gens(e, Mode::Rational, gens);
    ExprMap<long> rad = symbol_radicals(gens);
    if (rad.empty()) return together_of(*canonical_rf(e, &gens));     // one traversal, as before
    ExprMap<Expr> down;
    Expr lifted = lift_with(e, rad, down);
    return substitute(together_core(lifted), down);
}

void clear_poly_memo() { g_memo_generation.fetch_add(1, std::memory_order_relaxed); }

Expr lift_symbol_radicals(const Expr& e, ExprMap<Expr>& down, const Expr& keep) {
    ExprSet powers;
    for (const Expr& n : postorder(e))
        if (n.kind() == Kind::Pow && !(keep && as<PowNode>(n).base == keep)) powers.insert(n);
    ExprMap<long> rad = symbol_radicals(powers);
    if (rad.empty()) return e;
    return lift_with(e, rad, down);
}

Expr cancel(const Expr& e) { return together(e); }

std::pair<Expr, Expr> fraction(const Expr& e) {
    if (expanded_plain_polynomial(e)) {   // integer coefficients: the numerator is e itself (see together)
        auto& a = as<AddNode>(e);
        bool integral = a.constant.is_integer();
        for (size_t i = 0; integral && i < a.coeffs.size(); ++i) integral = a.coeffs[i].is_integer();
        if (integral) return {e, e.ctx()->one()};
    }
    CanonicalPtr cp = canonical_rf(e);
    Canonical& c = *cp;
    if (c.num) return {c.num, c.den};
    const Space& s = *c.space;
    // Move the numerator's rational content p/q out: N/D = (p N')/(q D).
    auto [a, b] = s.split_I(c.rf.n);
    fmpq_t ca, cb, g;
    fmpq_init(ca);
    fmpq_init(cb);
    fmpq_init(g);
    fmpq_mpoly_content(ca, a.get(), s.ctx());
    fmpq_mpoly_content(cb, b.get(), s.ctx());
    fmpz_gcd(fmpq_numref(g), fmpq_numref(ca), fmpq_numref(cb));
    fmpz_lcm(fmpq_denref(g), fmpq_denref(ca), fmpq_denref(cb));
    if (fmpz_is_zero(fmpq_numref(g))) fmpq_one(g);
    fmpq_canonicalise(g);
    MP n = c.rf.n, d = c.rf.d;
    fmpq_mpoly_scalar_div_fmpq(n.get(), n.get(), g, s.ctx());
    fmpq_t p, q;
    fmpq_init(p);
    fmpq_init(q);
    fmpq_set_fmpz(p, fmpq_numref(g));
    fmpq_set_fmpz(q, fmpq_denref(g));
    fmpq_mpoly_scalar_mul_fmpq(n.get(), n.get(), p, s.ctx());
    fmpq_mpoly_scalar_mul_fmpq(d.get(), d.get(), q, s.ctx());
    for (auto* x : {ca, cb, g, p, q}) fmpq_clear(x);
    c.num = s.to_expr(n);
    c.den = s.to_expr(d);
    return {c.num, c.den};
}

Expr factor(const Expr& e) { return factor(e, false); }

Expr factor(const Expr& e, bool gaussian) {
    check_deadline();
    if (!gaussian)  // a product given as a product: one factor at a time (factor_product.cpp)
        if (auto r = factor_product_fast(e)) return *r;
    CanonicalPtr cp = canonical_rf(e);
    const Canonical& c = *cp;
    check_deadline();
    const Space& s = *c.space;
    Context* ctx = e.ctx();
    if (gaussian || s.has_I(c.rf.n)) {
        // Over Q(i): monic irreducible factors times a Gaussian constant.
        std::vector<Expr> parts;
        auto add_factors = [&](const MP& p, long sign) {
            Num unit;
            for (auto& [h, k] : factor_gaussian(s, p, unit)) parts.push_back(pow(s.to_expr(h), integer(ctx, sign * k)));
            parts.push_back(number(ctx, sign > 0 ? unit : Num(1) / unit));
        };
        add_factors(c.rf.n, 1);
        if (!c.rf.d.is_one()) {
            if (gaussian) add_factors(c.rf.d, -1);
            else parts.push_back(pow(factor(s.to_expr(c.rf.d), false), ctx->minus_one()));
        }
        return mul(ctx, parts);
    }
    std::vector<Expr> parts;
    auto factor_into = [&](const MP& p, long sign) {
        Num constant;
        std::vector<std::pair<MP, long>> fs;
        if (!factor_over_q(s, p, constant, fs)) throw UnsupportedDomainError("factor: FLINT factorisation failed");
        for (auto& [base, k] : fs) parts.push_back(pow(s.to_expr(base), integer(ctx, sign * k)));
        parts.push_back(number(ctx, sign > 0 ? constant : Num(1) / constant));
    };
    factor_into(c.rf.n, 1);
    if (!c.rf.d.is_one()) factor_into(c.rf.d, -1);
    return mul(ctx, parts);
}

Expr gcd_poly(const Expr& a, const Expr& b) {
    check_same_context(a, b);
    ExprSet gens;
    collect_gens(a, Mode::Rational, gens);
    collect_gens(b, Mode::Rational, gens);
    Space s(a.ctx(), gens);
    RationalConverter conv(s);
    {   // gcd(c*x, c*y) = c*gcd(x, y) for a common syntactic factor c: no expansion of the product
        Expr com, xa, xb;
        MP C(s.ctx()), X(s.ctx()), Y(s.ctx()), h(s.ctx());
        if (split_common_factors(a, b, com, xa, xb) && to_poly_q(s, conv, com, C) && to_poly_q(s, conv, xa, X) &&
            to_poly_q(s, conv, xb, Y) && gcd_fast(h, X, Y, s)) {
            MP g = C * h;
            make_monic(g, s);
            return s.to_expr(g);
        }
    }
    RF ra = conv.canonicalize(conv.convert(a));
    RF rb = conv.canonicalize(conv.convert(b));
    if (!ra.d.is_one() || !rb.d.is_one()) throw UnsupportedDomainError("gcd_poly: arguments must be polynomials");
    if (s.has_I(ra.n) || s.has_I(rb.n)) return s.to_expr(gcd_gaussian(s, ra.n, rb.n));
    MP g(s.ctx());
    if (!gcd_fast(g, ra.n, rb.n, s)) throw UnsupportedDomainError("gcd_poly: FLINT gcd failed");
    return s.to_expr(g);
}

static Expr resultant_impl(const Expr& a, const Expr* b, const Expr& x, const char* name) {
    if (b) check_same_context(a, *b);
    if (x.kind() != Kind::Symbol) throw UnsupportedDomainError(std::string(name) + ": the variable must be a symbol");
    ExprSet gens;
    collect_gens(a, Mode::Rational, gens);
    if (b) collect_gens(*b, Mode::Rational, gens);
    gens.insert(x);
    Space s(a.ctx(), gens);
    RationalConverter conv(s);
    RF ra = conv.canonicalize(conv.convert(a));
    RF rb = conv.canonicalize(conv.convert(b ? *b : a));
    if (!ra.d.is_one() || (b && !rb.d.is_one())) throw UnsupportedDomainError(std::string(name) + ": arguments must be polynomials");
    if (s.has_I(ra.n) || (b && s.has_I(rb.n))) throw UnsupportedDomainError(std::string(name) + ": rational coefficients only");
    if (s.gens().size() == 1 && !ra.n.is_zero() && !rb.n.is_zero()) {  // univariate: fmpq_poly resultant
        fmpq_poly_t fa, fb;
        fmpq_poly_init(fa);
        fmpq_poly_init(fb);
        to_fmpq_poly(fa, ra.n, s);
        to_fmpq_poly(fb, rb.n, s);
        Expr out;
        bool have = false;
        fmpq_t r;
        fmpq_init(r);
        if (b) {
            fmpq_poly_resultant(r, fa, fb);
            have = true;
        } else if (fmpq_poly_degree(fa) >= 2) {
            slong n = fmpq_poly_degree(fa);
            fmpq_poly_t d;
            fmpq_poly_init(d);
            fmpq_poly_derivative(d, fa);
            fmpq_poly_resultant(r, fa, d);
            fmpq_t lc;
            fmpq_init(lc);
            fmpq_poly_get_coeff_fmpq(lc, fa, n);
            fmpq_div(r, r, lc);
            if (((n * (n - 1)) / 2) & 1) fmpq_neg(r, r);
            fmpq_clear(lc);
            fmpq_poly_clear(d);
            have = true;
        }
        if (have) out = number(a.ctx(), Num(r, Num(0).im()));
        fmpq_clear(r);
        fmpq_poly_clear(fa);
        fmpq_poly_clear(fb);
        if (have) return out;
    }
    MP r(s.ctx());
    slong v = s.index(x);
    int ok = b ? fmpq_mpoly_resultant(r.get(), ra.n.get(), rb.n.get(), v, s.ctx()) : fmpq_mpoly_discriminant(r.get(), ra.n.get(), v, s.ctx());
    if (!ok) throw UnsupportedDomainError(std::string(name) + ": FLINT failed");
    return s.to_expr(r);
}

Expr resultant(const Expr& a, const Expr& b, const Expr& x) { return resultant_impl(a, &b, x, "resultant"); }
Expr discriminant(const Expr& a, const Expr& x) { return resultant_impl(a, nullptr, x, "discriminant"); }

// Factor map of a term: base -> exponent, plus the coefficient.
static void term_factors(const Expr& t, Num& c, ExprMap<Expr>& f) {
    auto [k, rest] = split_coeff(t);
    c = k;
    std::vector<Expr> fs = rest.kind() == Kind::Mul ? as<MulNode>(rest).factors : std::vector<Expr>{rest};
    for (auto& x : fs) {
        if (is_one(x)) continue;
        auto [b, e] = x.kind() == Kind::Pow ? std::make_pair(as<PowNode>(x).base, as<PowNode>(x).exp)
                                            : std::make_pair(x, x.ctx()->one());
        f[b] = e;
    }
}

Expr coeff(const Expr& e, const Expr& monomial) {
    check_same_context(e, monomial);
    Context* ctx = e.ctx();
    Expr ex = expand(e);
    Num mc;
    ExprMap<Expr> mf;
    term_factors(monomial, mc, mf);
    if (!mc.is_one()) throw UnsupportedDomainError("coeff: the monomial must have coefficient 1");
    std::vector<Expr> terms;
    if (ex.kind() == Kind::Add) {
        auto& a = as<AddNode>(ex);
        for (size_t i = 0; i < a.terms.size(); ++i) terms.push_back(scale(a.coeffs[i], a.terms[i]));
        if (!a.constant.is_zero()) terms.push_back(number(ctx, a.constant));
    } else {
        terms.push_back(ex);
    }
    std::vector<Expr> out;
    for (auto& t : terms) {
        Num c;
        ExprMap<Expr> tf;
        if (is_number(t)) { c = num_of(t); } else { term_factors(t, c, tf); }
        bool match = true;
        for (auto& [b, k] : mf) {
            auto it = tf.find(b);
            if (it == tf.end() || it->second != k) { match = false; break; }
        }
        if (!match) continue;
        std::vector<Expr> rest{number(ctx, c)};
        for (auto& [b, k] : tf)
            if (!mf.count(b)) rest.push_back(pow(b, k));
        out.push_back(mul(ctx, rest));
    }
    return add(ctx, out);
}

std::vector<std::pair<std::vector<long>, Expr>> coefficients(const Expr& e, const std::vector<Expr>& gens) {
    Context* ctx = e.ctx();
    for (auto& g : gens) {
        check_same_context(e, g);
        if (is_number(g)) throw UnsupportedDomainError("coefficients: a generator must not be a number");
    }
    auto bad = [](const Expr& f) {
        return UnsupportedDomainError("coefficients: not a Laurent polynomial in the generators (factor " +
                                      print_text(f, "surface") + ")");
    };
    Expr ex = expand(e);
    std::vector<Expr> terms;
    if (ex.kind() == Kind::Add) {
        auto& a = as<AddNode>(ex);
        for (size_t i = 0; i < a.terms.size(); ++i) terms.push_back(scale(a.coeffs[i], a.terms[i]));
        if (!a.constant.is_zero()) terms.push_back(number(ctx, a.constant));
    } else if (!is_zero(ex)) {
        terms.push_back(ex);
    }
    std::map<std::vector<long>, std::vector<Expr>> groups;
    for (auto& t : terms) {
        check_deadline();
        Num c;
        ExprMap<Expr> tf;
        if (is_number(t)) c = num_of(t);
        else term_factors(t, c, tf);
        std::vector<long> k(gens.size(), 0);
        std::vector<Expr> rest{number(ctx, c)};
        for (auto& [b, x] : tf) {
            auto it = std::find(gens.begin(), gens.end(), b);
            if (it != gens.end()) {
                if (!is_integer_number(x) || !num_of(x).fits_si()) throw bad(pow(b, x));
                k[it - gens.begin()] = num_of(x).get_si();
                continue;
            }
            for (auto& g : gens)
                if (depends_on(b, g) || depends_on(x, g)) throw bad(pow(b, x));
            rest.push_back(pow(b, x));
        }
        groups[k].push_back(mul(ctx, rest));
    }
    std::vector<std::pair<std::vector<long>, Expr>> out;
    for (auto& [k, parts] : groups) {
        Expr c = add(ctx, parts);
        if (!is_zero(c)) out.emplace_back(k, c);
    }
    return out;
}

std::vector<std::pair<std::vector<long>, Expr>> coefficients_rational(const Expr& e, const std::vector<Expr>& gens) {
    // Normalise first, expand only the numerator: expanding a sum of terms with denominators in the
    // parameters gives one term per (numerator monomial, denominator) pair, which can be orders of
    // magnitude more terms than the result (a Mack polynomial at spin 14: 635k terms, 120 coefficients).
    for (auto& g : gens) check_same_context(e, g);
    auto [n, d] = fraction(e);
    if (is_number(d)) return coefficients(e, gens);           // a polynomial: nothing to normalise
    for (auto& g : gens)
        if (depends_on(d, g)) return coefficients(e, gens);   // a denominator in a generator: the Laurent path decides
    auto out = coefficients(n, gens);
    Expr inv = pow(d, e.ctx()->minus_one());
    for (auto& kc : out) {
        check_deadline();
        kc.second = together(mul(kc.second, inv));
    }
    return out;
}

long degree(const Expr& e, const Expr& var) {
    check_same_context(e, var);
    if (var.kind() != Kind::Symbol) throw UnsupportedDomainError("degree: the variable must be a symbol");
    Expr ex = expand(e);
    if (is_zero(ex)) return -1;  // documented: degree of 0 is -1
    long best = 0;
    std::vector<Expr> terms = ex.kind() == Kind::Add ? as<AddNode>(ex).terms : std::vector<Expr>{ex};
    for (auto& t : terms) {
        Num c;
        ExprMap<Expr> tf;
        if (is_number(t)) continue;
        term_factors(t, c, tf);
        for (auto& [b, k] : tf) {
            if (b == var) {
                if (!is_integer_number(k) || num_of(k).is_negative_real() || !num_of(k).fits_si())
                    throw UnsupportedDomainError("degree: the expression is not a polynomial in the variable");
                best = std::max(best, num_of(k).get_si());
            } else if (depends_on(b, var) || depends_on(k, var)) {
                throw UnsupportedDomainError("degree: the expression is not a polynomial in the variable");
            }
        }
    }
    return best;
}

bool is_rational_in_symbols(const Expr& e) {
    for (const Expr& n : postorder(e)) {
        switch (n.kind()) {
            case Kind::Number: case Kind::Symbol: case Kind::Add: case Kind::Mul:
                break;
            case Kind::Pow:
                if (!is_integer_number(as<PowNode>(n).exp) || is_number(as<PowNode>(n).base)) return false;
                break;
            default:
                return false;
        }
    }
    return true;
}

std::optional<bool> is_rational_zero(const Expr& e) {
    if (!is_rational_in_symbols(e)) return std::nullopt;
    return canonical_rf(e)->rf.n.is_zero();
}

}  // namespace wolfsymb
