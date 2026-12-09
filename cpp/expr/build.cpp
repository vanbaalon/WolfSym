// L0 constructors (PLAN-V4 §3.2, docs_external/semantics.md §4). Every builder returns
// an interned node in L0 normal form; the rules are cheap, terminating and
// idempotent. Nothing here expands products or evaluates functions beyond
// trivial exact values.
#include <algorithm>
#include <cmath>
#include <optional>

#include <flint/fmpz_factor.h>

#include "core/utf8.hpp"
#include "expr/expr.hpp"
#include "expr/small_vector.hpp"
#include "expr/traits.hpp"
#include "physics/special.hpp"
#include "integrate/rational.hpp"
#include "hypergeom/heads.hpp"
#include "hypergeom/appell.hpp"

namespace wolfsymb {

namespace {

// Interned without a candidate node: the vectors are copied (moved, for rvalues) only when the node is new.
Expr raw_pow(const Expr& b, const Expr& e) { return b.ctx()->make_pow(b, e); }
Expr raw_mul(Context* ctx, Num&& c, std::vector<Expr>&& f) { return ctx->make_mul(std::move(c), std::move(f)); }
Expr raw_mul(Context* ctx, const Num& c, const std::vector<Expr>& f) { return ctx->make_mul(c, f); }
Expr raw_call(Context* ctx, const Head* h, std::vector<Expr>&& args) { return ctx->make_call(h, std::move(args)); }
Expr raw_call(Context* ctx, const Head* h, const std::vector<Expr>& args) { return ctx->make_call(h, args); }

// Protected names: FacetIR reserves I and pi (v3 spec §5) and inf (infinity,
// as in 0..inf); EulerGamma is WolfSymb's constant gamma_E, Catalan Catalan's constant G.
bool is_reserved_symbol_name(const std::string& n) {
    return n == "I" || n == "pi" || n == "inf" || n == "EulerGamma" || n == "Catalan";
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

// Canonical grouping of numeric radicals (Mathematica: Sqrt[2] Sqrt[3] = Sqrt[6], 2^(1/3) 3^(1/3) = 6^(1/3)).
// Every factor N^x with N an integer > 1 (at most 128 bits) and x a rational in (0, 1) is split into primes;
// the exponent of each prime is summed over all such factors, its integer part goes into `coeff`, and the
// primes that share the same fractional exponent x are multiplied back into a single factor (prod p)^x.
// Runs only when two or more such factors are present (a single one is already canonical).
void merge_radical_factors(Context* ctx, Num& coeff, std::vector<Expr>& factors) {
    auto matches = [](const Expr& f) {
        if (f.kind() != Kind::Pow) return false;
        auto& p = as<PowNode>(f);
        if (!is_number(p.base) || !is_number(p.exp)) return false;
        const Num& b = num_of(p.base);
        const Num& x = num_of(p.exp);
        if (!b.is_integer() || !x.is_real() || x.is_integer()) return false;
        if (fmpz_cmp_si(fmpq_numref(b.re()), 1) <= 0 || fmpz_bits(fmpq_numref(b.re())) > 128) return false;
        return fmpq_sgn(x.re()) > 0 && fmpq_cmp_si(x.re(), 1) < 0;
    };
    size_t count = 0;
    for (auto& f : factors) count += matches(f);
    if (count < 2) return;
    std::vector<Expr> rest;
    std::vector<std::pair<Num, Num>> acc;  // prime, summed exponent
    for (auto& f : factors) {
        if (!matches(f)) {
            rest.push_back(f);
            continue;
        }
        auto& pw = as<PowNode>(f);
        fmpz_factor_t fac;
        fmpz_factor_init(fac);
        fmpz_factor(fac, fmpq_numref(num_of(pw.base).re()));
        for (slong i = 0; i < fac->num; ++i) {
            Num prime(fac->p + i);
            Num add = num_of(pw.exp) * Num((long)fac->exp[i]);
            bool found = false;
            for (auto& a : acc)
                if (a.first == prime) {
                    a.second = a.second + add;
                    found = true;
                    break;
                }
            if (!found) acc.emplace_back(prime, add);
        }
        fmpz_factor_clear(fac);
    }
    std::vector<Num> keys;      // distinct fractional exponents
    std::vector<Num> products;  // product of the primes sharing each
    fmpz_t fl;
    fmpq_t frac;
    fmpz_init(fl);
    fmpq_init(frac);
    for (auto& a : acc) {
        split_rational(a.second.re(), fl, frac);
        coeff = coeff * a.first.pow(fl);
        if (fmpq_is_zero(frac)) continue;
        Num key(frac, Num(0).im());
        bool found = false;
        for (size_t k = 0; k < keys.size(); ++k)
            if (keys[k] == key) {
                products[k] = products[k] * a.first;
                found = true;
                break;
            }
        if (!found) {
            keys.push_back(key);
            products.push_back(a.first);
        }
    }
    fmpz_clear(fl);
    fmpq_clear(frac);
    factors = std::move(rest);
    for (size_t k = 0; k < keys.size(); ++k) factors.push_back(raw_pow(number(ctx, products[k]), number(ctx, keys[k])));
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
    merge_radical_factors(ctx, coeff, factors);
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

Expr number(Context* ctx, Num v) { return ctx->intern_number(std::move(v)); }
Expr integer(Context* ctx, long v) { return number(ctx, Num(v)); }
Expr imaginary_unit(Context* ctx) { return number(ctx, Num::imaginary_unit()); }
// The constant e is represented as exp(1) (FacetIR has no `E` constant). A
// ConstantNode E exists only as the internal base key under which Mul combines
// exponentials: exp(a)*exp(b) -> E^(a+b) -> exp(a+b). It never leaves the builders.
static const Expr& e_base(Context* ctx) { return ctx->e_base(); }

Expr constant(Context* ctx, ConstantId id) {
    if (id == ConstantId::E) return call(ctx->builtin(Builtin::Exp), {ctx->one()}, ctx);
    return ctx->make_constant(id);
}

bool valid_identifier(const std::string& name) {
    // [A-Za-z][A-Za-z0-9]*, where the Unicode identifier letters of core/utf8.hpp count as letters and,
    // after the first letter, combining marks and subscripts may follow (x₁, x̄, v⃗)
    if (name.empty()) return false;
    for (size_t i = 0; i < name.size();) {
        char c = name[i];
        if (ascii_alpha(c) || (i > 0 && ascii_digit(c))) { ++i; continue; }
        size_t u = i == 0 ? utf8_letter_len(name, i) : utf8_continuation_len(name, i);
        if (!u) return false;
        i += u;
    }
    return true;
}

Expr symbol(Context* ctx, const std::string& name, uint32_t assumptions) {
    if (!valid_identifier(name))
        throw DeclarationConflictError("invalid symbol name '" + name +
                                       "': use letters and digits, starting with a letter "
                                       "('_' marks an index in FacetIR)");
    if (is_reserved_symbol_name(name))
        throw DeclarationConflictError("'" + name + "' is reserved for a built-in constant");
    return ctx->make_symbol(name, normalize_assumptions(assumptions));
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

namespace {

// Open-addressing index from a term node to its slot (nodes are canonical, so the pointer is the key).
// Replaces a node-based unordered_map, which allocated once per distinct term. Up to kLinear terms there is no
// table at all: a linear scan of the (few) terms is faster than allocating one.
struct TermIndex {
    static constexpr size_t kLinear = 8;
    std::vector<uint32_t> slots;  // slot + 1, 0 = empty; empty vector: linear mode
    size_t mask = 0;
    explicit TermIndex(size_t expected) {
        if (expected <= kLinear) return;
        size_t n = 16;
        while (n < expected * 2) n <<= 1;
        slots.assign(n, 0);
        mask = n - 1;
    }
    bool needs_grow(size_t terms) const { return slots.empty() ? terms > kLinear : terms * 2 > slots.size(); }
    // Slot of `key` in `rests`, or inserts it at position rests.size() (the caller appends) and returns -1.
    long find_or_insert(const std::vector<Expr>& rests, const Expr& key) {
        if (slots.empty()) {
            for (size_t i = 0; i < rests.size(); ++i)
                if (rests[i].get() == key.get()) return (long)i;
            return -1;
        }
        size_t h = (size_t)(key.hash() ^ (key.hash() >> 29)) & mask;
        while (slots[h]) {
            if (rests[slots[h] - 1].get() == key.get()) return (long)(slots[h] - 1);
            h = (h + 1) & mask;
        }
        slots[h] = (uint32_t)rests.size() + 1;
        return -1;
    }
    void grow(const std::vector<Expr>& rests) {
        size_t n = std::max<size_t>(32, slots.size() * 2);
        slots.assign(n, 0);
        mask = n - 1;
        for (size_t i = 0; i < rests.size(); ++i) {
            size_t h = (size_t)(rests[i].hash() ^ (rests[i].hash() >> 29)) & mask;
            while (slots[h]) h = (h + 1) & mask;
            slots[h] = (uint32_t)i + 1;
        }
    }
};

struct AddAcc {
    Context* ctx;
    Num constant{0};
    TermIndex index;
    std::vector<Expr> rests;
    std::vector<Num> coefs;
    explicit AddAcc(Context* c, size_t expected) : ctx(c), index(expected) {
        rests.reserve(expected);
        coefs.reserve(expected);
    }
    void push(const Num& c, const Expr& rest) {
        long at = index.find_or_insert(rests, rest);
        if (at < 0) {
            rests.push_back(rest);
            coefs.push_back(c);
            if (index.needs_grow(rests.size())) index.grow(rests);
        } else {
            coefs[(size_t)at] += c;
        }
    }
    // c * a, flattening sums and splitting numeric multiples off products.
    void feed(const Num& c, const Expr& a) {
        const bool unit = c.is_one();
        switch (a.kind()) {
            case Kind::Number:
                constant += unit ? num_of(a) : c * num_of(a);
                return;
            case Kind::Add: {
                auto& s = as<AddNode>(a);
                constant += unit ? s.constant : c * s.constant;
                for (size_t i = 0; i < s.terms.size(); ++i) push(unit ? s.coeffs[i] : c * s.coeffs[i], s.terms[i]);
                return;
            }
            case Kind::Mul: {
                // A numeric multiple of a sum is flattened into the sum.
                auto& m = as<MulNode>(a);
                if (m.factors.size() == 1 && m.factors[0].kind() == Kind::Add) {
                    auto& s = as<AddNode>(m.factors[0]);
                    Num mc = unit ? m.coeff : c * m.coeff;
                    constant += mc * s.constant;
                    for (size_t i = 0; i < s.terms.size(); ++i) push(mc * s.coeffs[i], s.terms[i]);
                    return;
                }
                auto [mc, rest] = split_coeff(a);
                push(unit ? mc : c * mc, rest);
                return;
            }
            default:
                push(c, a);
        }
    }
    Expr finish() {
        if (rests.size() <= 16) return finish_small();
        std::vector<size_t> keep;
        keep.reserve(rests.size());
        for (size_t i = 0; i < rests.size(); ++i)
            if (!coefs[i].is_zero()) keep.push_back(i);
        if (keep.empty()) return number(ctx, constant);
        if (keep.size() == 1 && constant.is_zero()) return scale(coefs[keep[0]], rests[keep[0]]);
        auto less = [&](size_t i, size_t j) { return compare_terms(rests[i], rests[j]) < 0; };
        // Terms fed from existing sums arrive as sorted runs (insertion order keeps them, also when terms
        // combine): a few runs are merged in O(n log runs) instead of sorting; unsorted input exits the scan
        // after a few dozen comparisons and is sorted as before (the result is the same order either way).
        std::vector<size_t> starts{0};
        for (size_t i = 1; i < keep.size() && starts.size() <= 16; ++i)
            if (less(keep[i], keep[i - 1])) starts.push_back(i);
        if (starts.size() > 16) {
            std::sort(keep.begin(), keep.end(), less);
        } else {
            starts.push_back(keep.size());
            while (starts.size() > 2) {  // merge neighbouring runs pairwise
                std::vector<size_t> next{0};
                for (size_t r = 0; r + 2 < starts.size(); r += 2) {
                    std::inplace_merge(keep.begin() + (long)starts[r], keep.begin() + (long)starts[r + 1],
                                       keep.begin() + (long)starts[r + 2], less);
                    next.push_back(starts[r + 2]);
                }
                if ((starts.size() - 1) % 2) next.push_back(starts.back());
                starts = std::move(next);
            }
        }
        std::vector<Num> k;
        std::vector<Expr> t;
        k.reserve(keep.size());
        t.reserve(keep.size());
        for (size_t i : keep) {
            k.push_back(std::move(coefs[i]));
            t.push_back(std::move(rests[i]));
        }
        return ctx->make_add(std::move(constant), std::move(k), std::move(t));
    }
    // finish() for a few terms: the zero terms are dropped and the rest sorted in place (insertion sort, the same
    // order as finish's sort since compare_terms orders distinct terms strictly), and the vectors become the node's.
    Expr finish_small() {
        size_t w = 0;
        for (size_t i = 0; i < rests.size(); ++i) {
            if (coefs[i].is_zero()) continue;
            if (w != i) {
                rests[w] = std::move(rests[i]);
                coefs[w] = std::move(coefs[i]);
            }
            ++w;
        }
        rests.resize(w);
        coefs.resize(w);
        if (w == 0) return number(ctx, constant);
        if (w == 1 && constant.is_zero()) return scale(coefs[0], rests[0]);
        for (size_t i = 1; i < w; ++i)
            for (size_t j = i; j > 0 && compare_terms(rests[j], rests[j - 1]) < 0; --j) {
                std::swap(rests[j], rests[j - 1]);
                std::swap(coefs[j], coefs[j - 1]);
            }
        return ctx->make_add(std::move(constant), std::move(coefs), std::move(rests));
    }
};

}  // namespace

static Expr add_impl(Context* ctx, const Expr* args, size_t nargs) {
    size_t expected = nargs;
    for (size_t i = 0; i < nargs; ++i)
        if (args[i].kind() == Kind::Add) expected += as<AddNode>(args[i]).terms.size();
    AddAcc acc(ctx, expected);
    const Num one(1);
    for (size_t i = 0; i < nargs; ++i) {
        if (args[i].ctx() != ctx) throw ContextMismatchError("expressions from different contexts cannot be combined; use wolfsymb.import_");
        acc.feed(one, args[i]);
    }
    return acc.finish();
}

Expr add(Context* ctx, const std::vector<Expr>& args) { return add_impl(ctx, args.data(), args.size()); }
// A braced list is read in place (no vector is allocated for it).
Expr add(Context* ctx, std::initializer_list<Expr> args) { return add_impl(ctx, args.begin(), args.size()); }

Expr add_weighted(Context* ctx, const Num& constant, const std::vector<Num>& coeffs, const std::vector<Expr>& terms) {
    AddAcc acc(ctx, terms.size());
    acc.constant = constant;
    for (size_t i = 0; i < terms.size(); ++i) {
        if (terms[i].ctx() != ctx) throw ContextMismatchError("expressions from different contexts cannot be combined; use wolfsymb.import_");
        acc.feed(coeffs[i], terms[i]);
    }
    return acc.finish();
}


// ---------------------------------------------------------------- numeric powers with a shared exponent
//
// Mathematica 15.0.1 merges powers of numeric bases that have the same exponent when the product is evaluated:
// 2^x 3^x -> 6^x, 2^I 3^I -> 6^I, (2/3)^x 3^x -> 2^x, 2^x Pi^x -> (2 Pi)^x, 2^n (1+Sqrt[5])^n -> (2 (1+Sqrt[5]))^n,
// Sqrt[3] Sqrt[Pi] -> Sqrt[3 Pi]; it does not merge x^n y^n, 2^x 3^(2x), (-2)^x (-3)^x or integer powers.
// Rational bases are oriented by the sign of the exponent: 2^(-x) 3^x -> (3/2)^x, 2^(-x) 3^(-x) -> 6^(-x), and
// a single (1/q)^x is q^(-x), (a/b)^(-x) is (b/a)^x. Checked against Mathematica on a table of ~100 inputs.

bool looks_negative(const Expr& u);
static Expr negated(const Expr& u);

// Value of a closed real numeric expression (numbers, Pi, e, sums, products, powers with a real numeric
// exponent of positive bases); false when it is not one, or when a sum cancels too much for a safe sign.
static bool closed_real_value(const Expr& e, double& v, int depth = 0) {
    if (depth > 12) return false;
    switch (e.kind()) {
        case Kind::Number: {
            const Num& n = num_of(e);
            if (!n.is_real()) return false;
            v = fmpq_get_d(n.re());
            return std::isfinite(v);
        }
        case Kind::Constant:
            switch (as<ConstantNode>(e).id) {
                case ConstantId::Pi: v = 3.14159265358979323846; return true;
                case ConstantId::E: v = 2.71828182845904523536; return true;
                default: return false;
            }
        case Kind::Add: {
            auto& a = as<AddNode>(e);
            double sum = 0, mag = 0, c;
            if (!a.constant.is_real()) return false;
            c = fmpq_get_d(a.constant.re());
            sum += c;
            mag += std::fabs(c);
            for (size_t i = 0; i < a.terms.size(); ++i) {
                double t;
                if (!a.coeffs[i].is_real() || !closed_real_value(a.terms[i], t, depth + 1)) return false;
                t *= fmpq_get_d(a.coeffs[i].re());
                sum += t;
                mag += std::fabs(t);
            }
            if (!std::isfinite(sum) || std::fabs(sum) <= 1e-9 * mag) return false;
            v = sum;
            return true;
        }
        case Kind::Mul: {
            auto& m = as<MulNode>(e);
            if (!m.coeff.is_real()) return false;
            double prod = fmpq_get_d(m.coeff.re());
            for (auto& f : m.factors) {
                double t;
                if (!closed_real_value(f, t, depth + 1)) return false;
                prod *= t;
            }
            if (!std::isfinite(prod)) return false;
            v = prod;
            return true;
        }
        case Kind::Pow: {
            auto& p = as<PowNode>(e);
            double b;
            if (!is_number(p.exp) || !num_of(p.exp).is_real() || !closed_real_value(p.base, b, depth + 1)) return false;
            double x = fmpq_get_d(num_of(p.exp).re());
            if (b <= 0 && !num_of(p.exp).is_integer()) return false;
            v = std::pow(b, x);
            return std::isfinite(v) && v != 0;
        }
        default:
            return false;
    }
}

static bool closed_positive(const Expr& e) {
    double v;
    return closed_real_value(e, v) && v > 0;
}

static bool positive_rational_number(const Expr& b) {
    return is_number(b) && num_of(b).is_real() && fmpq_sgn(num_of(b).re()) > 0;
}

// The reciprocal of a positive rational number.
static Expr rational_inverse(Context* ctx, const Expr& b) {
    Num r = Num(1) / num_of(b);
    return number(ctx, r);
}

// b^e for a positive rational b != 1 and an exponent that is neither an integer nor a real rational number,
// in Mathematica's orientation.
static Expr rational_power_symbolic(Context* ctx, const Expr& b, const Expr& e) {
    const Num& bv = num_of(b);
    if (fmpz_is_one(fmpq_numref(bv.re()))) {  // (1/q)^e = q^(-e)
        Expr q = number(ctx, Num(fmpq_denref(bv.re())));
        return raw_pow(q, negated(e));
    }
    if (!fmpz_is_one(fmpq_denref(bv.re())) && looks_negative(e)) return raw_pow(rational_inverse(ctx, b), negated(e));
    return raw_pow(b, e);
}

static bool symbolic_exponent(const Expr& e) {
    if (!is_number(e)) return true;
    return !num_of(e).is_real();
}

// Merge the factors b_i^e with numeric bases and a common exponent (see above). `factors` holds Pow nodes.
static bool merge_numeric_powers(Context* ctx, std::vector<Expr>& factors) {
    struct Cand {
        size_t at;
        Expr base, exp;     // as stored
        int sign;           // sign of the stored exponent (-1 when it looks negative)
        bool rational, negative_base;
    };
    std::vector<Cand> cands;
    for (size_t i = 0; i < factors.size(); ++i) {
        const Expr& f = factors[i];
        if (f.kind() != Kind::Pow) continue;
        auto& p = as<PowNode>(f);
        bool numeric_exp = is_number(p.exp) && num_of(p.exp).is_real();
        if (numeric_exp && num_of(p.exp).is_integer()) continue;
        Cand c;
        c.at = i;
        c.base = p.base;
        c.exp = p.exp;
        c.negative_base = false;
        if (is_number(p.base)) {
            const Num& bn = num_of(p.base);
            if (!bn.is_real() || bn.is_zero() || bn.is_one()) continue;
            c.rational = true;
            c.negative_base = fmpq_sgn(bn.re()) < 0;
        } else if (p.base.kind() != Kind::Symbol && p.base.kind() != Kind::Call) {
            double v;
            if (!closed_real_value(p.base, v)) continue;
            c.rational = false;
            c.negative_base = v < 0;
        } else {
            continue;
        }
        if (c.negative_base && numeric_exp) continue;
        c.sign = (!numeric_exp && looks_negative(p.exp)) ? -1 : 1;
        cands.push_back(std::move(c));
    }
    if (cands.size() < 2) return false;
    std::vector<bool> done(cands.size(), false);
    std::vector<size_t> drop;
    std::vector<Expr> added;
    for (size_t i = 0; i < cands.size(); ++i) {
        if (done[i]) continue;
        // the group of i: candidates whose exponent agrees up to the orientation of rational bases
        Expr E;       // exponent of the merged power
        int sigma = 1;
        // orientation: that of the non-rational members (they must agree), else positive
        std::vector<size_t> grp;
        auto absexp = [&](const Cand& c) { return c.sign < 0 ? negated(c.exp) : c.exp; };
        Expr ai = absexp(cands[i]);
        for (size_t j = i; j < cands.size(); ++j) {
            if (done[j]) continue;
            if (cands[j].negative_base) continue;
            if (absexp(cands[j]) == ai) grp.push_back(j);
        }
        if (grp.empty()) continue;
        bool have_nr = false, ok = true;
        for (size_t j : grp)
            if (!cands[j].rational) {
                if (!have_nr) sigma = cands[j].sign;
                else if (cands[j].sign != sigma) ok = false;
                have_nr = true;
            }
        if (!ok) continue;
        bool numeric_exp = is_number(cands[i].exp) && num_of(cands[i].exp).is_real();
        if (numeric_exp && !have_nr) continue;  // rational bases to a rational power: merge_radical_factors' job
        E = sigma < 0 ? negated(ai) : ai;
        std::vector<Expr> bases;
        for (size_t j : grp) {
            const Cand& c = cands[j];
            if (c.rational && c.sign != sigma && !numeric_exp) bases.push_back(rational_inverse(ctx, c.base));
            else bases.push_back(c.base);
        }
        // one negative base with exactly this exponent joins the group (a product of two negatives would differ)
        size_t joined = cands.size();
        for (size_t j = 0; j < cands.size() && !numeric_exp; ++j)
            if (!done[j] && cands[j].negative_base && cands[j].exp == E) {
                bases.push_back(cands[j].base);
                joined = j;
                break;
            }
        if (grp.size() + (joined < cands.size() ? 1 : 0) < 2) continue;
        if (joined < cands.size()) {
            done[joined] = true;
            drop.push_back(cands[joined].at);
        }
        for (size_t j : grp) {
            done[j] = true;
            drop.push_back(cands[j].at);
        }
        Expr B = mul(ctx, bases);
        if (is_one(B)) continue;
        if (is_number(B)) {
            if (positive_rational_number(B) && !numeric_exp) added.push_back(rational_power_symbolic(ctx, B, E));
            else added.push_back(raw_pow(B, E));
        } else {
            added.push_back(raw_pow(B, E));
        }
    }
    if (drop.empty()) return false;
    // groups dropped with no replacement (product 1) are handled by `added` lacking an entry
    std::sort(drop.begin(), drop.end());
    std::vector<Expr> out;
    out.reserve(factors.size());
    for (size_t i = 0, d = 0; i < factors.size(); ++i) {
        if (d < drop.size() && drop[d] == i) {
            ++d;
            continue;
        }
        out.push_back(factors[i]);
    }
    for (auto& a : added) out.push_back(a);
    factors = std::move(out);
    return true;
}

// ---------------------------------------------------------------- Mul

namespace {

// The factors of a product grouped by base, in order of first occurrence. Products are fed depth first and in
// order (a merged numeric power's constituents in reverse), as the work stack of the original loop did.
struct MulAcc {
    struct Ent {
        Expr b, e, lone;  // lone: the factor itself while the base occurred once, else empty
    };
    static constexpr size_t kLinear = 24;
    Context* ctx;
    Num coeff{1};
    SmallVector<Ent, 8> ents;
    ExprMap<size_t> index;  // base -> position, used only once there are many bases (a linear scan before)

    MulAcc(Context* c, size_t expected) : ctx(c) { ents.reserve(expected + 2); }

    void feed(const Expr& f) {
        if (f.ctx() != ctx) throw ContextMismatchError("expressions from different contexts cannot be combined; use wolfsymb.import_");
        switch (f.kind()) {
            case Kind::Number:
                coeff *= num_of(f);
                return;
            case Kind::Mul: {
                auto& m = as<MulNode>(f);
                coeff *= m.coeff;
                for (auto& g : m.factors) feed(g);
                return;
            }
            default:
                break;
        }
        // A merged numeric power ((2 (1 + Sqrt[5]))^n, Sqrt[2 Pi]) is taken apart again so that its
        // constituents combine with the other factors (Sqrt[2] Sqrt[2 Pi] = 2 Sqrt[Pi]); merge_numeric_powers
        // puts the result back together at the end.
        if (f.kind() == Kind::Pow) {
            auto& pw = as<PowNode>(f);
            if (pw.base.kind() == Kind::Mul && !(is_number(pw.exp) && num_of(pw.exp).is_integer())) {
                auto& bm = as<MulNode>(pw.base);
                bool positive = bm.coeff.is_positive_real() && closed_positive(pw.base);
                for (auto& g : bm.factors) positive = positive && closed_positive(g);
                if (positive) {
                    std::vector<Expr> parts;
                    parts.reserve(bm.factors.size() + 1);
                    parts.push_back(pow(number(ctx, bm.coeff), pw.exp));
                    for (auto& g : bm.factors) parts.push_back(pow(g, pw.exp));
                    for (auto it = parts.rbegin(); it != parts.rend(); ++it) feed(*it);
                    return;
                }
            }
        }
        auto [b, e] = split_power(f);
        size_t at = ents.size();
        if (ents.size() <= kLinear) {
            for (size_t i = 0; i < ents.size(); ++i)
                if (ents[i].b.get() == b.get()) {
                    at = i;
                    break;
                }
        } else {
            if (index.empty())
                for (size_t i = 0; i < ents.size(); ++i) index.emplace(ents[i].b, i);
            if (auto it = index.find(b); it != index.end()) at = it->second;
        }
        if (at == ents.size()) {
            if (!index.empty()) index.emplace(b, ents.size());
            ents.push_back({std::move(b), std::move(e), f.kind() == Kind::Pow ? f : Expr()});
        } else {
            ents[at].e = add(ents[at].e, e);
            ents[at].lone = Expr();
        }
    }
};

}  // namespace

static Expr mul_impl(Context* ctx, const Expr* args, size_t nargs, int depth) {
    MulAcc acc(ctx, nargs);
    for (size_t i = 0; i < nargs; ++i) acc.feed(args[i]);
    Num coeff = std::move(acc.coeff);
    if (coeff.is_zero()) return ctx->zero();
    std::vector<Expr> factors, again;
    factors.reserve(acc.ents.size());
    for (auto& ent : acc.ents) {
        // a power that occurs once is already canonical (this also keeps merged numeric powers from being split again)
        Expr r = ent.lone ? ent.lone : pow(ent.b, ent.e);
        switch (r.kind()) {
            case Kind::Number:
                coeff *= num_of(r);
                break;
            case Kind::Mul: {
                auto& m = as<MulNode>(r);
                coeff *= m.coeff;
                for (auto& g : m.factors) {
                    if (split_power(g).first == ent.b) factors.push_back(g);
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
        return mul_impl(ctx, next.data(), next.size(), depth + 1);
    }
    factors.insert(factors.end(), again.begin(), again.end());
    merge_radical_factors(ctx, coeff, factors);
    if (merge_numeric_powers(ctx, factors) && depth < 16) {  // a merged base may meet a power of the same base
        std::vector<Expr> next;
        next.reserve(factors.size() + 1);
        next.push_back(number(ctx, coeff));
        next.insert(next.end(), factors.begin(), factors.end());
        return mul_impl(ctx, next.data(), next.size(), depth + 1);
    }
    if (coeff.is_zero()) return ctx->zero();
    if (factors.empty()) return number(ctx, coeff);
    std::sort(factors.begin(), factors.end(),
              [](const Expr& x, const Expr& y) { return compare_factors(x, y) < 0; });
    if (factors.size() == 1 && coeff.is_one()) return factors[0];
    return raw_mul(ctx, std::move(coeff), std::move(factors));
}

Expr mul(Context* ctx, const std::vector<Expr>& args) { return mul_impl(ctx, args.data(), args.size(), 0); }
// A braced list is read in place (no vector is allocated for it).
Expr mul(Context* ctx, std::initializer_list<Expr> args) { return mul_impl(ctx, args.begin(), args.size(), 0); }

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
            if (!is_number(e)) return positive_rational_number(b) ? rational_power_symbolic(ctx, b, e) : raw_pow(b, e);
            const Num& ev = num_of(e);
            if (ev.is_integer()) return number(ctx, bv.pow(fmpq_numref(ev.re())));
            if (bv.is_zero()) {
                if (!ev.is_real()) return raw_pow(b, e);
                if (fmpq_sgn(ev.re()) > 0) return ctx->zero();
                throw DivisionByZeroError("0 raised to a negative power");
            }
            if (ev.is_real() && bv.is_real()) return radical(ctx, bv, ev);
            if (bv.is_real() && positive_rational_number(b)) return rational_power_symbolic(ctx, b, e);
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
            // (c f1 ... fk)^e splits the positive numeric content from the rest, as Mathematica does:
            // (2 x)^n = 2^n x^n, (2 Pi x)^n = (2 Pi)^n x^n, (-2 x)^n = 2^n (-x)^n, (3 x y)^n = 3^n (x y)^n,
            // Sqrt[Pi x] = Sqrt[Pi] Sqrt[x]; but ((1 + Sqrt[5])/2)^n, (2 Pi)^n and Sqrt[2 (1 + Sqrt[5])] stay whole
            // (the numeric powers are merged back by mul).
            const bool real_exp = is_number(e) && num_of(e).is_real();
            if (!m.coeff.is_real()) return raw_pow(b, e);
            std::vector<Expr> numeric, symbolic, split;
            for (auto& f : m.factors) {
                bool rational_power = f.kind() == Kind::Pow && positive_rational_number(as<PowNode>(f).base) && is_number(as<PowNode>(f).exp);
                double fv;
                if (rational_power) split.push_back(f);
                else if (closed_real_value(f, fv)) {
                    if (fv < 0) {  // a negative numeric factor: leave the branch alone
                        if (!real_exp) return raw_pow(b, e);
                        symbolic.push_back(f);
                    } else {
                        numeric.push_back(f);
                    }
                } else {
                    symbolic.push_back(f);
                }
            }
            if (real_exp && symbolic.empty()) {  // a purely numeric product to a rational power
                if (m.coeff.is_positive_real() && !m.coeff.is_one()) {
                    Expr pc = pow(number(ctx, m.coeff), e);
                    // (2 (1 + Sqrt[5]))^(1/2) stays whole (numeric rest that is not a radical, nothing to extract);
                    // this is also the form mul builds when it merges Sqrt[2] Sqrt[1 + Sqrt[5]]
                    if (pc.kind() == Kind::Pow && as<PowNode>(pc).base == number(ctx, m.coeff)) {
                        bool special = false;
                        for (auto& f : m.factors)
                            if (!(f.kind() == Kind::Pow && is_number(as<PowNode>(f).base))) special = true;
                        if (special && closed_positive(b)) return raw_pow(b, e);
                    }
                    Expr rest = m.factors.size() == 1 ? m.factors[0] : raw_mul(ctx, Num(1), m.factors);
                    return mul(pc, pow(rest, e));
                }
                return raw_pow(b, e);
            }
            Num c = m.coeff;
            bool negative = c.is_negative_real();
            if (negative) {
                if (symbolic.empty()) return raw_pow(b, e);
                c = -c;
            }
            if (c.is_one() && numeric.empty() && split.empty()) return raw_pow(b, e);
            if (!real_exp && !negative && symbolic.empty() && split.empty()) return raw_pow(b, e);
            std::vector<Expr> parts;
            if (!c.is_one() || !numeric.empty()) {
                numeric.insert(numeric.begin(), number(ctx, c));
                Expr nb = mul(ctx, numeric);
                parts.push_back(is_number(nb) || real_exp ? pow(nb, e) : raw_pow(nb, e));
            }
            for (auto& f : split) parts.push_back(pow(f, e));
            if (!symbolic.empty() || negative) {
                Expr sb;
                if (symbolic.size() == 1 && !negative) sb = symbolic[0];
                else sb = raw_mul(ctx, negative ? Num(-1) : Num(1), symbolic);
                parts.push_back(symbolic.size() == 1 && !negative ? pow(sb, e) : raw_pow(sb, e));
            }
            return mul(ctx, parts);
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

// asin(v), acos(v), atan(v) for v = q or q*sqrt(n) (q rational, n a positive integer) whose angle is a multiple of
// pi/12 with denominator 1, 2, 3, 4 or 6: v^2 in {0, 1/4, 1/2, 3/4, 1} (sine) or {0, 1/3, 1, 3} (tangent).
// Cheap and terminating (a structural match on canonical radicals), so an L0 rule.
static bool inverse_trig_value(Context* ctx, Builtin b, const Expr& x, Expr& out) {
    Num q, n(1);
    if (x.kind() == Kind::Number) {
        q = num_of(x);
    } else if (x.kind() == Kind::Pow) {
        auto& p = as<PowNode>(x);
        if (!is_integer_number(p.base) || !is_number(p.exp) || num_of(p.exp) != Num(1, 2)) return false;
        q = Num(1);
        n = num_of(p.base);
        if (!n.is_positive_real()) return false;
    } else if (x.kind() == Kind::Mul) {
        auto& m = as<MulNode>(x);
        if (m.factors.size() != 1 || m.factors[0].kind() != Kind::Pow) return false;
        auto& p = as<PowNode>(m.factors[0]);
        if (!is_integer_number(p.base) || !is_number(p.exp) || num_of(p.exp) != Num(1, 2)) return false;
        q = m.coeff;
        n = num_of(p.base);
        if (!n.is_positive_real()) return false;
    } else {
        return false;
    }
    if (!q.is_real()) return false;
    int sign = q.is_negative_real() ? -1 : 1;
    Num v2 = q * q * n;
    long twelfths = -1;
    if (b == Builtin::ATan) {
        if (v2.is_zero()) twelfths = 0;
        else if (v2 == Num(1, 3)) twelfths = 2;
        else if (v2 == Num(1)) twelfths = 3;
        else if (v2 == Num(3)) twelfths = 4;
    } else {
        if (v2.is_zero()) twelfths = 0;
        else if (v2 == Num(1, 4)) twelfths = 2;
        else if (v2 == Num(1, 2)) twelfths = 3;
        else if (v2 == Num(3, 4)) twelfths = 4;
        else if (v2 == Num(1)) twelfths = 6;
    }
    if (twelfths < 0) return false;
    Num angle = Num(sign * twelfths, 12);              // asin / atan, in units of pi
    if (b == Builtin::ACos) angle = Num(1, 2) - angle;  // acos(v) = pi/2 - asin(v)
    out = angle.is_zero() ? ctx->zero() : mul(number(ctx, angle), constant(ctx, ConstantId::Pi));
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

// ---------------------------------------------------------------- complex projections (GFX-CORE-001)

// Values known to be real: real numbers and constants, real-assumed symbols, projections, and sums,
// products, integer powers and real elementary functions of such.
bool is_known_real(const Expr& e, int depth) {
    if (depth > 64) return false;
    switch (e.kind()) {
        case Kind::Number: return num_of(e).is_real();
        case Kind::Constant: return true;
        case Kind::Symbol: return (as<SymbolNode>(e).assumptions & kReal) != 0;
        case Kind::Add: {
            auto& a = as<AddNode>(e);
            if (!a.constant.is_real()) return false;
            for (size_t i = 0; i < a.terms.size(); ++i)
                if (!a.coeffs[i].is_real() || !is_known_real(a.terms[i], depth + 1)) return false;
            return true;
        }
        case Kind::Mul: {
            auto& m = as<MulNode>(e);
            if (!m.coeff.is_real()) return false;
            for (auto& f : m.factors)
                if (!is_known_real(f, depth + 1)) return false;
            return true;
        }
        case Kind::Pow: {
            auto& p = as<PowNode>(e);
            return is_integer_number(p.exp) && is_known_real(p.base, depth + 1);
        }
        case Kind::Call: {
            auto& c = as<CallNode>(e);
            if (c.head->is_derivative()) return false;
            if (c.head->special == Special::Min || c.head->special == Special::Max) return true;
            switch (c.head->builtin) {
                case Builtin::Re: case Builtin::Im: case Builtin::Abs: case Builtin::Arg: case Builtin::ATan2:
                case Builtin::Floor: case Builtin::Ceil: case Builtin::Truncate: case Builtin::Round:
                case Builtin::FractionalPart: case Builtin::Sign: case Builtin::UnitStep:
                    return true;
                case Builtin::Exp: case Builtin::Sin: case Builtin::Cos: case Builtin::Tan: case Builtin::Sinh:
                case Builtin::Cosh: case Builtin::Tanh: case Builtin::ATan: case Builtin::ASinh:
                case Builtin::Erf: case Builtin::Erfc: case Builtin::AiryAi: case Builtin::AiryBi:
                case Builtin::AiryAiPrime: case Builtin::AiryBiPrime: case Builtin::SinIntegral:
                case Builtin::SinhIntegral: case Builtin::Erfi: case Builtin::FresnelS: case Builtin::FresnelC:
                case Builtin::Sec: case Builtin::Csc: case Builtin::Cot: case Builtin::Sech: case Builtin::Csch:
                case Builtin::Coth:
                    return is_known_real(c.args[0], depth + 1);
                default: return false;
            }
        }
        default: return false;
    }
}

namespace {

int known_sign(const Expr& e) {  // +1 / -1 when known, 0 otherwise
    if (e.kind() == Kind::Number) {
        const Num& n = num_of(e);
        return n.is_positive_real() ? 1 : n.is_negative_real() ? -1 : 0;
    }
    if (e.kind() == Kind::Constant) return 1;
    if (e.kind() == Kind::Symbol) {
        uint32_t a = as<SymbolNode>(e).assumptions;
        return (a & kPositive) ? 1 : (a & kNegative) ? -1 : 0;
    }
    return 0;
}

Num real_part(const Num& n) { fmpq_t z; fmpq_init(z); Num r(n.re(), z); fmpq_clear(z); return r; }
Num imag_part(const Num& n) { fmpq_t z; fmpq_init(z); Num r(n.im(), z); fmpq_clear(z); return r; }

const Head* builtin_head(Context* ctx, Builtin b) { return ctx->builtin(b); }

// atan2(y, x) for real numbers y, x, with the principal branch; (0, 0) stays unevaluated (undefined).
std::optional<Expr> atan2_numbers(Context* ctx, const Num& y, const Num& x) {
    Expr pi = constant(ctx, ConstantId::Pi);
    int sx = fmpq_sgn(x.re()), sy = fmpq_sgn(y.re());
    if (sx == 0 && sy == 0) return std::nullopt;
    if (sx == 0) return mul(number(ctx, Num(sy, 2)), pi);
    if (sy == 0) return sx > 0 ? ctx->zero() : pi;
    if (y == x) return mul(number(ctx, sx > 0 ? Num(1, 4) : Num(-3, 4)), pi);
    if (y == -x) return mul(number(ctx, sx > 0 ? Num(-1, 4) : Num(3, 4)), pi);
    Expr t = call(builtin_head(ctx, Builtin::ATan), {number(ctx, y / x)}, ctx);
    if (sx > 0) return t;
    return sy > 0 ? add(t, pi) : sub(t, pi);
}

std::optional<Expr> fold_projection(const Head* head, const Expr& x, Context* ctx) {
    Builtin b = head->builtin;
    auto self = [&](const Expr& u) { return call(head, {u}, ctx); };
    auto inner_is = [&](Builtin k) {
        return x.kind() == Kind::Call && as<CallNode>(x).head->builtin == k && !as<CallNode>(x).head->is_derivative();
    };
    if (is_number(x)) {
        const Num& n = num_of(x);
        switch (b) {
            case Builtin::Re: return number(ctx, real_part(n));
            case Builtin::Im: return number(ctx, imag_part(n));
            case Builtin::Conjugate: return number(ctx, n.conj());
            case Builtin::Abs:
                if (n.is_real()) return number(ctx, n.is_negative_real() ? -n : n);
                return pow(number(ctx, n.abs2()), ctx->half());
            case Builtin::Arg:
                if (n.is_zero()) return std::nullopt;   // undefined: stays arg(0)
                return atan2_numbers(ctx, imag_part(n), real_part(n));
            default: return std::nullopt;
        }
    }
    bool real = is_known_real(x, 0);
    int sign = known_sign(x);
    // Gaussian coefficients times known-real parts: re/im/conjugate act on the coefficients
    // (re(3 I x^2 + 2 x) = 2 x for real x); re and im are additive, so this is exact.
    if (!real && (b == Builtin::Re || b == Builtin::Im || b == Builtin::Conjugate)) {
        auto part = [&](const Num& c) {
            return b == Builtin::Re ? real_part(c) : b == Builtin::Im ? imag_part(c) : c.conj();
        };
        if (x.kind() == Kind::Add) {
            auto& a = as<AddNode>(x);
            bool all_real = true;
            for (auto& t : a.terms) all_real = all_real && is_known_real(t, 1);
            if (all_real) {
                std::vector<Expr> parts{number(ctx, part(a.constant))};
                for (size_t i = 0; i < a.terms.size(); ++i) parts.push_back(scale(part(a.coeffs[i]), a.terms[i]));
                return add(ctx, parts);
            }
        }
        if (x.kind() == Kind::Mul && !as<MulNode>(x).coeff.is_real()) {
            auto& m = as<MulNode>(x);
            Expr rest = m.factors.size() == 1 ? m.factors[0] : make_mul_l0(ctx, Num(1), m.factors);
            if (is_known_real(rest, 1)) return scale(part(m.coeff), rest);
        }
    }
    switch (b) {
        case Builtin::Re:
            if (real) return x;
            if (inner_is(Builtin::Conjugate)) return self(as<CallNode>(x).args[0]);
            break;
        case Builtin::Im:
            if (real) return ctx->zero();
            if (inner_is(Builtin::Conjugate)) return neg(self(as<CallNode>(x).args[0]));
            break;
        case Builtin::Conjugate:
            if (real) return x;
            if (inner_is(Builtin::Conjugate)) return as<CallNode>(x).args[0];
            if (x.kind() == Kind::Mul && !as<MulNode>(x).coeff.is_one()) {  // conj(c u) = conj(c) conj(u)
                auto& m = as<MulNode>(x);
                Expr rest = m.factors.size() == 1 ? m.factors[0] : make_mul_l0(ctx, Num(1), m.factors);
                return scale(m.coeff.conj(), self(rest));
            }
            break;
        case Builtin::Abs:
            if (sign > 0) return x;
            if (sign < 0) return neg(x);
            if (inner_is(Builtin::Abs)) return x;
            if (inner_is(Builtin::Conjugate)) return self(as<CallNode>(x).args[0]);
            break;
        case Builtin::Arg:
            if (sign > 0) return ctx->zero();
            if (sign < 0) return constant(ctx, ConstantId::Pi);
            if (inner_is(Builtin::Abs)) return std::nullopt;   // arg(|z|) is 0 except at z = 0: keep
            break;
        default: break;
    }
    // Real numeric factors: re(r u) = r re(u), im(r u) = r im(u), abs(r u) = |r| abs(u),
    // arg(r u) = arg(u) for r > 0.
    if (x.kind() == Kind::Mul && as<MulNode>(x).coeff.is_real() && !as<MulNode>(x).coeff.is_one()) {
        auto& m = as<MulNode>(x);
        Expr rest = m.factors.size() == 1 ? m.factors[0] : make_mul_l0(ctx, Num(1), m.factors);
        const Num& r = m.coeff;
        switch (b) {
            case Builtin::Re: case Builtin::Im: return scale(r, self(rest));
            case Builtin::Abs: return scale(r.is_negative_real() ? -r : r, self(rest));
            case Builtin::Arg: if (r.is_positive_real()) return self(rest); break;
            default: break;
        }
    }
    return std::nullopt;
}

// ---------------------------------------------------------------- predicates and piecewise (GFX-CORE-002)

Expr bool_value(Context* ctx, bool v) { return raw_call(ctx, ctx->builtin(v ? Builtin::True : Builtin::False), {}); }

bool is_bool(const Expr& e, bool v) {
    return e.kind() == Kind::Call && as<CallNode>(e).head->builtin == (v ? Builtin::True : Builtin::False);
}

std::optional<Expr> fold_predicate(const Head* head, const std::vector<Expr>& args, Context* ctx) {
    switch (head->builtin) {
        case Builtin::True: case Builtin::False: return std::nullopt;
        case Builtin::Not: {
            const Expr& c = args[0];
            if (is_bool(c, true)) return bool_value(ctx, false);
            if (is_bool(c, false)) return bool_value(ctx, true);
            if (c.kind() == Kind::Call && as<CallNode>(c).head->builtin == Builtin::Not) return as<CallNode>(c).args[0];
            return std::nullopt;
        }
        case Builtin::Lt: case Builtin::Le: {
            const Expr& a = args[0];
            const Expr& b = args[1];
            if (is_number(a) && is_number(b)) {
                if (!num_of(a).is_real() || !num_of(b).is_real())
                    throw UnsupportedDomainError("'" + head->name + "' orders real values; a non-real number was given");
                int c = num_of(a).compare(num_of(b));
                return bool_value(ctx, head->builtin == Builtin::Lt ? c < 0 : c <= 0);
            }
            if (a == b) return bool_value(ctx, head->builtin == Builtin::Le);
            return std::nullopt;
        }
        case Builtin::Eq: case Builtin::Ne: {
            const Expr& a = args[0];
            const Expr& b = args[1];
            bool eq = head->builtin == Builtin::Eq;
            if (a == b) return bool_value(ctx, eq);
            if (is_number(a) && is_number(b)) return bool_value(ctx, eq ? num_of(a) == num_of(b) : num_of(a) != num_of(b));
            if (compare(a, b) > 0) return raw_call(ctx, head, {b, a});  // symmetric: canonical argument order
            return std::nullopt;
        }
        default: return std::nullopt;
    }
}

// and/or: flattened, identity elements dropped, absorbing elements decide, duplicates removed,
// canonical order; no argument gives the identity, one argument itself.
Expr logic_call(const Head* head, const std::vector<Expr>& args, Context* ctx) {
    bool is_and = head->special == Special::And;
    std::vector<Expr> flat;
    ExprSet seen;
    std::vector<Expr> stack(args.rbegin(), args.rend());
    while (!stack.empty()) {
        Expr a = stack.back();
        stack.pop_back();
        if (a.kind() == Kind::Call && as<CallNode>(a).head == head) {
            auto& inner = as<CallNode>(a).args;
            for (auto it = inner.rbegin(); it != inner.rend(); ++it) stack.push_back(*it);
            continue;
        }
        if (is_bool(a, is_and)) continue;                        // and(true, c) = c
        if (is_bool(a, !is_and)) return bool_value(ctx, !is_and);  // and(false, c) = false
        if (seen.insert(a).second) flat.push_back(a);
    }
    if (flat.empty()) return bool_value(ctx, is_and);
    if (flat.size() == 1) return flat[0];
    std::sort(flat.begin(), flat.end(), [](const Expr& x, const Expr& y) { return compare(x, y) < 0; });
    return raw_call(ctx, head, flat);
}

// piecewise(v1, c1, ..., vk, ck, default): branches whose condition is false are dropped; a true
// condition ends the list (later branches cannot be reached); no branch left gives the default.
Expr piecewise_call(const Head* head, const std::vector<Expr>& args, Context* ctx) {
    if (args.size() % 2 == 0)
        throw ArityError("piecewise takes value, condition pairs and a default: piecewise(v1, c1, ..., default)");
    std::vector<Expr> out;
    Expr deflt = args.back();
    for (size_t i = 0; i + 1 < args.size(); i += 2) {
        const Expr& v = args[i];
        const Expr& c = args[i + 1];
        if (is_bool(c, false)) continue;
        if (is_bool(c, true)) { deflt = v; break; }
        out.push_back(v);
        out.push_back(c);
    }
    if (out.empty()) return deflt;
    out.push_back(deflt);
    return raw_call(ctx, head, out);
}

// ---------------------------------------------------------------- real scalar helpers (GFX-CORE-003)

bool is_rounding(Builtin b) {
    return b == Builtin::Floor || b == Builtin::Ceil || b == Builtin::Truncate || b == Builtin::Round;
}

// floor/ceil/truncate/round of a rational; round is ties-to-even.
Num round_rational(Builtin b, const Num& x) {
    fmpz_t q;
    fmpz_init(q);
    const fmpz* n = fmpq_numref(x.re());
    const fmpz* d = fmpq_denref(x.re());
    switch (b) {
        case Builtin::Floor: fmpz_fdiv_q(q, n, d); break;
        case Builtin::Ceil: fmpz_cdiv_q(q, n, d); break;
        case Builtin::Truncate: fmpz_tdiv_q(q, n, d); break;
        default: {  // round: floor(x + 1/2), then to even on an exact tie
            fmpz_t n2, d2;
            fmpz_init(n2);
            fmpz_init(d2);
            fmpz_mul_ui(n2, n, 2);
            fmpz_add(n2, n2, d);
            fmpz_mul_ui(d2, d, 2);
            fmpz_fdiv_q(q, n2, d2);                                  // floor((2n + d) / (2d))
            if (fmpz_equal_ui(d, 2) && fmpz_is_odd(q)) fmpz_sub_ui(q, q, 1);   // x + 1/2 integer: a tie
            fmpz_clear(n2);
            fmpz_clear(d2);
        }
    }
    Num r(q);
    fmpz_clear(q);
    return r;
}

// Integer-valued: integers, integer-assumed symbols, rounding calls, and sums, products and
// non-negative integer powers of those with integer coefficients.
bool is_integer_valued(const Expr& e, int depth = 0) {
    if (depth > 32) return false;
    switch (e.kind()) {
        case Kind::Number: return num_of(e).is_integer();
        case Kind::Symbol: return (as<SymbolNode>(e).assumptions & kInteger) != 0;
        case Kind::Add: {
            auto& a = as<AddNode>(e);
            if (!a.constant.is_integer()) return false;
            for (size_t i = 0; i < a.terms.size(); ++i)
                if (!a.coeffs[i].is_integer() || !is_integer_valued(a.terms[i], depth + 1)) return false;
            return true;
        }
        case Kind::Mul: {
            auto& m = as<MulNode>(e);
            if (!m.coeff.is_integer()) return false;
            for (auto& f : m.factors)
                if (!is_integer_valued(f, depth + 1)) return false;
            return true;
        }
        case Kind::Pow: {
            auto& p = as<PowNode>(e);
            return is_integer_number(p.exp) && !num_of(p.exp).is_negative_real() && is_integer_valued(p.base, depth + 1);
        }
        case Kind::Call: {
            auto& c = as<CallNode>(e);
            if (c.head->is_derivative()) return false;
            return is_rounding(c.head->builtin) || c.head->builtin == Builtin::Sign || c.head->builtin == Builtin::UnitStep;
        }
        default: return false;
    }
}

std::optional<Expr> fold_scalar(const Head* head, const Expr& x, Context* ctx) {
    Builtin b = head->builtin;
    if (is_number(x)) {
        const Num& n = num_of(x);
        if (!n.is_real()) throw UnsupportedDomainError("'" + head->name + "' takes real values; a non-real number was given");
        switch (b) {
            case Builtin::Sign: return number(ctx, Num(fmpq_sgn(n.re())));
            case Builtin::UnitStep: return number(ctx, Num(fmpq_sgn(n.re()) >= 0 ? 1 : 0));
            case Builtin::FractionalPart: return number(ctx, n - round_rational(Builtin::Truncate, n));
            default: return number(ctx, round_rational(b, n));
        }
    }
    uint32_t a = x.kind() == Kind::Symbol ? as<SymbolNode>(x).assumptions : 0;
    bool integer_valued = is_integer_valued(x);
    if (is_rounding(b) && integer_valued) return x;
    if (b == Builtin::FractionalPart && integer_valued) return ctx->zero();
    if (b == Builtin::Sign) {
        if (a & kPositive) return ctx->one();
        if (a & kNegative) return ctx->minus_one();
        if (x.kind() == Kind::Call && as<CallNode>(x).head->builtin == Builtin::Sign) return x;
    }
    if (b == Builtin::UnitStep) {
        if (a & (kPositive | kNonnegative)) return ctx->one();
        if (a & kNegative) return ctx->zero();
    }
    return std::nullopt;
}

// min/max: flattened, real numbers reduced to the extreme one, duplicates removed, canonical order.
Expr minmax_call(const Head* head, const std::vector<Expr>& args, Context* ctx) {
    if (args.empty()) throw ArityError("'" + head->name + "' needs at least one argument");
    bool is_min = head->special == Special::Min;
    std::vector<Expr> flat;
    ExprSet seen;
    std::optional<Num> best;
    std::vector<Expr> stack(args.rbegin(), args.rend());
    while (!stack.empty()) {
        Expr a = stack.back();
        stack.pop_back();
        if (a.kind() == Kind::Call && as<CallNode>(a).head == head) {
            auto& inner = as<CallNode>(a).args;
            for (auto it = inner.rbegin(); it != inner.rend(); ++it) stack.push_back(*it);
            continue;
        }
        if (is_number(a)) {
            const Num& n = num_of(a);
            if (!n.is_real()) throw UnsupportedDomainError("'" + head->name + "' takes real values; a non-real number was given");
            if (!best || (is_min ? n.compare(*best) < 0 : n.compare(*best) > 0)) best = n;
            continue;
        }
        if (seen.insert(a).second) flat.push_back(a);
    }
    if (best) flat.push_back(number(ctx, *best));
    if (flat.size() == 1) return flat[0];
    std::sort(flat.begin(), flat.end(), [](const Expr& x, const Expr& y) { return compare(x, y) < 0; });
    return raw_call(ctx, head, flat);
}

}  // namespace


// ---------------------------------------------------------------- Legendre functions

namespace {
// Coefficients (in x^j, j = 0..n) of d^m/dx^m P_n(x), exactly: P_n = 2^-n sum_k (-1)^k C(n,k) C(2n-2k,n) x^(n-2k).
std::vector<Num> legendre_poly_coeffs(long n, long m) {
    std::vector<Num> out((size_t)(n - m + 1), Num(0));
    for (long k = 0; 2 * k <= n; ++k) {
        long j = n - 2 * k;
        if (j < m) continue;
        fmpz_t a, b, c;
        fmpz_init(a);
        fmpz_init(b);
        fmpz_init(c);
        fmpz_bin_uiui(a, (ulong)n, (ulong)k);
        fmpz_bin_uiui(b, (ulong)(2 * n - 2 * k), (ulong)n);
        fmpz_mul(a, a, b);
        fmpz_fac_ui(b, (ulong)j);
        fmpz_fac_ui(c, (ulong)(j - m));
        fmpz_mul(a, a, b);                                   // C C j!/(j-m)!
        fmpz_one(b);
        fmpz_mul_2exp(b, b, (ulong)n);
        fmpz_mul(c, c, b);
        if (k % 2) fmpz_neg(a, a);
        out[(size_t)(j - m)] = Num::rational(a, c);
        fmpz_clear(a);
        fmpz_clear(b);
        fmpz_clear(c);
    }
    return out;
}
}  // namespace

// Rules of legendreP/legendreQ at construction (Mathematica's LegendreP conventions): the 4-argument form with
// type 1 is the 3-argument form; m = 0 is the 2-argument form for P; P_n(1), P_n(-1); and for integer n >= 0 (or
// -n - 1) and integer m the closed form: polynomial for m = 0, otherwise (-1)^m (1 - x^2)^(m/2) d^m P_n/dx^m
// (types 1 and 2, Ferrers) or (x^2 - 1)^(m/2) d^m P_n/dx^m (type 3, Hobson); P_n^m = 0 for |m| > n.
static Expr legendre_l0(Context* ctx, const Head* head, const std::vector<Expr>& args) {
    Builtin b = head->builtin;
    bool isP = b == Builtin::LegendreP || b == Builtin::LegendreP3 || b == Builtin::LegendreP4;
    const Expr& nn = args[0];
    const Expr& x = args.back();
    Expr mm = args.size() >= 3 ? args[1] : ctx->zero();
    long type = 1;
    if (args.size() == 4) {
        if (!is_integer_number(args[2]) || !num_of(args[2]).fits_si()) return Expr();
        type = num_of(args[2]).get_si();
        if (type < 1 || type > 3) return Expr();
    }
    auto P = [&](Builtin bb, const std::vector<Expr>& a) { return call(ctx->builtin(bb), a, ctx); };
    if (args.size() == 4 && type == 1) return P(isP ? Builtin::LegendreP3 : Builtin::LegendreQ3, {nn, mm, x});
    if (isP && args.size() >= 3 && is_zero(mm)) return P(Builtin::LegendreP, {nn, x});
    if (!isP && args.size() == 3 && is_zero(mm)) return P(Builtin::LegendreQ, {nn, x});
    if (isP && args.size() == 2 && is_number(x) && num_of(x) == Num(1)) return ctx->one();   // P_nu(1) = 1 for every degree
    if (!isP) return Expr();
    if (!is_integer_number(nn) || !num_of(nn).fits_si()) return Expr();
    long n = num_of(nn).get_si();
    if (n < 0) n = -n - 1;
    bool int_m = is_integer_number(mm) && num_of(mm).fits_si();
    if (args.size() == 2) {
        if (is_number(x) && num_of(x) == Num(1)) return ctx->one();
        if (is_number(x) && num_of(x) == Num(-1)) return integer(ctx, n % 2 ? -1 : 1);
    }
    if (!int_m || n > 60) return Expr();
    long m = num_of(mm).get_si();
    long am = m < 0 ? -m : m;
    if (am > n) return ctx->zero();
    auto cs = legendre_poly_coeffs(n, am);
    std::vector<Expr> terms;
    for (size_t j = 0; j < cs.size(); ++j)
        if (!cs[j].is_zero()) terms.push_back(mul(number(ctx, cs[j]), pow(x, integer(ctx, (long)j))));
    Expr poly = add(ctx, terms);
    if (am == 0) return poly;
    // (-1)^m (1 - x^2)^(m/2) [Ferrers] or (x^2 - 1)^(m/2) [Hobson], and the factor for a negative order
    Expr base = type == 3 ? sub(pow_si(x, 2), ctx->one()) : sub(ctx->one(), pow_si(x, 2));
    Expr fac = pow(base, number(ctx, Num(am, 2)));
    if (type != 3 && am % 2) fac = neg(fac);
    Expr r = mul(fac, poly);
    if (m < 0) {                                    // P^-m = (-1)^m (n - m)!/(n + m)! P^m (Ferrers), without (-1)^m (Hobson)
        fmpz_t a, c;
        fmpz_init(a);
        fmpz_init(c);
        fmpz_fac_ui(a, (ulong)(n - am));
        fmpz_fac_ui(c, (ulong)(n + am));
        if (type != 3 && am % 2) fmpz_neg(a, a);
        r = mul(number(ctx, Num::rational(a, c)), r);
        fmpz_clear(a);
        fmpz_clear(c);
    }
    return r;
}

Expr call(const Head* head, const std::vector<Expr>& args, Context* ctx) {
    if (head->arity >= 0 && (int)args.size() != head->arity)
        throw ArityError("'" + head->name + "' takes " + std::to_string(head->arity) + " argument(s), got " +
                         std::to_string(args.size()));
    for (auto& a : args)
        if (a.ctx() != ctx) throw ContextMismatchError("expressions from different contexts cannot be combined; use wolfsymb.import_");
    if (head->special == Special::And || head->special == Special::Or) return logic_call(head, args, ctx);
    if (head->special == Special::Min || head->special == Special::Max) return minmax_call(head, args, ctx);
    if (head->special == Special::Piecewise) {
        if (args.empty()) throw ArityError("piecewise needs at least a default value");
        return piecewise_call(head, args, ctx);
    }
    if (head->builtin == Builtin::RootSum && !head->is_derivative()) {  // integrate/rational.hpp
        if (args[2].kind() != Kind::Symbol) throw UnsupportedDomainError("rootSum: the third argument must be a symbol");
        if (auto v = ratint::root_sum_value(args[0], args[1], args[2])) return *v;
        return raw_call(ctx, head, args);
    }
    if (head->arity < 0 && head->special != Special::NCMul) {
        // eta, mzv, hpl, mpl: the L0 rules of their modules (expr/traits.hpp).
        if (args.empty()) throw ArityError("'" + head->name + "' needs at least one argument");
        if (const HeadTraits* t = head_traits(head->special); t && t->l0)
            if (Expr v = t->l0(ctx, head, args)) return v;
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
    if (physics::is_special(head)) {
        if (Expr v = physics::l0(ctx, head, args)) return v;
        return raw_call(ctx, head, args);
    }
    if (hypergeom::is_hyper_head(head)) {  // hypergeom/heads.cpp: z = 0, a zero upper parameter, U(0, b, z)
        if (Expr v = hypergeom::fixed_l0(ctx, head, args)) return v;
        return raw_call(ctx, head, args);
    }
    if (hypergeom::is_appell_head(head)) {  // hypergeom/appell.cpp: x = y = 0, a vanishing upper parameter
        if (Expr v = hypergeom::appell_l0(ctx, head, args)) return v;
        return raw_call(ctx, head, args);
    }
    switch (head->builtin) {
        case Builtin::LegendreP: case Builtin::LegendreP3: case Builtin::LegendreP4: case Builtin::LegendreQ:
        case Builtin::LegendreQ3: case Builtin::LegendreQ4:
            if (Expr v = legendre_l0(ctx, head, args)) return v;
            return raw_call(ctx, head, args);
        default: break;
    }
    if (head->builtin == Builtin::ATan2) {
        if (is_number(args[0]) && is_number(args[1]) && num_of(args[0]).is_real() && num_of(args[1]).is_real())
            if (auto r = atan2_numbers(ctx, num_of(args[0]), num_of(args[1]))) return *r;
        return raw_call(ctx, head, args);
    }
    switch (head->builtin) {
        case Builtin::Re: case Builtin::Im: case Builtin::Conjugate: case Builtin::Abs: case Builtin::Arg:
            if (auto r = fold_projection(head, args[0], ctx)) return *r;
            return raw_call(ctx, head, args);
        case Builtin::Lt: case Builtin::Le: case Builtin::Eq: case Builtin::Ne: case Builtin::Not:
        case Builtin::True: case Builtin::False:
            if (auto r = fold_predicate(head, args, ctx)) return *r;
            return raw_call(ctx, head, args);
        case Builtin::Floor: case Builtin::Ceil: case Builtin::Truncate: case Builtin::Round:
        case Builtin::FractionalPart: case Builtin::Sign: case Builtin::UnitStep:
            if (auto r = fold_scalar(head, args[0], ctx)) return *r;
            return raw_call(ctx, head, args);
        default: break;
    }
    const Expr& x = args[0];
    switch (head->builtin) {
        // Odd functions: f(-u) = -f(u); even functions: f(-u) = f(u). Valid on
        // all of C with the principal branches.
        case Builtin::Sin: case Builtin::Tan: case Builtin::Sinh: case Builtin::Tanh:
        case Builtin::ASin: case Builtin::ATan: case Builtin::ASinh: case Builtin::ATanh:
        case Builtin::Csc: case Builtin::Cot: case Builtin::Csch: case Builtin::Coth:
            if (looks_negative(x)) return neg(call(head, {negated(x)}, ctx));
            break;
        case Builtin::Cos: case Builtin::Cosh: case Builtin::Sec: case Builtin::Sech:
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
    // sec, csc, cot at the same multiples of pi (where finite): 1/cos, 1/sin, cos/sin.
    if ((head->builtin == Builtin::Sec || head->builtin == Builtin::Csc || head->builtin == Builtin::Cot) &&
        pi_multiple(x, q)) {
        Expr sv, cv;
        bool have_s = sin_pi_multiple(ctx, q, sv);
        bool have_c = sin_pi_multiple(ctx, q + Num(1, 2), cv);
        if (head->builtin == Builtin::Sec && have_c && !is_zero(cv)) return pow(cv, ctx->minus_one());
        if (head->builtin == Builtin::Csc && have_s && !is_zero(sv)) return pow(sv, ctx->minus_one());
        if (head->builtin == Builtin::Cot && have_s && have_c && !is_zero(sv)) return div(cv, sv);
    }
    // asin, acos, atan at the values of sin and tan at multiples of pi/12 folded above (L0: a structural match).
    if (head->builtin == Builtin::ASin || head->builtin == Builtin::ACos || head->builtin == Builtin::ATan) {
        Expr v;
        if (inverse_trig_value(ctx, head->builtin, x, v)) return v;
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
        case Builtin::Cos: case Builtin::Cosh: case Builtin::Sec: case Builtin::Sech:
            if (at(0)) return ctx->one();
            break;
        case Builtin::ACos: case Builtin::ACosh:
            if (at(1)) return ctx->zero();
            break;
        case Builtin::StieltjesGamma:
            if (at(0)) return constant(ctx, ConstantId::EulerGamma);  // gamma_0 = EulerGamma
            break;
        case Builtin::Erf:
            if (at(0)) return ctx->zero();
            break;
        case Builtin::Erfc:
            if (at(0)) return ctx->one();
            break;
        case Builtin::SinIntegral: case Builtin::SinhIntegral: case Builtin::Erfi: case Builtin::FresnelS:
        case Builtin::FresnelC:
            if (at(0)) return ctx->zero();
            break;
        case Builtin::LogIntegral:  // li(0) = 0
            if (at(0)) return ctx->zero();
            break;
        case Builtin::PolyLog: {  // Li_s(0) = 0, Li_1(z) = -log(1 - z), Li_0(z) = z/(1 - z), Li_s(1) = zeta(s) (s >= 2)
            const Expr& z = args[1];
            if (is_zero(z)) return ctx->zero();
            if (is_integer_number(x) && num_of(x) == Num(1))
                return neg(call(ctx->builtin(Builtin::Log), {sub(ctx->one(), z)}, ctx));
            if (is_integer_number(x) && num_of(x) == Num(0)) return div(z, sub(ctx->one(), z));
            if (is_integer_number(x) && num_of(x).fits_si() && num_of(x).get_si() >= 2 && is_number(z) && num_of(z) == Num(1))
                return call(ctx->builtin(Builtin::Zeta), {x}, ctx);
            break;
        }
        case Builtin::EllipticK: case Builtin::EllipticE:  // K(0) = E(0) = pi/2, E(1) = 1
            if (at(0)) return mul(ctx->half(), constant(ctx, ConstantId::Pi));
            if (head->builtin == Builtin::EllipticE && at(1)) return ctx->one();
            break;
        case Builtin::EllipticF: case Builtin::EllipticEInc:  // F(0|m) = E(0|m) = 0, F(phi|0) = E(phi|0) = phi
            if (at(0)) return ctx->zero();
            if (is_zero(args[1])) return x;
            break;
        case Builtin::EllipticPiInc:  // Pi(n; 0|m) = 0
            if (is_zero(args[1])) return ctx->zero();
            break;
        case Builtin::EllipticPi:  // Pi(0|m) = K(m)
            if (at(0)) return call(ctx->builtin(Builtin::EllipticK), {args[1]}, ctx);
            break;
        case Builtin::BesselK:  // K_(-nu) = K_nu (a real negative order)
            if (is_number(x) && num_of(x).is_negative_real())
                return call(head, {number(ctx, Num(-1) * num_of(x)), args[1]}, ctx);
            break;
        case Builtin::BesselJ: case Builtin::BesselI:  // J_n(0) = I_n(0) = [n = 0] for integer n
            if (is_integer_number(x) && num_of(x).is_negative_real() && num_of(x).fits_si()) {  // J_-n = (-1)^n J_n, I_-n = I_n
                long nn = -num_of(x).get_si();
                Expr v = call(head, {integer(ctx, nn), args[1]}, ctx);
                return (head->builtin == Builtin::BesselJ && nn % 2) ? neg(v) : v;
            }
            if (is_zero(args[1]) && is_integer_number(x)) return is_zero(x) ? ctx->one() : ctx->zero();
            break;
        case Builtin::GammaUpper: case Builtin::GammaRegularized: {
            // Gamma(a, z), Q(a, z) = Gamma(a, z)/Gamma(a). As Mathematica (Gamma[3, z], Gamma[5/2, z] stay unevaluated;
            // functionExpand gives the closed forms of DLMF 8.4, 8.8.1): Gamma(1, z) = Q(1, z) = exp(-z); Q(a, z) = 0 for
            // a = 0, -1, -2, ... (1/Gamma(a) = 0, z not 0); at z = 0: Gamma(a, 0) = Gamma(a) and Q(a, 0) = 1 for a a number
            // with Re a > 0, Q(0, 0) = 0. The other values at z = 0 (ComplexInfinity, Infinity, Indeterminate in Mathematica)
            // have no expression here and stay unevaluated.
            const Expr& z = args[1];
            const bool reg = head->builtin == Builtin::GammaRegularized;
            if (is_number(x) && fmpq_sgn(num_of(x).re()) > 0 && is_zero(z))
                return reg ? ctx->one() : call(ctx->builtin(Builtin::Gamma), {x}, ctx);
            if (reg && is_integer_number(x) && num_of(x).fits_si() && num_of(x).get_si() <= 0 &&
                (!is_zero(z) || num_of(x).get_si() == 0))
                return ctx->zero();
            if (is_integer_number(x) && num_of(x).fits_si() && num_of(x).get_si() == 1)
                return call(ctx->builtin(Builtin::Exp), {neg(z)}, ctx);
            break;
        }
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
    return ctx->make_mul(std::move(coeff), std::move(factors));
}

Expr make_add_l0(Context* ctx, Num constant, std::vector<Num> coeffs, std::vector<Expr> terms) {
    return ctx->make_add(std::move(constant), std::move(coeffs), std::move(terms));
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
