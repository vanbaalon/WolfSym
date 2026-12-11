#include "tools/tools.hpp"
#include "core/scope_exit.hpp"
#include "tools/apart_fast.hpp"
#include "tools/rewrite.hpp"

#include <algorithm>
#include <unordered_map>
#include <map>

#include <flint/ulong_extras.h>

#include "core/deadline.hpp"
#include "core/sha256.hpp"
#include "expr/ops.hpp"
#include "io/cbor.hpp"
#include "poly/poly.hpp"

namespace wolfsymb {

// ---------------------------------------------------------------- argument view and paths

std::vector<Expr> args_view(const Expr& e) {
    Context* c = e.ctx();
    switch (e.kind()) {
        case Kind::Add: {
            auto& a = as<AddNode>(e);
            std::vector<Expr> r;
            if (!a.constant.is_zero()) r.push_back(number(c, a.constant));
            for (size_t i = 0; i < a.terms.size(); ++i) r.push_back(scale(a.coeffs[i], a.terms[i]));
            return r;
        }
        case Kind::Mul: {
            auto& m = as<MulNode>(e);
            std::vector<Expr> r;
            if (!m.coeff.is_one()) r.push_back(number(c, m.coeff));
            r.insert(r.end(), m.factors.begin(), m.factors.end());
            return r;
        }
        default:
            return children(e);
    }
}

Expr from_args(const Expr& like, const std::vector<Expr>& args) {
    Context* c = like.ctx();
    switch (like.kind()) {
        case Kind::Add: return add(c, args);
        case Kind::Mul: return mul(c, args);
        case Kind::Pow:
            if (args.size() != 2) throw ArityError("a power has two arguments");
            return pow(args[0], args[1]);
        case Kind::Call: return call(as<CallNode>(like).head, args, c);
        default:
            if (!args.empty()) throw ArityError("atoms have no arguments");
            return like;
    }
}

Expr subexpr_at(const Expr& e, const std::vector<int>& path) {
    Expr cur = e;
    for (int i : path) {
        std::vector<Expr> a = args_view(cur);
        if (i < 0 || i >= (int)a.size()) throw UnsupportedDomainError("path index out of range");
        cur = a[i];
    }
    return cur;
}

static Expr replace_at_rec(const Expr& e, const std::vector<int>& path, size_t k, const Expr& value) {
    if (k == path.size()) return value;
    std::vector<Expr> a = args_view(e);
    int i = path[k];
    if (i < 0 || i >= (int)a.size()) throw UnsupportedDomainError("path index out of range");
    a[i] = replace_at_rec(a[i], path, k + 1, value);
    return from_args(e, a);
}

Expr replace_at(const Expr& e, const std::vector<int>& path, const Expr& value) {
    check_same_context(e, value);
    return replace_at_rec(e, path, 0, value);
}

// ---------------------------------------------------------------- leaf count and statistics

namespace {

long bits_of(const Num& v) {
    long b = 0;
    for (const fmpq* q : {v.re(), v.im()})
        b = std::max<long>(b, std::max<long>(fmpz_bits(fmpq_numref(q)), fmpz_bits(fmpq_denref(q))));
    return b;
}

long real_leaves(const fmpq* q) { return fmpz_is_one(fmpq_denref(q)) ? 1 : 3; }  // n or Rational[p, q]

long number_leaves(const Num& v) {
    if (v.is_real()) return real_leaves(v.re());
    return 1 + real_leaves(v.re()) + real_leaves(v.im());  // Complex[a, b]
}

}  // namespace

namespace {

// Leaves of one node from the leaf counts of its children (`lc.at(child)`).
long node_leaves(const Expr& n, const ExprMap<long>& lc) {
    long v = 0;
    switch (n.kind()) {
        case Kind::Number: v = number_leaves(num_of(n)); break;
        case Kind::Symbol: case Kind::Constant: v = 1; break;
        case Kind::Pow: v = 1 + lc.at(as<PowNode>(n).base) + lc.at(as<PowNode>(n).exp); break;
        case Kind::Call: {
            auto& c = as<CallNode>(n);
            if (c.head->builtin == Builtin::Exp) {
                // E^x is Power[E, x]; E itself is one symbol.
                v = is_one(c.args[0]) ? 1 : 2 + lc.at(c.args[0]);
                break;
            }
            long head = c.head->is_derivative() ? 1 + (long)c.head->orders.size() + 1 : 1;  // Derivative[n..][f]
            v = head;
            for (auto& a : c.args) v += lc.at(a);
            break;
        }
        case Kind::Mul: {
            auto& m = as<MulNode>(n);
            v = 1 + (m.coeff.is_one() ? 0 : number_leaves(m.coeff));
            for (auto& f : m.factors) v += lc.at(f);
            break;
        }
        case Kind::Add: {
            auto& a = as<AddNode>(n);
            v = 1 + (a.constant.is_zero() ? 0 : number_leaves(a.constant));
            for (size_t i = 0; i < a.terms.size(); ++i) {
                const Expr& t = a.terms[i];
                const Num& c = a.coeffs[i];
                if (c.is_one()) { v += lc.at(t); continue; }
                // c * t is one Times[c, factors...]
                if (t.kind() == Kind::Mul) v += lc.at(t) + number_leaves(c);
                else v += 1 + number_leaves(c) + lc.at(t);
            }
            break;
        }
        default: v = 1;
    }
    return v;
}

}  // namespace

long leaf_count(const Expr& root) {
    ExprMap<long> lc;
    for (const Expr& n : postorder(root)) lc.emplace(n, node_leaves(n, lc));
    return lc.at(root);
}

long leaf_count_cached(const Expr& root, ExprMap<long>& lc) {
    if (auto it = lc.find(root); it != lc.end()) return it->second;
    // Post-order over the nodes not yet in the cache (explicit stack: no recursion limit).
    std::vector<std::pair<Expr, bool>> stack{{root, false}};
    while (!stack.empty()) {
        auto [n, expanded] = stack.back();
        stack.pop_back();
        if (lc.count(n)) continue;
        if (expanded) { lc.emplace(n, node_leaves(n, lc)); continue; }
        stack.push_back({n, true});
        for (const Expr& k : children(n))
            if (!lc.count(k)) stack.push_back({k, false});
    }
    return lc.at(root);
}

Stats stats(const Expr& e) {
    Stats s;
    NodeStats ns = node_stats(e);
    s.unique_nodes = ns.unique_nodes;
    s.tree_size = ns.tree_size;
    s.depth = ns.depth;
    s.term_count = e.kind() == Kind::Add ? as<AddNode>(e).terms.size() + (as<AddNode>(e).constant.is_zero() ? 0 : 1) : 1;
    s.leaf_count = leaf_count(e);
    s.rational_in_symbols = is_rational_in_symbols(e);
    bool negative = false;
    for (const Expr& n : postorder(e)) {
        switch (n.kind()) {
            case Kind::Number:
                s.gaussian |= !num_of(n).is_real();
                s.max_coefficient_bits = std::max(s.max_coefficient_bits, bits_of(num_of(n)));
                break;
            case Kind::Symbol: ++s.symbols; break;
            case Kind::Call: ++s.calls; break;
            case Kind::Pow:
                if (is_number(as<PowNode>(n).exp) && num_of(as<PowNode>(n).exp).is_negative_real()) negative = true;
                break;
            case Kind::Mul:
                s.gaussian |= !as<MulNode>(n).coeff.is_real();
                s.max_coefficient_bits = std::max(s.max_coefficient_bits, bits_of(as<MulNode>(n).coeff));
                break;
            case Kind::Add: {
                auto& a = as<AddNode>(n);
                s.gaussian |= !a.constant.is_real();
                s.max_coefficient_bits = std::max(s.max_coefficient_bits, bits_of(a.constant));
                for (auto& c : a.coeffs) {
                    s.gaussian |= !c.is_real();
                    s.max_coefficient_bits = std::max(s.max_coefficient_bits, bits_of(c));
                }
                break;
            }
            default: break;
        }
    }
    s.polynomial = s.rational_in_symbols && !negative;
    return s;
}

std::string digest(const Expr& e) { return sha256_hex("wolfsymb-digest-v1" + serialize(e)); }

// ---------------------------------------------------------------- polynomial information

namespace {

// Numeric coefficient and remaining factor list of a term.
void term_parts(const Expr& t, Num& c, std::vector<Expr>& factors) {
    factors.clear();
    if (is_number(t)) { c = num_of(t); return; }
    if (t.kind() == Kind::Mul) {
        c = as<MulNode>(t).coeff;
        factors = as<MulNode>(t).factors;
        return;
    }
    c = Num(1);
    factors.push_back(t);
}

std::pair<Expr, Expr> base_exponent(const Expr& f) {
    if (f.kind() == Kind::Pow) return {as<PowNode>(f).base, as<PowNode>(f).exp};
    return {f, f.ctx()->one()};
}

void fold_content(const Num& c, fmpz_t g, fmpz_t l) {
    for (const fmpq* q : {c.re(), c.im()}) {
        if (fmpq_is_zero(q)) continue;
        fmpz_gcd(g, g, fmpq_numref(q));
        fmpz_lcm(l, l, fmpq_denref(q));
    }
}

}  // namespace

PolyInfo poly_info(const Expr& e, const std::vector<Expr>& vars_in) {
    PolyInfo info;
    info.vars = vars_in.empty() ? free_symbols(e) : vars_in;
    for (auto& v : info.vars) check_same_context(e, v);
    info.degrees.assign(info.vars.size(), 0);
    Expr ex = expand(e);
    std::vector<Expr> terms = ex.kind() == Kind::Add ? args_view(ex) : std::vector<Expr>{ex};
    if (is_zero(ex)) terms.clear();
    fmpz_t g, l;
    fmpz_init(g);
    fmpz_init_set_ui(l, 1);
    auto clear_gl = scope_exit([&] { fmpz_clear(g); fmpz_clear(l); });
    std::vector<Expr> fs;
    for (auto& t : terms) {
        check_deadline();
        Num c;
        term_parts(t, c, fs);
        long total = 0;
        for (auto& f : fs) {
            auto [b, k] = base_exponent(f);
            auto it = std::find(info.vars.begin(), info.vars.end(), b);
            if (it != info.vars.end()) {
                if (!is_integer_number(k) || num_of(k).is_negative_real() || !num_of(k).fits_si())
                    throw UnsupportedDomainError("poly_info: not a polynomial in the variables");
                long d = num_of(k).get_si();
                size_t idx = (size_t)(it - info.vars.begin());
                info.degrees[idx] = std::max(info.degrees[idx], d);
                total += d;
            } else {
                for (auto& v : info.vars)
                    if (depends_on(f, v)) throw UnsupportedDomainError("poly_info: not a polynomial in the variables");
                info.numeric_coefficients = false;
            }
        }
        info.total_degree = std::max(info.total_degree, total);
        info.coefficient_bits = std::max(info.coefficient_bits, bits_of(c));
        fold_content(c, g, l);
        ++info.term_count;
    }
    if (fmpz_is_zero(g)) info.content = Num(0);
    else info.content = Num::rational(g, l);
    return info;
}

// ---------------------------------------------------------------- numerator, denominator, factor_terms

Expr numerator(const Expr& e) { return fraction(e).first; }
Expr denominator(const Expr& e) { return fraction(e).second; }

Expr factor_terms(const Expr& e) {
    Context* ctx = e.ctx();
    if (e.kind() == Kind::Mul) {
        auto& m = as<MulNode>(e);
        std::vector<Expr> fs{number(ctx, m.coeff)};
        for (auto& f : m.factors) fs.push_back(factor_terms(f));
        return mul(ctx, fs);
    }
    if (e.kind() == Kind::Pow) {
        auto& p = as<PowNode>(e);
        return pow(factor_terms(p.base), p.exp);
    }
    if (e.kind() != Kind::Add) return e;
    {   // A sum with a constant term has no common monomial; with content 1 (and a positive leading coefficient) it
        // is returned as it is, which the general path below would also do -- without building the term lists.
        const AddNode& a = as<AddNode>(e);
        if (!a.constant.is_zero()) {
            fmpz_t g, l;
            fmpz_init(g);
            fmpz_init_set_ui(l, 1);
            fold_content(a.constant, g, l);
            for (const Num& c : a.coeffs) fold_content(c, g, l);
            bool unit = fmpz_is_one(g) && fmpz_is_one(l);
            fmpz_clear(g);
            fmpz_clear(l);
            bool negative = !a.coeffs.empty() && a.coeffs[0].is_real() && a.coeffs[0].is_negative_real();
            if (unit && !negative) return e;
        }
    }
    std::vector<Expr> terms = args_view(e);
    // Rational content over all real and imaginary parts.
    fmpz_t g, l;
    fmpz_init(g);
    fmpz_init_set_ui(l, 1);
    std::vector<std::vector<Expr>> factor_lists;
    std::vector<Num> coeffs;
    std::vector<Expr> fs;
    for (auto& t : terms) {
        Num c;
        term_parts(t, c, fs);
        fold_content(c, g, l);
        coeffs.push_back(c);
        factor_lists.push_back(fs);
    }
    Num content = fmpz_is_zero(g) ? Num(1) : Num::rational(g, l);
    fmpz_clear(g);
    fmpz_clear(l);
    // Sign: make the leading (first non-constant) term's coefficient positive.
    const AddNode& a = as<AddNode>(e);
    if (!a.coeffs.empty() && a.coeffs[0].is_real() && a.coeffs[0].is_negative_real()) content = -content;
    // Common monomial: bases present in every term, with the smallest numeric exponent.
    ExprMap<Num> common;
    bool first = true;
    for (auto& list : factor_lists) {
        ExprMap<Num> here;
        for (auto& f : list) {
            auto [b, k] = base_exponent(f);
            if (is_number(k) && num_of(k).is_real()) here[b] = num_of(k);
        }
        if (first) { common = here; first = false; continue; }
        for (auto it = common.begin(); it != common.end();) {
            auto h = here.find(it->first);
            if (h == here.end()) { it = common.erase(it); continue; }
            if (h->second.compare(it->second) < 0) it->second = h->second;
            ++it;
        }
    }
    std::vector<Expr> mono;
    for (auto& [b, k] : common) mono.push_back(pow(b, number(ctx, k)));
    Expr m = mono.empty() ? ctx->one() : mul(ctx, mono);
    if (content.is_one() && is_one(m)) return e;
    Expr divisor = mul(number(ctx, content), m);
    Expr inv = pow(divisor, ctx->minus_one());
    std::vector<Expr> inner;
    for (auto& t : terms) inner.push_back(mul(t, inv));
    return mul(ctx, {divisor, add(ctx, inner)});
}

// ---------------------------------------------------------------- collect

namespace {

Expr apply_named(const Expr& e, const std::string& op, const Expr& var);

Expr collect_level(const Expr& ex, const std::vector<Expr>& vars, size_t k, const std::string& op);

Expr collect_rec(const Expr& e, const std::vector<Expr>& vars, size_t k, const std::string& op) {
    if (k == vars.size()) return op.empty() ? e : apply_named(e, op, Expr());
    return collect_level(expand(e), vars, k, op);
}

// collect_rec after the expansion of its argument (ex = expand(e)).
Expr collect_level(const Expr& ex, const std::vector<Expr>& vars, size_t k, const std::string& op) {
    Context* ctx = ex.ctx();
    const Expr& v = vars[k];
    if (ex.kind() == Kind::Add) {
        // Fast path: split the sum's terms by their power of v without
        // rebuilding them. Removing a common factor keeps the canonical term
        // order, so each group is a valid L0 sum (checked, else rebuilt).
        auto& a = as<AddNode>(ex);
        struct Group {
            Expr power;
            Num constant{0};
            std::vector<Num> coeffs;
            std::vector<Expr> rests;
        };
        std::vector<Group> groups;
        std::unordered_map<const Node*, size_t> index;   // powers are hash-consed: one lookup per term, not a scan
        auto group_of = [&](const Expr& power) -> Group& {
            auto it = index.find(power.get());
            if (it != index.end()) return groups[it->second];
            index.emplace(power.get(), groups.size());
            groups.push_back(Group{power, Num(0), {}, {}});
            return groups.back();
        };
        if (!a.constant.is_zero()) group_of(ctx->zero()).constant = a.constant;
        for (size_t i = 0; i < a.terms.size(); ++i) {
            const Expr& t = a.terms[i];
            Expr power = ctx->zero(), rest = t;
            if (t == v) {
                power = ctx->one();
                rest = Expr();
            } else if (t.kind() == Kind::Pow && as<PowNode>(t).base == v) {
                power = as<PowNode>(t).exp;
                rest = Expr();
            } else if (t.kind() == Kind::Mul) {
                auto& m = as<MulNode>(t);
                for (size_t j = 0; j < m.factors.size(); ++j) {
                    auto [b, kk] = base_exponent(m.factors[j]);
                    if (b != v) continue;
                    power = kk;
                    std::vector<Expr> fs;
                    fs.reserve(m.factors.size() - 1);
                    for (size_t q = 0; q < m.factors.size(); ++q)
                        if (q != j) fs.push_back(m.factors[q]);
                    rest = fs.size() == 1 ? fs[0] : make_mul_l0(ctx, Num(1), std::move(fs));
                    break;
                }
            }
            Group& g = group_of(power);
            if (!rest) g.constant += a.coeffs[i];
            else {
                g.coeffs.push_back(a.coeffs[i]);
                g.rests.push_back(rest);
            }
        }
        std::sort(groups.begin(), groups.end(), [](auto& x, auto& y) { return compare(x.power, y.power) < 0; });
        std::vector<Expr> out;
        for (auto& g : groups) {
            bool sorted = true;
            for (size_t i = 1; i < g.rests.size() && sorted; ++i)
                sorted = compare_terms(g.rests[i - 1], g.rests[i]) < 0;
            Expr sum;
            if (g.rests.empty()) sum = number(ctx, g.constant);
            else if (g.rests.size() == 1 && g.constant.is_zero()) sum = scale(g.coeffs[0], g.rests[0]);
            else if (sorted) sum = make_add_l0(ctx, g.constant, std::move(g.coeffs), std::move(g.rests));
            else {
                std::vector<Expr> parts{number(ctx, g.constant)};
                for (size_t i = 0; i < g.rests.size(); ++i) parts.push_back(scale(g.coeffs[i], g.rests[i]));
                sum = add(ctx, parts);
            }
            Expr coef = k + 1 == vars.size() ? (op.empty() ? sum : apply_named(sum, op, Expr())) : collect_rec(sum, vars, k + 1, op);
            out.push_back(mul(coef, pow(v, g.power)));
        }
        return add(ctx, out);
    }
    std::vector<Expr> terms = ex.kind() == Kind::Add ? args_view(ex) : std::vector<Expr>{ex};
    // exponent -> coefficient parts, ordered by exponent
    std::vector<std::pair<Expr, std::vector<Expr>>> groups;
    std::unordered_map<const Node*, size_t> gindex;
    std::vector<Expr> fs;
    for (auto& t : terms) {
        check_deadline();
        Num c;
        term_parts(t, c, fs);
        Expr power = ctx->zero();
        std::vector<Expr> rest{number(ctx, c)};
        for (auto& f : fs) {
            auto [b, kk] = base_exponent(f);
            if (b == v) power = kk;
            else rest.push_back(f);
        }
        Expr coef = mul(ctx, rest);
        auto it = gindex.find(power.get());
        if (it == gindex.end()) {
            gindex.emplace(power.get(), groups.size());
            groups.push_back({power, {coef}});
        } else {
            groups[it->second].second.push_back(coef);
        }
    }
    std::sort(groups.begin(), groups.end(), [](auto& x, auto& y) { return compare(x.first, y.first) < 0; });
    std::vector<Expr> out;
    for (auto& [power, parts] : groups) {
        Expr coef = collect_rec(add(ctx, parts), vars, k + 1, op);
        out.push_back(mul(coef, pow(v, power)));
    }
    return add(ctx, out);
}

}  // namespace

Expr collect(const Expr& e, const std::vector<Expr>& vars, const std::string& coeff_op) {
    for (auto& v : vars) check_same_context(e, v);
    return collect_rec(e, vars, 0, coeff_op);
}

Expr collect_expanded(const Expr& e, const Expr& expanded, const std::vector<Expr>& vars, const std::string& coeff_op) {
    for (auto& v : vars) check_same_context(e, v);
    if (vars.empty()) return coeff_op.empty() ? e : apply_named(e, coeff_op, Expr());
    return collect_level(expanded, vars, 0, coeff_op);
}

// ---------------------------------------------------------------- apart

namespace {

// Univariate polynomial in `v` with coefficients in Q(i)(other symbols),
// kept in canonical rational form; c[k] is the coefficient of v^k.
struct UPoly {
    std::vector<Expr> c;
    Context* ctx;

    explicit UPoly(Context* x) : ctx(x) {}
    long deg() const { return (long)c.size() - 1; }
    bool zero() const { return c.empty(); }
    void trim() {
        while (!c.empty() && is_zero(c.back())) c.pop_back();
    }
    const Expr& lead() const { return c.back(); }
};

// Coefficient-swell guard (W10-16). The coefficients are rational functions in the other symbols, canonicalised by
// together() (a multivariate gcd inside FLINT that cannot be interrupted). The extended Euclid of pinvmod over
// Q(params) swells roughly twofold per step, so a few steps past the point where the operand is hopeless one call
// ran for seconds and above 1.5 GB, deaf to the time budget. The operand's tree size (counted with early exit, so
// the check is O(limit) even on a heavily shared DAG) is compared with a fixed limit before the call: successful
// calls in the apart differential never exceed 45 000 nodes, the limit is 200 000.
constexpr long kApartCoeffNodes = 200000;

bool tree_size_within(const Expr& e, long& left) {
    if (--left < 0) return false;
    switch (e.kind()) {
        case Kind::Add:
        case Kind::Mul:
        case Kind::Call:
            for (const Expr& a : args_view(e))
                if (!tree_size_within(a, left)) return false;
            return true;
        case Kind::Pow:
            return tree_size_within(as<PowNode>(e).base, left) && tree_size_within(as<PowNode>(e).exp, left);
        default:
            return true;
    }
}

Expr kcanon(const Expr& e) {
    if (is_number(e)) return e;
    check_deadline();
    long left = kApartCoeffNodes;
    if (!tree_size_within(e, left))
        throw ExpansionBudgetExceeded("apart: a coefficient grew beyond " + std::to_string(kApartCoeffNodes) +
                                      " nodes (extended Euclid over a multivariate coefficient field)");
    return together(e);
}
Expr kadd(const Expr& a, const Expr& b) { return kcanon(add(a, b)); }
Expr ksub(const Expr& a, const Expr& b) { return kcanon(sub(a, b)); }
Expr kmul(const Expr& a, const Expr& b) { return kcanon(mul(a, b)); }
Expr kdiv(const Expr& a, const Expr& b) { return kcanon(div(a, b)); }

UPoly to_upoly(const Expr& e, const Expr& v) {
    Context* ctx = e.ctx();
    UPoly p(ctx);
    Expr ex = expand(e);
    std::vector<Expr> terms = ex.kind() == Kind::Add ? args_view(ex) : std::vector<Expr>{ex};
    std::vector<std::vector<Expr>> parts;
    std::vector<Expr> fs;
    for (auto& t : terms) {
        if (is_zero(t)) continue;
        Num c;
        term_parts(t, c, fs);
        long k = 0;
        std::vector<Expr> rest{number(ctx, c)};
        for (auto& f : fs) {
            auto [b, kk] = base_exponent(f);
            if (b == v) {
                if (!is_integer_number(kk) || num_of(kk).is_negative_real())
                    throw UnsupportedDomainError("apart: not a polynomial in the variable");
                k = num_of(kk).get_si();
            } else {
                if (depends_on(f, v)) throw UnsupportedDomainError("apart: the variable appears inside another function");
                rest.push_back(f);
            }
        }
        if ((long)parts.size() <= k) parts.resize(k + 1);
        parts[k].push_back(mul(ctx, rest));
    }
    for (auto& ps : parts) p.c.push_back(kcanon(add(ctx, ps)));
    p.trim();
    return p;
}

Expr from_upoly(const UPoly& p, const Expr& v) {
    std::vector<Expr> terms;
    for (size_t k = 0; k < p.c.size(); ++k)
        if (!is_zero(p.c[k])) terms.push_back(mul(p.c[k], pow_si(v, (long)k)));
    return add(p.ctx, terms);
}

UPoly padd(const UPoly& a, const UPoly& b, bool subtract = false) {
    UPoly r(a.ctx);
    r.c.resize(std::max(a.c.size(), b.c.size()), a.ctx->zero());
    for (size_t i = 0; i < r.c.size(); ++i) {
        Expr x = i < a.c.size() ? a.c[i] : a.ctx->zero();
        Expr y = i < b.c.size() ? b.c[i] : a.ctx->zero();
        r.c[i] = subtract ? ksub(x, y) : kadd(x, y);
    }
    r.trim();
    return r;
}

UPoly pmul(const UPoly& a, const UPoly& b) {
    UPoly r(a.ctx);
    if (a.zero() || b.zero()) return r;
    std::vector<std::vector<Expr>> parts(a.c.size() + b.c.size() - 1);
    for (size_t i = 0; i < a.c.size(); ++i)
        for (size_t j = 0; j < b.c.size(); ++j)
            if (!is_zero(a.c[i]) && !is_zero(b.c[j])) parts[i + j].push_back(mul(a.c[i], b.c[j]));
    for (auto& ps : parts) r.c.push_back(kcanon(add(a.ctx, ps)));
    r.trim();
    return r;
}

void pdivrem(const UPoly& a, const UPoly& b, UPoly& q, UPoly& r) {
    if (b.zero()) throw DivisionByZeroError("apart: division by the zero polynomial");
    q = UPoly(a.ctx);
    r = a;
    if (r.deg() < b.deg()) return;
    q.c.assign(r.deg() - b.deg() + 1, a.ctx->zero());
    while (!r.zero() && r.deg() >= b.deg()) {
        check_deadline();
        long shift = r.deg() - b.deg();
        Expr f = kdiv(r.lead(), b.lead());
        q.c[shift] = f;
        for (size_t i = 0; i < b.c.size(); ++i) r.c[i + shift] = ksub(r.c[i + shift], kmul(f, b.c[i]));
        r.c.back() = a.ctx->zero();  // exact cancellation of the leading term
        r.trim();
    }
    q.trim();
}

UPoly pmod(const UPoly& a, const UPoly& b) {
    UPoly q(a.ctx), r(a.ctx);
    pdivrem(a, b, q, r);
    return r;
}

// s with s*a = 1 mod b (a and b coprime).
UPoly pinvmod(const UPoly& a, const UPoly& b) {
    Context* ctx = a.ctx;
    UPoly r0 = b, r1 = pmod(a, b);
    UPoly s0(ctx), s1(ctx);
    s1.c = {ctx->one()};
    while (!r1.zero() && r1.deg() > 0) {
        UPoly q(ctx), r(ctx);
        pdivrem(r0, r1, q, r);
        UPoly s = padd(s0, pmul(q, s1), true);
        r0 = r1;
        r1 = r;
        s0 = s1;
        s1 = s;
    }
    if (r1.zero()) throw UnsupportedDomainError("apart: factors are not coprime");
    UPoly inv(ctx);
    inv.c = {kdiv(ctx->one(), r1.c[0])};
    return pmod(pmul(s1, inv), b);
}

}  // namespace

Expr apart(const Expr& e, const Expr& v) { return apart_impl(e, v, true); }
Expr apart_general(const Expr& e, const Expr& v) { return apart_impl(e, v, false); }

Expr apart_impl(const Expr& e, const Expr& v, bool fast_path) {
    check_same_context(e, v);
    if (v.kind() != Kind::Symbol) throw UnsupportedDomainError("apart: the variable must be a symbol");
    auto [num, den] = fraction(e);
    if (!depends_on(den, v)) return expand(e);
    return apart_fraction(num, den, v, fast_path);
}

Expr apart_fraction(const Expr& num, const Expr& den, const Expr& v, bool fast_path) {
    Context* ctx = num.ctx();
    if (fast_path)
        if (auto fast = apart_rational_fast(num, den, v)) return *fast;
    UPoly N = to_upoly(num, v), D = to_upoly(den, v);
    UPoly Q(ctx), R(ctx);
    pdivrem(N, D, Q, R);
    // Factor the (real, integer) denominator over Q; factors free of v are constants.
    Expr fd = factor(den);
    std::vector<Expr> fl = fd.kind() == Kind::Mul ? args_view(fd) : std::vector<Expr>{fd};
    Expr c = ctx->one();
    std::vector<std::pair<Expr, long>> qs;
    for (auto& f : fl) {
        auto [b, k] = base_exponent(f);
        if (!depends_on(b, v)) { c = mul(c, f); continue; }
        if (!is_integer_number(k) || !num_of(k).is_positive_real()) throw UnsupportedDomainError("apart: unexpected factorisation");
        long kk = num_of(k).get_si();
        // Normalise each factor to a positive leading coefficient in v.
        Expr lead = to_upoly(b, v).lead();
        if (is_number(lead) && num_of(lead).is_real() && num_of(lead).is_negative_real()) {
            qs.push_back({add(ctx, {neg(b)}), kk});  // flattened: -(a - x) = x - a
            if (kk % 2) c = neg(c);
            continue;
        }
        qs.push_back({b, kk});
    }
    std::vector<Expr> out{from_upoly(Q, v)};
    if (!R.zero()) {
        Expr inv_c = pow(c, ctx->minus_one());
        for (size_t i = 0; i < qs.size(); ++i) {
            check_deadline();
            UPoly q = to_upoly(qs[i].first, v);
            UPoly P(ctx);
            P.c = {ctx->one()};
            for (long j = 0; j < qs[i].second; ++j) P = pmul(P, q);
            UPoly M(ctx);
            M.c = {ctx->one()};
            for (size_t j = 0; j < qs.size(); ++j) {
                if (j == i) continue;
                UPoly qj = to_upoly(qs[j].first, v);
                for (long t = 0; t < qs[j].second; ++t) M = pmul(M, qj);
            }
            UPoly A = qs.size() == 1 ? pmod(R, P) : pmod(pmul(pmod(R, P), pinvmod(M, P)), P);
            // q-adic digits: A = a0 + a1 q + ... ; term a_j / q^(k - j)
            long k = qs[i].second;
            for (long j = 0; j < k && !A.zero(); ++j) {
                UPoly quo(ctx), rem(ctx);
                pdivrem(A, q, quo, rem);
                if (!rem.zero())  // numerator with its rational content pulled out, as Mathematica writes it
                    out.push_back(mul(ctx, {inv_c, factor_terms(from_upoly(rem, v)), pow_si(qs[i].first, -(k - j))}));
                A = quo;
            }
        }
    }
    return add(ctx, out);
}

// ---------------------------------------------------------------- named operations, merge, predicates

namespace {

Expr apply_named(const Expr& e, const std::string& op, const Expr& var) {
    if (op == "expand") return expand(e);
    if (op == "together") return together(e);
    if (op == "cancel") return cancel(e);
    if (op == "factor") return factor(e);
    if (op == "factor_terms") return factor_terms(e);
    if (op == "numerator") return numerator(e);
    if (op == "denominator") return denominator(e);
    if (op == "apart" || op == "collect") {
        if (!var) throw UnsupportedDomainError(op + " needs a variable");
        return op == "apart" ? apart(e, var) : collect(e, {var});
    }
    if (op == "assumptions") return apply_assumptions(e);
    if (op == "trig_sin") return pythagoras(e, "sin");
    if (op == "trig_cos") return pythagoras(e, "cos");
    if (op == "trig_sinh") return pythagoras(e, "sinh");
    if (op == "trig_cosh") return pythagoras(e, "cosh");
    throw UnsupportedDomainError("unknown operation '" + op + "'");
}

}  // namespace

Expr apply_op(const Expr& e, const std::string& op, const Expr& var) { return apply_named(e, op, var); }

Expr merge_terms(const Expr& e, const std::vector<int>& indices, const std::string& op, const Expr& var) {
    if (e.kind() != Kind::Add) throw UnsupportedDomainError("merge_terms: the target must be a sum");
    std::vector<Expr> a = args_view(e);
    std::vector<bool> chosen(a.size(), false);
    for (int i : indices) {
        if (i < 0 || i >= (int)a.size()) throw UnsupportedDomainError("merge_terms: index out of range");
        if (chosen[i]) throw UnsupportedDomainError("merge_terms: repeated index");
        chosen[i] = true;
    }
    if (indices.size() < 2) throw UnsupportedDomainError("merge_terms: choose at least two terms");
    std::vector<Expr> picked, rest;
    for (size_t i = 0; i < a.size(); ++i) (chosen[i] ? picked : rest).push_back(a[i]);
    rest.push_back(apply_named(add(e.ctx(), picked), op, var));
    return add(e.ctx(), rest);
}

bool is_expanded(const Expr& e) { return expand(e) == e; }
bool is_together(const Expr& e) { return together(e) == e; }
bool is_factored(const Expr& e) { return factor(e) == e; }
bool is_collected(const Expr& e, const std::vector<Expr>& vars) { return collect(e, vars) == e; }
bool is_apart(const Expr& e, const Expr& var) { return apart(e, var) == e; }

// ---------------------------------------------------------------- modular evaluation

namespace {

constexpr uint64_t kUndefined = ~0ull;

struct Mod {
    uint64_t p, pinv, sqrtm1 = 0;
    bool have_sqrtm1 = false;
    uint64_t mul(uint64_t a, uint64_t b) const { return n_mulmod2_preinv(a, b, p, pinv); }
    uint64_t add(uint64_t a, uint64_t b) const { return n_addmod(a, b, p); }
    uint64_t inv(uint64_t a) const { return a == 0 ? kUndefined : n_invmod(a, p); }
    uint64_t fmpz_mod(const fmpz_t z) const { return fmpz_fdiv_ui(z, p); }
    uint64_t rational(const fmpq* q) const {
        uint64_t d = fmpz_mod(fmpq_denref(q));
        if (d == 0) return kUndefined;
        return mul(fmpz_mod(fmpq_numref(q)), inv(d));
    }
    uint64_t number(const Num& v) const {
        uint64_t re = rational(v.re());
        if (v.is_real() || re == kUndefined) return re;
        if (!have_sqrtm1) throw UnsupportedDomainError("evaluate_mod: I needs a prime p = 1 mod 4");
        uint64_t im = rational(v.im());
        if (im == kUndefined) return kUndefined;
        return add(re, mul(im, sqrtm1));
    }
};

}  // namespace

std::vector<std::optional<uint64_t>> evaluate_mod(const Expr& e, const std::vector<Expr>& vars,
                                                  const std::vector<std::vector<uint64_t>>& points, uint64_t p) {
    if (p < 3 || p >= (1ull << 62) || !n_is_prime(p)) throw UnsupportedDomainError("evaluate_mod: p must be an odd prime below 2^62");
    Mod M{p, n_preinvert_limb(p)};
    if (p % 4 == 1) {
        M.sqrtm1 = n_sqrtmod(p - 1, p);
        M.have_sqrtm1 = true;
    }
    for (auto& v : vars) check_same_context(e, v);
    std::vector<Expr> order = postorder(e);
    ExprMap<size_t> slot;
    for (size_t i = 0; i < order.size(); ++i) slot.emplace(order[i], i);
    // Point-independent data: numbers, coefficients, variable indices.
    struct Op {
        Kind kind;
        uint64_t value = 0;                // numbers / constants of sums
        std::vector<uint64_t> coeffs;      // Add coefficients, or Mul coefficient in value
        std::vector<size_t> kids;
        int var = -1;
        long long exponent = 0;            // Pow
        bool exp_negative = false;
    };
    std::vector<Op> ops(order.size());
    for (size_t i = 0; i < order.size(); ++i) {
        const Expr& n = order[i];
        Op& o = ops[i];
        o.kind = n.kind();
        switch (n.kind()) {
            case Kind::Number: o.value = M.number(num_of(n)); break;
            case Kind::Symbol: {
                auto it = std::find(vars.begin(), vars.end(), n);
                if (it == vars.end()) throw UnsupportedDomainError("evaluate_mod: no value for symbol '" + as<SymbolNode>(n).name + "'");
                o.var = (int)(it - vars.begin());
                break;
            }
            case Kind::Add: {
                auto& a = as<AddNode>(n);
                o.value = M.number(a.constant);
                for (size_t k = 0; k < a.terms.size(); ++k) {
                    o.coeffs.push_back(M.number(a.coeffs[k]));
                    o.kids.push_back(slot.at(a.terms[k]));
                }
                break;
            }
            case Kind::Mul: {
                auto& m = as<MulNode>(n);
                o.value = M.number(m.coeff);
                for (auto& f : m.factors) o.kids.push_back(slot.at(f));
                break;
            }
            case Kind::Pow: {
                auto& pw = as<PowNode>(n);
                if (!is_integer_number(pw.exp)) throw UnsupportedDomainError("evaluate_mod: non-integer powers are not supported");
                o.kids.push_back(slot.at(pw.base));
                fmpz_t k;
                fmpz_init(k);
                fmpz_abs(k, fmpq_numref(num_of(pw.exp).re()));
                o.exp_negative = num_of(pw.exp).is_negative_real();
                o.exponent = (long long)fmpz_fdiv_ui(k, p - 1);  // Fermat, valid for nonzero bases
                if (o.exponent == 0 && !fmpz_is_zero(k)) o.exponent = (long long)(p - 1);
                fmpz_clear(k);
                break;
            }
            default:
                throw UnsupportedDomainError("evaluate_mod: functions and constants are not supported");
        }
    }
    std::vector<std::optional<uint64_t>> out;
    out.reserve(points.size());
    std::vector<uint64_t> val(order.size());
    for (auto& pt : points) {
        check_deadline();
        if (pt.size() != vars.size()) throw UnsupportedDomainError("evaluate_mod: each point needs one value per variable");
        bool undefined = false;
        for (size_t i = 0; i < order.size() && !undefined; ++i) {
            const Op& o = ops[i];
            uint64_t v = 0;
            switch (o.kind) {
                case Kind::Number: v = o.value; break;
                case Kind::Symbol: v = pt[o.var] % p; break;
                case Kind::Add:
                    v = o.value;
                    for (size_t k = 0; k < o.kids.size() && v != kUndefined; ++k) {
                        uint64_t t = val[o.kids[k]];
                        if (t == kUndefined || o.coeffs[k] == kUndefined) { v = kUndefined; break; }
                        v = M.add(v, M.mul(o.coeffs[k], t));
                    }
                    break;
                case Kind::Mul:
                    v = o.value;
                    for (size_t k = 0; k < o.kids.size() && v != kUndefined; ++k) {
                        uint64_t t = val[o.kids[k]];
                        v = t == kUndefined ? kUndefined : M.mul(v, t);
                    }
                    break;
                case Kind::Pow: {
                    uint64_t b = val[o.kids[0]];
                    if (b == kUndefined) { v = kUndefined; break; }
                    if (b == 0) { v = o.exp_negative ? kUndefined : 0; break; }
                    v = n_powmod2_preinv(b, (ulong)o.exponent, p, M.pinv);
                    if (o.exp_negative) v = M.inv(v);
                    break;
                }
                default: break;
            }
            if (v == kUndefined) undefined = true;
            val[i] = v;
        }
        out.push_back(undefined ? std::nullopt : std::optional<uint64_t>(val[order.size() - 1]));
    }
    return out;
}

}  // namespace wolfsymb
