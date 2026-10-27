// Canonical total order on expressions (PLAN-V4 §3.1 rule 4).
#include "expr/expr.hpp"

namespace wolfsymb {

namespace {

int cmp_int(long a, long b) { return a < b ? -1 : (a > b ? 1 : 0); }

int cmp_str(const std::string& a, const std::string& b) {
    int c = a.compare(b);
    return c < 0 ? -1 : (c > 0 ? 1 : 0);
}

// Plain (base, exponent) view of a Mul factor; unlike split_power it does not
// rewrite exp(a) as E^a, so it reflects the stored structure.
std::pair<const Expr*, const Expr*> base_exp(const Expr& f, const Expr& one) {
    if (f.kind() == Kind::Pow) {
        auto& p = as<PowNode>(f);
        return {&p.base, &p.exp};
    }
    return {&f, &one};
}

template <class Seq, class Cmp>
int cmp_seq(const Seq& a, const Seq& b, Cmp cmp) {
    size_t n = std::min(a.size(), b.size());
    for (size_t i = 0; i < n; ++i) {
        int c = cmp(a[i], b[i]);
        if (c) return c;
    }
    return cmp_int((long)a.size(), (long)b.size());
}

}  // namespace

int compare_heads(const Head* a, const Head* b) {
    if (a == b) return 0;
    int c = cmp_str(a->name, b->name);
    if (c) return c;
    c = cmp_int(a->arity, b->arity);
    if (c) return c;
    c = cmp_int(a->is_derivative(), b->is_derivative());
    if (c) return c;
    return cmp_seq(a->orders, b->orders, [](int x, int y) { return cmp_int(x, y); });
}

int compare_factors(const Expr& f, const Expr& g) {
    if (f == g) return 0;
    const Expr& one = f.ctx()->one();
    auto [bf, ef] = base_exp(f, one);
    auto [bg, eg] = base_exp(g, one);
    int c = compare(*bf, *bg);
    return c ? c : compare(*ef, *eg);
}

namespace {

// The factors of a term: a Mul's factor list, or the term itself as the single factor (no allocation).
struct Factors {
    const Expr* data;
    size_t n;
    const Expr& operator[](size_t i) const { return data[i]; }
    size_t size() const { return n; }
};
Factors factors_of(const Expr& t) {
    if (t.kind() == Kind::Mul) {
        const auto& f = as<MulNode>(t).factors;
        return {f.data(), f.size()};
    }
    return {&t, 1};
}

bool has_numeric_power(const Factors& fs) {
    for (size_t i = 0; i < fs.n; ++i)
        if (fs[i].kind() == Kind::Pow && is_number(as<PowNode>(fs[i]).exp) && num_of(as<PowNode>(fs[i]).exp).is_real())
            return true;
    return false;
}

// Total degree of a term: the sum of its real numeric exponents, with any
// other exponent counting as 1.
Num term_degree(const Factors& factors) {
    Num d(0);
    for (size_t i = 0; i < factors.n; ++i) {
        const Expr& f = factors[i];
        if (f.kind() == Kind::Pow && is_number(as<PowNode>(f).exp) && num_of(as<PowNode>(f).exp).is_real())
            d += num_of(as<PowNode>(f).exp);
        else
            d += Num(1);
    }
    return d;
}

// -compare(degree(a), degree(b)); without numeric exponents the degree is the number of factors (no Num arithmetic).
int compare_degrees_desc(const Factors& fa, const Factors& fb) {
    if (!has_numeric_power(fa) && !has_numeric_power(fb)) return cmp_int((long)fb.n, (long)fa.n);
    return -term_degree(fa).compare(term_degree(fb));
}

// Lexicographic on factors by base; for equal bases the higher exponent first.
int compare_factors_desc(const Expr& f, const Expr& g) {
    if (f == g) return 0;
    const Expr& one = f.ctx()->one();
    auto [bf, ef] = base_exp(f, one);
    auto [bg, eg] = base_exp(g, one);
    int c = compare(*bf, *bg);
    return c ? c : -compare(*ef, *eg);
}

}  // namespace

// Terms of a sum are in graded lexicographic order, highest degree first:
// x^2 > x*y > x > y, and (x + y)^3 expands as x^3 + 3x^2y + 3xy^2 + y^3.
int compare_terms(const Expr& a, const Expr& b) {
    if (a == b) return 0;
    int c = compare_degrees_desc(factors_of(a), factors_of(b));
    if (c) return c;
    return compare_terms_same_degree(a, b);
}

int compare_terms_same_degree(const Expr& a, const Expr& b) {
    if (a == b) return 0;
    Factors fa = factors_of(a), fb = factors_of(b);
    int c = 0;
    size_t n = std::min(fa.n, fb.n);
    for (size_t i = 0; i < n; ++i)
        if ((c = compare_factors_desc(fa[i], fb[i]))) return c;
    c = cmp_int((long)fb.n, (long)fa.n);
    if (c) return c;
    return compare(a, b);
}

int compare(const Expr& a, const Expr& b) {
    if (a == b) return 0;
    if (a.kind() != b.kind()) return cmp_int((int)a.kind(), (int)b.kind());
    int c = 0;
    switch (a.kind()) {
        case Kind::Number:
            c = num_of(a).compare(num_of(b));
            break;
        case Kind::Constant:
            c = cmp_int((int)as<ConstantNode>(a).id, (int)as<ConstantNode>(b).id);
            break;
        case Kind::Symbol: {
            auto& x = as<SymbolNode>(a);
            auto& y = as<SymbolNode>(b);
            c = cmp_str(x.name, y.name);
            if (!c) c = cmp_int(x.assumptions, y.assumptions);
            break;
        }
        case Kind::Call: {
            auto& x = as<CallNode>(a);
            auto& y = as<CallNode>(b);
            c = compare_heads(x.head, y.head);
            if (!c) c = cmp_seq(x.args, y.args, compare);
            break;
        }
        case Kind::Pow: {
            auto& x = as<PowNode>(a);
            auto& y = as<PowNode>(b);
            c = compare(x.base, y.base);
            if (!c) c = compare(x.exp, y.exp);
            break;
        }
        case Kind::Mul: {
            auto& x = as<MulNode>(a);
            auto& y = as<MulNode>(b);
            c = cmp_seq(x.factors, y.factors, compare_factors);
            if (!c) c = x.coeff.compare(y.coeff);
            break;
        }
        case Kind::Add: {
            auto& x = as<AddNode>(a);
            auto& y = as<AddNode>(b);
            size_t n = std::min(x.terms.size(), y.terms.size());
            for (size_t i = 0; i < n && !c; ++i) {
                c = compare_terms(x.terms[i], y.terms[i]);
                if (!c) c = x.coeffs[i].compare(y.coeffs[i]);
            }
            if (!c) c = cmp_int((long)x.terms.size(), (long)y.terms.size());
            if (!c) c = x.constant.compare(y.constant);
            break;
        }
        default:
            break;
    }
    if (c) return c;
    // Structurally equal nodes are the same pointer within a context, so only
    // nodes from different contexts can reach this point.
    return cmp_str(a.ctx()->id(), b.ctx()->id());
}

}  // namespace wolfsymb
