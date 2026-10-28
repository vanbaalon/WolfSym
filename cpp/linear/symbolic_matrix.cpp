#include "linear/symbolic_matrix.hpp"

#include "core/deadline.hpp"
#include "expr/ops.hpp"
#include "poly/mpoly.hpp"
#include "poly/rational.hpp"


namespace wolfsymb {

namespace {

using namespace poly_detail;

// Every number real, every generator a symbol (so no relation among the generators is lost).
bool admissible(const Expr& e, ExprSet& gens) {
    for (const Expr& n : postorder(e))
        if (n.kind() == Kind::Number && !num_of(n).is_real()) return false;
    check_exponents_fit(e);
    collect_gens(e, Mode::Rational, gens);
    return true;
}

struct Prepared {
    std::unique_ptr<Space> space;
    std::vector<MP> m;       // row-major polynomial matrix: row i of the input times L_i
    std::vector<MP> scale;   // L_i, the cleared denominators
    bool polynomial = true;
};

std::optional<Prepared> prepare(const std::vector<Expr>& entries, size_t n) {
    if (n == 0 || entries.size() != n * n) return std::nullopt;
    Context* ctx = entries[0].ctx();
    ExprSet gens;
    for (const Expr& e : entries) {
        if (e.ctx() != ctx || ctx->settings().characteristic || !admissible(e, gens)) return std::nullopt;
    }
    for (const Expr& g : gens)
        if (g.kind() != Kind::Symbol) return std::nullopt;
    Prepared p;
    p.space = std::make_unique<Space>(ctx, gens);
    const Space& s = *p.space;
    RationalConverter conv(s);
    std::vector<RF> rf;
    rf.reserve(entries.size());
    for (const Expr& e : entries) rf.push_back(conv.canonicalize(conv.convert(e)));
    p.m.reserve(entries.size());
    for (size_t i = 0; i < n; ++i) {
        MP l = s.one();
        for (size_t j = 0; j < n; ++j) {
            const MP& d = rf[i * n + j].d;
            if (d.is_one()) continue;
            p.polynomial = false;
            MP g(s.ctx());
            if (!fmpq_mpoly_gcd(g.get(), l.get(), d.get(), s.ctx()))
                throw UnsupportedDomainError("polynomial gcd failed (exponents too large)");
            l = l * d.exact_div(g);
        }
        for (size_t j = 0; j < n; ++j) {
            const RF& r = rf[i * n + j];
            p.m.push_back(r.d.is_one() ? (l.is_one() ? r.n : r.n * l) : r.n * l.exact_div(r.d));
        }
        p.scale.push_back(std::move(l));
    }
    return p;
}

// The nonzero entry of column k in rows k.. with the fewest terms (the cheapest pivot), or -1.
long choose_pivot(const std::vector<MP>& m, size_t rows, size_t width, size_t k, size_t col) {
    long best = -1;
    for (size_t i = k; i < rows; ++i) {
        const MP& v = m[i * width + col];
        if (v.is_zero()) continue;
        if (best < 0 || v.length() < m[best * width + col].length()) best = (long)i;
    }
    return best;
}

void swap_rows(std::vector<MP>& m, size_t width, size_t a, size_t b) {
    for (size_t j = 0; j < width; ++j) std::swap(m[a * width + j], m[b * width + j]);
}

// (p a - q b) / prev, exactly
MP bareiss_step(const MP& p, const MP& a, const MP& q, const MP& b, const MP& prev) {
    MP t = q.is_zero() || b.is_zero() ? p * a : p * a - q * b;
    return prev.is_one() || t.is_zero() ? t : t.exact_div(prev);
}

Expr quotient(const Space& s, RationalConverter& conv, MP num, MP den) {
    RF r = conv.canonicalize(RF{std::move(num), std::move(den)});
    Expr top = s.to_expr(r.n);
    return r.d.is_one() ? top : mul(top, pow(s.to_expr(r.d), s.ectx()->minus_one()));
}

MP product(const Space& s, const std::vector<MP>& ps) {
    MP r = s.one();
    for (const MP& p : ps)
        if (!p.is_one()) r = r * p;
    return r;
}

}  // namespace

std::optional<Expr> symbolic_det(const std::vector<Expr>& entries, size_t n, bool* polynomial) {
    auto prepared = prepare(entries, n);
    if (!prepared) return std::nullopt;
    Prepared& p = *prepared;
    if (polynomial) *polynomial = p.polynomial;
    const Space& s = *p.space;
    std::vector<MP>& m = p.m;
    MP prev = s.one();
    bool negate = false;
    for (size_t k = 0; k + 1 < n; ++k) {
        check_deadline();
        long piv = choose_pivot(m, n, n, k, k);
        if (piv < 0) return number(s.ectx(), Num(0));
        if ((size_t)piv != k) {
            swap_rows(m, n, k, (size_t)piv);
            negate = !negate;
        }
        const MP& pk = m[k * n + k];
        for (size_t i = k + 1; i < n; ++i) {
            const MP q = m[i * n + k];
            for (size_t j = k + 1; j < n; ++j) m[i * n + j] = bareiss_step(pk, m[i * n + j], q, m[k * n + j], prev);
        }
        prev = pk;
    }
    MP d = m[n * n - 1];
    if (negate) d = d.neg();
    RationalConverter conv(s);
    return quotient(s, conv, std::move(d), product(s, p.scale));
}

std::optional<SymbolicInverse> symbolic_inverse(const std::vector<Expr>& entries, size_t n) {
    auto prepared = prepare(entries, n);
    if (!prepared) return std::nullopt;
    Prepared& p = *prepared;
    const Space& s = *p.space;
    // the augmented matrix [M | I], n x 2n
    const size_t w = 2 * n;
    std::vector<MP> m;
    m.reserve(n * w);
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) m.push_back(std::move(p.m[i * n + j]));
        for (size_t j = 0; j < n; ++j) m.push_back(i == j ? s.one() : s.zero());
    }
    MP prev = s.one();
    bool negate = false;
    for (size_t k = 0; k < n; ++k) {
        check_deadline();
        long piv = choose_pivot(m, n, w, k, k);
        if (piv < 0) throw UnsupportedDomainError("Inverse: singular matrix");
        if ((size_t)piv != k) {
            swap_rows(m, w, k, (size_t)piv);
            negate = !negate;
        }
        const MP pk = m[k * w + k];
        for (size_t i = 0; i < n; ++i) {
            if (i == k) continue;
            const MP q = m[i * w + k];
            for (size_t j = k + 1; j < w; ++j) m[i * w + j] = bareiss_step(pk, m[i * w + j], q, m[k * w + j], prev);
            m[i * w + k] = s.zero();
        }
        // The pivot row stays: its entries are already the minors of order k + 1 (Cramer numerators over the first
        // k + 1 rows), the scale every other row reaches in this step. The diagonal entries of the rows above are
        // not updated (they would all become pk); only the last pivot is read.
        prev = pk;
    }
    // [d I | adj(PM) P]: every diagonal entry equals d = det(PM)
    const MP& d = m[(n - 1) * w + (n - 1)];
    RationalConverter conv(s);
    SymbolicInverse out;
    out.polynomial = p.polynomial;
    out.values.reserve(n * n);
    // Entry (i, j) is a/d with a = adj_ij L_j. d is made primitive with a positive leading coefficient (dn = d/c);
    // each entry is cancelled by gcd(a, dn), skipped where it is 1 for a cheap reason (a constant; a monomial
    // while no variable divides dn), and the denominator expression is shared by the entries that do not cancel.
    MP dn = d;
    fmpq_t c, lc;
    fmpq_init(c);
    fmpq_init(lc);
    fmpq_mpoly_content(c, dn.get(), s.ctx());
    fmpq_mpoly_get_term_coeff_fmpq(lc, dn.get(), 0, s.ctx());
    if (fmpq_sgn(lc) < 0) fmpq_neg(c, c);
    fmpq_mpoly_scalar_div_fmpq(dn.get(), dn.get(), c, s.ctx());
    const bool constant = dn.is_constant();
    const slong nv = s.nv();
    bool monomial_factor = false;           // some variable divides dn
    if (!constant) {
        std::vector<slong> lo(nv), e(nv);
        std::vector<ulong> eu(nv);
        for (slong t = 0; t < dn.length(); ++t) {
            fmpq_mpoly_get_term_exp_ui(eu.data(), dn.get(), t, s.ctx());
            for (slong v = 0; v < nv; ++v) lo[v] = t ? std::min<slong>(lo[v], (slong)eu[v]) : (slong)eu[v];
        }
        for (slong v = 0; v < nv; ++v) monomial_factor = monomial_factor || lo[v] > 0;
    }
    Expr dinv = constant ? Expr() : pow(s.to_expr(dn), s.ectx()->minus_one());
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) {
            const MP& a0 = m[i * w + n + j];
            if (a0.is_zero()) {
                out.values.push_back(number(s.ectx(), Num(0)));
                continue;
            }
            MP a = p.scale[j].is_one() ? a0 : a0 * p.scale[j];
            fmpq_mpoly_scalar_div_fmpq(a.get(), a.get(), c, s.ctx());
            if (constant) {
                out.values.push_back(s.to_expr(a));
                continue;
            }
            if (a.is_constant() || (a.length() == 1 && !monomial_factor)) {
                out.values.push_back(mul(s.to_expr(a), dinv));
                continue;
            }
            MP g(s.ctx());
            if (!fmpq_mpoly_gcd(g.get(), a.get(), dn.get(), s.ctx()))
                throw UnsupportedDomainError("polynomial gcd failed (exponents too large)");
            if (g.is_constant()) {
                out.values.push_back(mul(s.to_expr(a), dinv));
                continue;
            }
            RF r = conv.canonicalize(RF{a.exact_div(g), dn.exact_div(g)});
            Expr top = s.to_expr(r.n);
            out.values.push_back(r.d.is_one() ? top : mul(top, pow(s.to_expr(r.d), s.ectx()->minus_one())));
        }
    fmpq_clear(c);
    fmpq_clear(lc);
    out.determinant = quotient(s, conv, negate ? d.neg() : d, product(s, p.scale));
    return out;
}

}  // namespace wolfsymb
