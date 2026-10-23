#include "groebner/api.hpp"

#include <optional>

#include "core/error.hpp"
#include "expr/ops.hpp"
#include "poly/poly.hpp"
#include "poly/rational.hpp"

namespace wolfsymb {

namespace {

gb::Order to_gb(MonomialOrder o) {
    return o == MonomialOrder::Lex ? gb::Order::Lex : o == MonomialOrder::DegLex ? gb::Order::DegLex : gb::Order::DegRevLex;
}

// Input with coefficients in Q(i), or nullopt when a coefficient involves parameters.
std::optional<std::vector<gb::QPoly>> rational_input(const std::vector<Expr>& polys, const std::vector<Expr>& gens) {
    std::vector<gb::QPoly> out;
    for (const Expr& p : polys) {
        gb::QPoly f;
        for (auto& [k, c] : coefficients(p, gens)) {
            if (!is_number(c)) return std::nullopt;
            std::vector<uint32_t> e(k.size());
            for (size_t i = 0; i < k.size(); ++i) {
                if (k[i] < 0) throw UnsupportedDomainError("groebner_basis: negative power of a generator");
                e[i] = (uint32_t)k[i];
            }
            f.push_back({std::move(e), num_of(c)});
        }
        if (!f.empty()) out.push_back(std::move(f));
    }
    return out;
}

// Polynomials given as (exponents, coefficient) terms, through FLINT: Space::to_expr builds
// the canonical sum in one pass (term-by-term L0 construction is far slower).
template <class Poly, class Coeff>
std::vector<Expr> to_exprs(Context* ctx, const std::vector<Expr>& gens, const std::vector<Poly>& polys, Coeff coeff) {
    poly_detail::Space s(ctx, gens);
    std::vector<Expr> out;
    std::vector<ulong> e(s.nv(), 0);
    fmpq_t q;
    fmpq_init(q);
    for (const Poly& f : polys) {
        poly_detail::TermSink sink(s.ctx());
        sink.reserve(f.size());
        for (const auto& t : f) {
            for (size_t i = 0; i < gens.size(); ++i) e[i] = t.exp[i];
            coeff(q, t);
            sink.add(q, e.data());
        }
        out.push_back(s.to_expr(sink.finish()));
    }
    fmpq_clear(q);
    return out;
}

}  // namespace

std::vector<Expr> groebner_basis(const std::vector<Expr>& polys, const std::vector<Expr>& gens, MonomialOrder order,
                                 unsigned long modulus, gb::F4Stats* stats) {
    if (gens.empty()) throw UnsupportedDomainError("groebner_basis: no generators");
    for (const Expr& g : gens)
        if (g.kind() != Kind::Symbol) throw UnsupportedDomainError("groebner_basis: generators must be symbols");
    Context* ctx = gens[0].ctx();
    auto in = rational_input(polys, gens);
    if (modulus) {
        if (!in) throw UnsupportedDomainError("groebner_basis: modulus needs rational coefficients in the generators");
        auto G = gb::groebner_mod(*in, (int)gens.size(), to_gb(order), (uint32_t)modulus, stats);
        return to_exprs(ctx, gens, G, [](fmpq_t q, const gb::ModTerm& t) { fmpq_set_ui(q, t.coeff, 1); });
    }
    if (!in || groebner_engine() == "buchberger") return QuotientRing(gens, polys, order).basis();
    auto G = gb::groebner_q(*in, (int)gens.size(), to_gb(order));
    bool gaussian = false;
    for (auto& f : G)
        for (auto& t : f) gaussian = gaussian || !t.coeff.is_real();
    if (!gaussian) return to_exprs(ctx, gens, G, [](fmpq_t q, const gb::Term& t) { fmpq_set(q, t.coeff.re()); });
    std::vector<Expr> out;  // Q(i) coefficients: term by term
    for (auto& f : G) {
        std::vector<Expr> terms;
        for (auto& t : f) {
            std::vector<Expr> fs{number(ctx, t.coeff)};
            for (size_t i = 0; i < gens.size(); ++i)
                if (t.exp[i]) fs.push_back(pow_si(gens[i], (long)t.exp[i]));
            terms.push_back(mul(ctx, fs));
        }
        out.push_back(add(ctx, terms));
    }
    return out;
}

}  // namespace wolfsymb
