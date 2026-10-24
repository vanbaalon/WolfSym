#include "groebner/api.hpp"
#include "groebner/rur.hpp"

#include <atomic>
#include <chrono>
#include <optional>

#include <flint/fmpq_poly.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>

#include "core/deadline.hpp"
#include "core/error.hpp"
#include "core/pool.hpp"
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
// Polynomials convert independently (interning is thread-safe): in parallel.
template <class Poly, class Coeff>
std::vector<Expr> to_exprs(Context* ctx, const std::vector<Expr>& gens, const std::vector<Poly>& polys, Coeff coeff) {
    poly_detail::Space s(ctx, gens);
    std::vector<Expr> out(polys.size());
    std::atomic<size_t> next{0};
    size_t terms = 0;
    for (const Poly& f : polys) terms += f.size();
    int nt = terms >= 20000 ? std::min<int>(pool_width(), (int)polys.size()) : 1;
    parallel_for(nt, [&](int) {
        std::vector<ulong> e(s.nv(), 0);
        fmpq_t q;
        fmpq_init(q);
        for (size_t k; (k = next.fetch_add(1)) < polys.size();) {
            const Poly& f = polys[k];
            poly_detail::TermSink sink(s.ctx());
            sink.reserve(f.size());
            for (const auto& t : f) {
                for (size_t i = 0; i < gens.size(); ++i) e[i] = t.exp[i];
                coeff(q, t);
                sink.add(q, e.data());
            }
            out[k] = s.to_expr(sink.finish());
        }
        fmpq_clear(q);
    });
    return out;
}

}  // namespace

std::vector<Expr> groebner_basis(const std::vector<Expr>& polys, const std::vector<Expr>& gens, MonomialOrder order,
                                 unsigned long modulus, gb::F4Stats* stats, gb::QStats* qstats, bool monte_carlo) {
    if (gens.empty()) throw UnsupportedDomainError("groebner_basis: no generators");
    for (const Expr& g : gens)
        if (g.kind() != Kind::Symbol) throw UnsupportedDomainError("groebner_basis: generators must be symbols");
    Context* ctx = gens[0].ctx();
    auto in = rational_input(polys, gens);
    if (modulus) {
        if (!in) throw UnsupportedDomainError("groebner_basis: modulus needs rational coefficients in the generators");
        auto G = gb::groebner_mod(*in, (int)gens.size(), to_gb(order), (uint32_t)modulus, stats, monte_carlo);
        return to_exprs(ctx, gens, G, [](fmpq_t q, const gb::ModTerm& t) { fmpq_set_ui(q, t.coeff, 1); });
    }
    if (!in || groebner_engine() == "buchberger") return QuotientRing(gens, polys, order).basis();
    gb::QOptions qo;
    qo.stats = qstats;
    auto G = gb::groebner_q(*in, (int)gens.size(), to_gb(order), qo);
    bool gaussian = false;
    for (auto& f : G)
        for (auto& t : f) gaussian = gaussian || !t.coeff.is_real();
    if (!gaussian) {
        auto t0 = std::chrono::steady_clock::now();
        auto out = to_exprs(ctx, gens, G, [](fmpq_t q, const gb::Term& t) { fmpq_set(q, t.coeff.re()); });
        if (qstats) qstats->t_output = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        return out;
    }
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

IdealDimension ideal_dimension(const std::vector<Expr>& polys, const std::vector<Expr>& gens) {
    if (gens.empty()) throw UnsupportedDomainError("ideal_dimension: no generators");
    auto in = rational_input(polys, gens);
    if (!in) throw UnsupportedDomainError("ideal_dimension: the coefficients must be numbers (no parameters)");
    const size_t n = gens.size();
    auto G = gb::groebner_q(*in, (int)n, gb::Order::DegRevLex);
    // Leading exponents (grevlex maximum of each element).
    std::vector<uint64_t> lead_support;  // bit i: x_i occurs in the leading monomial
    for (const auto& f : G) {
        const std::vector<uint32_t>* best = nullptr;
        uint32_t bd = 0;
        for (const auto& t : f) {
            uint32_t d = 0;
            for (uint32_t x : t.exp) d += x;
            bool better = !best || d > bd;
            if (best && d == bd)
                for (size_t i = n; i-- > 0;)
                    if (t.exp[i] != (*best)[i]) { better = t.exp[i] < (*best)[i]; break; }
            if (better) { best = &t.exp; bd = d; }
        }
        uint64_t m = 0;
        for (size_t i = 0; i < n && i < 64; ++i)
            if ((*best)[i]) m |= 1ull << i;
        if (m == 0) return {-1, {}};  // a constant: the unit ideal
        lead_support.push_back(m);
    }
    if (n > 24) throw UnsupportedDomainError("ideal_dimension: more than 24 generators");
    // U is independent when no leading monomial's support lies inside U.
    IdealDimension best;
    best.dimension = -1;
    uint64_t best_set = 0;
    for (uint64_t U = 0; U < (1ull << n); ++U) {
        long size = __builtin_popcountll(U);
        if (size <= best.dimension) continue;
        bool ok = true;
        for (uint64_t m : lead_support)
            if ((m & ~U) == 0) { ok = false; break; }
        if (ok) { best.dimension = size; best_set = U; }
    }
    for (size_t i = 0; i < n; ++i)
        if (best_set >> i & 1) best.independent.push_back(gens[i]);
    return best;
}

RURResult rational_univariate_representation(const std::vector<Expr>& polys, const std::vector<Expr>& gens) {
    if (gens.empty()) throw UnsupportedDomainError("solve: no unknowns");
    for (const Expr& g : gens)
        if (g.kind() != Kind::Symbol) throw UnsupportedDomainError("solve: unknowns must be symbols");
    Context* ctx = gens[0].ctx();
    auto in = rational_input(polys, gens);
    if (!in) throw UnsupportedDomainError("solve: the coefficients must be numbers (no parameters)");
    RURResult out;
    gb::RUR r = gb::rur(*in, (int)gens.size(), out.dimension);
    auto nums = [&](const std::vector<Num>& v) {
        std::vector<Expr> e;
        for (auto& c : v) e.push_back(number(ctx, c));
        return e;
    };
    out.weights = nums(r.weights);
    out.m = nums(r.m);
    out.mu = nums(r.mu);
    for (auto& gi : r.g) out.g.push_back(nums(gi));
    return out;
}

namespace {

struct QP {
    fmpq_poly_t p;
    QP() { fmpq_poly_init(p); }
    explicit QP(const std::vector<Expr>& c) : QP() {
        for (size_t k = 0; k < c.size(); ++k) {
            if (!is_number(c[k]) || !num_of(c[k]).is_real()) throw UnsupportedDomainError("rur: rational coefficients expected");
            fmpq_poly_set_coeff_fmpq(p, (slong)k, num_of(c[k]).re());
        }
    }
    QP(const QP& o) : QP() { fmpq_poly_set(p, o.p); }
    ~QP() { fmpq_poly_clear(p); }
    std::vector<Expr> coeffs(Context* ctx) const {
        std::vector<Expr> out;
        fmpq_t q;
        fmpq_init(q);
        for (slong k = 0; k <= fmpq_poly_degree(p); ++k) {
            fmpq_poly_get_coeff_fmpq(q, p, k);
            out.push_back(number(ctx, Num::take_real(q)));
        }
        fmpq_clear(q);
        return out;
    }
};

}  // namespace

std::vector<RURFactor> rur_split(const std::vector<Expr>& m, const std::vector<Expr>& mu, const std::vector<std::vector<Expr>>& g) {
    if (m.empty()) return {};
    Context* ctx = m[0].ctx();
    QP M(m), MU(mu), dM;
    fmpq_poly_derivative(dM.p, M.p);
    fmpz_poly_t mz;
    fmpz_poly_init(mz);
    fmpq_poly_get_numerator(mz, M.p);
    fmpz_poly_factor_t fac;
    fmpz_poly_factor_init(fac);
    fmpz_poly_factor(fac, mz);
    std::vector<RURFactor> out;
    for (slong j = 0; j < fac->num; ++j) {
        check_deadline();
        QP F;
        fmpq_poly_set_fmpz_poly(F.p, fac->p + j);
        fmpq_poly_make_monic(F.p, F.p);
        RURFactor rf;
        rf.f = F.coeffs(ctx);
        // multiplicity of F in mu
        QP rest(MU), q, r;
        rf.multiplicity = 0;
        while (fmpq_poly_degree(rest.p) >= fmpq_poly_degree(F.p)) {
            fmpq_poly_divrem(q.p, r.p, rest.p, F.p);
            if (!fmpq_poly_is_zero(r.p)) break;
            fmpq_poly_swap(rest.p, q.p);
            ++rf.multiplicity;
        }
        if (rf.multiplicity == 0) rf.multiplicity = 1;
        // inv = 1 / m' mod F (m is squarefree: gcd(m', F) = 1), by the extended gcd.
        QP dmod, inv, cof, gg;
        fmpq_poly_rem(dmod.p, dM.p, F.p);
        fmpq_poly_xgcd(gg.p, inv.p, cof.p, dmod.p, F.p);
        for (const auto& gi : g) {
            QP G(gi), h;
            fmpq_poly_rem(G.p, G.p, F.p);
            fmpq_poly_mul(h.p, G.p, inv.p);
            fmpq_poly_rem(h.p, h.p, F.p);
            rf.h.push_back(h.coeffs(ctx));
        }
        out.push_back(std::move(rf));
    }
    fmpz_poly_factor_clear(fac);
    fmpz_poly_clear(mz);
    // Factors by degree, then coefficients (a deterministic order).
    std::stable_sort(out.begin(), out.end(), [](const RURFactor& a, const RURFactor& b) { return a.f.size() < b.f.size(); });
    return out;
}

}  // namespace wolfsymb
