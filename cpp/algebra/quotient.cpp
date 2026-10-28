#include "algebra/quotient.hpp"

#include <algorithm>
#include <map>
#include <memory>
#include <optional>
#include <set>

#include "core/deadline.hpp"
#include "groebner/f4.hpp"
#include "groebner/param.hpp"

#include <flint/fmpq_poly.h>
#include "expr/ops.hpp"
#include "poly/poly.hpp"
#include "poly/rational.hpp"

namespace wolfsymb {

MonomialOrder monomial_order_from_name(const std::string& name) {
    if (name == "lex") return MonomialOrder::Lex;
    if (name == "deglex") return MonomialOrder::DegLex;
    if (name == "degrevlex") return MonomialOrder::DegRevLex;
    throw UnsupportedDomainError("unknown monomial order '" + name + "' (use lex, deglex or degrevlex)");
}

namespace {
std::string g_engine = "auto";
}

void set_groebner_engine(const std::string& name) {
    if (name != "auto" && name != "f4" && name != "buchberger")
        throw UnsupportedDomainError("groebner engine must be auto, f4 or buchberger");
    g_engine = name;
}
std::string groebner_engine() { return g_engine; }

namespace {

using namespace poly_detail;
using Exps = std::vector<slong>;

// A polynomial space for one computation: the ring generators first (in the
// ring's order), then the parameters, then I. In FLINT's LEX order the terms
// that share a generator monomial are contiguous, so a polynomial over
// K = Q(i)(parameters) is a run of groups (alpha, coefficient).
class Work {
public:
    Work(const std::vector<Expr>& gens, MonomialOrder order, const std::vector<Expr>& exprs)
        : ng_(gens.size()), order_(order) {
        ExprSet atoms;
        for (const Expr& e : exprs) collect_gens(e, Mode::Rational, atoms);
        ExprSet gset(gens.begin(), gens.end());
        std::vector<Expr> params;
        for (const Expr& a : atoms) {
            if (gset.count(a)) continue;
            for (const Expr& g : gens)
                if (depends_on(a, g))
                    throw UnsupportedDomainError("quotient ring: generator inside a non-polynomial atom");
            params.push_back(a);
        }
        std::sort(params.begin(), params.end(), [](const Expr& a, const Expr& b) { return compare(a, b) < 0; });
        std::vector<Expr> vars = gens;
        vars.insert(vars.end(), params.begin(), params.end());
        Context* ctx = gens.empty() ? Context::default_context() : gens[0].ctx();
        if (!exprs.empty()) ctx = exprs[0].ctx();
        // Space::to_expr builds products in the order of its variables, which must then be the
        // canonical factor order; generators given in another order take the general builder.
        canonical_order_ = true;
        for (size_t i = 1; i < vars.size(); ++i)
            if (compare_factors(vars[i - 1], vars[i]) > 0) canonical_order_ = false;
        space_ = std::make_unique<Space>(ctx, std::move(vars));
        conv_ = std::make_unique<RationalConverter>(*space_);
    }

    const Space& s() const { return *space_; }
    RationalConverter& conv() { return *conv_; }
    size_t ng() const { return ng_; }
    MonomialOrder order() const { return order_; }

    RF rf(const Expr& e) { return conv_->canonicalize(conv_->convert(e)); }
    MP poly(const Expr& e) {
        RF r = rf(e);
        if (has_gens(r.d)) throw UnsupportedDomainError("quotient ring: relations must be polynomial in the generators");
        return r.n;
    }
    Expr to_expr(const MP& p) const {
        if (canonical_order_) return space_->to_expr(p);
        const Space& s = *space_;
        Context* ectx = s.gens().empty() ? Context::default_context() : s.gens()[0].ctx();
        std::vector<Expr> terms;
        std::vector<slong> e(s.nv());
        fmpq_t c;
        fmpq_init(c);
        for (slong t = 0; t < p.length(); ++t) {
            fmpq_mpoly_get_term_coeff_fmpq(c, p.get(), t, s.ctx());
            fmpq_mpoly_get_term_exp_si(e.data(), p.get(), t, s.ctx());
            Num k = Num::take_real(c);
            const slong iv = s.iv();
            if (e[iv] % 4 == 1 || e[iv] % 4 == 3) k = k * Num::imaginary_unit();
            if (e[iv] % 4 == 2 || e[iv] % 4 == 3) k = -k;
            std::vector<Expr> f{number(ectx, k)};
            for (slong i = 0; i < iv; ++i)
                if (e[i]) f.push_back(pow_si(s.gens()[i], e[i]));
            terms.push_back(mul(ectx, f));
        }
        fmpq_clear(c);
        return add(ectx, terms);
    }
    Expr to_expr(const RF& r) const {
        Expr n = space_->to_expr(r.n);
        if (r.d.is_one()) return n;
        return mul(n, pow(space_->to_expr(r.d), space_->ectx()->minus_one()));
    }

    bool has_gens(const MP& p) const {
        for (size_t i = 0; i < ng_; ++i)
            if (fmpq_mpoly_degree_si(p.get(), (slong)i, space_->ctx()) > 0) return true;
        return false;
    }

    int cmp(const Exps& a, const Exps& b) const {
        if (order_ != MonomialOrder::Lex) {
            slong da = 0, db = 0;
            for (size_t i = 0; i < ng_; ++i) { da += a[i]; db += b[i]; }
            if (da != db) return da < db ? -1 : 1;
            if (order_ == MonomialOrder::DegRevLex) {
                for (size_t i = ng_; i-- > 0;)
                    if (a[i] != b[i]) return a[i] > b[i] ? -1 : 1;
                return 0;
            }
        }
        for (size_t i = 0; i < ng_; ++i)
            if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1;
        return 0;
    }

    // The leading generator monomial and its coefficient (a polynomial in
    // the parameters and I). False for the zero polynomial.
    bool leading(const MP& p, Exps& alpha, MP* coeff) const {
        slong len = p.length();
        if (len == 0) return false;
        const fmpq_mpoly_ctx_struct* c = space_->ctx();
        slong nv = space_->nv();
        Exps e(nv);
        slong best_start = 0, best_end = 0;
        Exps best;
        slong t = 0;
        while (t < len) {
            fmpq_mpoly_get_term_exp_si(e.data(), p.get(), t, c);
            Exps g(e.begin(), e.begin() + ng_);
            slong start = t++;
            while (t < len) {
                fmpq_mpoly_get_term_exp_si(e.data(), p.get(), t, c);
                if (!std::equal(g.begin(), g.end(), e.begin())) break;
                ++t;
            }
            if (start == 0 || cmp(g, best) > 0) {
                best = g;
                best_start = start;
                best_end = t;
            }
            if (order_ == MonomialOrder::Lex) break;  // the first run leads
        }
        alpha = best;
        alpha.resize(nv, 0);
        if (coeff) {
            MP r(c);
            fmpq_t q;
            fmpq_init(q);
            std::vector<ulong> eu(nv);
            for (slong k = best_start; k < best_end; ++k) {
                fmpq_mpoly_get_term_coeff_fmpq(q, p.get(), k, c);
                fmpq_mpoly_get_term_exp_si(e.data(), p.get(), k, c);
                for (slong i = 0; i < nv; ++i) eu[i] = (size_t)i < ng_ ? 0 : (ulong)e[i];
                fmpq_mpoly_push_term_fmpq_ui(r.get(), q, eu.data(), c);
            }
            fmpq_clear(q);
            fmpq_mpoly_sort_terms(r.get(), c);
            fmpq_mpoly_combine_like_terms(r.get(), c);
            *coeff = std::move(r);
        }
        return true;
    }

    // Groups (alpha, coefficient) of p over K.
    std::vector<std::pair<Exps, MP>> groups(const MP& p) const {
        std::vector<std::pair<Exps, MP>> out;
        const fmpq_mpoly_ctx_struct* c = space_->ctx();
        slong nv = space_->nv(), len = p.length();
        Exps e(nv);
        std::vector<ulong> eu(nv);
        fmpq_t q;
        fmpq_init(q);
        for (slong t = 0; t < len; ++t) {
            fmpq_mpoly_get_term_exp_si(e.data(), p.get(), t, c);
            Exps g(e.begin(), e.begin() + ng_);
            g.resize(nv, 0);
            if (out.empty() || out.back().first != g) out.push_back({g, MP(c)});
            fmpq_mpoly_get_term_coeff_fmpq(q, p.get(), t, c);
            for (slong i = 0; i < nv; ++i) eu[i] = (size_t)i < ng_ ? 0 : (ulong)e[i];
            fmpq_mpoly_push_term_fmpq_ui(out.back().second.get(), q, eu.data(), c);
        }
        fmpq_clear(q);
        for (auto& [g, m] : out) {
            fmpq_mpoly_sort_terms(m.get(), c);
            fmpq_mpoly_combine_like_terms(m.get(), c);
        }
        return out;
    }

    MP mono(const Exps& a) const { return space_->monomial(a); }

    MP gcd(const MP& a, const MP& b) const {
        MP g(space_->ctx());
        if (!fmpq_mpoly_gcd(g.get(), a.get(), b.get(), space_->ctx()))
            throw UnsupportedDomainError("quotient ring: polynomial gcd failed");
        return g;
    }

    bool is_constant(const MP& p) const { return fmpq_mpoly_is_fmpq(p.get(), space_->ctx()); }

    // p divided by its content over Q[parameters, I] (as a polynomial in
    // the generators), with a positive first coefficient.
    MP primitive(const MP& p) const {
        if (p.is_zero()) return p;
        MP r = p;
        // A leading coefficient with i is made real (times its conjugate),
        // so pseudo-division never multiplies by Gaussian constants.
        {
            Exps alpha;
            MP lc(space_->ctx());
            leading(r, alpha, &lc);
            if (space_->has_I(lc)) r = space_->reduce(r * space_->conj(lc));
        }
        auto gs = groups(r);
        MP g = gs[0].second;
        for (size_t i = 1; i < gs.size() && !is_constant(g); ++i) g = gcd(g, gs[i].second);
        if (!is_constant(g) && !space_->has_I(g)) r = r.exact_div(g);
        fmpq_t c, lc;
        fmpq_init(c);
        fmpq_init(lc);
        fmpq_mpoly_content(c, r.get(), space_->ctx());
        Exps alpha;
        MP lead(space_->ctx());
        leading(r, alpha, &lead);
        fmpq_mpoly_get_term_coeff_fmpq(lc, lead.get(), 0, space_->ctx());
        if (fmpq_sgn(lc) < 0) fmpq_neg(c, c);
        fmpq_mpoly_scalar_div_fmpq(r.get(), r.get(), c, space_->ctx());
        fmpq_clear(c);
        fmpq_clear(lc);
        return r;
    }

private:
    size_t ng_;
    bool canonical_order_ = true;
    MonomialOrder order_;
    std::unique_ptr<Space> space_;
    std::unique_ptr<RationalConverter> conv_;
};

struct GB {
    MP poly;
    Exps lm;
    MP lc;
};

bool divides(const Exps& a, const Exps& b, size_t ng) {
    for (size_t i = 0; i < ng; ++i)
        if (a[i] > b[i]) return false;
    return true;
}

Exps lcm_exps(const Exps& a, const Exps& b) {
    Exps r(a.size());
    for (size_t i = 0; i < a.size(); ++i) r[i] = std::max(a[i], b[i]);
    return r;
}

Exps sub_exps(const Exps& a, const Exps& b) {
    Exps r(a.size());
    for (size_t i = 0; i < a.size(); ++i) r[i] = a[i] - b[i];
    return r;
}

// A work budget for a first, cheap Buchberger attempt (small systems with parameters): every
// reduction step and every pair costs one unit, and the attempt is abandoned (BuchbergerBudget)
// when the units run out or a polynomial grows beyond max_terms. Thread-local: nullptr = no budget.
struct BuchbergerBudget {};
struct PairBudget {
    long units;
    slong max_terms;
};
thread_local PairBudget* t_budget = nullptr;

inline void spend(const MP& p) {
    if (!t_budget) return;
    if (--t_budget->units < 0 || p.length() > t_budget->max_terms) throw BuchbergerBudget{};
}

// Normal form of p modulo G over K: returns R and D with p = R / D in the
// quotient, R reduced (no term divisible by a leading monomial of G).
std::pair<MP, MP> normal_form(Work& w, const MP& p, const std::vector<GB>& G) {
    const Space& s = w.s();
    MP P = s.reduce(p), R = s.zero(), D = s.one();
    Exps alpha;
    MP c(s.ctx());
    while (w.leading(P, alpha, &c)) {
        check_deadline();
        spend(P);
        const GB* g = nullptr;
        for (const GB& b : G)
            if (divides(b.lm, alpha, w.ng())) { g = &b; break; }
        if (!g) {
            MP lead = c * w.mono(alpha);
            R = R + lead;
            P = P - lead;
            continue;
        }
        MP a = s.one(), b = c;
        if (w.is_constant(g->lc)) {
            fmpq_t q;
            fmpq_init(q);
            fmpq_mpoly_get_fmpq(q, g->lc.get(), s.ctx());
            fmpq_mpoly_scalar_div_fmpq(b.get(), b.get(), q, s.ctx());
            fmpq_clear(q);
        } else {
            MP f = w.gcd(g->lc, c);
            a = g->lc.exact_div(f);
            b = c.exact_div(f);
        }
        // P keeps degree <= 1 in I: only the (small) step and products with
        // a Gaussian multiplier a can create I^2.
        MP step = s.reduce(b * w.mono(sub_exps(alpha, g->lm)) * g->poly);
        if (a.is_one()) {
            P = P - step;
        } else if (!s.has_I(a)) {
            P = a * P - step;
            R = a * R;
            D = a * D;
        } else {
            P = s.reduce(a * P) - step;
            R = s.reduce(a * R);
            D = s.reduce(a * D);
        }
    }
    return {std::move(R), std::move(D)};
}

GB make_gb(Work& w, const MP& p) {
    GB g{p, {}, MP(w.s().ctx())};
    w.leading(g.poly, g.lm, &g.lc);
    return g;
}

// Reduced Groebner basis over K (Buchberger with the product and chain
// criteria, normal selection strategy).
// F4 (multi-modular, coefficients in Q(i)). Without parameters the result is the reduced
// basis. With parameters (engine "f4" only), F4 runs on the block order generators >>
// parameters, whose basis is a (not yet reduced) basis over Q(i)(parameters).
std::optional<std::vector<MP>> groebner_f4(Work& w, const std::vector<MP>& input, bool& is_reduced) {
    is_reduced = true;
    const Space& s = w.s();
    if (g_engine == "buchberger") return std::nullopt;
    const slong nv = s.nv(), iv = s.iv();
    const int ng = (int)w.ng(), nx = (int)nv - 1;  // generators, then parameters; I is the last variable
    // One real parameter: evaluation and interpolation (F4 replays at many values of the
    // parameter). Otherwise the block-order basis can be far larger than the basis over
    // Q(parameters), so other parameter cases use F4 only when asked for (engine "f4").
    const bool one_param = nx == ng + 1 && g_engine == "auto";
    const bool few_params = nx > ng + 1 && g_engine == "auto";
    if (nx > ng && g_engine != "f4" && !one_param && !few_params) return std::nullopt;
    std::vector<gb::QPoly> in;
    std::vector<slong> e(nv);
    fmpq_t q, zero;
    fmpq_init(q);
    fmpq_init(zero);
    for (const MP& p0 : input) {
        MP p = s.reduce(p0);  // I of degree <= 1: the exponent of I selects the real or imaginary part
        std::map<std::vector<uint32_t>, Num> terms;
        for (slong t = 0; t < p.length(); ++t) {
            fmpq_mpoly_get_term_exp_si(e.data(), p.get(), t, s.ctx());
            fmpq_mpoly_get_term_coeff_fmpq(q, p.get(), t, s.ctx());
            Num c = e[iv] ? Num(zero, q) : Num(q, zero);
            auto key = std::vector<uint32_t>(e.begin(), e.begin() + nx);
            auto it = terms.find(key);
            if (it == terms.end()) terms.emplace(key, c);
            else it->second = it->second + c;
        }
        gb::QPoly f;
        for (auto& [k, c] : terms)
            if (!c.is_zero()) f.push_back({k, c});
        if (!f.empty()) in.push_back(std::move(f));
    }
    fmpq_clear(q);
    fmpq_clear(zero);
    gb::Order o = w.order() == MonomialOrder::Lex ? gb::Order::Lex
                  : w.order() == MonomialOrder::DegLex ? gb::Order::DegLex : gb::Order::DegRevLex;
    if (few_params) {
        bool real = true;
        for (auto& f : in)
            for (auto& t : f) real = real && t.coeff.is_real();
        if (!real) return std::nullopt;
        std::optional<std::vector<gb::QPoly>> P;
        try {
            P = gb::groebner_parameters(in, ng, nx - ng, gb::OrderSpec(o));
        } catch (const ExpansionBudgetExceeded&) {
            return std::nullopt;
        }
        if (!P) return std::nullopt;
        // The numerators: polynomials in the generators and the parameters.
        std::vector<MP> B;
        std::vector<ulong> eu(nv, 0);
        for (const gb::QPoly& f : *P) {
            MP m(s.ctx());
            for (const gb::Term& t : f) {
                for (int i = 0; i < nx; ++i) eu[i] = t.exp[i];
                fmpq_mpoly_push_term_fmpq_ui(m.get(), t.coeff.re(), eu.data(), s.ctx());
            }
            fmpq_mpoly_sort_terms(m.get(), s.ctx());
            fmpq_mpoly_combine_like_terms(m.get(), s.ctx());
            B.push_back(std::move(m));
        }
        std::fill(eu.begin(), eu.end(), 0);
        return B;
    }
    if (one_param) {
        bool real = true;
        for (auto& f : in)
            for (auto& t : f) real = real && t.coeff.is_real();
        if (!real) return std::nullopt;
        std::optional<std::vector<gb::PPoly>> P;
        try {
            P = gb::groebner_one_parameter(in, ng, gb::OrderSpec(o));
        } catch (const ExpansionBudgetExceeded&) {  // exponents beyond F4's 16 bits: generic engine
            return std::nullopt;
        }
        if (!P) return std::nullopt;
        // Each element times the lcm of its denominators: a polynomial in the generators and t.
        std::vector<MP> B;
        std::vector<ulong> eu(nv, 0);
        for (const gb::PPoly& f : *P) {
            fmpq_poly_t Lc, num, den, q;
            fmpq_poly_init(Lc);
            fmpq_poly_init(num);
            fmpq_poly_init(den);
            fmpq_poly_init(q);
            fmpq_poly_one(Lc);
            auto load = [](fmpq_poly_t out, const std::vector<Num>& c) {
                fmpq_poly_zero(out);
                for (size_t d = 0; d < c.size(); ++d) fmpq_poly_set_coeff_fmpq(out, (slong)d, c[d].re());
            };
            for (const gb::PTerm& t : f) {
                load(den, t.coeff.den);
                fmpq_poly_lcm(Lc, Lc, den);
            }
            MP m(s.ctx());
            fmpq_t c;
            fmpq_init(c);
            for (const gb::PTerm& t : f) {
                load(num, t.coeff.num);
                load(den, t.coeff.den);
                fmpq_poly_div(q, Lc, den);
                fmpq_poly_mul(q, q, num);
                for (int i = 0; i < ng; ++i) eu[i] = t.exp[i];
                for (slong d = 0; d <= fmpq_poly_degree(q); ++d) {
                    fmpq_poly_get_coeff_fmpq(c, q, d);
                    if (fmpq_is_zero(c)) continue;
                    eu[ng] = (ulong)d;
                    fmpq_mpoly_push_term_fmpq_ui(m.get(), c, eu.data(), s.ctx());
                }
            }
            eu[ng] = 0;
            fmpq_clear(c);
            fmpq_mpoly_sort_terms(m.get(), s.ctx());
            fmpq_mpoly_combine_like_terms(m.get(), s.ctx());
            B.push_back(std::move(m));
            fmpq_poly_clear(Lc);
            fmpq_poly_clear(num);
            fmpq_poly_clear(den);
            fmpq_poly_clear(q);
        }
        return B;  // already the reduced basis over Q(t)
    }
    is_reduced = nx == ng;
    std::vector<gb::QPoly> out = gb::groebner_q(in, nx, gb::OrderSpec(o, nx > ng ? ng : 0));
    std::vector<MP> B;
    std::vector<ulong> eu(nv, 0);
    for (const gb::QPoly& f : out) {
        MP m(s.ctx());
        for (const gb::Term& t : f) {
            for (int i = 0; i < nx; ++i) eu[i] = t.exp[i];
            eu[iv] = 0;
            if (!fmpq_is_zero(t.coeff.re())) fmpq_mpoly_push_term_fmpq_ui(m.get(), t.coeff.re(), eu.data(), s.ctx());
            eu[iv] = 1;
            if (!fmpq_is_zero(t.coeff.im())) fmpq_mpoly_push_term_fmpq_ui(m.get(), t.coeff.im(), eu.data(), s.ctx());
        }
        eu[iv] = 0;
        fmpq_mpoly_sort_terms(m.get(), s.ctx());
        fmpq_mpoly_combine_like_terms(m.get(), s.ctx());
        B.push_back(std::move(m));
    }
    return B;
}

std::vector<GB> groebner(Work& w, std::vector<MP> input, bool trusted = false);

// Small inputs with parameters: Buchberger over K directly (tens of microseconds) before the
// evaluation/interpolation engine, whose fixed cost (trace learning, many points, several
// primes) is about a millisecond. The attempt stops after a fixed amount of work.
bool small_parametric(const Work& w, const std::vector<MP>& input) {
    if (g_engine != "auto" || w.s().nv() - 1 <= (slong)w.ng() || w.ng() > 4) return false;
    slong terms = 0;
    for (const MP& p : input) terms += p.length();
    return terms <= 48;
}

std::vector<GB> groebner(Work& w, std::vector<MP> input, bool trusted) {
    bool f4_reduced = true;
    if (!trusted && !t_budget && small_parametric(w, input)) {
        PairBudget b{400, 400};
        t_budget = &b;
        try {
            std::vector<GB> G = groebner(w, input, false);
            t_budget = nullptr;
            return G;
        } catch (const BuchbergerBudget&) {
            t_budget = nullptr;
        } catch (...) {
            t_budget = nullptr;
            throw;
        }
    }
    if (!trusted && !t_budget)
        if (auto B = groebner_f4(w, input, f4_reduced)) {
            if (!f4_reduced) return groebner(w, std::move(*B), true);  // reduce over K
            std::vector<GB> G;
            for (const MP& m : *B) G.push_back(make_gb(w, w.primitive(m)));
            std::sort(G.begin(), G.end(), [&](const GB& a, const GB& b) { return w.cmp(a.lm, b.lm) > 0; });
            return G;
        }
    std::vector<GB> G;
    for (MP& p : input) {
        if (trusted) {  // an externally computed basis: keep the elements as they are
            if (!p.is_zero()) G.push_back(make_gb(w, w.primitive(p)));
            continue;
        }
        auto [r, d] = normal_form(w, p, G);
        (void)d;
        if (r.is_zero()) continue;
        G.push_back(make_gb(w, w.primitive(r)));
    }
    if (!trusted) {
        // Pairs (i, j) still to process.
        std::set<std::pair<size_t, size_t>> pairs;
        for (size_t i = 0; i < G.size(); ++i)
            for (size_t j = i + 1; j < G.size(); ++j) pairs.insert({i, j});
        std::vector<bool> alive(G.size(), true);
        auto pair_lcm = [&](const std::pair<size_t, size_t>& pr) { return lcm_exps(G[pr.first].lm, G[pr.second].lm); };
        while (!pairs.empty()) {
            check_deadline();
            // Normal strategy: the pair with the smallest lcm.
            auto best = pairs.begin();
            Exps bl = pair_lcm(*best);
            for (auto it = std::next(pairs.begin()); it != pairs.end(); ++it) {
                Exps l = pair_lcm(*it);
                if (w.cmp(l, bl) < 0) { best = it; bl = l; }
            }
            auto [i, j] = *best;
            pairs.erase(best);
            if (t_budget && --t_budget->units < 0) throw BuchbergerBudget{};
            const GB &gi = G[i], &gj = G[j];
            Exps l = bl;
            // Product criterion: coprime leading monomials reduce to zero.
            bool coprime = true;
            for (size_t k = 0; k < w.ng(); ++k)
                if (gi.lm[k] && gj.lm[k]) { coprime = false; break; }
            if (coprime) continue;
            // Chain criterion: some g_k with lm(g_k) | lcm whose pairs with i and j are done.
            bool chain = false;
            for (size_t k = 0; k < G.size() && !chain; ++k) {
                if (k == i || k == j || !divides(G[k].lm, l, w.ng())) continue;
                auto key = [](size_t a, size_t b) { return std::make_pair(std::min(a, b), std::max(a, b)); };
                if (!pairs.count(key(i, k)) && !pairs.count(key(j, k))) chain = true;
            }
            if (chain) continue;
            MP f = w.gcd(gi.lc, gj.lc);
            MP ai = gj.lc.exact_div(f), aj = gi.lc.exact_div(f);
            MP spoly = w.s().reduce(ai * w.mono(sub_exps(l, gi.lm)) * gi.poly - aj * w.mono(sub_exps(l, gj.lm)) * gj.poly);
            auto [r, d] = normal_form(w, spoly, G);
            (void)d;
            if (r.is_zero()) continue;
            G.push_back(make_gb(w, w.primitive(r)));
            alive.push_back(true);
            for (size_t k = 0; k + 1 < G.size(); ++k) pairs.insert({k, G.size() - 1});
        }
    }
    // Minimal basis: drop elements whose leading monomial is divisible by another's.
    std::vector<GB> minimal;
    for (size_t i = 0; i < G.size(); ++i) {
        bool redundant = false;
        for (size_t j = 0; j < G.size() && !redundant; ++j) {
            if (i == j || !divides(G[j].lm, G[i].lm, w.ng())) continue;
            // Equal leading monomials: keep the first one.
            redundant = G[j].lm != G[i].lm || j < i;
        }
        if (!redundant) minimal.push_back(G[i]);
    }
    // Interreduce the tails.
    std::vector<GB> reduced;
    for (size_t i = 0; i < minimal.size(); ++i) {
        std::vector<GB> others;
        for (size_t j = 0; j < minimal.size(); ++j)
            if (j != i) others.push_back(minimal[j]);
        // Reduce the tail only: the leading term is not divisible by the others.
        MP lead = minimal[i].lc * w.mono(minimal[i].lm);
        auto [r, d] = normal_form(w, minimal[i].poly - lead, others);
        MP p = w.s().reduce(lead * d + r);
        reduced.push_back(make_gb(w, w.primitive(p)));
    }
    std::sort(reduced.begin(), reduced.end(), [&](const GB& a, const GB& b) { return w.cmp(a.lm, b.lm) > 0; });
    return reduced;
}

// Standard monomials (not divisible by any leading monomial), or nullopt if
// infinitely many.
std::optional<std::vector<Exps>> standard_exps(const std::vector<std::vector<long>>& leading, size_t ng) {
    std::vector<long> bound(ng, -1);
    for (const auto& lm : leading) {
        int nz = -1, count = 0;
        for (size_t i = 0; i < ng; ++i)
            if (lm[i]) { nz = (int)i; ++count; }
        if (count == 0) return std::vector<Exps>{};  // trivial ideal
        if (count == 1 && (bound[nz] < 0 || lm[nz] < bound[nz])) bound[nz] = lm[nz];
    }
    for (long b : bound)
        if (b < 0) return std::nullopt;
    std::vector<Exps> out;
    Exps cur(ng, 0);
    while (true) {
        bool ok = true;
        for (const auto& lm : leading) {
            bool div = true;
            for (size_t i = 0; i < ng; ++i)
                if (lm[i] > cur[i]) { div = false; break; }
            if (div) { ok = false; break; }
        }
        if (ok) out.push_back(cur);
        size_t k = 0;
        while (k < ng) {
            if (++cur[k] < bound[k]) break;
            cur[k] = 0;
            ++k;
        }
        if (k == ng) break;
    }
    return out;
}

// ---------------------------------------------------------------- linear algebra over K

struct KLinear {
    Work& w;
    RF zero() const { return RF{w.s().zero(), w.s().one()}; }
    RF one() const { return RF{w.s().one(), w.s().one()}; }
    RF add(const RF& a, const RF& b) { return w.conv().add(a, b); }
    RF mul(const RF& a, const RF& b) { return w.conv().times(a, b); }
    RF neg(const RF& a) { return RF{a.n.neg(), a.d}; }
    RF inv(const RF& a) { return w.conv().power(a, -1); }
};

// Coordinates of a reduced element R/D on the standard monomials.
std::vector<RF> coordinates(Work& w, const MP& R, const MP& D, const std::vector<Exps>& std_mons) {
    std::vector<RF> out(std_mons.size(), RF{w.s().zero(), w.s().one()});
    for (auto& [alpha, c] : w.groups(R)) {
        auto it = std::find(std_mons.begin(), std_mons.end(), alpha);
        if (it == std_mons.end())
            throw Error("InternalError", "E_INTERNAL", "quotient ring: reduced form outside the standard monomials");
        out[it - std_mons.begin()] = w.conv().canonicalize(RF{c, D});
    }
    return out;
}

// Solve A x = b over K (A square, given by columns). Throws
// DivisionByZeroError when A is singular.
std::vector<RF> solve(KLinear& K, std::vector<std::vector<RF>> cols, std::vector<RF> b) {
    size_t n = b.size();
    // Row-major augmented matrix.
    std::vector<std::vector<RF>> m(n, std::vector<RF>(n + 1, K.zero()));
    for (size_t j = 0; j < n; ++j)
        for (size_t i = 0; i < n; ++i) m[i][j] = cols[j][i];
    for (size_t i = 0; i < n; ++i) m[i][n] = b[i];
    for (size_t c = 0; c < n; ++c) {
        check_deadline();
        size_t p = c;
        while (p < n && m[p][c].n.is_zero()) ++p;
        if (p == n) throw DivisionByZeroError("element is not invertible in the quotient ring (zero divisor)");
        std::swap(m[p], m[c]);
        RF pinv = K.inv(m[c][c]);
        for (size_t j = c; j <= n; ++j) m[c][j] = K.mul(m[c][j], pinv);
        for (size_t r = 0; r < n; ++r) {
            if (r == c || m[r][c].n.is_zero()) continue;
            RF f = m[r][c];
            for (size_t j = c; j <= n; ++j)
                if (!m[c][j].n.is_zero()) m[r][j] = K.add(m[r][j], K.neg(K.mul(f, m[c][j])));
        }
    }
    std::vector<RF> x(n, K.zero());
    for (size_t i = 0; i < n; ++i) x[i] = m[i][n];
    return x;
}

Expr fresh_symbol(Context* ctx, const std::string& stem, const std::vector<Expr>& avoid) {
    for (int k = 1;; ++k) {
        Expr s = symbol(ctx, stem + std::to_string(k));
        bool used = false;
        for (const Expr& e : avoid)
            if (depends_on(e, s)) { used = true; break; }
        if (!used) return s;
    }
}

}  // namespace

// ---------------------------------------------------------------- small bases

std::optional<std::vector<Expr>> groebner_basis_small(const std::vector<Expr>& polys, const std::vector<Expr>& gens,
                                                      MonomialOrder order, long units, long max_terms) {
    Work w(gens, order, polys);
    if (w.s().nv() - 1 != (slong)w.ng()) return std::nullopt;  // parameters: the caller's engine
    std::vector<MP> in;
    for (const Expr& r : polys) in.push_back(w.poly(r));
    for (const MP& p : in)
        if (w.s().has_I(p)) return std::nullopt;
    PairBudget b{units, (slong)max_terms};
    t_budget = &b;
    std::vector<GB> G;
    try {
        G = groebner(w, std::move(in), false);
    } catch (const BuchbergerBudget&) {
        t_budget = nullptr;
        return std::nullopt;
    } catch (...) {
        t_budget = nullptr;
        throw;
    }
    t_budget = nullptr;
    std::vector<Expr> out;
    fmpq_t lc;
    fmpq_init(lc);
    for (GB& g : G) {
        if (g.poly.is_zero()) continue;
        fmpq_mpoly_get_term_coeff_fmpq(lc, g.lc.get(), 0, w.s().ctx());
        MP m = g.poly;
        fmpq_mpoly_scalar_div_fmpq(m.get(), m.get(), lc, w.s().ctx());
        out.push_back(w.to_expr(m));
    }
    fmpq_clear(lc);
    return out;
}

// ---------------------------------------------------------------- QuotientRing

QuotientRing::QuotientRing(std::vector<Expr> generators, std::vector<Expr> relations, MonomialOrder order)
    : QuotientRing(std::move(generators), std::move(relations), {}, order) {}

QuotientRing::QuotientRing(std::vector<Expr> generators, std::vector<Expr> relations, std::vector<Expr> trusted_basis,
                           MonomialOrder order)
    : gens_(std::move(generators)), relations_(std::move(relations)), order_(order) {
    if (gens_.empty()) throw UnsupportedDomainError("quotient ring: no generators");
    ExprSet seen;
    for (const Expr& g : gens_) {
        if (g.kind() != Kind::Symbol) throw UnsupportedDomainError("quotient ring: generators must be symbols");
        if (!seen.insert(g).second) throw UnsupportedDomainError("quotient ring: repeated generator");
    }
    bool trusted = !trusted_basis.empty();
    std::vector<Expr> all = relations_;
    all.insert(all.end(), trusted_basis.begin(), trusted_basis.end());
    Work w(gens_, order_, all);
    std::vector<MP> polys;
    for (const Expr& r : trusted ? trusted_basis : relations_) polys.push_back(w.poly(r));
    std::vector<GB> G = groebner(w, std::move(polys), trusted);
    if (trusted) {
        // The relations must lie in the ideal of the external basis.
        for (const Expr& r : relations_) {
            auto [rem, d] = normal_form(w, w.poly(r), G);
            (void)d;
            if (!rem.is_zero()) throw UnsupportedDomainError("quotient ring: the external basis does not contain a relation");
        }
    }
    elimination_ = true;
    for (const GB& g : G) {
        basis_.push_back(w.to_expr(g.poly));
        leading_.emplace_back(g.lm.begin(), g.lm.begin() + gens_.size());
        long deg = 0;
        for (size_t i = 0; i < gens_.size(); ++i) deg += g.lm[i];
        if (deg == 0) trivial_ = true;
        if (deg != 1) elimination_ = false;
    }
    if (elimination_) {
        // Tails must be free of every leading generator.
        for (const GB& g : G) {
            MP tail = g.poly - g.lc * w.mono(g.lm);
            for (const auto& lm : leading_)
                for (size_t i = 0; i < gens_.size(); ++i)
                    if (lm[i] && fmpq_mpoly_degree_si(tail.get(), (slong)i, w.s().ctx()) > 0) elimination_ = false;
        }
    }
}

bool QuotientRing::is_zero_expr(const Expr& e) { return e.kind() == Kind::Number && num_of(e).is_zero(); }

std::optional<long> QuotientRing::dimension() const {
    auto s = standard_exps(leading_, gens_.size());
    if (!s) return std::nullopt;
    return (long)s->size();
}

std::vector<Expr> QuotientRing::standard_monomials() const {
    auto s = standard_exps(leading_, gens_.size());
    if (!s) throw UnsupportedDomainError("quotient ring is not zero-dimensional");
    std::vector<Expr> out;
    for (const Exps& a : *s) {
        std::vector<Expr> f;
        for (size_t i = 0; i < gens_.size(); ++i)
            if (a[i]) f.push_back(pow_si(gens_[i], a[i]));
        out.push_back(mul(gens_[0].ctx(), f));
    }
    return out;
}

namespace {

struct Loaded {
    std::vector<GB> G;
    std::optional<std::vector<Exps>> std_mons;
};

Loaded load(Work& w, const std::vector<Expr>& basis, const std::vector<std::vector<long>>& leading, size_t ng) {
    Loaded L;
    for (const Expr& b : basis) L.G.push_back(make_gb(w, w.poly(b)));
    auto s = standard_exps(leading, ng);
    if (s) {
        L.std_mons = std::vector<Exps>();
        for (Exps a : *s) {
            a.resize(w.s().nv(), 0);
            L.std_mons->push_back(a);
        }
    }
    return L;
}

// Inverse of a reduced element R (over the parameter denominator D) on the
// standard monomials: returns the RF numerator/denominator of R^-1 * D.
// Exact division in Q(i)[parameters] (b divides a there).
MP kdiv(const Work& w, const MP& a, const MP& b) {
    const Space& s = w.s();
    if (w.is_constant(b)) {
        fmpq_t q;
        fmpq_init(q);
        fmpq_mpoly_get_fmpq(q, b.get(), s.ctx());
        MP r = a;
        fmpq_mpoly_scalar_div_fmpq(r.get(), r.get(), q, s.ctx());
        fmpq_clear(q);
        return r;
    }
    if (!s.has_I(b)) return a.exact_div(b);
    MP c = s.conj(b);
    return s.reduce(a * c).exact_div(s.reduce(b * c));
}

RF invert(Work& w, const Loaded& L, const MP& R) {
    const auto& B = *L.std_mons;
    const Space& s = w.s();
    size_t n = B.size();
    // Column j holds the coordinates of R * x^(b_j) = sum_i M[i][j] x^(b_i) / D_j.
    std::vector<std::vector<MP>> M(n, std::vector<MP>(n + 1, s.zero()));
    std::vector<MP> D;
    for (size_t j = 0; j < n; ++j) {
        auto [r0, d0] = normal_form(w, s.reduce(R * w.mono(B[j])), L.G);
        RF col = w.conv().canonicalize(RF{r0, d0});  // drop the content pseudo-division introduced
        MP r = col.n, d = col.d;
        for (auto& [alpha, c] : w.groups(r)) {
            auto it = std::find(B.begin(), B.end(), alpha);
            if (it == B.end())
                throw Error("InternalError", "E_INTERNAL", "quotient ring: reduced form outside the standard monomials");
            M[it - B.begin()][j] = c;
        }
        D.push_back(d);
    }
    size_t one = n;
    for (size_t i = 0; i < n; ++i)
        if (std::all_of(B[i].begin(), B[i].begin() + w.ng(), [](slong v) { return v == 0; })) one = i;
    M[one][n] = s.one();
    // Fraction-free Gauss-Jordan (Bareiss): every division is exact; at the
    // end each diagonal entry is det(M) and the last column is det(M) * y.
    MP prev = s.one();
    for (size_t k = 0; k < n; ++k) {
        check_deadline();
        size_t p = k;
        while (p < n && M[p][k].is_zero()) ++p;
        if (p == n) throw DivisionByZeroError("element is not invertible in the quotient ring (zero divisor)");
        if (p != k) std::swap(M[p], M[k]);
        for (size_t i = 0; i < n; ++i) {
            if (i == k) continue;
            for (size_t j = 0; j <= n; ++j) {
                if (j == k) continue;
                MP v = s.reduce(M[k][k] * M[i][j] - M[i][k] * M[k][j]);
                M[i][j] = v.is_zero() ? v : kdiv(w, v, prev);
            }
            M[i][k] = s.zero();
        }
        prev = M[k][k];
    }
    // x_j = D_j * y_j with y_j = M[j][n] / det.
    MP num = s.zero();
    for (size_t j = 0; j < n; ++j)
        if (!M[j][n].is_zero()) num = num + s.reduce(D[j] * M[j][n]) * w.mono(B[j]);
    return w.conv().canonicalize(RF{s.reduce(num), prev});
}

}  // namespace

namespace {

// Elimination bases (each element lc*x_i - tail, tails free of leading
// generators) with numeric leading coefficients: the normal form is the
// substitution x_i -> tail/lc, done by one FLINT composition. Empty when not
// applicable.
std::optional<MP> substitution_form(Work& w, const Loaded& L, const MP& p) {
    const Space& s = w.s();
    std::vector<MP> images;
    for (slong v = 0; v < s.nv(); ++v) images.push_back(s.gen(v));
    for (const GB& g : L.G) {
        if (!w.is_constant(g.lc)) return std::nullopt;
        slong v = -1;
        for (size_t i = 0; i < w.ng(); ++i)
            if (g.lm[i]) v = (slong)i;
        fmpq_t q;
        fmpq_init(q);
        fmpq_mpoly_get_fmpq(q, g.lc.get(), s.ctx());
        MP tail = g.poly - g.lc * w.mono(g.lm);
        fmpq_neg(q, q);
        fmpq_mpoly_scalar_div_fmpq(tail.get(), tail.get(), q, s.ctx());
        fmpq_clear(q);
        images[v] = std::move(tail);
    }
    std::vector<const fmpq_mpoly_struct*> ptrs;
    for (const MP& m : images) ptrs.push_back(m.get());
    MP r(s.ctx());
    if (!fmpq_mpoly_compose_fmpq_mpoly(r.get(), p.get(), const_cast<fmpq_mpoly_struct* const*>(ptrs.data()), s.ctx(), s.ctx()))
        return std::nullopt;
    return s.reduce(r);
}

}  // namespace

Expr QuotientRing::reduce(const Expr& e) const {
    if (trivial_) return e.ctx()->zero();
    std::vector<Expr> exprs = basis_;
    exprs.push_back(e);
    Work w(gens_, order_, exprs);
    Loaded L = load(w, basis_, leading_, gens_.size());
    RF x = w.rf(e);
    if (elimination_) {
        auto n = substitution_form(w, L, x.n);
        auto d = n ? substitution_form(w, L, x.d) : std::nullopt;
        if (n && d) {
            if (d->is_zero()) throw DivisionByZeroError("denominator is zero in the quotient ring");
            return w.to_expr(w.conv().canonicalize(RF{*n, *d}));
        }
    }
    auto [rn, dn] = normal_form(w, x.n, L.G);
    if (!w.has_gens(x.d)) return w.to_expr(w.conv().canonicalize(RF{rn, w.s().reduce(dn * x.d)}));
    auto [rd, dd] = normal_form(w, x.d, L.G);
    if (rd.is_zero()) throw DivisionByZeroError("denominator is zero in the quotient ring");
    // e = (rn/dn) / (rd/dd) = rn * dd / (dn * rd)
    MP num = w.s().reduce(rn * dd), den_par = dn;
    if (!w.has_gens(rd)) return w.to_expr(w.conv().canonicalize(RF{num, w.s().reduce(den_par * rd)}));
    if (L.std_mons) {
        RF inv = invert(w, L, rd);
        auto [r2, d2] = normal_form(w, w.s().reduce(num * inv.n), L.G);
        return w.to_expr(w.conv().canonicalize(RF{r2, w.s().reduce(d2 * inv.d * den_par)}));
    }
    // Other quotients: reduced numerator over reduced denominator, with
    // common factors cancelled. Not canonical in general (equality is decided
    // by is_zero on the difference, through the numerator).
    return w.to_expr(w.conv().canonicalize(RF{num, w.s().reduce(den_par * rd)}));
}

bool QuotientRing::is_zero(const Expr& e) const {
    if (trivial_) return true;
    Expr r = reduce(e);
    if (is_zero_expr(r)) return true;
    if (dimension()) return false;  // canonical: nonzero normal form
    // a / b = 0 in the ring of fractions exactly when a lies in the ideal
    // (b is not a zero divisor).
    Expr num = fraction(together(r)).first;
    return is_zero_expr(reduce(num));
}

Expr QuotientRing::inverse(const Expr& e) const { return reduce(pow(e, e.ctx()->minus_one())); }

Expr QuotientRing::minimal_polynomial(const Expr& e, const Expr& t) const {
    if (t.kind() != Kind::Symbol) throw UnsupportedDomainError("minimal_polynomial: the variable must be a symbol");
    for (const Expr& g : gens_)
        if (g == t) throw UnsupportedDomainError("minimal_polynomial: the variable must not be a generator");
    if (trivial_) return e.ctx()->one();
    Expr er = reduce(e);
    std::vector<Expr> exprs = basis_;
    exprs.push_back(er);
    exprs.push_back(t);
    Work w(gens_, order_, exprs);
    Loaded L = load(w, basis_, leading_, gens_.size());
    if (!L.std_mons) throw UnsupportedDomainError("minimal_polynomial: the quotient is not zero-dimensional");
    const auto& B = *L.std_mons;
    KLinear K{w};
    RF x = w.rf(er);
    // Numeric coefficients (no parameters): exact Q(i) vectors and an
    // incremental echelon form, one elimination step per power.
    if (std::optional<Expr> mp = [&]() -> std::optional<Expr> {
            const Space& s = w.s();
            if (!w.is_constant(x.d) && !(s.has_I(x.d) && x.d.length() <= 2)) return std::nullopt;
            size_t n = B.size();
            auto num_of_poly = [&](const MP& c) -> std::optional<Num> {
                // c is a constant a + b I (degree <= 1 in I, no other variables)
                fmpq_t q;
                fmpq_init(q);
                Num out(0);
                bool ok = true;
                std::vector<ulong> e(s.nv());
                for (slong i = 0; i < c.length() && ok; ++i) {
                    fmpq_mpoly_get_term_exp_ui(e.data(), c.get(), i, s.ctx());
                    for (slong v = 0; v < s.iv(); ++v) ok = ok && e[v] == 0;
                    fmpq_mpoly_get_term_coeff_fmpq(q, c.get(), i, s.ctx());
                    fmpq_t zero;
                    fmpq_init(zero);
                    out = out + (e[s.iv()] ? Num(zero, q) : Num(q, zero));
                    fmpq_clear(zero);
                }
                fmpq_clear(q);
                if (!ok) return std::nullopt;
                return out;
            };
            auto vec = [&](const MP& r, const MP& d) -> std::optional<std::vector<Num>> {
                auto dn = num_of_poly(d);
                if (!dn || dn->is_zero()) return std::nullopt;
                std::vector<Num> v(n, Num(0));
                for (auto& [alpha, c] : w.groups(r)) {
                    auto it = std::find(B.begin(), B.end(), alpha);
                    auto cn = num_of_poly(c);
                    if (it == B.end() || !cn) return std::nullopt;
                    v[it - B.begin()] = *cn / *dn;
                }
                return v;
            };
            // rows: (vector, combination of powers), each with a pivot column
            std::vector<std::vector<Num>> rows, combos;
            std::vector<size_t> pivots;
            MP xp = s.reduce(x.n), p = s.one(), pd = s.one();
            auto xd = num_of_poly(x.d);
            if (!xd) return std::nullopt;
            for (size_t k = 0; k <= n; ++k) {
                check_deadline();
                auto [r, d] = normal_form(w, p, L.G);
                auto v = vec(r, s.reduce(d * pd));
                if (!v) return std::nullopt;
                std::vector<Num> c(k + 1, Num(0));
                c[k] = Num(1);
                for (size_t i = 0; i < rows.size(); ++i) {
                    const Num f = (*v)[pivots[i]];
                    if (f.is_zero()) continue;
                    for (size_t j = 0; j < n; ++j) (*v)[j] = (*v)[j] - f * rows[i][j];
                    for (size_t j = 0; j < combos[i].size(); ++j) c[j] = c[j] - f * combos[i][j];
                }
                size_t piv = n;
                for (size_t j = 0; j < n; ++j)
                    if (!(*v)[j].is_zero()) { piv = j; break; }
                if (piv == n) {
                    std::vector<Expr> terms;
                    for (size_t j = 0; j <= k; ++j)
                        if (!c[j].is_zero()) terms.push_back(mul(number(e.ctx(), c[j]), pow_si(t, (long)j)));
                    return fraction(add(e.ctx(), terms)).first;
                }
                Num inv = Num(1) / (*v)[piv];
                for (auto& a : *v) a = a * inv;
                for (auto& a : c) a = a * inv;
                // keep earlier rows reduced at the new pivot
                for (size_t i = 0; i < rows.size(); ++i) {
                    const Num f = rows[i][piv];
                    if (f.is_zero()) continue;
                    for (size_t j = 0; j < n; ++j) rows[i][j] = rows[i][j] - f * (*v)[j];
                    combos[i].resize(k + 1, Num(0));
                    for (size_t j = 0; j <= k; ++j) combos[i][j] = combos[i][j] - f * c[j];
                }
                rows.push_back(*v);
                combos.push_back(c);
                pivots.push_back(piv);
                // next power: reduce(p * x), denominators stay numeric
                auto [r2, d2] = normal_form(w, s.reduce(r * xp), L.G);
                p = r2;
                pd = s.reduce(d2 * s.reduce(d * pd) * x.d);
            }
            return std::nullopt;
        }())
        return *mp;
    // Powers e^k on the standard monomials until they become dependent.
    std::vector<std::vector<RF>> powers;
    MP pn = w.s().one(), pd = w.s().one();
    for (size_t k = 0; k <= B.size(); ++k) {
        check_deadline();
        auto [r, d] = normal_form(w, pn, L.G);
        powers.push_back(coordinates(w, r, w.s().reduce(d * pd), B));
        // Is powers[k] in the span of powers[0..k-1]? Solve the least-squares-free
        // way: find c with sum_{j<k} c_j p_j = p_k on a full-rank subset of rows.
        if (k > 0) {
            // Gaussian elimination on the n x k system [p_0 .. p_{k-1} | p_k].
            size_t n = B.size();
            std::vector<std::vector<RF>> m(n, std::vector<RF>(k + 1, K.zero()));
            for (size_t i = 0; i < n; ++i)
                for (size_t j = 0; j <= k; ++j) m[i][j] = powers[j][i];
            size_t row = 0;
            std::vector<size_t> pivcol;
            for (size_t c = 0; c < k && row < n; ++c) {
                size_t p = row;
                while (p < n && m[p][c].n.is_zero()) ++p;
                if (p == n) continue;
                std::swap(m[p], m[row]);
                RF inv = K.inv(m[row][c]);
                for (size_t j = c; j <= k; ++j) m[row][j] = K.mul(m[row][j], inv);
                for (size_t r = 0; r < n; ++r) {
                    if (r == row || m[r][c].n.is_zero()) continue;
                    RF f = m[r][c];
                    for (size_t j = c; j <= k; ++j) m[r][j] = K.add(m[r][j], K.neg(K.mul(f, m[row][j])));
                }
                pivcol.push_back(c);
                ++row;
            }
            bool consistent = true;
            for (size_t r = row; r < n; ++r)
                if (!m[r][k].n.is_zero()) { consistent = false; break; }
            if (consistent) {
                // t^k - sum c_j t^j, with c_j from the pivot rows.
                Expr result = pow_si(t, (long)k);
                std::vector<Expr> terms{result};
                for (size_t r = 0; r < pivcol.size(); ++r)
                    terms.push_back(mul(neg(w.to_expr(m[r][k])), pow_si(t, (long)pivcol[r])));
                Expr poly = add(e.ctx(), terms);
                return fraction(poly).first;
            }
        }
        RF next = K.mul(RF{pn, pd}, x);
        pn = next.n;
        pd = next.d;
        // Keep the numerator reduced to bound its size.
        auto [r2, d2] = normal_form(w, pn, L.G);
        RF red = w.conv().canonicalize(RF{r2, w.s().reduce(d2 * pd)});
        pn = red.n;
        pd = red.d;
    }
    throw Error("InternalError", "E_INTERNAL", "minimal_polynomial: no relation found");
}

SeriesResult QuotientRing::branch(const Expr& gen, const Expr& var, const Expr& point, bool at_infinity,
                                  const Expr& leading, const Num& order) const {
    if (std::find(gens_.begin(), gens_.end(), gen) == gens_.end())
        throw UnsupportedDomainError("branch: not a generator of the ring");
    if (std::find(gens_.begin(), gens_.end(), var) != gens_.end())
        throw UnsupportedDomainError("branch: the expansion variable must be a parameter");
    // An annihilating polynomial F(t): a basis element in gen alone, else the minimal polynomial.
    Context* ctx = gen.ctx();
    Expr t = fresh_symbol(ctx, "t", {leading, var});
    Expr F;
    for (const Expr& b : basis_) {
        bool only = true;
        for (const Expr& g : gens_)
            if (g != gen && depends_on(b, g)) { only = false; break; }
        if (only && depends_on(b, gen)) { F = substitute(b, ExprMap<Expr>{{gen, t}}); break; }
    }
    if (!F) F = minimal_polynomial(gen, t);
    // Leading term of the requested branch.
    SeriesResult ls = wolfsymb::series(leading, var, point, at_infinity, order);
    long lv = ls.valuation();
    auto matches = [&](const SeriesResult& c) {
        if (lv >= ls.end || c.den != ls.den || !is_one(c.prefactor) || !is_one(ls.prefactor)) return false;
        if (c.valuation() != lv) return false;
        return together(sub(c.coeffs[lv - c.start], ls.coeffs[lv - ls.start])) == ctx->zero();
    };
    // Quadratics: the explicit roots, the one with the requested leading term.
    if (degree(F, t) == 2) {
        Expr a = coeff(F, pow_si(t, 2)), b = coeff(F, t), c = substitute(F, ExprMap<Expr>{{t, ctx->zero()}});
        Expr root = pow(sub(mul(b, b), mul(ctx, {integer(ctx, 4), a, c})), ctx->half());
        for (int sign : {1, -1}) {
            try {
                Expr r = div(add(neg(b), sign > 0 ? root : neg(root)), mul(integer(ctx, 2), a));
                SeriesResult cand = wolfsymb::series(r, var, point, at_infinity, order);
                if (matches(cand)) return cand;
            } catch (const UnsupportedDomainError&) {
            }
        }
    }
    Expr dF = diff(F, t, 1);
    // Newton-Puiseux: refine the approximation L until the remaining root is
    // simple, then finish with Newton. With G(d) = F(L + d) = sum g_k d^k,
    // the next correction c * t^gamma comes from the lower convex hull of
    // the points (k, ord g_k); when the active edge runs from k = 0 to k = 1
    // the root is simple.
    Expr tpow_unit = at_infinity ? pow(var, ctx->minus_one()) : (is_zero(point) ? var : sub(var, point));
    auto tpower = [&](const Num& g) { return pow(tpow_unit, number(ctx, g)); };
    struct Lead {
        Num ord;
        Expr coeff;
    };
    auto leading_term = [&](const Expr& e) -> std::optional<Lead> {
        if (together(e) == ctx->zero()) return std::nullopt;
        SeriesResult sr = series_terms(e, var, point, at_infinity, 1);
        if (!is_one(sr.prefactor)) throw UnsupportedDomainError("branch: non-analytic coefficient");
        long v = sr.valuation();
        return Lead{Num(v, (unsigned long)sr.den), sr.coeffs[v - sr.start]};
    };
    Expr L = leading;
    Num last_ord = leading_term(L) ? leading_term(L)->ord : Num(0);
    Expr d = fresh_symbol(ctx, "wsDelta", {F, L, var});
    for (int step = 0; step < 40; ++step) {
        check_deadline();
        Expr G = expand(substitute(F, ExprMap<Expr>{{t, add(L, d)}}));
        long deg = degree(G, d);
        std::vector<std::optional<Lead>> g(deg + 1);
        for (long k = 0; k <= deg; ++k) g[k] = leading_term(k == 0 ? substitute(G, ExprMap<Expr>{{d, ctx->zero()}}) : coeff(G, pow_si(d, k)));
        if (!g[0]) return wolfsymb::series(L, var, point, at_infinity, order);  // L is an exact root
        // Lower convex hull from k = 0: the edge leaving (0, ord g_0) with the
        // smallest slope gives the dominant correction; its exponent must
        // exceed the last term's.
        long k1 = 0, k2 = -1;
        Num best_gamma(0);
        for (long k = 1; k <= deg; ++k) {
            if (!g[k]) continue;
            Num gamma = (g[0]->ord - g[k]->ord) / Num(k);  // d ~ t^gamma balances g_0 and g_k d^k
            if (k2 < 0 || gamma.compare(best_gamma) > 0 || (gamma == best_gamma && k > k2)) {
                best_gamma = gamma;
                k2 = k;
            }
        }
        if (k2 < 0) throw UnsupportedDomainError("branch: the polynomial does not determine the branch");
        if (best_gamma.compare(last_ord) <= 0)
            throw UnsupportedDomainError("branch: the leading term is not the start of a root");
        if (k2 == 1) {
            // Simple: Newton converges quadratically from L.
            Expr x = L;
            for (int it = 0; it < 64; ++it) {
                check_deadline();
                Expr st = sub(x, div(substitute(F, ExprMap<Expr>{{t, x}}), substitute(dF, ExprMap<Expr>{{t, x}})));
                Expr next = wolfsymb::series(st, var, point, at_infinity, order).truncate();
                if (next == x) return wolfsymb::series(x, var, point, at_infinity, order);
                x = next;
            }
            throw UnsupportedDomainError("branch: Newton iteration did not converge");
        }
        // Edge polynomial sum over points on the edge a_k c^k (k from 0 to k2).
        std::vector<Expr> a(k2 + 1, ctx->zero());
        for (long k = 0; k <= k2; ++k)
            if (g[k] && g[k]->ord == g[0]->ord - best_gamma * Num(k)) a[k] = g[k]->coeff;
        // The correction coefficient must be determined uniquely: a single
        // root of multiplicity k2 (a_{k2} (c - r)^{k2}).
        Expr r = neg(div(a[k2 - 1], mul(integer(ctx, k2), a[k2])));
        Expr check = ctx->zero();
        std::vector<Expr> terms;
        for (long k = 0; k <= k2; ++k) terms.push_back(mul(a[k], pow_si(r, k)));
        if (together(add(ctx, terms)) != ctx->zero())
            throw UnsupportedDomainError(
                "branch: several roots continue this leading term; give more leading terms to choose one");
        (void)check;
        L = add(L, mul(r, tpower(best_gamma)));
        last_ord = best_gamma;
    }
    throw UnsupportedDomainError("branch: Newton-Puiseux did not terminate");
}

SeriesResult QuotientRing::series(const Expr& e, const Expr& var, const Expr& point, bool at_infinity,
                                  const Num& order, const std::vector<std::pair<Expr, Expr>>& branches) const {
    Expr base;
    try {
        base = reduce(e);
    } catch (const UnsupportedDomainError&) {
        base = e;
    }
    Context* ctx = e.ctx();
    Num extra(4);
    for (int attempt = 0; attempt < 8; ++attempt) {
        ExprMap<Expr> subs;
        std::vector<Expr> deltas;
        std::vector<Expr> avoid{base, var};
        for (auto& [g, lead] : branches) avoid.push_back(lead);
        for (auto& [g, lead] : branches) {
            SeriesResult b = branch(g, var, point, at_infinity, lead, order + extra);
            Expr d = fresh_symbol(ctx, "wsRemainder", avoid);
            avoid.push_back(d);
            deltas.push_back(d);
            // g = truncation + delta * t^(end/den) (times the prefactor): the
            // remainder is bounded, so coefficients free of delta are exact.
            Expr rem = mul(d, b.term_power(b.end));
            if (!is_one(b.prefactor)) rem = mul(rem, b.prefactor);
            subs.emplace(g, add(b.truncate(), rem));
        }
        SeriesResult s = wolfsymb::series(substitute(base, subs), var, point, at_infinity, order);
        bool clean = true;
        for (const Expr& c : s.coeffs)
            for (const Expr& d : deltas)
                if (depends_on(c, d)) { clean = false; break; }
        if (clean) {
            for (const Expr& d : deltas)
                if (depends_on(s.prefactor, d)) clean = false;
        }
        if (clean) return s;
        extra = extra * Num(2);
    }
    throw UnsupportedDomainError("quotient ring series: precision could not be certified (cancellation too deep)");
}

}  // namespace wolfsymb
