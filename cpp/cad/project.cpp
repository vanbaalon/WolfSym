// Projection phase of CAD on FLINT fmpz_mpoly (see project.hpp).
#include "cad/project.hpp"

#include <flint/fmpq.h>
#include <flint/fmpz_mpoly.h>
#include <flint/fmpz_mpoly_factor.h>

#include <algorithm>
#include <optional>

#include "core/deadline.hpp"
#include "core/error.hpp"

namespace wolfsymb::cad {

namespace {

struct MP {
    fmpz_mpoly_t v;
    const fmpz_mpoly_ctx_struct* ctx;
    explicit MP(const fmpz_mpoly_ctx_t c) : ctx(c) { fmpz_mpoly_init(v, ctx); }
    MP(const MP& o) : ctx(o.ctx) { fmpz_mpoly_init(v, ctx); fmpz_mpoly_set(v, o.v, ctx); }
    MP& operator=(const MP& o) { fmpz_mpoly_set(v, o.v, ctx); return *this; }
    ~MP() { fmpz_mpoly_clear(v, ctx); }
};

class Projector {
public:
    Projector(int n) : n_(n) { fmpz_mpoly_ctx_init(ctx_, n, ORD_LEX); }
    ~Projector() {
        polys_.clear();
        fmpz_mpoly_ctx_clear(ctx_);
    }

    int level(const fmpz_mpoly_t f) const {
        for (int k = n_; k >= 1; --k)
            if (fmpz_mpoly_degree_si(f, k - 1, ctx_) > 0) return k;
        return 0;
    }

    // The id of the irreducible f (sign normalised: positive leading coefficient), added if new; -1 for a
    // constant. *flip is set when f was negated.
    int add(fmpz_mpoly_t f, bool* flip = nullptr) {
        if (flip) *flip = false;
        if (fmpz_mpoly_is_fmpz(f, ctx_)) return -1;
        fmpz_t c;
        fmpz_init(c);
        fmpz_mpoly_get_term_coeff_fmpz(c, f, 0, ctx_);
        if (fmpz_sgn(c) < 0) {
            fmpz_mpoly_neg(f, f, ctx_);
            if (flip) *flip = true;
        }
        fmpz_clear(c);
        for (size_t i = 0; i < polys_.size(); ++i)
            if (fmpz_mpoly_equal(polys_[i].v, f, ctx_)) return (int)i;
        polys_.emplace_back(ctx_);
        fmpz_mpoly_set(polys_.back().v, f, ctx_);
        levels_.push_back(level(f));
        return (int)polys_.size() - 1;
    }

    // Factor e and add its irreducible factors; returns their ids. sign/exps optional (atoms).
    std::vector<int> add_factors(const fmpz_mpoly_t e, int* sign = nullptr, std::vector<int>* exps = nullptr) {
        std::vector<int> out;
        if (sign) *sign = fmpz_mpoly_is_zero(e, ctx_) ? 0 : 1;
        if (fmpz_mpoly_is_zero(e, ctx_)) return out;
        if (fmpz_mpoly_is_fmpz(e, ctx_)) {
            if (sign) {
                fmpz_t c;
                fmpz_init(c);
                fmpz_mpoly_get_fmpz(c, e, ctx_);
                *sign = fmpz_sgn(c);
                fmpz_clear(c);
            }
            return out;
        }
        check_deadline();
        fmpz_mpoly_factor_t fac;
        fmpz_mpoly_factor_init(fac, ctx_);
        if (!fmpz_mpoly_factor(fac, e, ctx_)) {
            fmpz_mpoly_factor_clear(fac, ctx_);
            throw UnsupportedDomainError("cad: factorisation failed");
        }
        int s = fmpz_sgn(fac->constant);
        for (slong i = 0; i < fac->num; ++i) {
            bool flip = false;
            int id = add(fac->poly + i, &flip);
            long ex = fmpz_get_si(fac->exp + i);
            if (id < 0) continue;
            if (flip && (ex & 1)) s = -s;
            if (std::find(out.begin(), out.end(), id) == out.end() || exps) {
                out.push_back(id);
                if (exps) exps->push_back((int)ex);
            }
        }
        if (sign) *sign = s;
        fmpz_mpoly_factor_clear(fac, ctx_);
        return out;
    }

    int n_;
    fmpz_mpoly_ctx_t ctx_;
    std::vector<MP> polys_;
    std::vector<int> levels_;
};

}  // namespace

Projection project(int n, const std::vector<Terms>& atoms, const std::vector<int>& ec_candidates, bool use_ec) {
    if (n < 1) throw UnsupportedDomainError("cad: no variables");
    Projector P(n);
    const fmpz_mpoly_ctx_struct* ctx = P.ctx_;
    Projection out;
    std::vector<MP> atom_polys;
    fmpq_t q;
    fmpq_init(q);
    fmpz_t L, c;
    fmpz_init(L);
    fmpz_init(c);
    std::vector<ulong> ex(n);
    for (const Terms& t : atoms) {
        atom_polys.emplace_back(ctx);
        fmpz_one(L);
        std::vector<Fq> cs(t.size());
        for (size_t i = 0; i < t.size(); ++i) {
            if (fmpq_set_str(cs[i].v, t[i].second.c_str(), 10) != 0)
                throw UnsupportedDomainError("cad: invalid rational coefficient");
            fmpq_canonicalise(cs[i].v);
            fmpz_lcm(L, L, fmpq_denref(cs[i].v));
        }
        for (size_t i = 0; i < t.size(); ++i) {
            if ((int)t[i].first.size() != n) throw UnsupportedDomainError("cad: bad exponent vector");
            for (int v = 0; v < n; ++v) ex[v] = (ulong)t[i].first[v];
            fmpz_divexact(c, L, fmpq_denref(cs[i].v));
            fmpz_mul(c, c, fmpq_numref(cs[i].v));
            MP term(ctx);
            fmpz_mpoly_set_coeff_fmpz_ui(term.v, c, ex.data(), ctx);
            fmpz_mpoly_add(atom_polys.back().v, atom_polys.back().v, term.v, ctx);
        }
        int sign = 0;
        std::vector<int> exps;
        std::vector<int> ids = P.add_factors(atom_polys.back().v, &sign, &exps);
        std::vector<std::pair<int, int>> fs;
        for (size_t i = 0; i < ids.size(); ++i) fs.push_back({ids[i], exps[i]});
        out.atoms.push_back({sign, fs});
    }
    fmpq_clear(q);
    fmpz_clear(L);
    fmpz_clear(c);
    // equational constraint: an equation conjunct whose polynomial is a power of one irreducible of level n
    int ec = -1;
    if (use_ec && n > 1) {
        slong best_deg = 0, best_len = 0;
        for (int a : ec_candidates) {
            const auto& fs = out.atoms.at(a).second;
            if (fs.size() != 1 || P.levels_[fs[0].first] != n) continue;
            int id = fs[0].first;
            slong d = fmpz_mpoly_total_degree_si(P.polys_[id].v, ctx), len = fmpz_mpoly_length(P.polys_[id].v, ctx);
            if (ec < 0 || d < best_deg || (d == best_deg && len < best_len)) {
                ec = id;
                best_deg = d;
                best_len = len;
            }
        }
    }
    out.ec = ec;
    // projection, level n down to 2
    size_t nprev = P.polys_.size();
    std::vector<std::vector<std::optional<std::vector<int>>>> cz;
    std::vector<std::optional<std::vector<int>>> disc;
    std::vector<char> lifted;
    auto grow = [&]() {
        cz.resize(P.polys_.size());
        disc.resize(P.polys_.size());
        lifted.resize(P.polys_.size(), 1);
    };
    grow();
    (void)nprev;
    for (int k = n; k >= 2; --k) {
        std::vector<int> lev;
        for (size_t i = 0; i < P.polys_.size(); ++i)
            if (P.levels_[i] == k) lev.push_back((int)i);
        bool with_ec = ec >= 0 && k == n;
        slong var = k - 1;
        for (int f : lev) {
            grow();
            if (with_ec && f != ec) {
                lifted[f] = 0;
                continue;
            }
            MP F = P.polys_[f];
            slong d = fmpz_mpoly_degree_si(F.v, var, ctx);
            std::vector<std::optional<std::vector<int>>> chain(d + 1);
            MP C(ctx);
            for (slong j = d; j >= 0; --j) {
                ulong e = (ulong)j;
                fmpz_mpoly_get_coeff_vars_ui(C.v, F.v, &var, &e, 1, ctx);
                if (fmpz_mpoly_is_zero(C.v, ctx)) continue;
                if (fmpz_mpoly_is_fmpz(C.v, ctx)) {
                    chain[j] = std::vector<int>{};
                    break;
                }
                chain[j] = P.add_factors(C.v);
            }
            std::vector<int> dfac;
            if (d >= 2) {
                MP D(ctx);
                if (!fmpz_mpoly_discriminant(D.v, F.v, var, ctx))
                    throw UnsupportedDomainError("cad: discriminant failed");
                dfac = P.add_factors(D.v);
            }
            grow();
            cz[f] = chain;
            disc[f] = dfac;
        }
        auto resultant = [&](int a, int b) {
            MP R(ctx);
            MP A = P.polys_[a], B = P.polys_[b];
            if (!fmpz_mpoly_resultant(R.v, A.v, B.v, var, ctx))
                throw UnsupportedDomainError("cad: resultant failed");
            std::vector<int> fs = P.add_factors(R.v);
            grow();
            out.res.push_back({a, b, fs});
        };
        if (with_ec) {
            for (int g : lev)
                if (g != ec) resultant(ec, g);
        } else {
            for (size_t i = 0; i < lev.size(); ++i)
                for (size_t j = i + 1; j < lev.size(); ++j) resultant(lev[i], lev[j]);
        }
    }
    grow();
    // output
    std::vector<ulong> e(n);
    fmpz_t cc;
    fmpz_init(cc);
    for (size_t i = 0; i < P.polys_.size(); ++i) {
        const fmpz_mpoly_struct* F = P.polys_[i].v;
        int k = P.levels_[i];
        PolyInput pi;
        pi.level = k;
        slong d = fmpz_mpoly_degree_si(F, k - 1, ctx);
        pi.coef.assign(d + 1, {});
        Terms tm;
        for (slong t = 0; t < fmpz_mpoly_length(F, ctx); ++t) {
            fmpz_mpoly_get_term_exp_ui(e.data(), F, t, ctx);
            fmpz_mpoly_get_term_coeff_fmpz(cc, F, t, ctx);
            char* s = fmpz_get_str(nullptr, 10, cc);
            std::string cs(s);
            flint_free(s);
            std::vector<int> all(e.begin(), e.end());
            std::vector<int> low(e.begin(), e.begin() + (k - 1));
            pi.coef[e[k - 1]].push_back({low, cs});
            tm.push_back({all, cs});
        }
        if (k == 1) {
            pi.cz.assign(d + 1, std::nullopt);
            pi.cz[d] = std::vector<int>{};
            pi.disc = std::vector<int>{};
        } else {
            pi.cz = cz[i];
            pi.disc = disc[i];
            if (pi.cz.empty()) pi.cz.assign(d + 1, std::nullopt);
        }
        pi.lifted = lifted[i] != 0;
        out.polys.push_back(std::move(pi));
        out.terms.push_back(std::move(tm));
    }
    fmpz_clear(cc);
    return out;
}

}  // namespace wolfsymb::cad
