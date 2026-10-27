// Projection phase of CAD on FLINT fmpz_mpoly (see project.hpp).
#include "cad/project.hpp"

#include <flint/fmpq.h>
#include <flint/fmpz_mpoly.h>
#include <flint/fmpz_mpoly_factor.h>

#include <algorithm>
#include <optional>

#include "cad/mpoly.hpp"
#include "core/deadline.hpp"
#include "core/error.hpp"

namespace wolfsymb::cad {

using detail::MP;
using detail::Projector;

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
        // prefer a constraint with a constant coefficient in x_n: it vanishes identically nowhere, so it has no
        // curtain and the reduced projection is never abandoned; then the lowest total degree, the fewest terms
        slong best_deg = 0, best_len = 0;
        bool best_safe = false;
        for (int a : ec_candidates) {
            const auto& fs = out.atoms.at(a).second;
            if (fs.size() != 1 || P.levels_[fs[0].first] != n) continue;
            int id = fs[0].first;
            slong d = fmpz_mpoly_total_degree_si(P.polys_[id].v, ctx), len = fmpz_mpoly_length(P.polys_[id].v, ctx);
            bool safe = false;
            {
                slong var = n - 1, dn = fmpz_mpoly_degree_si(P.polys_[id].v, var, ctx);
                MP C(ctx);
                for (slong j = 0; j <= dn && !safe; ++j) {
                    ulong e = (ulong)j;
                    fmpz_mpoly_get_coeff_vars_ui(C.v, P.polys_[id].v, &var, &e, 1, ctx);
                    safe = !fmpz_mpoly_is_zero(C.v, ctx) && fmpz_mpoly_is_fmpz(C.v, ctx);
                }
            }
            if (ec < 0 || (safe && !best_safe) ||
                (safe == best_safe && (d < best_deg || (d == best_deg && len < best_len)))) {
                ec = id;
                best_deg = d;
                best_len = len;
                best_safe = safe;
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
            // the leading coefficient (Lazard); further coefficients are only scanned for a constant one
            bool never_nullified = false, lead = true;
            for (slong j = d; j >= 0; --j) {
                ulong e = (ulong)j;
                fmpz_mpoly_get_coeff_vars_ui(C.v, F.v, &var, &e, 1, ctx);
                if (fmpz_mpoly_is_zero(C.v, ctx)) continue;
                if (fmpz_mpoly_is_fmpz(C.v, ctx)) {
                    chain[j] = std::vector<int>{};
                    never_nullified = true;
                    break;
                }
                if (lead) chain[j] = P.add_factors(C.v);
                lead = false;
            }
            // Lazard's projection also needs the trailing coefficient (the lowest nonzero coefficient in x_k), except
            // for a polynomial that vanishes identically nowhere (a constant coefficient): C. W. Brown and S.
            // McCallum, "Enhancements to Lazard's method for cylindrical algebraic decomposition", CASC 2020
            for (slong j = 0; j <= d && !never_nullified; ++j) {
                ulong e = (ulong)j;
                fmpz_mpoly_get_coeff_vars_ui(C.v, F.v, &var, &e, 1, ctx);
                if (fmpz_mpoly_is_zero(C.v, ctx)) continue;
                if (!chain[j]) chain[j] = P.add_factors(C.v);
                break;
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
