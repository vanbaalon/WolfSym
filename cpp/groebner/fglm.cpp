// Change of order for zero-dimensional ideals modulo p (Faugere-Gianni-Lazard-Mora): the
// reduced lex basis from the reduced grevlex basis. F4 in lex order is not degree-compatible:
// intermediate degrees in the last variables run away even when the lex basis is small, so a
// lex request on a zero-dimensional ideal is computed as grevlex followed by FGLM.
#include <map>
#include <set>

#include <flint/ulong_extras.h>

#include "core/deadline.hpp"
#include "core/error.hpp"
#include "groebner/f4_impl.hpp"

namespace wolfsymb::gb::detail {

bool standard_monomials(const std::vector<std::vector<uint32_t>>& leads, int n, std::vector<std::vector<uint32_t>>& out,
                        size_t limit, bool throw_on_limit) {
    std::vector<uint32_t> bound(n, 0);
    for (const auto& e : leads) {
        int nz = -1, cnt = 0;
        for (int i = 0; i < n; ++i)
            if (e[i]) { nz = i; ++cnt; }
        if (cnt == 0) { out.clear(); return true; }  // unit ideal
        if (cnt == 1 && (bound[nz] == 0 || e[nz] < bound[nz])) bound[nz] = e[nz];
    }
    for (int i = 0; i < n; ++i)
        if (bound[i] == 0) return false;
    auto divides = [&](const std::vector<uint32_t>& a, const std::vector<uint32_t>& b) {
        for (int i = 0; i < n; ++i)
            if (a[i] > b[i]) return false;
        return true;
    };
    // Breadth-first from 1: a standard monomial's divisors are standard.
    out.clear();
    std::vector<std::vector<uint32_t>> frontier{std::vector<uint32_t>(n, 0)};
    std::map<std::vector<uint32_t>, char> seen;
    seen[frontier[0]] = 1;
    while (!frontier.empty()) {
        std::vector<std::vector<uint32_t>> next;
        for (auto& m : frontier) {
            bool standard = true;
            for (const auto& e : leads)
                if (divides(e, m)) { standard = false; break; }
            if (!standard) continue;
            out.push_back(m);
            if (out.size() > limit) {
                if (throw_on_limit) throw UnsupportedDomainError("solve: more than " + std::to_string(limit) + " solutions");
                return false;
            }
            for (int i = 0; i < n; ++i) {
                auto c = m;
                ++c[i];
                if (seen.emplace(c, 1).second) next.push_back(std::move(c));
            }
        }
        frontier.swap(next);
    }
    return true;
}

bool fglm_lex(const std::vector<ModPoly>& G, int n, uint32_t p, std::vector<ModPoly>& out, size_t limit) {
    std::vector<std::vector<uint32_t>> leads;
    for (const ModPoly& g : G) leads.push_back(g[0].exp);
    std::vector<std::vector<uint32_t>> S;
    if (!standard_monomials(leads, n, S, limit, false)) return false;
    out.clear();
    if (S.empty()) {  // the unit ideal
        out.push_back(ModPoly{{std::vector<uint32_t>(n, 0), 1}});
        return true;
    }
    const size_t D = S.size();
    F4 f(n, Order::DegRevLex, p);
    std::vector<Poly> B;
    for (const ModPoly& g : G) {
        Poly q;
        for (const ModTerm& t : g) {
            q.m.push_back(f.T.insert(t.exp.data()));
            q.c.push_back(t.coeff);
        }
        B.push_back(std::move(q));
    }
    f.set_basis(std::move(B));
    std::map<Mon, uint32_t> sidx;
    std::vector<Mon> smon(D);
    for (size_t k = 0; k < D; ++k) sidx[smon[k] = f.T.insert(S[k].data())] = (uint32_t)k;

    // Multiplication maps: x_i * s_k as a sparse vector over the standard monomials.
    using Sparse = std::vector<std::pair<uint32_t, uint32_t>>;
    std::vector<std::vector<Sparse>> mult(n, std::vector<Sparse>(D));
    std::vector<Mon> border;
    std::vector<std::pair<int, uint32_t>> border_at;
    for (int i = 0; i < n; ++i) {
        std::vector<uint32_t> e(n, 0);
        e[i] = 1;
        Mon xi = f.T.insert(e.data());
        for (size_t k = 0; k < D; ++k) {
            Mon m = f.T.mul(xi, smon[k]);
            auto it = sidx.find(m);
            if (it != sidx.end()) mult[i][k] = {{it->second, 1}};
            else { border.push_back(m); border_at.push_back({i, (uint32_t)k}); }
        }
    }
    auto nfs = f.normal_forms(border);
    for (size_t b = 0; b < border.size(); ++b) {
        Sparse v;
        for (auto& [m, c] : nfs[b]) v.push_back({sidx.at(m), c});
        mult[border_at[b].first][border_at[b].second] = std::move(v);
    }

    // Walk the monomials in increasing lex order (x_0 largest).
    auto lex_less = [n](const std::vector<uint32_t>& a, const std::vector<uint32_t>& b) {
        for (int i = 0; i < n; ++i)
            if (a[i] != b[i]) return a[i] < b[i];
        return false;
    };
    struct Cand {
        int parent;  // index of the lex-standard monomial m / x_var (-1: the monomial 1)
        int var;
    };
    std::map<std::vector<uint32_t>, Cand, decltype(lex_less)> queue(lex_less);
    queue.emplace(std::vector<uint32_t>(n, 0), Cand{-1, -1});
    std::vector<std::vector<uint32_t>> lex_std;   // lex-standard monomials
    std::vector<std::vector<uint32_t>> std_vec;   // their vectors (normal forms over S)
    std::vector<std::vector<uint32_t>> row_vec;   // echelon rows, pivot entry 1
    std::vector<std::vector<uint32_t>> row_comb;  // row = sum_j comb_j * std_vec[j]
    std::vector<uint32_t> row_piv;
    std::vector<std::vector<uint32_t>> new_leads;
    std::vector<ModPoly> found;
    const uint32_t one_idx = sidx.at(f.T.one());
    std::vector<uint64_t> acc(D);
    while (!queue.empty()) {
        check_deadline();
        auto node = queue.begin();
        std::vector<uint32_t> m = node->first;
        Cand c = node->second;
        queue.erase(node);
        bool multiple = false;
        for (const auto& l : new_leads) {
            bool d = true;
            for (int i = 0; i < n && d; ++i) d = l[i] <= m[i];
            if (d) { multiple = true; break; }
        }
        if (multiple) continue;
        std::vector<uint32_t> v(D, 0);
        if (c.parent < 0) {
            v[one_idx] = 1;
        } else {
            std::fill(acc.begin(), acc.end(), 0);
            const auto& pv = std_vec[c.parent];
            for (size_t k = 0; k < D; ++k) {
                if (!pv[k]) continue;
                for (auto& [j, w] : mult[c.var][k]) acc[j] = (acc[j] + (uint64_t)pv[k] * w) % p;
            }
            for (size_t k = 0; k < D; ++k) v[k] = (uint32_t)acc[k];
        }
        const std::vector<uint32_t> vm = v;
        std::vector<uint64_t> a(lex_std.size() + 1, 0);  // reduced v = vec(m) - sum a_j vec(s_j)
        for (size_t r = 0; r < row_vec.size(); ++r) {
            uint64_t t = v[row_piv[r]];
            if (!t) continue;
            uint64_t neg = p - t;
            const auto& rv = row_vec[r];
            for (size_t k = 0; k < D; ++k)
                if (rv[k]) v[k] = (uint32_t)((v[k] + neg * rv[k]) % p);
            const auto& rc = row_comb[r];
            for (size_t j = 0; j < rc.size(); ++j)
                if (rc[j]) a[j] = (a[j] + t * rc[j]) % p;
        }
        size_t piv = D;
        for (size_t k = 0; k < D; ++k)
            if (v[k]) { piv = k; break; }
        if (piv == D) {
            ModPoly g{{m, 1}};
            for (size_t j = lex_std.size(); j-- > 0;)  // decreasing lex: lex_std is increasing
                if (a[j]) g.push_back({lex_std[j], (uint32_t)((p - a[j]) % p)});
            found.push_back(std::move(g));
            new_leads.push_back(m);
            continue;
        }
        if (lex_std.size() >= D) return false;  // cannot happen for a Groebner basis
        uint64_t inv = n_invmod(v[piv], p);
        for (auto& x : v) x = (uint32_t)((uint64_t)x * inv % p);
        std::vector<uint32_t> comb(lex_std.size() + 1, 0);
        for (size_t j = 0; j < lex_std.size(); ++j) comb[j] = (uint32_t)((p - a[j]) % p * inv % p);
        comb[lex_std.size()] = (uint32_t)inv;
        row_vec.push_back(std::move(v));
        row_comb.push_back(std::move(comb));
        row_piv.push_back((uint32_t)piv);
        int idx = (int)lex_std.size();
        lex_std.push_back(m);
        std_vec.push_back(vm);
        for (int i = 0; i < n; ++i) {
            auto e = m;
            ++e[i];
            queue.emplace(std::move(e), Cand{idx, i});
        }
    }
    out.assign(found.rbegin(), found.rend());  // decreasing leading monomial
    return true;
}

}  // namespace wolfsymb::gb::detail
