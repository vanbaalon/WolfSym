// Wick's theorem relative to the Fermi vacuum: see wick.hpp.
#include "manybody/wick.hpp"

#include <algorithm>
#include <functional>
#include <map>

#include "core/deadline.hpp"
#include "core/error.hpp"
#include "core/progress.hpp"

namespace wolfsymb::manybody {

namespace {

using Key = std::vector<uint32_t>;

// The factor in its minimal form under its symmetry group; sign 0 when the factor vanishes (equal to minus itself).
int min_factor(const Problem& P, Factor& f) {
    if (f.tensor >= P.symmetry.size() || P.symmetry[f.tensor].empty()) return 1;
    std::vector<uint32_t> best = f.labels, cur(f.labels.size());
    int best_sign = 1;
    for (const SignedPerm& g : P.symmetry[f.tensor]) {
        if (g.perm.size() != f.labels.size())
            throw UnsupportedDomainError("wick: a symmetry permutation does not match the tensor's rank");
        for (size_t k = 0; k < cur.size(); ++k) cur[k] = f.labels[g.perm[k]];
        if (cur == f.labels && g.sign < 0) return 0;   // the factor equals minus itself
        if (cur < best) { best = cur; best_sign = g.sign; }
    }
    f.labels = best;
    return best_sign;
}

// Canonical relabelling of the summed indices of one term (factors already delta-resolved). Returns sign 0 when the
// term vanishes; otherwise the sign relating the canonical factors to the given ones.
int canonical(const Problem& P, std::vector<Factor>& factors) {
    std::vector<uint32_t> dummies[2];
    for (const Factor& f : factors)
        for (uint32_t l : f.labels) {
            if (l >= P.space.size()) throw UnsupportedDomainError("wick: a label without a space");
            if (P.external[l]) continue;
            auto& d = dummies[(int)P.space[l]];
            if (std::find(d.begin(), d.end(), l) == d.end()) d.push_back(l);
        }
    for (int s = 0; s < 2; ++s)
        if (dummies[s].size() > P.pool[s].size())
            throw UnsupportedDomainError("wick: more summed indices than names in the pool");
    std::vector<uint32_t> po(dummies[0].size()), pv(dummies[1].size());
    for (size_t i = 0; i < po.size(); ++i) po[i] = (uint32_t)i;
    for (size_t i = 0; i < pv.size(); ++i) pv[i] = (uint32_t)i;
    std::vector<Factor> best, cur;
    Key best_key;
    int best_sign = 0;
    bool clash = false, have = false;
    std::map<uint32_t, uint32_t> rename;
    do {
        do {
            rename.clear();
            for (size_t i = 0; i < po.size(); ++i) rename[dummies[0][i]] = P.pool[0][po[i]];
            for (size_t i = 0; i < pv.size(); ++i) rename[dummies[1][i]] = P.pool[1][pv[i]];
            cur = factors;
            int sign = 1;
            for (Factor& f : cur) {
                for (uint32_t& l : f.labels) {
                    auto it = rename.find(l);
                    if (it != rename.end()) l = it->second;
                }
                sign *= min_factor(P, f);
            }
            if (sign == 0) return 0;   // a factor vanishes by its own symmetry
            std::sort(cur.begin(), cur.end());
            Key key;
            for (const Factor& f : cur) {
                key.push_back(f.tensor);
                key.insert(key.end(), f.labels.begin(), f.labels.end());
                key.push_back(UINT32_MAX);
            }
            if (!have || key < best_key) { best_key = std::move(key); best = cur; best_sign = sign; clash = false; have = true; }
            else if (key == best_key && sign != best_sign) clash = true;
        } while (std::next_permutation(pv.begin(), pv.end()));
    } while (std::next_permutation(po.begin(), po.end()));
    if (clash) return 0;
    factors = std::move(best);
    return best_sign;
}

struct Accumulator {
    std::map<std::vector<Factor>, Num> acc;
    void add(const Problem& P, std::vector<Factor> factors, const Num& c) {
        int s = canonical(P, factors);
        if (s == 0) return;
        Num& slot = acc[factors];
        slot = slot + (s > 0 ? c : -c);
    }
    std::vector<Term> result() const {
        std::vector<Term> out;
        for (const auto& [f, c] : acc)
            if (!c.is_zero()) out.push_back({c, f});
        return out;
    }
};

struct FlatOp {
    int group;
    bool dagger;
    uint32_t label;
    Space space;
    bool quasi_annihilator;   // a_a (virtual) or a†_i (occupied): the left operator of a nonzero contraction
};

}  // namespace

std::vector<Term> canonicalize(const Problem& P, const std::vector<Term>& terms) {
    Accumulator acc;
    for (const Term& t : terms) acc.add(P, t.factors, t.coeff);
    return acc.result();
}

std::vector<Term> vacuum_expectation(const Problem& P, const std::vector<Product>& products, Stats* stats) {
    Accumulator acc;
    size_t found = 0;
    progress::begin("wick", "products", products.size());
    struct End { ~End() { progress::end(); } } end_progress;
    for (const Product& pr : products) {
        progress::advance(1);
        progress::partial(acc.acc.size());
        std::vector<FlatOp> ops;
        for (size_t g = 0; g < pr.groups.size(); ++g)
            for (const Op& o : pr.groups[g]) {
                if (o.label >= P.space.size()) throw UnsupportedDomainError("wick: an operator label without a space");
                Space s = P.space[o.label];
                bool qa = (s == Space::Virtual) ? !o.dagger : o.dagger;
                ops.push_back({(int)g, o.dagger, o.label, s, qa});
            }
        size_t n = ops.size();
        if (n % 2) continue;
        size_t ng = pr.groups.size();
        std::vector<char> used(n, 0);
        std::vector<std::pair<uint32_t, uint32_t>> deltas;
        std::vector<int> links(ng * ng, 0);
        std::function<void(int)> rec = [&](int sign) {
            size_t first = 0;
            while (first < n && used[first]) ++first;
            if (first == n) {
                if (pr.hub >= 0)
                    for (int g : pr.need)
                        if (links[(size_t)pr.hub * ng + (size_t)g] == 0) return;
                ++found;
                if ((found & 4095) == 0) check_deadline();
                // resolve the deltas: each pair identifies two labels (one may be external)
                std::map<uint32_t, uint32_t> sub;
                for (auto [x, y] : deltas) {
                    bool ex = P.external[x], ey = P.external[y];
                    if (ex && ey) {
                        if (x != y) throw UnsupportedDomainError("wick: a contraction of two external indices (a δ of externals) is not supported");
                        continue;
                    }
                    if (ey) std::swap(x, y);
                    sub[y] = x;   // y is summed
                }
                std::vector<Factor> fs = pr.factors;
                for (Factor& f : fs)
                    for (uint32_t& l : f.labels) {
                        auto it = sub.find(l);
                        if (it != sub.end()) l = it->second;
                    }
                acc.add(P, std::move(fs), sign > 0 ? pr.coeff : -pr.coeff);
                return;
            }
            const FlatOp& x = ops[first];
            if (!x.quasi_annihilator) return;   // nothing to its left can absorb it
            used[first] = 1;
            int between = 0;
            for (size_t j = first + 1; j < n; ++j) {
                if (used[j]) continue;
                const FlatOp& y = ops[j];
                if (y.group != x.group && !y.quasi_annihilator && y.space == x.space && y.dagger != x.dagger) {
                    used[j] = 1;
                    deltas.push_back({x.label, y.label});
                    int a = std::min(x.group, y.group), b = std::max(x.group, y.group);
                    ++links[(size_t)a * ng + (size_t)b];
                    ++links[(size_t)b * ng + (size_t)a];
                    rec((between % 2) ? -sign : sign);
                    --links[(size_t)a * ng + (size_t)b];
                    --links[(size_t)b * ng + (size_t)a];
                    deltas.pop_back();
                    used[j] = 0;
                }
                ++between;
            }
            used[first] = 0;
        };
        rec(1);
    }
    std::vector<Term> out = acc.result();
    if (stats) { stats->contractions = found; stats->terms = out.size(); }
    return out;
}

}  // namespace wolfsymb::manybody
