#include "tensor/canon.hpp"

#include <algorithm>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <unordered_map>

namespace wolfsymb::tensor {

namespace {

// immortal: threads that released the GIL may still canonicalize while exit() runs the static destructors
std::mutex& groups_mutex = *new std::mutex;
std::vector<std::shared_ptr<const Group>>& groups = *new std::vector<std::shared_ptr<const Group>>;

struct State {
    std::vector<char> used;
    std::vector<int> dn;    // dummy number per label, -1 when not yet placed
    std::vector<char> fl;   // variance flip per placed dummy
    int ndum = 0;
    int sign = 1;
    std::vector<std::pair<int, int>> placed;  // (factor, group element)
};

struct StateHash {
    size_t operator()(const State* s) const {
        size_t h = 1469598103934665603ull;
        auto mix = [&](long v) { h = (h ^ static_cast<size_t>(v)) * 1099511628211ull; };
        for (char c : s->used) mix(c);
        for (int v : s->dn) mix(v);
        for (char c : s->fl) mix(c);
        return h;
    }
};

struct StateEq {
    bool operator()(const State* a, const State* b) const {
        return a->used == b->used && a->dn == b->dn && a->fl == b->fl;
    }
};

}  // namespace

int register_group(Group g) {
    std::lock_guard<std::mutex> lock(groups_mutex);
    groups.push_back(std::make_shared<const Group>(std::move(g)));
    return static_cast<int>(groups.size()) - 1;
}

TermResult canonical_term(const TermInput& in) {
    const size_t n = in.head.size();
    if (n == 0) return {1, {}};
    std::vector<std::shared_ptr<const Group>> gs(n);
    {
        std::lock_guard<std::mutex> lock(groups_mutex);
        for (size_t k = 0; k < n; ++k) gs[k] = groups.at(in.group[k]);
    }
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return in.head[a] < in.head[b]; });
    const size_t nl = in.rank.size();
    std::vector<int> count(nl, 0);
    for (const auto& ls : in.label)
        for (int l : ls) ++count[l];

    // The key segment of factor k under group element g placed after state st: per slot
    // (dummy?, number or label rank, space, lower?). Returns false as soon as it exceeds best.
    std::vector<std::pair<int, char>> fresh;  // (label, flip) of dummies first placed here
    auto segment = [&](const State& st, size_t k, const std::vector<int>& perm, std::vector<int>& seg,
                       const std::vector<int>* best, bool& smaller) {
        seg.clear();
        fresh.clear();
        smaller = best == nullptr;
        const auto& lab = in.label[k];
        const auto& up = in.up[k];
        const auto& sp = in.space[k];
        for (size_t i = 0; i < lab.size(); ++i) {
            const int x = lab[perm[i]];
            const bool xup = up[perm[i]];
            int key[4];
            if (count[x] == 2) {
                int num = st.dn[x];
                char f = num >= 0 ? st.fl[x] : 0;
                for (size_t q = 0; num < 0 && q < fresh.size(); ++q)
                    if (fresh[q].first == x) {
                        num = st.ndum + static_cast<int>(q);
                        f = fresh[q].second;
                    }
                if (num < 0) {
                    num = st.ndum + static_cast<int>(fresh.size());
                    f = !xup && in.flip[x];
                    fresh.push_back({x, f});
                }
                key[0] = 1; key[1] = num; key[2] = sp[perm[i]]; key[3] = xup == static_cast<bool>(f);
            } else {
                key[0] = 0; key[1] = in.rank[x]; key[2] = sp[perm[i]]; key[3] = !xup;
            }
            for (int j = 0; j < 4; ++j) {
                if (!smaller) {
                    const int b = (*best)[seg.size()];
                    if (key[j] > b) return false;
                    if (key[j] < b) smaller = true;
                }
                seg.push_back(key[j]);
            }
        }
        return true;
    };

    std::vector<State> states(1);
    states[0].used.assign(n, 0);
    states[0].dn.assign(nl, -1);
    states[0].fl.assign(nl, 0);
    std::vector<int> best, seg;
    std::vector<std::array<int, 3>> cands;  // (state, factor, group element) with the least key
    for (size_t pos = 0; pos < n; ++pos) {
        const int h = in.head[order[pos]];
        bool have = false;
        cands.clear();
        for (size_t si = 0; si < states.size(); ++si) {
            const State& st = states[si];
            for (size_t k = 0; k < n; ++k) {
                if (st.used[k] || in.head[k] != h) continue;
                const Group& G = *gs[k];
                for (size_t g = 0; g < G.size(); ++g) {
                    if (G[g].second == 0) continue;
                    bool smaller;
                    if (!segment(st, k, G[g].first, seg, have ? &best : nullptr, smaller)) continue;
                    if (smaller) {
                        best.swap(seg);
                        have = true;
                        cands.clear();
                    }
                    cands.push_back({static_cast<int>(si), static_cast<int>(k), static_cast<int>(g)});
                }
            }
        }
        // Ties with the same key but different numberings stay; identical states merge.
        std::vector<State> next;
        next.reserve(cands.size());
        std::unordered_map<const State*, size_t, StateHash, StateEq> seen;
        for (const auto& [si, k, g] : cands) {
            const State& st = states[si];
            const auto& [perm, s] = (*gs[k])[g];
            bool smaller;
            segment(st, k, perm, seg, nullptr, smaller);
            State ns = st;
            ns.used[k] = 1;
            for (size_t q = 0; q < fresh.size(); ++q) {
                ns.dn[fresh[q].first] = st.ndum + static_cast<int>(q);
                ns.fl[fresh[q].first] = fresh[q].second;
            }
            ns.ndum = st.ndum + static_cast<int>(fresh.size());
            ns.sign = st.sign * s;
            ns.placed.push_back({k, g});
            next.push_back(std::move(ns));
            auto [it, inserted] = seen.emplace(&next.back(), next.size() - 1);
            if (!inserted) {
                if (next[it->second].sign != next.back().sign && !in.anonymous) return {0, {}};
                next.pop_back();
            }
        }
        states.swap(next);
    }
    if (!in.anonymous)
        for (const State& st : states)
            if (st.sign != states[0].sign) return {0, {}};
    const State& st = states[0];
    TermResult out{st.sign, {}};
    for (const auto& [k, g] : st.placed) {
        const auto& perm = (*gs[k])[g].first;
        Placed p{k, perm, {}};
        for (size_t i = 0; i < perm.size(); ++i) {
            const int x = in.label[k][perm[i]];
            const bool xup = in.up[k][perm[i]];
            if (count[x] == 2)
                p.slot.push_back({1, st.dn[x], xup != static_cast<bool>(st.fl[x])});
            else
                p.slot.push_back({0, x, xup});
        }
        out.placed.push_back(std::move(p));
    }
    return out;
}

std::vector<std::pair<long, TermResult>> antisymmetrize(const TermInput& in,
                                                        const std::vector<std::pair<int, int>>& pos,
                                                        const std::vector<std::pair<int, int>>& pairs) {
    const int m = static_cast<int>(pos.size());
    std::vector<int> labels(m), perm(m);
    for (int i = 0; i < m; ++i) labels[i] = in.label[pos[i].first][pos[i].second];
    std::iota(perm.begin(), perm.end(), 0);
    std::map<std::vector<int>, std::pair<long, TermResult>> acc;
    TermInput t = in;
    std::vector<int> code;
    do {
        bool rep = true;
        for (auto [p, q] : pairs)
            if (perm[p] > perm[q]) rep = false;
        if (!rep) continue;
        int sign = 1;
        for (int i = 0; i < m; ++i)
            for (int j = i + 1; j < m; ++j)
                if (perm[i] > perm[j]) sign = -sign;
        for (int i = 0; i < m; ++i) t.label[pos[i].first][pos[i].second] = labels[perm[i]];
        TermResult r = canonical_term(t);
        if (r.sign == 0) continue;
        code.clear();
        for (const Placed& pl : r.placed) {
            code.push_back(in.head[pl.factor]);
            for (size_t i = 0; i < pl.slot.size(); ++i) {
                code.insert(code.end(), pl.slot[i].begin(), pl.slot[i].end());
                code.push_back(in.space[pl.factor][pl.perm[i]]);
            }
        }
        auto [it, inserted] = acc.try_emplace(code, 0L, TermResult{1, {}});
        if (inserted) it->second.second.placed = std::move(r.placed);
        it->second.first += sign * r.sign;
    } while (std::next_permutation(perm.begin(), perm.end()));
    std::vector<std::pair<long, TermResult>> out;
    for (auto& [code, entry] : acc)
        if (entry.first != 0) out.push_back(std::move(entry));
    return out;
}

}  // namespace wolfsymb::tensor
