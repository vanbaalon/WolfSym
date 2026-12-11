// Traces of Dirac matrices: see trace.hpp.
#include "dirac/trace.hpp"

#include <algorithm>
#include <functional>
#include <map>
#include <unordered_map>

#include "core/deadline.hpp"
#include "core/error.hpp"
#include "core/progress.hpp"

namespace wolfsymb::dirac {

namespace {

thread_local size_t t_matchings = 0;

// A contracted factor: two endpoint labels (indices or momenta), ordered.
struct Key {
    std::vector<uint64_t> factors;   // sorted (endpoint a id << 32 | endpoint b id), a <= b
    int dpow = 0;
    bool operator<(const Key& o) const { return dpow != o.dpow ? dpow < o.dpow : factors < o.factors; }
};

}  // namespace

size_t last_matchings() { return t_matchings; }

Expr gamma_trace(Context* ctx, const std::vector<Slot>& slots, const Expr& D, const Num& trace_norm) {
    size_t n = slots.size();
    t_matchings = 0;
    if (n % 2) return ctx->zero();
    if (n > 20) throw UnsupportedDomainError("gamma_trace: more than 20 γ matrices (over 654 million matchings)");
    if (n == 0) return number(ctx, trace_norm);
    // endpoint labels: distinct (label, momentum) -> id
    std::vector<std::pair<Expr, bool>> labels;
    auto label_id = [&](const Slot& s) -> uint32_t {
        for (size_t i = 0; i < labels.size(); ++i)
            if (labels[i].first == s.label && labels[i].second == s.momentum) return (uint32_t)i;
        labels.push_back({s.label, s.momentum});
        return (uint32_t)(labels.size() - 1);
    };
    std::vector<uint32_t> lid(n);
    for (size_t i = 0; i < n; ++i) lid[i] = label_id(slots[i]);
    // repeat links: an index occurring in exactly two slots is summed; three or more is an error
    std::vector<int> partner(n, -1);
    for (size_t i = 0; i < n; ++i) {
        if (slots[i].momentum) continue;
        for (size_t j = i + 1; j < n; ++j) {
            if (slots[j].momentum || lid[j] != lid[i]) continue;
            if (partner[i] >= 0 || partner[j] >= 0)
                throw UnsupportedDomainError("gamma_trace: an index occurs more than twice");
            partner[i] = (int)j;
            partner[j] = (int)i;
        }
    }
    std::map<Key, long long> acc;
    {
        uint64_t total = 1;   // (n − 1)!! matchings
        for (size_t k = n - 1; k > 1; k -= 2) total *= k;
        progress::begin("gamma_trace", "matchings", total);
    }
    struct End { ~End() { progress::end(); } } end_progress;
    std::vector<int> match(n, -1);
    std::vector<int> stack;   // the slots in the order they were paired
    // recursive enumeration of perfect matchings with the sign of the anticommutation expansion
    std::vector<char> used(n, 0);
    std::vector<char> seen(n, 0);
    auto contract = [&](int sign) {
        ++t_matchings;
        if ((t_matchings & 4095) == 0) {
            check_deadline();
            progress::advance(4096);
            progress::partial(acc.size());
        }
        Key k;
        std::fill(seen.begin(), seen.end(), 0);
        for (size_t s = 0; s < n; ++s) {
            if (seen[s]) continue;
            // walk from an endpoint (a slot without a repeat link) if this component has one
            size_t start = s;
            if (partner[s] >= 0) {
                // find an endpoint of this component, or detect a cycle
                size_t cur = s;
                bool cycle = false;
                // move along: cur -> match -> partner -> match ...
                size_t steps = 0;
                while (true) {
                    size_t m = (size_t)match[cur];
                    if (partner[m] < 0) { start = m; break; }
                    cur = (size_t)partner[m];
                    if (cur == s) { cycle = true; break; }
                    if (++steps > n) { cycle = true; break; }
                }
                if (cycle) {
                    size_t c = s;
                    do {
                        seen[c] = 1;
                        seen[(size_t)match[c]] = 1;
                        c = (size_t)partner[(size_t)match[c]];
                    } while (c != s && !seen[c]);
                    k.dpow += 1;
                    continue;
                }
            }
            // a path from endpoint `start`: follow match, then partner, until an endpoint
            size_t cur = start;
            seen[cur] = 1;
            while (true) {
                size_t m = (size_t)match[cur];
                seen[m] = 1;
                if (partner[m] < 0) {
                    uint32_t a = lid[start], b = lid[m];
                    if (a > b) std::swap(a, b);
                    k.factors.push_back(((uint64_t)a << 32) | b);
                    break;
                }
                cur = (size_t)partner[m];
                seen[cur] = 1;
            }
        }
        std::sort(k.factors.begin(), k.factors.end());
        acc[k] += sign;
    };
    // enumerate: pair the first unused slot with each later unused one; sign (−1)^(number of unused slots between)
    std::function<void(int)> rec = [&](int sign) {
        size_t first = 0;
        while (first < n && used[first]) ++first;
        if (first == n) { contract(sign); return; }
        used[first] = 1;
        int between = 0;
        for (size_t j = first + 1; j < n; ++j) {
            if (used[j]) continue;
            used[j] = 1;
            match[first] = (int)j;
            match[j] = (int)first;
            rec((between % 2) ? -sign : sign);
            used[j] = 0;
            ++between;
        }
        used[first] = 0;
    };
    rec(1);
    // the result: tr(1) Σ coefficient D^dpow Π pair(a, b)
    const Head* pair_head = ctx->function("Pair", 2);
    std::vector<Expr> terms;
    auto pair_expr = [&](uint32_t a, uint32_t b) -> Expr {
        Expr x = labels[a].first, y = labels[b].first;
        if (compare(y, x) < 0) std::swap(x, y);
        return call(pair_head, {x, y}, ctx);
    };
    for (auto& [k, c] : acc) {
        if (c == 0) continue;
        std::vector<Expr> fs{number(ctx, trace_norm * Num((long)c))};
        if (k.dpow) fs.push_back(pow(D, number(ctx, Num((long)k.dpow))));
        for (uint64_t f : k.factors) {
            uint32_t a = (uint32_t)(f >> 32), b = (uint32_t)(f & 0xFFFFFFFFu);
            fs.push_back(pair_expr(a, b));
        }
        terms.push_back(mul(ctx, fs));
    }
    return terms.empty() ? ctx->zero() : add(ctx, terms);
}

}  // namespace wolfsymb::dirac
