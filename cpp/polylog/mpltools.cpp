#include "polylog/mpltools.hpp"

#include <algorithm>
#include <functional>
#include <map>

#include "core/cite.hpp"
#include "core/error.hpp"
#include "expr/ops.hpp"
#include "poly/poly.hpp"
#include "polylog/rules.hpp"

namespace wolfsymb {

namespace {

using IWord = std::vector<int>;

std::map<IWord, long> shuffle_words(const std::vector<IWord>& ws) {
    std::map<IWord, long> lin{{IWord{}, 1}};
    for (auto& b : ws) {
        std::map<IWord, long> next;
        for (auto& [a, m] : lin) {
            IWord cur;
            std::function<void(size_t, size_t)> rec = [&](size_t i, size_t j) {
                if (i == a.size() && j == b.size()) { next[cur] += m; return; }
                if (i < a.size()) { cur.push_back(a[i]); rec(i + 1, j); cur.pop_back(); }
                if (j < b.size()) { cur.push_back(b[j]); rec(i, j + 1); cur.pop_back(); }
            };
            rec(0, 0);
        }
        lin = std::move(next);
    }
    return lin;
}

using Mono = std::vector<IWord>;  // a product of Lyndon words (sorted)
using Poly = std::map<Mono, Num>;

const Poly& decompose(const IWord& w) {
    static auto& memo = *new std::map<IWord, Poly>;
    auto it = memo.find(w);
    if (it != memo.end()) return it->second;
    Poly out;
    if (w.empty()) out[Mono{}] = Num(1);
    else if (is_lyndon(w)) out[Mono{w}] = Num(1);
    else {
        auto f = lyndon_factorization(w);
        auto P = shuffle_words(f);
        Num alpha(P.at(w));
        Mono m = f;
        std::sort(m.begin(), m.end());
        out[m] += Num(1) / alpha;
        for (auto& [u, c] : P) {
            if (u == w || c == 0) continue;
            for (auto& [mm, d] : decompose(u)) out[mm] += Num(-c) / alpha * d;
        }
        for (auto i = out.begin(); i != out.end();) i = i->second.is_zero() ? out.erase(i) : std::next(i);
    }
    return memo.emplace(w, std::move(out)).first->second;
}

bool letters_of(const CallNode& c, std::vector<Expr>& a) {
    if (c.head->is_derivative() || (c.head->special != Special::HPL && c.head->special != Special::MPL)) return false;
    a.assign(c.args.begin() + 1, c.args.end());
    return true;
}

Expr call_with(const CallNode& c, const Expr& z, const std::vector<Expr>& letters, Context* ctx) {
    std::vector<Expr> a{z};
    a.insert(a.end(), letters.begin(), letters.end());
    return call(c.head, a, ctx);
}

}  // namespace

bool is_lyndon(const IWord& w) {
    if (w.empty()) return false;
    for (size_t i = 1; i < w.size(); ++i)
        if (!std::lexicographical_compare(w.begin(), w.end(), w.begin() + (long)i, w.end())) return false;
    return true;
}

std::vector<IWord> lyndon_factorization(const IWord& s) {  // Duval
    std::vector<IWord> out;
    size_t n = s.size(), i = 0;
    while (i < n) {
        size_t j = i + 1, k = i;
        while (j < n && s[k] <= s[j]) {
            k = s[k] < s[j] ? i : k + 1;
            ++j;
        }
        while (i <= k) {
            out.emplace_back(s.begin() + (long)i, s.begin() + (long)(i + j - k));
            i += j - k;
        }
    }
    return out;
}

Expr lyndon_decompose(const Expr& e, const std::vector<Expr>& order) {
    WOLFSYMB_CITE("Radford1979");
    WOLFSYMB_CITE("DuhrDulat2019PolyLogTools");
    Context* ctx = e.ctx();
    return map_bottom_up(e, [&](const Expr& n, std::vector<Expr>& kids) -> Expr {
        Expr r = kids.empty() ? n : rebuild(n, kids);
        if (r.kind() != Kind::Call) return r;
        auto& c = as<CallNode>(r);
        std::vector<Expr> a;
        if (!letters_of(c, a) || a.size() < 2) return r;
        // ranks of the letters
        std::vector<Expr> alphabet = order;
        if (alphabet.empty() && c.head->special == Special::HPL)
            alphabet = {integer(ctx, 0), integer(ctx, 1), integer(ctx, -1)};
        for (auto& l : a)
            if (std::find(alphabet.begin(), alphabet.end(), l) == alphabet.end()) alphabet.push_back(l);
        IWord w;
        for (auto& l : a) w.push_back((int)(std::find(alphabet.begin(), alphabet.end(), l) - alphabet.begin()));
        if (is_lyndon(w)) return r;
        std::vector<Expr> parts;
        for (auto& [m, coef] : decompose(w)) {
            std::vector<Expr> fs{number(ctx, coef)};
            for (auto& u : m) {
                std::vector<Expr> lu;
                for (int k : u) lu.push_back(alphabet[k]);
                fs.push_back(call_with(c, c.args[0], lu, ctx));
            }
            parts.push_back(mul(ctx, fs));
        }
        return add(ctx, parts);
    });
}

Expr extract_zeros(const Expr& e) {
    WOLFSYMB_CITE("DuhrDulat2019PolyLogTools");
    Context* ctx = e.ctx();
    std::function<Expr(const CallNode&, const std::vector<Expr>&)> ex = [&](const CallNode& c, const std::vector<Expr>& a) -> Expr {
        size_t k = 0;
        while (k < a.size() && is_zero(a[a.size() - 1 - k])) ++k;
        if (k == 0 || k == a.size()) return call_with(c, c.args[0], a, ctx);
        // G(w', 0) with w = w' 0: G(0) G(w') = sum over insertions of 0 into w'; w appears k times
        std::vector<Expr> wp(a.begin(), a.end() - 1);
        Expr lg = call(ctx->builtin(Builtin::Log), {c.args[0]}, ctx);
        std::vector<Expr> parts{mul(lg, ex(c, wp))};
        for (size_t pos = 0; pos <= wp.size(); ++pos) {
            std::vector<Expr> y = wp;
            y.insert(y.begin() + (long)pos, ctx->zero());
            if (y == a) continue;
            parts.push_back(neg(ex(c, y)));
        }
        return div(add(ctx, parts), integer(ctx, (long)k));
    };
    return expand(map_bottom_up(e, [&](const Expr& n, std::vector<Expr>& kids) -> Expr {
        Expr r = kids.empty() ? n : rebuild(n, kids);
        if (r.kind() != Kind::Call) return r;
        auto& c = as<CallNode>(r);
        std::vector<Expr> a;
        if (!letters_of(c, a)) return r;
        return ex(c, a);
    }));
}

Expr to_classical_polylogs(const Expr& e) {
    WOLFSYMB_CITE("DuhrDulat2019PolyLogTools");
    Context* ctx = e.ctx();
    return map_bottom_up(e, [&](const Expr& n, std::vector<Expr>& kids) -> Expr {
        Expr r = kids.empty() ? n : rebuild(n, kids);
        if (r.kind() != Kind::Call) return r;
        auto& c = as<CallNode>(r);
        std::vector<Expr> a;
        if (!letters_of(c, a) || a.empty()) return r;
        const Expr& z = c.args[0];
        bool h = c.head->special == Special::HPL;
        long sign = 1;
        if (h)
            for (auto& l : a)
                if (is_one(l)) sign = -sign;
        size_t m = a.size();
        const Expr& last = a.back();
        if (is_zero(last)) return r;
        bool same = std::all_of(a.begin(), a.end(), [&](const Expr& l) { return l == last; });
        bool zeros = std::all_of(a.begin(), a.end() - 1, [](const Expr& l) { return is_zero(l); });
        Expr out;
        if (same) {  // G(a^n; z) = log(1 - z/a)^n/n!
            Num f(1);
            for (size_t i = 2; i <= m; ++i) f *= Num((long)i);
            out = mul(number(ctx, Num(1) / f), pow_si(call(ctx->builtin(Builtin::Log), {sub(ctx->one(), div(z, last))}, ctx), (long)m));
        } else if (zeros) {  // G(0^(m-1), a; z) = -Li_m(z/a)
            out = neg(call(ctx->builtin(Builtin::PolyLog), {integer(ctx, (long)m), div(z, last)}, ctx));
        } else {
            return r;
        }
        return sign == 1 ? out : neg(out);
    });
}

}  // namespace wolfsymb
