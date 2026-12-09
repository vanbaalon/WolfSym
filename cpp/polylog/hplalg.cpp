#include "polylog/hplalg.hpp"

#include <algorithm>
#include <functional>
#include <map>
#include <mutex>

#include "core/deadline.hpp"
#include "core/error.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "mzv/reduce.hpp"
#include "poly/poly.hpp"

namespace wolfsymb {

namespace {

using Word = std::vector<int>;

const Head* hpl_head(Context* ctx) { return ctx->function("hpl", -1); }

Expr H(Context* ctx, const Expr& x, const Word& w) {
    if (w.empty()) return ctx->one();
    std::vector<Expr> a{x};
    for (int l : w) a.push_back(integer(ctx, l));
    return call(hpl_head(ctx), a, ctx);
}

void check_letters(const Word& w, bool allow_minus) {
    for (int l : w)
        if (l != 0 && l != 1 && !(allow_minus && l == -1))
            throw UnsupportedDomainError(std::string("hpl: letters must be ") + (allow_minus ? "-1, 0, 1" : "0, 1") +
                                         " (a-notation)");
}

std::map<Word, long> shuffle(const Word& a, const Word& b) {
    std::map<Word, long> out;
    Word cur;
    std::function<void(size_t, size_t)> rec = [&](size_t i, size_t j) {
        if (i == a.size() && j == b.size()) { out[cur] += 1; return; }
        if (i < a.size()) { cur.push_back(a[i]); rec(i + 1, j); cur.pop_back(); }
        if (j < b.size()) { cur.push_back(b[j]); rec(i, j + 1); cur.pop_back(); }
    };
    rec(0, 0);
    return out;
}

long factorial_si(size_t k) {
    long f = 1;
    for (size_t i = 2; i <= k; ++i) f *= (long)i;
    return f;
}

std::mutex& alg_mu() {
    static std::mutex& m = *new std::mutex;
    return m;
}

// H(w; 1), shuffle-regularised with H(0; 1) = 0 and H(1; 1) = h1 (0 by default; -log 2 for the tangential base
// point of y = (1 - x)/(1 + x) at x = 0, where 1 - y ~ 2 x).
Expr at_one(Context* ctx, const Word& w, std::map<Word, Expr>& memo, const Expr& h1 = Expr()) {
    auto it = memo.find(w);
    if (it != memo.end()) return it->second;
    Expr out;
    size_t n = w.size();
    if (n == 0) out = ctx->one();
    else if (w.back() == 0) {
        size_t k = 0;
        while (k < n && w[n - 1 - k] == 0) ++k;
        if (k == n) out = ctx->zero();
        else {
            Word rest(w.begin(), w.end() - 1);
            std::vector<Expr> parts;
            for (auto& [y, m] : shuffle(Word{0}, rest))
                if (y != w) parts.push_back(mul(integer(ctx, -m), at_one(ctx, y, memo, h1)));
            out = div(add(ctx, parts), integer(ctx, (long)k));
        }
    } else if (w.front() == 1) {
        size_t k = 0;
        while (k < n && w[k] == 1) ++k;
        if (k == n) out = !h1 || is_zero(h1) ? ctx->zero() : div(pow_si(h1, (long)k), integer(ctx, factorial_si(k)));
        else {
            Word rest(w.begin() + 1, w.end());
            std::vector<Expr> parts;
            if (h1 && !is_zero(h1)) parts.push_back(mul(h1, at_one(ctx, rest, memo, h1)));
            for (auto& [y, m] : shuffle(Word{1}, rest))
                if (y != w) parts.push_back(mul(integer(ctx, -m), at_one(ctx, y, memo, h1)));
            out = div(add(ctx, parts), integer(ctx, (long)k));
        }
    } else {
        bool plain = std::all_of(w.begin(), w.end(), [](int l) { return l == 0 || l == 1; });
        if (plain) {  // 0^(m1-1) 1 0^(m2-1) 1 ... -> zeta(m1, m2, ...)
            std::vector<Expr> idx;
            long run = 0;
            for (int l : w) {
                ++run;
                if (l == 1) { idx.push_back(integer(ctx, run)); run = 0; }
            }
            out = idx.size() == 1 ? call(ctx->builtin(Builtin::Zeta), idx, ctx) : call(ctx->function("mzv", -1), idx, ctx);
        } else {
            out = H(ctx, ctx->one(), w);  // the L0 rules give Euler sums
        }
    }
    out = expand(out);
    memo.emplace(w, out);
    return out;
}

using Lin = std::map<Word, Expr>;  // Σ c_w H(w; x) (the empty word: a constant)

void lin_add(Lin& a, const Word& w, const Expr& c) {
    auto it = a.find(w);
    if (it == a.end()) a.emplace(w, c);
    else it->second = add(it->second, c);
}

// ∫_0^x f_b(t) F(t) dt for F = Σ c_w H(w; t): Σ c_w H(b w; x)
Lin integrate(const Lin& F, int b, const Expr& sign) {
    Lin out;
    for (auto& [w, c] : F) {
        Word w2{b};
        w2.insert(w2.end(), w.begin(), w.end());
        lin_add(out, w2, mul(sign, c));
    }
    return out;
}

}  // namespace

Expr hpl_at_one(const std::vector<int>& word) {
    check_letters(word, true);
    Context* ctx = Context::default_context();
    std::lock_guard<std::mutex> lock(alg_mu());
    static auto& memo = *new std::map<Word, Expr>;
    return zeta_reduce(at_one(ctx, word, memo));
}

namespace {

// A factor of a product as an HPL: hpl(x, w) itself, or a weight-1 one that the head evaluates on construction
// (log x = H(0; x), log(1 - y) = -H(1; y), log(1 + y) = H(-1; y)).
struct HFactor {
    Expr arg;
    Word w;
    long sign = 1;
    bool genuine = false;
};

bool as_hfactor(const Expr& f, HFactor& out) {
    if (f.kind() != Kind::Call) return false;
    auto& c = as<CallNode>(f);
    if (c.head->special == Special::HPL) {
        Word w;
        for (size_t i = 1; i < c.args.size(); ++i) {
            if (!is_integer_number(c.args[i]) || !num_of(c.args[i]).fits_si()) return false;
            long l = num_of(c.args[i]).get_si();
            if (l < -1 || l > 1) return false;  // m-notation: left alone
            w.push_back((int)l);
        }
        out = {c.args[0], w, 1, true};
        return true;
    }
    if (c.head->builtin != Builtin::Log || c.args.size() != 1) return false;
    const Expr& u = c.args[0];
    if (u.kind() == Kind::Add) {
        auto& a = as<AddNode>(u);
        if (a.constant == Num(1) && a.terms.size() == 1 && (a.coeffs[0] == Num(1) || a.coeffs[0] == Num(-1))) {
            bool minus = a.coeffs[0] == Num(-1);
            out = {a.terms[0], Word{minus ? 1 : -1}, minus ? -1 : 1, false};
            return true;
        }
    }
    out = {u, Word{0}, 1, false};
    return true;
}

}  // namespace

Expr hpl_shuffle_expand(const Expr& e) {
    Context* ctx = e.ctx();
    return map_bottom_up(e, [&](const Expr& n, std::vector<Expr>& kids) -> Expr {
        Expr r = kids.empty() ? n : rebuild(n, kids);
        if (r.kind() != Kind::Mul && r.kind() != Kind::Pow) return r;
        std::vector<Expr> factors = r.kind() == Kind::Mul ? as<MulNode>(r).factors : std::vector<Expr>{r};
        Num coeff = r.kind() == Kind::Mul ? as<MulNode>(r).coeff : Num(1);
        struct Item { Expr factor; HFactor h; long pw; };
        std::vector<Item> items;
        std::vector<Expr> rest;
        for (auto& f : factors) {
            Expr base = f;
            long pw = 1;
            if (f.kind() == Kind::Pow && is_integer_number(as<PowNode>(f).exp) && num_of(as<PowNode>(f).exp).fits_si() &&
                num_of(as<PowNode>(f).exp).get_si() > 0) {
                base = as<PowNode>(f).base;
                pw = num_of(as<PowNode>(f).exp).get_si();
            }
            HFactor h;
            if (as_hfactor(base, h)) items.push_back({f, h, pw});
            else rest.push_back(f);
        }
        // groups by argument; a group is shuffled when it has a genuine hpl factor or two factors in all
        std::vector<std::pair<Expr, std::vector<const Item*>>> groups;
        for (auto& it : items) {
            size_t g = 0;
            while (g < groups.size() && !(groups[g].first == it.h.arg)) ++g;
            if (g == groups.size()) groups.push_back({it.h.arg, {}});
            groups[g].second.push_back(&it);
        }
        bool any = false;
        std::vector<Expr> parts{number(ctx, coeff)};
        for (auto& x : rest) parts.push_back(x);
        for (auto& [arg, its] : groups) {
            long count = 0;
            bool genuine = false;
            for (auto* it : its) { count += it->pw; genuine = genuine || it->h.genuine; }
            if (!genuine || count < 2) {
                for (auto* it : its) parts.push_back(it->factor);
                continue;
            }
            any = true;
            std::map<Word, long> lin{{Word{}, 1}};
            long sign = 1;
            for (auto* it : its)
                for (long k = 0; k < it->pw; ++k) {
                    sign *= it->h.sign;
                    std::map<Word, long> next;
                    for (auto& [u, m] : lin)
                        for (auto& [v2, m2] : shuffle(u, it->h.w)) next[v2] += m * m2;
                    lin = std::move(next);
                }
            std::vector<Expr> sum;
            for (auto& [w, m] : lin) sum.push_back(mul(integer(ctx, sign * m), H(ctx, arg, w)));
            parts.push_back(add(ctx, sum));
        }
        if (!any) return r;
        return expand(mul(ctx, parts));
    });
}


Expr hpl_transform(const std::vector<int>& word, const Expr& x, const std::string& kind) {
    Context* ctx = x.ctx();
    if (kind == "-x") {
        check_letters(word, true);
        long nz = 0;
        Word w;
        for (int l : word) { if (l) ++nz; w.push_back(-l); }
        Expr h = H(ctx, x, w);
        return nz % 2 ? neg(h) : h;
    }
    // pulled-back kernels (letter -> [(letter, sign)])
    std::map<int, std::vector<std::pair<int, long>>> pull;
    if (kind == "1-x") {
        check_letters(word, false);
        pull[0] = {{1, -1}};
        pull[1] = {{0, -1}};
    } else if (kind == "(1-x)/(1+x)") {
        check_letters(word, true);
        pull[0] = {{1, -1}, {-1, -1}};
        pull[1] = {{-1, 1}, {0, -1}};
        pull[-1] = {{-1, -1}};
    } else {
        throw UnsupportedDomainError("hpl_transform: kind must be \"1-x\", \"-x\" or \"(1-x)/(1+x)\" (x -> 1/x needs a branch "
                                     "prescription and is not provided)");
    }
    std::lock_guard<std::mutex> lock(alg_mu());
    static auto& one_memo = *new std::map<Word, Expr>;
    static auto& two_memo = *new std::map<Word, Expr>;
    bool moebius = kind != "1-x";
    Expr h1 = moebius ? neg(call(ctx->builtin(Builtin::Log), {integer(ctx, 2)}, ctx)) : Expr();
    // T(a w) = Σ_b s_b ∫_0^x f_b T(w) + H(a w; 1)   (f(0) = 1)
    std::map<Word, Lin> memo;
    std::function<Lin(const Word&)> T = [&](const Word& w) -> Lin {
        auto it = memo.find(w);
        if (it != memo.end()) return it->second;
        Lin out;
        if (w.empty()) out[Word{}] = ctx->one();
        else {
            check_deadline();
            Word rest(w.begin() + 1, w.end());
            Lin inner = T(rest);
            for (auto& [b, sgn] : pull.at(w[0]))
                for (auto& [v, c] : integrate(inner, b, integer(ctx, sgn))) lin_add(out, v, c);
            lin_add(out, Word{}, at_one(ctx, w, moebius ? two_memo : one_memo, h1));
        }
        memo.emplace(w, out);
        return out;
    };
    std::vector<Expr> parts;
    for (auto& [v, c] : T(word)) parts.push_back(mul(zeta_reduce(expand(c)), H(ctx, x, v)));
    return expand(add(ctx, parts));
}

Expr hpl_series(const std::vector<int>& word, const Expr& x, int order) {
    check_letters(word, true);
    Context* ctx = x.ctx();
    if (order < 0) throw UnsupportedDomainError("hpl_series: the order must be >= 0");
    // terms c x^k log^j x, (k, j) -> c
    using Ser = std::map<std::pair<int, int>, Num>;
    std::function<Ser(size_t)> S = [&](size_t i) -> Ser {
        if (i == word.size()) return Ser{{{0, 0}, Num(1)}};
        Ser inner = S(i + 1), out;
        int a = word[i];
        auto integrate_power = [&](int m, int j, const Num& c) {  // ∫_0^x t^(m-1) log^j t dt, m >= 1
            Num fact(1), mpow(m);
            for (int r = 0; r <= j; ++r) {
                // Σ_r (-1)^r j!/(j-r)! x^m log^(j-r) / m^(r+1)
                Num term = c * fact / mpow;
                if (r % 2) term = -term;
                out[{m, j - r}] += term;
                fact = fact * Num(j - r);
                mpow = mpow * Num(m);
            }
        };
        for (auto& [kj, c] : inner) {
            auto [k, j] = kj;
            if (c.is_zero()) continue;
            if (a == 0) {
                if (k == 0) out[{0, j + 1}] += c / Num(j + 1);
                else integrate_power(k, j, c);
            } else {
                // f_1 = Σ t^n, f_-1 = Σ (-t)^n
                for (int n = 0; k + n + 1 <= order; ++n) {
                    Num cn = (a == -1 && n % 2) ? -c : c;
                    integrate_power(k + n + 1, j, cn);
                }
            }
        }
        for (auto it = out.begin(); it != out.end();) it = (it->second.is_zero() || it->first.first > order) ? out.erase(it) : std::next(it);
        return out;
    };
    std::vector<Expr> parts;
    Expr lg = call(ctx->builtin(Builtin::Log), {x}, ctx);
    for (auto& [kj, c] : S(0)) parts.push_back(mul(ctx, {number(ctx, c), pow_si(x, kj.first), pow_si(lg, kj.second)}));
    return add(ctx, parts);
}

// ---------------------------------------------------------------- single-valued HPLs

namespace {

using NSer = std::map<Word, Expr>;  // noncommutative series in x0 (letter 0), x1 (letter 1)

NSer nmul(Context* ctx, const NSer& a, const NSer& b, size_t N) {
    NSer out;
    for (auto& [u, cu] : a)
        for (auto& [v, cv] : b) {
            if (u.size() + v.size() > N) continue;
            Word w = u;
            w.insert(w.end(), v.begin(), v.end());
            auto it = out.find(w);
            Expr c = mul(cu, cv);
            if (it == out.end()) out.emplace(w, c);
            else it->second = add(it->second, c);
        }
    for (auto it = out.begin(); it != out.end();) {
        it->second = expand(it->second);
        it = is_zero(it->second) ? out.erase(it) : std::next(it);
    }
    (void)ctx;
    return out;
}

// letters x0 -> x0, x1 -> y1 in a series
NSer subst(Context* ctx, const NSer& s, const NSer& y1, size_t N) {
    NSer out;
    std::map<size_t, NSer> pw;
    for (auto& [w, c] : s) {
        NSer t{{Word{}, c}};
        for (int l : w) {
            NSer f = l == 0 ? NSer{{Word{0}, ctx->one()}} : y1;
            t = nmul(ctx, t, f, N);
            if (t.empty()) break;
        }
        for (auto& [v, cv] : t) {
            auto it = out.find(v);
            if (it == out.end()) out.emplace(v, cv);
            else it->second = expand(add(it->second, cv));
        }
    }
    for (auto it = out.begin(); it != out.end();) it = is_zero(it->second) ? out.erase(it) : std::next(it);
    return out;
}

NSer reversed(const NSer& s) {
    NSer out;
    for (auto& [w, c] : s) out.emplace(Word(w.rbegin(), w.rend()), c);
    return out;
}

// inverse of a series with constant term 1: Σ_k (1 - S)^k
NSer ninverse(Context* ctx, const NSer& s, size_t N) {
    NSer one{{Word{}, ctx->one()}}, d;  // d = 1 - S
    for (auto& [w, c] : s)
        if (!w.empty()) d.emplace(w, neg(c));
    NSer out = one, p = one;
    for (size_t k = 1; k <= N; ++k) {
        p = nmul(ctx, p, d, N);
        if (p.empty()) break;
        for (auto& [w, c] : p) {
            auto it = out.find(w);
            if (it == out.end()) out.emplace(w, c);
            else it->second = expand(add(it->second, c));
        }
    }
    return out;
}

void all_words(size_t N, std::vector<Word>& out) {
    out.push_back({});
    for (size_t k = 1; k <= N; ++k) {
        size_t start = out.size();
        (void)start;
        std::vector<Word> layer;
        for (auto& w : out)
            if (w.size() == k - 1)
                for (int l : {0, 1}) {
                    Word v = w;
                    v.push_back(l);
                    layer.push_back(v);
                }
        out.insert(out.end(), layer.begin(), layer.end());
    }
}

}  // namespace

Expr svhpl(const std::vector<int>& word, const Expr& z) {
    check_letters(word, false);
    Context* ctx = z.ctx();
    size_t N = word.size();
    if (N == 0) return ctx->one();
    std::lock_guard<std::mutex> lock(alg_mu());
    static auto& one_memo = *new std::map<Word, Expr>;
    static auto& y1_memo = *new std::map<size_t, NSer>;
    std::vector<Word> words;
    all_words(N, words);
    // y1 for this weight (cached per weight)
    auto yit = y1_memo.find(N);
    if (yit == y1_memo.end()) {
        NSer Z;
        for (auto& w : words) {
            Expr c = zeta_reduce(at_one(ctx, w, one_memo));
            if (!is_zero(c)) Z.emplace(w, c);
        }
        NSer Zi = ninverse(ctx, Z, N);
        NSer x1{{Word{1}, ctx->one()}};
        NSer rhs = nmul(ctx, nmul(ctx, Zi, x1, N), Z, N);  // Z^-1 x1 Z
        NSer y1 = x1;
        NSer Zt = reversed(Z);
        for (size_t it = 0; it < N / 2 + 2; ++it) {
            check_deadline();
            NSer ZY = subst(ctx, Zt, y1, N);  // Z~(x0, y1)
            NSer next = nmul(ctx, nmul(ctx, ninverse(ctx, ZY, N), rhs, N), ZY, N);
            for (auto& [w, c] : next) c = zeta_reduce(c);
            y1 = next;
        }
        yit = y1_memo.emplace(N, y1).first;
    }
    const NSer& y1 = yit->second;
    // L~_Y(conj z) = Σ_v H_v(conj z) (v reversed, x1 -> y1): word w2 -> Σ_v c H_v(z̄)
    Expr zb = call(ctx->builtin(Builtin::Conjugate), {z}, ctx);
    std::map<Word, std::vector<Expr>> right;
    for (auto& v : words) {
        Word vr(v.rbegin(), v.rend());
        NSer sv = subst(ctx, NSer{{vr, ctx->one()}}, y1, N);
        for (auto& [w2, c] : sv) right[w2].push_back(mul(c, H(ctx, zb, v)));
    }
    // L_w = Σ_{w = u w2} H_u(z) [Σ_v c H_v(z̄)]_w2
    std::vector<Expr> parts;
    for (size_t cut = 0; cut <= N; ++cut) {
        Word u(word.begin(), word.begin() + (long)cut), w2(word.begin() + (long)cut, word.end());
        auto it = right.find(w2);
        if (it == right.end()) continue;
        parts.push_back(mul(H(ctx, z, u), add(ctx, it->second)));
    }
    return expand(add(ctx, parts));
}

}  // namespace wolfsymb
