#include "mzv/svmzv.hpp"
#include "core/cite.hpp"

#include <algorithm>
#include <functional>
#include <map>
#include <memory>
#include <mutex>

#include <flint/fmpq.h>
#include <flint/fmpq_mat.h>

#include "core/deadline.hpp"
#include "core/error.hpp"
#include "eta/eta.hpp"
#include "eta/packet.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "poly/poly.hpp"

namespace wolfsymb {

namespace {

using Bits = std::vector<char>;          // iterated-integral letters a_1..a_n in {0, 1}
using Mono = std::vector<int>;           // sorted indices into zeta_generators(.., 1)
using GPoly = std::map<Mono, Num>;       // a polynomial in the Data Mine generators
using FWord = std::vector<int>;          // f-alphabet letters 3, 5, 7, ...
using UKey = std::pair<int, FWord>;      // (power of f2, word)
using UElem = std::map<UKey, Num>;

std::mutex& sv_mu() {
    static std::mutex& m = *new std::mutex;
    return m;
}

struct NotSingleValued : Error {
    explicit NotSingleValued(const std::string& m) : Error("UnsupportedDomainError", "E_NOT_SINGLE_VALUED", m) {}
};

void add_to(GPoly& acc, const GPoly& p, const Num& c) {
    if (c.is_zero()) return;
    for (auto& [m, v] : p) {
        Num& slot = acc[m];
        slot += v * c;
        if (slot.is_zero()) acc.erase(m);
    }
}

GPoly gmul(const GPoly& a, const GPoly& b) {
    GPoly out;
    Mono mm;
    for (auto& [ma, ca] : a)
        for (auto& [mb, cb] : b) {
            mm.clear();
            std::merge(ma.begin(), ma.end(), mb.begin(), mb.end(), std::back_inserter(mm));
            Num& slot = out[mm];
            slot += ca * cb;
            if (slot.is_zero()) out.erase(mm);
        }
    return out;
}

const std::vector<ZetaWord>& gens(int weight) { return zeta_generators(weight, 1); }

int gen_index(const ZetaWord& w) {
    const auto& g = gens((int)eta_weight(w));
    for (size_t i = 0; i < g.size(); ++i)
        if (g[i] == w) return (int)i;
    return -1;
}

// ---- iterated integrals I(a; w; b), letters and endpoints in {0, 1}

std::map<Bits, long> shuffle_bits(const Bits& a, const Bits& b) {
    std::map<Bits, long> out;
    if (a.empty()) { out[b] = 1; return out; }
    if (b.empty()) { out[a] = 1; return out; }
    Bits a1(a.begin() + 1, a.end()), b1(b.begin() + 1, b.end());
    for (auto& [w, n] : shuffle_bits(a1, b)) {
        Bits x{a[0]};
        x.insert(x.end(), w.begin(), w.end());
        out[x] += n;
    }
    for (auto& [w, n] : shuffle_bits(a, b1)) {
        Bits x{b[0]};
        x.insert(x.end(), w.begin(), w.end());
        out[x] += n;
    }
    return out;
}

// Shuffle regularisation of I(0; w; 1) (I(0; 0; 1) = I(0; 1; 1) = 0): convergent words (a_1 = 1, a_n = 0).
const std::map<Bits, Num>& regularize(const Bits& w) {
    static auto& memo = *new std::map<Bits, std::map<Bits, Num>>;
    auto it = memo.find(w);
    if (it != memo.end()) return it->second;
    std::map<Bits, Num> out;
    size_t n = w.size();
    auto peel = [&](size_t count, const Bits& rest, bool front) {
        // (letter) ш rest contains w `count` times; the other words have one letter fewer at that end
        Bits letter{front ? (char)0 : (char)1};
        auto sh = front ? shuffle_bits(letter, rest) : shuffle_bits(rest, letter);
        for (auto& [y, m] : sh) {
            if (y == w) continue;
            for (auto& [z, v] : regularize(y)) out[z] += -(Num(m) * v);
        }
        for (auto it2 = out.begin(); it2 != out.end();) {
            it2->second = it2->second / Num((long)count);
            it2 = it2->second.is_zero() ? out.erase(it2) : std::next(it2);
        }
    };
    if (n == 0) {
        out[w] = Num(1);
    } else if (w[0] == 0) {
        size_t a = 0;
        while (a < n && w[a] == 0) ++a;
        if (a < n) peel(a, Bits(w.begin() + 1, w.end()), true);  // all zeros: 0
    } else if (w[n - 1] == 1) {
        size_t b = 0;
        while (b < n && w[n - 1 - b] == 1) ++b;
        if (b < n) peel(b, Bits(w.begin(), w.end() - 1), false);
    } else {
        out[w] = Num(1);
    }
    return memo.emplace(w, std::move(out)).first->second;
}

// I(0; w; 1) = (-1)^k ζ(s) for w = 1 0^(s_k - 1) ... 1 0^(s_1 - 1) (s_1 on the largest index).
Bits word_bits(const ZetaWord& s) {
    Bits w;
    for (size_t j = s.size(); j-- > 0;) {
        w.push_back(1);
        w.insert(w.end(), (size_t)(s[j] - 1), 0);
    }
    return w;
}

GPoly reduce_word(const ZetaWord& s) {
    GPoly out;
    for (const ZetaTerm& t : zeta_reduce_word(s, 1)) {
        Mono m = t.gens;
        std::sort(m.begin(), m.end());
        out[m] += t.coeff;
    }
    return out;
}

// I(0; w; 1) for a convergent w, in the generators.
GPoly convergent_value(const Bits& w) {
    ZetaWord blocks;
    for (size_t i = 0; i < w.size();) {
        size_t j = i + 1;
        while (j < w.size() && w[j] == 0) ++j;
        blocks.push_back((int)(j - i));
        i = j;
    }
    ZetaWord s(blocks.rbegin(), blocks.rend());
    GPoly r = reduce_word(s);
    if (s.size() % 2) for (auto& [m, v] : r) v = -v;
    return r;
}

const GPoly& value_0w1(const Bits& w) {
    static auto& memo = *new std::map<Bits, GPoly>;
    auto it = memo.find(w);
    if (it != memo.end()) return it->second;
    GPoly out;
    for (auto& [z, c] : regularize(w)) {
        if (z.empty()) { out[Mono{}] += c; continue; }
        add_to(out, convergent_value(z), c);
    }
    for (auto i = out.begin(); i != out.end();) i = i->second.is_zero() ? out.erase(i) : std::next(i);
    return memo.emplace(w, std::move(out)).first->second;
}

// I(a; w; b) for endpoints in {0, 1}.
GPoly value_iterated(char a, const Bits& w, char b) {
    if (w.empty()) return GPoly{{Mono{}, Num(1)}};
    if (a == b) return {};
    if (a == 0) return value_0w1(w);
    Bits r(w.rbegin(), w.rend());  // I(1; w; 0) = (-1)^n I(0; reverse w; 1)
    GPoly v = value_0w1(r);
    if (w.size() % 2) for (auto& [m, c] : v) c = -c;
    return v;
}

// ---- the f-alphabet

void shuffle_merge(const FWord& a, const FWord& b, std::map<FWord, long>& out, FWord& cur, size_t i, size_t j) {
    if (i == a.size() && j == b.size()) { out[cur] += 1; return; }
    if (i < a.size()) { cur.push_back(a[i]); shuffle_merge(a, b, out, cur, i + 1, j); cur.pop_back(); }
    if (j < b.size()) { cur.push_back(b[j]); shuffle_merge(a, b, out, cur, i, j + 1); cur.pop_back(); }
}

std::map<FWord, long> shuffle_f(const FWord& a, const FWord& b) {
    std::map<FWord, long> out;
    FWord cur;
    shuffle_merge(a, b, out, cur, 0, 0);
    return out;
}

void uadd(UElem& acc, const UKey& k, const Num& c) {
    if (c.is_zero()) return;
    Num& slot = acc[k];
    slot += c;
    if (slot.is_zero()) acc.erase(k);
}

UElem umul(const UElem& a, const UElem& b) {
    UElem out;
    for (auto& [ka, ca] : a)
        for (auto& [kb, cb] : b)
            for (auto& [w, n] : shuffle_f(ka.second, kb.second)) uadd(out, {ka.first + kb.first, w}, ca * cb * Num(n));
    return out;
}

UElem phi_poly(const GPoly& p);

// ∂_r applied to I(0; W; 1) (W the letters), as a polynomial in the generators.
GPoly partial_r(const Bits& W, int r, int zeta_r_index) {
    GPoly out;
    const size_t N = W.size();
    Bits A{0};
    A.insert(A.end(), W.begin(), W.end());
    A.push_back(1);
    for (size_t p = 0; p + (size_t)r <= N; ++p) {
        Bits window(A.begin() + (long)p + 1, A.begin() + (long)p + 1 + r);
        GPoly left = value_iterated(A[p], window, A[p + (size_t)r + 1]);
        auto it = left.find(Mono{zeta_r_index});
        if (it == left.end()) continue;  // the coefficient of ζ(r) modulo products
        Bits rest(W.begin(), W.begin() + (long)p);
        rest.insert(rest.end(), W.begin() + (long)p + r, W.end());
        add_to(out, value_0w1(rest), it->second);
    }
    return out;
}

// D_r of I(0; W; 1): weight-r generator h -> the right factor (a polynomial of weight |W| - r).
std::map<int, GPoly> coaction_bits(const Bits& W, int r) {
    std::map<int, GPoly> out;
    const size_t N = W.size();
    Bits A{0};
    A.insert(A.end(), W.begin(), W.end());
    A.push_back(1);
    for (size_t p = 0; p + (size_t)r <= N; ++p) {
        Bits window(A.begin() + (long)p + 1, A.begin() + (long)p + 1 + r);
        GPoly left = value_iterated(A[p], window, A[p + (size_t)r + 1]);
        Bits rest(W.begin(), W.begin() + (long)p);
        rest.insert(rest.end(), W.begin() + (long)p + r, W.end());
        const GPoly* right = nullptr;
        for (auto& [m, c] : left) {
            if (m.size() != 1) continue;  // products vanish in the Lie coalgebra (and ζ(2) has even weight)
            if (!right) right = &value_0w1(rest);
            add_to(out[m[0]], *right, c);
        }
    }
    for (auto it = out.begin(); it != out.end();) it = it->second.empty() ? out.erase(it) : std::next(it);
    return out;
}

const std::map<int, GPoly>& coaction_gen(int g, int r) {
    static auto& memo = *new std::map<std::pair<int, int>, std::map<int, GPoly>>;
    auto key = std::make_pair(g, r);
    auto it = memo.find(key);
    if (it != memo.end()) return it->second;
    const ZetaWord& w = zeta_generators(0, 1)[(size_t)g];
    std::map<int, GPoly> out;
    if (w != ZetaWord{2} && (int)eta_weight(w) >= r) {
        out = coaction_bits(word_bits(w), r);
        if (w.size() % 2)
            for (auto& [h, x] : out) for (auto& [m, c] : x) c = -c;
    }
    return memo.emplace(key, std::move(out)).first->second;
}

// D_r of a polynomial in the generators (Leibniz: D_r(ab) = (1 ⊗ a) D_r b + (1 ⊗ b) D_r a).
std::map<int, GPoly> coaction_poly(const GPoly& p, int r) {
    std::map<int, GPoly> out;
    for (auto& [m, c] : p)
        for (size_t i = 0; i < m.size(); ++i) {
            if (i && m[i] == m[i - 1]) continue;  // repeated factors: counted with multiplicity below
            size_t mult = (size_t)std::count(m.begin(), m.end(), m[i]);
            Mono others = m;
            others.erase(std::find(others.begin(), others.end(), m[i]));
            for (auto& [h, x] : coaction_gen(m[i], r))
                add_to(out[h], gmul(x, GPoly{{others, Num(1)}}), c * Num((long)mult));
        }
    for (auto it = out.begin(); it != out.end();) it = it->second.empty() ? out.erase(it) : std::next(it);
    return out;
}

// φ of I(0; W; 1) from the coaction, without the pure f2 term.
UElem phi_bits(const Bits& W) {
    UElem out;
    const int N = (int)W.size();
    for (int r = 3; r <= N; r += 2) {
        check_deadline();
        int zr = gen_index({r});
        GPoly d = partial_r(W, r, zr);
        if (d.empty()) continue;
        for (auto& [k, c] : phi_poly(d)) {
            FWord w{r};
            w.insert(w.end(), k.second.begin(), k.second.end());
            uadd(out, {k.first, w}, c);
        }
    }
    return out;
}

const UElem& phi_gen(int g) {
    static auto& memo = *new std::map<int, UElem>;
    auto it = memo.find(g);
    if (it != memo.end()) return it->second;
    const ZetaWord& w = zeta_generators(0, 1)[(size_t)g];
    UElem out;
    if (w == ZetaWord{2}) {
        out[{1, {}}] = Num(1);
    } else if (w.size() == 1 && w[0] % 2) {
        out[{0, {w[0]}}] = Num(1);
    } else {
        // ζ(g) = (-1)^k I(0; W; 1); the pure f2 term of even-weight generators is chosen 0
        out = phi_bits(word_bits(w));
        if (w.size() % 2) for (auto& [k, c] : out) c = -c;
    }
    return memo.emplace(g, std::move(out)).first->second;
}

UElem phi_poly(const GPoly& p) {
    UElem out;
    for (auto& [m, c] : p) {
        UElem t{{{0, {}}, Num(1)}};
        for (int g : m) t = umul(t, phi_gen(g));
        for (auto& [k, v] : t) uadd(out, k, v * c);
    }
    return out;
}

// sv on the f-alphabet (Brown, arXiv:1309.5309): Σ_{uv = w} u ш reverse(v), f2 -> 0.
UElem sv_f(const UElem& x) {
    UElem out;
    for (auto& [k, c] : x) {
        if (k.first > 0) continue;
        const FWord& w = k.second;
        for (size_t i = 0; i <= w.size(); ++i) {
            FWord u(w.begin(), w.begin() + (long)i), v(w.begin() + (long)i, w.end());
            std::reverse(v.begin(), v.end());
            for (auto& [y, n] : shuffle_f(u, v)) uadd(out, {0, y}, c * Num(n));
        }
    }
    return out;
}

// ---- φ^-1, weight by weight

void odd_words(int n, FWord& cur, std::vector<FWord>& out) {
    if (n == 0) { out.push_back(cur); return; }
    for (int a = 3; a <= n; a += 2) {
        cur.push_back(a);
        odd_words(n - a, cur, out);
        cur.pop_back();
    }
}

// monomials in the generators of weight >= 3 with total weight n
void monomials(int n, int from, Mono& cur, std::vector<Mono>& out, const std::vector<int>& weights) {
    if (n == 0) { out.push_back(cur); return; }
    for (int g = from; g < (int)weights.size(); ++g) {
        if (weights[g] < 3 || weights[g] > n) continue;
        cur.push_back(g);
        monomials(n - weights[g], g, cur, out, weights);
        cur.pop_back();
    }
}

struct Inverse {
    std::vector<FWord> words;
    std::vector<Mono> monos;
    std::map<FWord, size_t> row;
    std::vector<std::vector<Num>> inv;  // inv[m][w]: x_m = Σ_w inv[m][w] t_w
};

const Inverse& inverse_at(int n) {
    static auto& memo = *new std::map<int, Inverse>;
    auto it = memo.find(n);
    if (it != memo.end()) return it->second;
    Inverse I;
    FWord cur;
    odd_words(n, cur, I.words);
    const auto& G = gens(std::max(n, 2));
    std::vector<int> weights;
    for (auto& g : G) weights.push_back((int)eta_weight(g));
    Mono mc;
    monomials(n, 0, mc, I.monos, weights);
    if (I.words.size() != I.monos.size())
        throw Error("InternalError", "E_INTERNAL", "sv: f-alphabet and basis dimensions differ at weight " + std::to_string(n));
    size_t d = I.words.size();
    for (size_t i = 0; i < d; ++i) I.row[I.words[i]] = i;
    if (d) {
        fmpq_mat_t A, B;
        fmpq_mat_init(A, (slong)d, (slong)d);
        fmpq_mat_init(B, (slong)d, (slong)d);
        for (size_t j = 0; j < d; ++j) {
            GPoly m{{I.monos[j], Num(1)}};
            for (auto& [k, c] : phi_poly(m))
                if (k.first == 0) fmpq_set(fmpq_mat_entry(A, (slong)I.row.at(k.second), (slong)j), c.re());
        }
        if (!fmpq_mat_inv(B, A)) {
            fmpq_mat_clear(A); fmpq_mat_clear(B);
            throw Error("InternalError", "E_INTERNAL", "sv: the f-alphabet map is singular at weight " + std::to_string(n));
        }
        I.inv.assign(d, std::vector<Num>(d));
        fmpq_t zero;
        fmpq_init(zero);
        for (size_t a = 0; a < d; ++a)
            for (size_t b = 0; b < d; ++b) I.inv[a][b] = Num(fmpq_mat_entry(B, (slong)a, (slong)b), zero);
        fmpq_clear(zero);
        fmpq_mat_clear(A);
        fmpq_mat_clear(B);
    }
    return memo.emplace(n, std::move(I)).first->second;
}

// φ^-1 of a homogeneous element of weight n (exact, including its f2 parts).
GPoly phi_inverse(UElem T, int n) {
    GPoly X;
    const int z2 = gen_index({2});
    for (int k = 0; 2 * k <= n; ++k) {
        int wn = n - 2 * k;
        std::map<FWord, Num> comp;
        for (auto& [key, c] : T)
            if (key.first == k) comp[key.second] = c;
        if (comp.empty()) continue;
        const Inverse& I = inverse_at(wn);
        if (wn == 0) {
            Num c = comp.count(FWord{}) ? comp[FWord{}] : Num(0);
            Mono m(k, z2);
            add_to(X, GPoly{{m, Num(1)}}, c);
            uadd(T, {k, {}}, -c);
            continue;
        }
        for (size_t mi = 0; mi < I.monos.size(); ++mi) {
            Num x(0);
            for (auto& [w, c] : comp) {
                auto r = I.row.find(w);
                if (r == I.row.end()) throw Error("InternalError", "E_INTERNAL", "sv: an f-word outside the basis");
                x += I.inv[mi][r->second] * c;
            }
            if (x.is_zero()) continue;
            Mono m = I.monos[mi];
            m.insert(m.end(), (size_t)k, z2);
            std::sort(m.begin(), m.end());
            add_to(X, GPoly{{m, Num(1)}}, x);
            for (auto& [key, c] : phi_poly(GPoly{{I.monos[mi], Num(1)}})) uadd(T, {key.first + k, key.second}, -(c * x));
        }
    }
    for (auto& [key, c] : T)
        if (!c.is_zero()) throw Error("InternalError", "E_INTERNAL", "sv: the inverse f-alphabet map did not close");
    return X;
}

const GPoly& sv_of_word(const ZetaWord& w) {
    static auto& memo = *new std::map<ZetaWord, GPoly>;
    auto it = memo.find(w);
    if (it != memo.end()) return it->second;
    UElem u = phi_poly(reduce_word(w));
    GPoly r = phi_inverse(sv_f(u), (int)eta_weight(w));
    return memo.emplace(w, std::move(r)).first->second;
}

Expr gpoly_expr(Context* ctx, const GPoly& p, const std::string& even_basis) {
    const auto& G = zeta_generators(0, 1);
    std::vector<Expr> terms;
    for (auto& [m, c] : p) {
        std::vector<Expr> f{number(ctx, c)};
        for (int g : m) {
            if (G[(size_t)g] == ZetaWord{2} && even_basis == "pi")
                f.push_back(mul(number(ctx, Num(1, 6)), pow_si(constant(ctx, ConstantId::Pi), 2)));
            else
                f.push_back(mzv_expr(ctx, G[(size_t)g]));
        }
        terms.push_back(mul(ctx, f));
    }
    return add(ctx, terms);
}

void check_word(const ZetaWord& w) {
    if (w.empty()) throw UnsupportedDomainError("zetaSV: the word is empty");
    for (int s : w)
        if (s < 1) throw UnsupportedDomainError("zetaSV: single-valued Euler sums (negative indices) are not provided");
    if (w[0] == 1) throw UnsupportedDomainError("zetaSV: the word starts with 1 (divergent)");
}

bool is_sv_call(const Expr& n, ZetaWord& w) {
    if (n.kind() != Kind::Call) return false;
    auto& c = as<CallNode>(n);
    if (c.head->name != "zetaSV" || c.head->builtin != Builtin::None) return false;
    w.clear();
    for (auto& a : c.args) {
        if (!is_integer_number(a) || !num_of(a).fits_si()) throw UnsupportedDomainError("zetaSV: the indices must be integers");
        w.push_back((int)num_of(a).get_si());
    }
    return true;
}

}  // namespace

Expr zeta_sv_call(Context* ctx, const ZetaWord& w) {
    std::vector<Expr> a;
    for (int s : w) a.push_back(integer(ctx, s));
    return call(ctx->function("zetaSV", (int)w.size()), a, ctx);
}

Expr zeta_sv_value(Context* ctx, const ZetaWord& w, const std::string& even_basis) {
    WOLFSYMB_CITE("Brown2014svmzv");
    check_word(w);
    std::lock_guard<std::mutex> lock(sv_mu());
    gens((int)eta_weight(w));
    return gpoly_expr(ctx, sv_of_word(w), even_basis);
}

Expr zeta_sv_expand(const Expr& e, const std::string& even_basis) {
    Context* ctx = e.ctx();
    ExprMap<Expr> sub;
    ZetaWord w;
    for (const Expr& n : postorder(e))
        if (is_sv_call(n, w) && !sub.count(n)) sub.emplace(n, zeta_sv_value(ctx, w, even_basis));
    if (sub.empty()) return e;
    ExprMap<Expr> done;
    for (const Expr& n : postorder(e)) {
        auto it = sub.find(n);
        if (it != sub.end()) { done.emplace(n, it->second); continue; }
        std::vector<Expr> kids = children(n);
        if (kids.empty()) { done.emplace(n, n); continue; }
        for (auto& k : kids) k = done.at(k);
        done.emplace(n, rebuild(n, kids));
    }
    return expand(done.at(e));
}

std::vector<ZetaWord> zeta_sv_generators(int max_weight) {
    std::vector<ZetaWord> out;
    for (auto& g : zeta_generators(max_weight, 1))
        if (eta_weight(g) % 2 && eta_weight(g) <= max_weight) out.push_back(g);
    return out;
}

std::vector<std::tuple<int, std::vector<int>, Num>> zeta_f_alphabet(const ZetaWord& w, bool via_reduction) {
    check_word(w);
    std::lock_guard<std::mutex> lock(sv_mu());
    gens((int)eta_weight(w));
    UElem u;
    if (via_reduction) {
        u = phi_poly(reduce_word(w));
    } else {
        u = phi_bits(word_bits(w));
        if (w.size() % 2) for (auto& [k, c] : u) c = -c;
    }
    std::vector<std::tuple<int, std::vector<int>, Num>> out;
    for (auto& [k, c] : u) out.emplace_back(k.first, k.second, c);
    return out;
}

namespace {

// e as polynomials in the generators, grouped by their coefficient atoms (weight-0 atoms only) and weight.
struct Split {
    ZetaRing R;
    std::map<ZetaRing::Mono, std::map<int, GPoly>> groups;
    explicit Split(Context* ctx) : R(ctx) {}
    Expr rest_expr(const ZetaRing::Mono& rest) const {
        return rest.empty() ? R.ctx()->one() : R.to_expr(ZetaRing::Poly{{rest, Num(1)}});
    }
};

std::unique_ptr<Split> split_expr(const Expr& e, const char* what) {
    auto S = std::make_unique<Split>(e.ctx());
    ZetaRing& R = S->R;
    ZetaRing::Poly p = R.reduce(R.from_expr(zeta_sv_expand(e)));
    int max_w = 2;
    for (auto& [m, c] : p)
        for (int a : m)
            if (R.atom(a).kind == ZetaRing::AtomKind::Zeta) max_w = std::max(max_w, (int)eta_weight(R.atom(a).word));
    const auto& G = gens(max_w);
    std::map<ZetaWord, int> index;
    for (size_t i = 0; i < G.size(); ++i) index[G[i]] = (int)i;
    for (auto& [m, c] : p) {
        Mono gm;
        ZetaRing::Mono rest;
        int weight = 0;
        for (int a : m) {
            const auto& at = R.atom(a);
            if (at.kind == ZetaRing::AtomKind::Zeta) {
                auto it = index.find(at.word);
                if (it == index.end())
                    throw UnsupportedDomainError(std::string(what) + ": alternating sums are not provided");
                gm.push_back(it->second);
                weight += (int)eta_weight(at.word);
            } else if (at.weight != 0) {
                throw NotSingleValued(std::string(what) + ": " +
                                      print_text(R.to_expr(ZetaRing::Poly{{ZetaRing::Mono{a}, Num(1)}}), "surface") +
                                      " is not a multiple zeta value or a weight-0 coefficient");
            } else {
                rest.push_back(a);
            }
        }
        std::sort(gm.begin(), gm.end());
        add_to(S->groups[rest][weight], GPoly{{gm, Num(1)}}, c);
    }
    return S;
}

}  // namespace

std::vector<std::pair<Expr, Expr>> zeta_coaction(const Expr& e, int r) {
    WOLFSYMB_CITE("Brown2012decomposition");
    if (r < 3 || r % 2 == 0) throw UnsupportedDomainError("zeta_coaction: r must be odd and at least 3");
    Context* ctx = e.ctx();
    auto S = split_expr(e, "zeta_coaction");
    std::lock_guard<std::mutex> lock(sv_mu());
    std::map<int, std::vector<Expr>> right;  // generator h -> parts of its right factor
    for (auto& [rest, by_weight] : S->groups) {
        Expr ce = S->rest_expr(rest);
        for (auto& [n, poly] : by_weight)
            for (auto& [h, x] : coaction_poly(poly, r)) right[h].push_back(mul(ce, gpoly_expr(ctx, x, "pi")));
    }
    std::vector<std::pair<Expr, Expr>> out;
    const auto& G = zeta_generators(0, 1);
    for (auto& [h, parts] : right) {
        Expr x = expand(add(ctx, parts));
        if (!is_zero(x)) out.push_back({mzv_expr(ctx, G[(size_t)h]), x});
    }
    return out;
}

Expr zeta_derivative(const Expr& e, int r) {
    if (r < 3 || r % 2 == 0) throw UnsupportedDomainError("zeta_derivative: r must be odd and at least 3 (∂_3, ∂_5, ...)");
    Context* ctx = e.ctx();
    auto S = split_expr(e, "zeta_derivative");
    std::lock_guard<std::mutex> lock(sv_mu());
    gens(r);
    int zr = gen_index({r});
    std::vector<Expr> parts;
    for (auto& [rest, by_weight] : S->groups) {
        Expr ce = S->rest_expr(rest);
        for (auto& [n, poly] : by_weight) {
            auto d = coaction_poly(poly, r);
            auto it = d.find(zr);
            if (it != d.end()) parts.push_back(mul(ce, gpoly_expr(ctx, it->second, "pi")));
        }
    }
    return expand(add(ctx, parts));
}

Expr zeta_f_alphabet_expr(const Expr& e) {
    Context* ctx = e.ctx();
    auto S = split_expr(e, "zeta_f_alphabet");
    std::lock_guard<std::mutex> lock(sv_mu());
    Expr f2 = symbol(ctx, "f2");
    std::vector<Expr> parts;
    for (auto& [rest, by_weight] : S->groups) {
        Expr ce = S->rest_expr(rest);
        for (auto& [n, poly] : by_weight)
            for (auto& [k, c] : phi_poly(poly)) {
                std::vector<Expr> f{number(ctx, c), ce, pow_si(f2, k.first)};
                if (!k.second.empty()) {
                    std::vector<Expr> a;
                    for (int x : k.second) a.push_back(integer(ctx, x));
                    f.push_back(call(ctx->function("fWord", (int)a.size()), a, ctx));
                }
                parts.push_back(mul(ctx, f));
            }
    }
    return add(ctx, parts);
}

Expr from_f_alphabet(const Expr& f) {
    Context* ctx = f.ctx();
    Expr e = expand(f);
    std::vector<std::pair<Num, Expr>> terms;  // (coefficient, term)
    if (e.kind() == Kind::Add) {
        auto& a = as<AddNode>(e);
        if (!a.constant.is_zero()) terms.push_back({a.constant, ctx->one()});
        for (size_t i = 0; i < a.terms.size(); ++i) terms.push_back({a.coeffs[i], a.terms[i]});
    } else if (!is_zero(e)) {
        terms.push_back({Num(1), e});
    }
    ExprMap<std::map<int, UElem>> groups;  // coefficient expression -> weight -> element
    for (auto& [c0, t] : terms) {
        Num c = c0;
        int k = 0;
        FWord w;
        std::vector<Expr> rest;
        std::vector<Expr> factors;
        if (t.kind() == Kind::Mul) {
            c = c * as<MulNode>(t).coeff;
            factors = as<MulNode>(t).factors;
        } else if (t.kind() == Kind::Number) {
            c = c * num_of(t);
        } else {
            factors = {t};
        }
        bool have_word = false;
        for (auto& x : factors) {
            if (x.kind() == Kind::Symbol && as<SymbolNode>(x).name == "f2") { k += 1; continue; }
            if (x.kind() == Kind::Pow && as<PowNode>(x).base.kind() == Kind::Symbol &&
                as<SymbolNode>(as<PowNode>(x).base).name == "f2" && is_integer_number(as<PowNode>(x).exp)) {
                k += (int)num_of(as<PowNode>(x).exp).get_si();
                continue;
            }
            if (x.kind() == Kind::Call && as<CallNode>(x).head->name == "fWord") {
                if (have_word) throw UnsupportedDomainError("from_f_alphabet: a product of two f-words (use the shuffle product)");
                have_word = true;
                for (auto& a : as<CallNode>(x).args) {
                    if (!is_integer_number(a) || num_of(a).get_si() < 3 || num_of(a).get_si() % 2 == 0)
                        throw UnsupportedDomainError("from_f_alphabet: f-letters are odd integers >= 3");
                    w.push_back((int)num_of(a).get_si());
                }
                continue;
            }
            rest.push_back(x);
        }
        int weight = 2 * k;
        for (int x : w) weight += x;
        Expr ce = rest.empty() ? ctx->one() : mul(ctx, rest);
        uadd(groups[ce][weight], {k, w}, c);
    }
    std::lock_guard<std::mutex> lock(sv_mu());
    std::vector<Expr> parts;
    for (auto& [ce, by_weight] : groups)
        for (auto& [n, u] : by_weight) {
            gens(std::max(n, 2));
            parts.push_back(mul(ce, gpoly_expr(ctx, phi_inverse(u, n), "pi")));
        }
    return expand(add(ctx, parts));
}

bool is_single_valued(const Expr& e) {
    try {
        to_zeta_sv(e);
        return true;
    } catch (const NotSingleValued&) {
        return false;
    }
}

Expr to_zeta_sv(const Expr& e) {
    WOLFSYMB_CITE("Brown2014svmzv");
    Context* ctx = e.ctx();
    ZetaRing R(ctx);
    ZetaRing::Poly p = R.reduce(R.from_expr(zeta_sv_expand(e)));
    std::lock_guard<std::mutex> lock(sv_mu());
    // split each monomial into its generator part and its coefficient part (weight-0 atoms only)
    int max_w = 0;
    for (auto& [m, c] : p)
        for (int a : m)
            if (R.atom(a).kind == ZetaRing::AtomKind::Zeta) max_w = std::max(max_w, (int)eta_weight(R.atom(a).word));
    const auto& G = gens(std::max(max_w, 2));
    std::map<ZetaWord, int> index;
    for (size_t i = 0; i < G.size(); ++i) index[G[i]] = (int)i;
    std::map<ZetaRing::Mono, std::map<int, GPoly>> groups;  // coefficient atoms -> weight -> polynomial
    for (auto& [m, c] : p) {
        Mono gm;
        ZetaRing::Mono rest;
        int weight = 0;
        for (int a : m) {
            const auto& at = R.atom(a);
            if (at.kind == ZetaRing::AtomKind::Zeta) {
                auto it = index.find(at.word);
                if (it == index.end()) throw Error("InternalError", "E_INTERNAL", "to_zeta_sv: an unreduced MZV");
                gm.push_back(it->second);
                weight += (int)eta_weight(at.word);
            } else if (at.weight != 0) {
                throw NotSingleValued("to_zeta_sv: " + print_text(R.to_expr(ZetaRing::Poly{{ZetaRing::Mono{a}, Num(1)}}), "surface") +
                                      " is not a single-valued constant (only MZVs and weight-0 coefficients)");
            } else {
                rest.push_back(a);
            }
        }
        std::sort(gm.begin(), gm.end());
        add_to(groups[rest][weight], GPoly{{gm, Num(1)}}, c);
    }
    // the single-valued basis of weight n: products of sv(g), g odd-weight generators
    std::map<int, GPoly> svg;
    auto sv_gen = [&](int g) -> const GPoly& {
        auto it = svg.find(g);
        if (it == svg.end()) it = svg.emplace(g, sv_of_word(G[(size_t)g])).first;
        return it->second;
    };
    std::vector<int> weights;
    for (auto& g : G) weights.push_back((int)eta_weight(g) % 2 ? (int)eta_weight(g) : 1000);  // odd only
    std::vector<Expr> out;
    for (auto& [rest, by_weight] : groups) {
        Expr coef_atoms = rest.empty() ? ctx->one() : R.to_expr(ZetaRing::Poly{{rest, Num(1)}});
        for (auto& [n, target] : by_weight) {
            if (target.empty()) continue;
            if (n == 0) {
                out.push_back(mul(number(ctx, target.begin()->second), coef_atoms));
                continue;
            }
            std::vector<Mono> basis;
            Mono cur;
            monomials(n, 0, cur, basis, weights);
            std::vector<GPoly> images;
            for (auto& b : basis) {
                GPoly v{{Mono{}, Num(1)}};
                for (int g : b) v = gmul(v, sv_gen(g));
                images.push_back(std::move(v));
            }
            std::map<Mono, size_t> rows;
            for (auto& v : images) for (auto& [m, c] : v) rows.emplace(m, rows.size());
            for (auto& [m, c] : target)
                if (!rows.count(m)) throw NotSingleValued("to_zeta_sv: the expression is not single-valued (weight " +
                                                          std::to_string(n) + ")");
            // solve images * x = target for the real and imaginary parts (rational systems)
            const slong R_ = (slong)rows.size(), C_ = (slong)basis.size();
            std::vector<Num> x(basis.size());
            for (int part = 0; part < 2; ++part) {
                fmpq_mat_t M;
                fmpq_mat_init(M, R_, C_ + 1);
                for (size_t j = 0; j < images.size(); ++j)
                    for (auto& [m, c] : images[j]) fmpq_set(fmpq_mat_entry(M, (slong)rows.at(m), (slong)j), c.re());
                bool any = false;
                for (auto& [m, c] : target) {
                    fmpq_set(fmpq_mat_entry(M, (slong)rows.at(m), C_), part ? c.im() : c.re());
                    any |= !fmpq_is_zero(part ? c.im() : c.re());
                }
                if (!any) { fmpq_mat_clear(M); continue; }
                slong rank = fmpq_mat_rref(M, M);
                // consistency: no pivot in the augmented column
                std::vector<slong> pivot_of_col(C_ + 1, -1);
                for (slong i = 0; i < rank; ++i)
                    for (slong j = 0; j <= C_; ++j)
                        if (!fmpq_is_zero(fmpq_mat_entry(M, i, j))) { pivot_of_col[j] = i; break; }
                if (pivot_of_col[C_] >= 0) {
                    fmpq_mat_clear(M);
                    throw NotSingleValued("to_zeta_sv: the expression is not in the single-valued subalgebra (weight " +
                                          std::to_string(n) + ")");
                }
                fmpq_t zero;
                fmpq_init(zero);
                for (slong j = 0; j < C_; ++j) {
                    if (pivot_of_col[j] < 0) continue;
                    Num v(fmpq_mat_entry(M, pivot_of_col[j], C_), zero);
                    x[(size_t)j] += part ? Num::imaginary_unit() * v : v;
                }
                fmpq_clear(zero);
                fmpq_mat_clear(M);
            }
            for (size_t j = 0; j < basis.size(); ++j) {
                if (x[j].is_zero()) continue;
                std::vector<Expr> f{number(ctx, x[j]), coef_atoms};
                for (int g : basis[j]) f.push_back(zeta_sv_call(ctx, G[(size_t)g]));
                out.push_back(mul(ctx, f));
            }
        }
    }
    return add(ctx, out);
}

}  // namespace wolfsymb
