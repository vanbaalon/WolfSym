#include "polylog/ssum.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <mutex>
#include <tuple>

#include <flint/acb_poly.h>
#include <flint/fmpq_poly.h>

#include "core/cite.hpp"
#include "core/deadline.hpp"
#include "core/error.hpp"
#include "expr/ops.hpp"
#include "expr/traits.hpp"
#include "io/lower.hpp"
#include "mzv/reduce.hpp"
#include "numeric/eval.hpp"
#include "poly/poly.hpp"
#include "polylog/hplalg.hpp"
#include "polylog/polylog.hpp"
#include "polylog/rules.hpp"

namespace wolfsymb {

namespace {

using Word = std::vector<int>;

// ---------------------------------------------------------------- the Mellin representation

// I(w; 0) = int_{0 < t1 < t2 < ... < 1} f_w1(t1) f_w2(t2) ..., regularised, not reduced. w1 is the innermost variable of
// G(wk, ..., w1; 1), and G = (-1)^#(letters 1) H.
Expr word_value(Word w) {
    std::reverse(w.begin(), w.end());
    long ones = std::count(w.begin(), w.end(), 1);
    return scale(Num(ones % 2 ? -1 : 1), hpl_at_one_raw(w));
}

struct Term {
    Expr g;
    int s;   // the letter +-1 and the sign of s^n
    Word w;  // I(w; x)
};
struct Rep {
    Expr c;
    std::vector<Term> terms;
};

std::recursive_mutex& ssum_mu() {
    static std::recursive_mutex& m = *new std::recursive_mutex;
    return m;
}

void check_index(const SSumIndex& a) {
    for (int x : a)
        if (x == 0) throw UnsupportedDomainError("sSum: the indices must be nonzero integers");
}

const Rep& rep_of(Context* ctx, const SSumIndex& a) {
    static auto& cache = *new std::map<SSumIndex, Rep>;
    auto it = cache.find(a);
    if (it != cache.end()) return it->second;
    Rep r;
    if (a.empty()) {
        r.c = ctx->one();
    } else {
        const Rep rest = rep_of(ctx, SSumIndex(a.begin() + 1, a.end()));
        int s = a[0] < 0 ? -1 : 1;
        Word zeros(std::abs(a[0]) - 1, 0);
        std::vector<Expr> c;
        auto put = [&](const Expr& g, int sg, const Word& w) {
            if (is_zero(g)) return;
            r.terms.push_back({g, sg, w});
            Word v{sg};
            v.insert(v.end(), w.begin(), w.end());
            c.push_back(neg(mul(g, word_value(v))));
        };
        put(rest.c, s, zeros);
        for (auto& t : rest.terms) {
            Word w = zeros;
            w.push_back(t.s);
            w.insert(w.end(), t.w.begin(), t.w.end());
            put(t.g, s * t.s, w);
        }
        r.c = expand(add(ctx, c));
    }
    return cache.emplace(a, std::move(r)).first->second;
}

// Reduction to the basis; above the weight caps the sums stay as they are.
Expr reduced(const Expr& e) {
    try {
        return zeta_reduce(e);
    } catch (const Error& err) {
        if (err.code() != "E_ETA_WEIGHT") throw;
        return expand(e);
    }
}

// f over the words of 0^k ш w with multiplicity one per insertion pattern: w with k_i zeros before letter i. Zeros next
// to zeros of w give the same word several times: multiplicities are collected.
std::map<Word, long> insert_zeros(const Word& w, long k) {
    std::map<Word, long> out;
    Word cur;
    std::function<void(size_t, long)> rec = [&](size_t i, long left) {
        if (i == w.size()) {
            Word v = cur;
            v.insert(v.end(), (size_t)left, 0);
            out[v] += 1;
            return;
        }
        size_t n = cur.size();
        for (long j = 0; j <= left; ++j) {
            cur.push_back(w[i]);
            rec(i + 1, left - j);
            cur.pop_back();
            cur.push_back(0);
        }
        cur.resize(n);
    };
    rec(0, k);
    return out;
}

// ---------------------------------------------------------------- expansions at the integers

// [eps^k] S_a(eps), (-1)^n = eta
Expr taylor_at_zero(Context* ctx, const SSumIndex& a, int eta, long k) {
    static auto& cache = *new std::map<std::tuple<SSumIndex, int, long>, Expr>;
    if (k < 0) return ctx->zero();
    if (a.empty()) return k == 0 ? ctx->one() : ctx->zero();
    auto key = std::make_tuple(a, eta, k);
    auto it = cache.find(key);
    if (it != cache.end()) return it->second;
    const Rep& r = rep_of(ctx, a);
    std::vector<Expr> parts;
    if (k == 0) parts.push_back(r.c);
    for (auto& t : r.terms) {
        check_deadline();
        std::vector<Expr> sum;
        for (auto& [w, m] : insert_zeros(t.w, k)) {
            Word v{t.s};
            v.insert(v.end(), w.begin(), w.end());
            sum.push_back(scale(Num(m), word_value(v)));
        }
        long sg = (k % 2 ? -1 : 1) * (t.s < 0 ? eta : 1);
        parts.push_back(scale(Num(sg), mul(t.g, add(ctx, sum))));
    }
    Expr v = reduced(expand(add(ctx, parts)));
    cache.emplace(key, v);
    return v;
}

long index_weight(const SSumIndex& a) {
    long w = 0;
    for (int x : a) w += std::abs(x);
    return w;
}
bool alternating(const SSumIndex& a) {
    return std::any_of(a.begin(), a.end(), [](int x) { return x < 0; });
}

Expr laurent_rec(Context* ctx, const SSumIndex& a, long j, int eta, long k) {
    static auto& cache = *new std::map<std::tuple<SSumIndex, long, int, long>, Expr>;
    if (a.empty()) return k == 0 ? ctx->one() : ctx->zero();
    if (!alternating(a)) eta = 1;
    if (k < (j < 0 ? -index_weight(a) : 0)) return ctx->zero();
    if (j == 0) return taylor_at_zero(ctx, a, eta, k);
    auto key = std::make_tuple(a, j, eta, k);
    auto it = cache.find(key);
    if (it != cache.end()) return it->second;
    // S_a(j) = S_a(j - 1) + s^j j^-m S_rest(j), used at i = j (j > 0) or i = j + 1 (j < 0)
    SSumIndex rest(a.begin() + 1, a.end());
    long m = std::abs(a[0]);
    long i = j > 0 ? j : j + 1;
    int eta_i = j > 0 ? eta : -eta;
    long sg = (a[0] < 0 ? eta_i : 1) * (j > 0 ? 1 : -1);
    std::vector<Expr> parts{laurent_rec(ctx, a, j > 0 ? j - 1 : j + 1, -eta, k)};
    if (i == 0) {
        parts.push_back(scale(Num(sg), laurent_rec(ctx, rest, 0, eta_i, k + m)));
    } else {
        long low = i < 0 ? -index_weight(rest) : 0;
        Num b = Num(i).pow_si(-m) * Num(sg);  // sg binomial(-m, l) i^(-m - l)
        for (long l = 0; k - l >= low; ++l) {
            parts.push_back(scale(b, laurent_rec(ctx, rest, i, eta_i, k - l)));
            b = b * Num(-m - l) / Num((l + 1) * i);
        }
    }
    Expr v = expand(add(ctx, parts));
    cache.emplace(key, v);
    return v;
}

constexpr long kMaxShift = 4000;

// The recursion in n runs through all integers between 0 and n0: fill the tables outwards from 0 first.
Expr laurent(Context* ctx, const SSumIndex& a, long n0, int parity, long k) {
    if (std::labs(n0) > kMaxShift)
        throw UnsupportedDomainError("sSum: expansions are supported at integers |n| <= " + std::to_string(kMaxShift));
    std::lock_guard<std::recursive_mutex> lock(ssum_mu());
    long step = n0 > 0 ? 1 : -1;
    for (long j = step * 50; std::labs(j) < std::labs(n0); j += step * 50)
        laurent_rec(ctx, a, j, (n0 - j) % 2 ? -parity : parity, k);
    return laurent_rec(ctx, a, n0, parity, k);
}

// ---------------------------------------------------------------- large n

struct QPoly {
    fmpq_poly_t p;
    QPoly() { fmpq_poly_init(p); }
    QPoly(const QPoly& o) { fmpq_poly_init(p); fmpq_poly_set(p, o.p); }
    QPoly& operator=(const QPoly& o) { fmpq_poly_set(p, o.p); return *this; }
    ~QPoly() { fmpq_poly_clear(p); }
};
using LogPoly = std::vector<QPoly>;  // sum_j log(t)^j p_j(t)

// t f_l(x) dx/dt for x = e^-t, dt > 0 towards x = 0: 0 -> t, 1 -> -t/(e^t - 1), -1 -> t/(e^t + 1); through t^(K-1).
void letter_poly(QPoly& out, int l, slong K) {
    fmpq_poly_t t, e;
    fmpq_poly_init(t);
    fmpq_poly_init(e);
    fmpq_poly_set_coeff_si(t, 1, 1);
    if (l == 0) {
        fmpq_poly_set(out.p, t);
    } else {
        fmpq_poly_exp_series(e, t, K + 1);
        if (l == 1) {
            fmpq_poly_set_coeff_si(e, 0, 0);
            fmpq_poly_shift_right(e, e, 1);
            fmpq_poly_inv_series(out.p, e, K);
            fmpq_poly_neg(out.p, out.p);
        } else {
            fmpq_poly_set_coeff_si(e, 0, 2);
            fmpq_poly_inv_series(out.p, e, K);
            fmpq_poly_mullow(out.p, out.p, t, K);
        }
    }
    fmpq_poly_clear(t);
    fmpq_poly_clear(e);
}

void q_div(fmpq_t q, slong n) {
    fmpz_t z;
    fmpz_init_set_si(z, n);
    fmpq_div_fmpz(q, q, z);
    fmpz_clear(z);
}

// t e^-t f_s(x) I(w; x) in powers of t and log t, through t^(K-1)
LogPoly integrand(int s, const Word& w, slong K) {
    std::map<int, QPoly> letters;
    auto letter = [&](int l) -> const QPoly& {
        auto it = letters.find(l);
        if (it == letters.end()) {
            it = letters.emplace(l, QPoly()).first;
            letter_poly(it->second, l, K);
        }
        return it->second;
    };
    LogPoly f(1);
    fmpq_poly_set_si(f[0].p, 1);
    fmpq_t q;
    fmpq_init(q);
    for (size_t i = w.size(); i-- > 0;) {
        check_deadline();
        LogPoly g(f.size());
        for (size_t j = 0; j < f.size(); ++j) fmpq_poly_mullow(g[j].p, f[j].p, letter(w[i]).p, K);
        // int_0^t dt/t of t^k log^j: t^k log^j/k - (j/k) int t^(k-1) log^(j-1) for k > 0, log^(j+1)/(j+1) for k = 0
        LogPoly h(f.size() + 1);
        for (size_t j = g.size(); j-- > 0;)
            for (slong k = 0; k < fmpq_poly_length(g[j].p); ++k) {
                fmpq_poly_get_coeff_fmpq(q, g[j].p, k);
                if (fmpq_is_zero(q)) continue;
                if (k == 0) {
                    q_div(q, (slong)j + 1);
                    fmpq_poly_set_coeff_fmpq(h[j + 1].p, 0, q);  // the only source of this entry
                    continue;
                }
                q_div(q, k);
                fmpq_poly_set_coeff_fmpq(h[j].p, k, q);
                if (j > 0) {
                    fmpq_t u;
                    fmpq_init(u);
                    fmpq_mul_si(q, q, (slong)j);
                    fmpq_poly_get_coeff_fmpq(u, g[j - 1].p, k);
                    fmpq_sub(u, u, q);
                    fmpq_poly_set_coeff_fmpq(g[j - 1].p, k, u);
                    fmpq_clear(u);
                }
            }
        while (h.size() > 1 && fmpq_poly_is_zero(h.back().p)) h.pop_back();
        f = std::move(h);
    }
    for (auto& p : f) fmpq_poly_mullow(p.p, p.p, letter(s).p, K);
    fmpq_clear(q);
    return f;
}

const LogPoly& integrand_cached(int s, const Word& w, slong K) {
    static auto& cache = *new std::map<std::pair<int, Word>, std::pair<slong, LogPoly>>;
    auto& e = cache[{s, w}];
    if (e.first < K) {
        slong K2 = std::max<slong>(K + K / 4, 12);
        e.second = integrand(s, w, K2);
        e.first = K2;
    }
    return e.second;
}

Num qcoeff(const QPoly& p, slong k) {
    fmpq_t q;
    fmpq_init(q);
    fmpq_poly_get_coeff_fmpq(q, p.p, k);
    Num r(q, Num(0).im());
    fmpq_clear(q);
    return r;
}

// int_0^oo e^(-n t) t^(k-1) log^j(t) dt = n^-k j! [s^j] (Gamma(k + s) n^-s - delta_k0/s), and
// Gamma(1 + s) n^-s = exp(-s (log n + EulerGamma) + sum_{r >= 2} (-1)^r zeta(r) s^r/r).
//
// A_i = [s^i] Gamma(1 + s) e^(s EulerGamma): polynomials in zeta values
const Expr& gamma_coeff(Context* ctx, int i) {
    static auto& A = *new std::vector<Expr>;
    if (A.empty()) A.push_back(ctx->one());
    while ((int)A.size() <= i) {  // i A_i = sum_{r >= 2} (-1)^r zeta(r) A_{i-r}
        int m = (int)A.size();
        std::vector<Expr> parts;
        for (int r = 2; r <= m; ++r)
            parts.push_back(scale(Num(r % 2 ? -1 : 1) / Num(m),
                                  mul(call(ctx->builtin(Builtin::Zeta), {integer(ctx, r)}, ctx), A[m - r])));
        A.push_back(expand(add(ctx, parts)));
    }
    return A[i];
}

long factorial_si(int k) {
    long f = 1;
    for (int i = 2; i <= k; ++i) f *= i;
    return f;
}

// [s^i] prod_{l=1}^{k-1} (l + s), i <= top
std::vector<Num> rising(long k, int top) {
    std::vector<Num> c(top + 1, Num(0));
    c[0] = Num(1);
    for (long l = 1; l < k; ++l)
        for (int i = top; i >= 0; --i) c[i] = c[i] * Num(l) + (i ? c[i - 1] : Num(0));
    return c;
}

// ---------------------------------------------------------------- back to nested sums

using SLin = std::map<SSumIndex, Expr>;

void lin_add(SLin& a, const SSumIndex& w, const Expr& c) {
    auto [it, fresh] = a.emplace(w, c);
    if (!fresh) it->second = add(it->second, c);
}

// int_0^1 ((s x)^n - 1) f_s(x) I(w; x) dx = sum_{i <= n} s^i int x^(i-1) I(w; x) dx
SLin transform_of(Context* ctx, int s, const Word& w) {
    size_t z = 0;
    while (z < w.size() && w[z] == 0) ++z;
    int m = (int)z + 1;
    SLin out;
    if (z == w.size()) {
        out.emplace(SSumIndex{s * m}, ctx->one());
        return out;
    }
    int l = w[z];
    Word tail(w.begin() + (long)z, w.end());
    for (auto& [v, c] : transform_of(ctx, l, Word(tail.begin() + 1, tail.end()))) {
        SSumIndex u{s * l * m};
        u.insert(u.end(), v.begin(), v.end());
        lin_add(out, u, c);
    }
    lin_add(out, SSumIndex{s * l * m}, word_value(tail));
    return out;
}

Expr ssum_derivative(Context* ctx, const Expr& n, const SSumIndex& a, int parity) {
    std::lock_guard<std::recursive_mutex> lock(ssum_mu());
    const Rep& r = rep_of(ctx, a);
    SLin lin;
    for (auto& t : r.terms)
        for (auto& [w, m] : insert_zeros(t.w, 1)) {
            Expr g = scale(Num(-m), t.g);
            Word v{t.s};
            v.insert(v.end(), w.begin(), w.end());
            lin_add(lin, {}, mul(g, word_value(v)));
            for (auto& [u, c] : transform_of(ctx, t.s, w)) lin_add(lin, u, mul(g, c));
        }
    std::vector<Expr> parts;
    for (auto& [u, c] : lin) parts.push_back(mul(reduced(expand(c)), ssum_call(ctx, n, u, parity)));
    return expand(add(ctx, parts));
}

// ---------------------------------------------------------------- expressions

int head_parity(const Head* h) {
    return h->special == Special::SSumEven ? 1 : h->special == Special::SSumOdd ? -1 : 0;
}
bool is_ssum_head(const Head* h) {
    return !h->is_derivative() &&
           (h->special == Special::SSum || h->special == Special::SSumEven || h->special == Special::SSumOdd);
}

// Z_b = sum_{i1 > i2 > ...}: Z_{a b w} = S_a(Z_{b w}) - S_{a + b}(Z_w) at the same upper bound
std::map<SSumIndex, long> z_to_s(const std::vector<int>& b) {
    if (b.size() <= 1) return {{b, 1}};
    std::map<SSumIndex, long> out;
    for (auto& [w, c] : z_to_s(std::vector<int>(b.begin() + 1, b.end()))) {
        SSumIndex u{b[0]};
        u.insert(u.end(), w.begin(), w.end());
        out[u] += c;
    }
    for (auto& [w, c] : z_to_s(std::vector<int>(b.begin() + 2, b.end()))) {
        SSumIndex u{b[0] + b[1]};
        u.insert(u.end(), w.begin(), w.end());
        out[u] -= c;
    }
    return out;
}

Expr zsum_as_ssum(const CallNode& c, Context* ctx) {
    std::vector<int> b;
    if (!polylog_indices(c.args, 1, b)) throw UnsupportedDomainError("zSum: the indices must be positive integers");
    std::vector<Expr> parts;
    for (auto& [w, k] : z_to_s(b)) parts.push_back(scale(Num(k), ssum_call(ctx, c.args[0], w)));
    return add(ctx, parts);
}

int merge(int a, int b) {
    int m = std::abs(a) + std::abs(b);
    return (a < 0) != (b < 0) ? -m : m;
}

std::map<SSumIndex, long> s_stuffle(const SSumIndex& a, const SSumIndex& b) {
    if (a.empty()) return {{b, 1}};
    if (b.empty()) return {{a, 1}};
    SSumIndex a1(a.begin() + 1, a.end()), b1(b.begin() + 1, b.end());
    std::map<SSumIndex, long> out;
    auto put = [&](int x, const std::map<SSumIndex, long>& t, long sg) {
        for (auto& [w, c] : t) {
            SSumIndex u{x};
            u.insert(u.end(), w.begin(), w.end());
            out[u] += sg * c;
        }
    };
    put(a[0], s_stuffle(a1, b), 1);
    put(b[0], s_stuffle(a, b1), 1);
    put(merge(a[0], b[0]), s_stuffle(a1, b1), -1);
    return out;
}

Expr ssum_l0(Context* ctx, const Head* head, const std::vector<Expr>& args) {
    if (args.size() == 1) return ctx->one();
    SSumIndex a;
    if (!polylog_indices(args, 1, a)) return Expr();
    check_index(a);
    int parity = head_parity(head);
    if (parity && !alternating(a)) return ssum_call(ctx, args[0], a);
    if (!is_integer_number(args[0]) || !num_of(args[0]).fits_si()) return Expr();
    long n = num_of(args[0]).get_si();
    if (n < 0 || n > 2000) return Expr();
    if (parity && (n % 2 == 0) != (parity > 0)) return Expr();  // the other continuation: not rational
    std::vector<Num> next(n + 1, Num(1));
    for (size_t j = a.size(); j-- > 0;) {
        std::vector<Num> cur(n + 1, Num(0));
        for (long m = 1; m <= n; ++m) {
            Num t = Num(m).pow_si(-std::abs(a[j])) * next[m];
            cur[m] = a[j] < 0 && m % 2 ? cur[m - 1] - t : cur[m - 1] + t;
        }
        next = std::move(cur);
    }
    return number(ctx, next[n]);
}

const char* kParityHint =
    ": a sum with negative indices has different continuations from even and odd n; use sSumEven or sSumOdd "
    "(ssum_continue, or the parity option of ssum_series)";

Expr ssum_partial(const CallNode& c, size_t k, Context* ctx) {
    if (k != 0) throw UnsupportedDomainError("diff: the indices of " + c.head->name + " are constants");
    if (c.args.size() == 1) return ctx->zero();
    SSumIndex a;
    if (!polylog_indices(c.args, 1, a)) throw UnsupportedDomainError("diff: the indices of nested sums must be integers");
    int parity = head_parity(c.head);
    if (!parity && alternating(a)) throw UnsupportedDomainError(std::string("diff: sSum") + kParityHint);
    return ssum_derivative(ctx, c.args[0], a, parity);
}

}  // namespace

Expr zsum_partial(const CallNode& c, Context* ctx) {
    std::vector<int> b;
    if (!polylog_indices(c.args, 1, b)) throw UnsupportedDomainError("diff: the indices of nested sums must be integers");
    std::vector<Expr> parts;
    for (auto& [w, k] : z_to_s(b))
        if (!w.empty()) parts.push_back(scale(Num(k), ssum_derivative(ctx, c.args[0], w, 0)));
    return expand(add(ctx, parts));
}

Expr ssum_call(Context* ctx, const Expr& n, const SSumIndex& a, int parity) {
    WOLFSYMB_CITE("Vermaseren1999");
    if (a.empty()) return ctx->one();
    std::vector<Expr> args{n};
    for (int x : a) args.push_back(integer(ctx, x));
    if (!alternating(a)) parity = 0;
    return call(ctx->function(parity > 0 ? "sSumEven" : parity < 0 ? "sSumOdd" : "sSum", -1), args, ctx);
}

Expr ssum_laurent_coeff(Context* ctx, const SSumIndex& a, long n0, int parity, long k) {
    WOLFSYMB_CITE("Vermaseren1999");
    WOLFSYMB_CITE("RemiddiVermaseren2000");
    check_index(a);
    if (alternating(a)) {
        WOLFSYMB_CITE("KotikovVelizhanin2005");
        if (!parity) throw UnsupportedDomainError(std::string("series: sSum") + kParityHint);
    }
    return laurent(ctx, a, n0, parity ? parity : 1, k);
}

long ssum_leading(Context* ctx, const SSumIndex& a, long n0, int parity) {
    if (n0 >= 0) return 0;
    for (long k = -index_weight(a); k < 0; ++k)
        if (!is_zero(ssum_laurent_coeff(ctx, a, n0, parity, k))) return k;
    return 0;
}

int ssum_asymptotic_logs(const SSumIndex& a) { return (int)a.size(); }

Expr ssum_asymptotic_coeff(Context* ctx, const SSumIndex& a, int parity, long k, int p) {
    WOLFSYMB_CITE("Vermaseren1999");
    WOLFSYMB_CITE("Bluemlein2009harmonic");
    check_index(a);
    if (alternating(a)) {
        WOLFSYMB_CITE("KotikovVelizhanin2005");
        if (!parity) throw UnsupportedDomainError(std::string("series: sSum") + kParityHint);
    }
    if (k < 0) return ctx->zero();
    std::lock_guard<std::recursive_mutex> lock(ssum_mu());
    const Rep& r = rep_of(ctx, a);
    std::vector<Expr> parts;
    if (k == 0 && p == 0) parts.push_back(r.c);
    for (auto& t : r.terms) {
        const LogPoly& f = integrand_cached(t.s, t.w, k + 1);
        int J = (int)f.size() - 1;
        std::vector<Num> rs = rising(k, J + 1);
        std::vector<Expr> sum;
        for (int j = 0; j <= J; ++j) {
            Num q = qcoeff(f[j], k);
            if (q.is_zero()) continue;
            q = q * Num(factorial_si(j));
            // [s^j'] prod_{l<k}(l + s) e^(-s L) A(s), j' = j (k > 0) or j + 1 (k = 0); the coefficient of L^p
            int top = (k == 0 ? j + 1 : j) - p;
            Num e = Num(p % 2 ? -1 : 1) / Num(factorial_si(p));
            for (int i = 0; i <= top; ++i)
                if (!rs[i].is_zero()) sum.push_back(scale(q * e * rs[i], gamma_coeff(ctx, top - i)));
        }
        if (sum.empty()) continue;
        long sg = t.s < 0 ? parity : 1;
        parts.push_back(scale(Num(sg), mul(t.g, add(ctx, sum))));
    }
    return reduced(expand(add(ctx, parts)));
}

Expr zsum_to_ssum(const Expr& e) {
    Context* ctx = e.ctx();
    return map_bottom_up(e, [&](const Expr& n, std::vector<Expr>& kids) -> Expr {
        Expr r = kids.empty() ? n : rebuild(n, kids);
        if (r.kind() != Kind::Call || as<CallNode>(r).head->special != Special::ZSum) return r;
        WOLFSYMB_CITE("Vermaseren1999");
        return zsum_as_ssum(as<CallNode>(r), ctx);
    });
}

Expr ssum_stuffle(const Expr& e) {
    WOLFSYMB_CITE("Vermaseren1999");
    WOLFSYMB_CITE("Hoffman2000");
    Context* ctx = e.ctx();
    Expr ex = expand(e);
    std::vector<Expr> out;
    std::vector<Expr> terms{ex};
    if (ex.kind() == Kind::Add) {
        auto& s = as<AddNode>(ex);
        terms.assign(1, number(ctx, s.constant));
        for (size_t i = 0; i < s.terms.size(); ++i) terms.push_back(scale(s.coeffs[i], s.terms[i]));
    }
    for (const Expr& t : terms) {
        std::vector<Expr> rest;
        struct Group {
            Expr n;
            std::vector<SSumIndex> words;
        };
        std::map<std::pair<std::string, int>, Group> groups;  // (argument, parity; 2: no negative indices)
        auto factor = [&](const Expr& f, long p) {
            SSumIndex a;
            if (p > 0 && f.kind() == Kind::Call && is_ssum_head(as<CallNode>(f).head) &&
                polylog_indices(as<CallNode>(f).args, 1, a)) {
                auto& c = as<CallNode>(f);
                auto& g = groups[{print_text(c.args[0], "surface"), alternating(a) ? head_parity(c.head) : 2}];
                g.n = c.args[0];
                for (long i = 0; i < p; ++i) g.words.push_back(a);
                return;
            }
            rest.push_back(p == 1 ? f : pow_si(f, p));
        };
        auto one = [&](const Expr& f) {
            if (f.kind() == Kind::Pow && is_integer_number(as<PowNode>(f).exp) && num_of(as<PowNode>(f).exp).fits_si())
                factor(as<PowNode>(f).base, num_of(as<PowNode>(f).exp).get_si());
            else
                factor(f, 1);
        };
        if (t.kind() == Kind::Mul) {
            rest.push_back(number(ctx, as<MulNode>(t).coeff));
            for (const Expr& f : as<MulNode>(t).factors) one(f);
        } else {
            one(t);
        }
        for (auto& [key, g] : groups) {  // sums without negative indices join the first alternating group
            if (key.second == 2) continue;
            auto it = groups.find({key.first, 2});
            if (it == groups.end()) continue;
            for (auto& w : it->second.words) g.words.push_back(w);
            it->second.words.clear();
        }
        for (auto& [key, g] : groups) {
            std::map<SSumIndex, long> lin{{{}, 1}};
            for (auto& b : g.words) {
                std::map<SSumIndex, long> next;
                for (auto& [a, k] : lin)
                    for (auto& [c, k2] : s_stuffle(a, b)) next[c] += k * k2;
                lin = std::move(next);
            }
            std::vector<Expr> sum;
            for (auto& [c, k] : lin)
                sum.push_back(scale(Num(k), ssum_call(ctx, g.n, c, key.second == 2 ? 0 : key.second)));
            rest.push_back(add(ctx, sum));
        }
        out.push_back(expand(mul(ctx, rest)));
    }
    return expand(add(ctx, out));
}

Expr ssum_continue(const Expr& e, const Expr& n, const std::string& parity) {
    if (parity != "even" && parity != "odd")
        throw UnsupportedDomainError("ssum_continue: the parity of n is \"even\" or \"odd\"");
    int eta = parity == "even" ? 1 : -1;
    Context* ctx = e.ctx();
    return map_bottom_up(e, [&](const Expr& x, std::vector<Expr>& kids) -> Expr {
        Expr r = kids.empty() ? x : rebuild(x, kids);
        if (r.kind() != Kind::Call || as<CallNode>(r).head->special != Special::SSum) return r;
        auto& c = as<CallNode>(r);
        SSumIndex a;
        if (!depends_on(c.args[0], n) || !polylog_indices(c.args, 1, a) || !alternating(a)) return r;
        Expr b = expand(substitute(c.args[0], {{n, ctx->zero()}}));
        Expr al = expand(sub(substitute(c.args[0], {{n, ctx->one()}}), b));
        if (!is_integer_number(b) || !is_integer_number(al) || !is_zero(expand(sub(c.args[0], add(mul(al, n), b)))))
            throw UnsupportedDomainError("ssum_continue: the argument of an alternating sum must be k n + m with integers k, m");
        auto odd = [](const Expr& v) { return !(num_of(v) / Num(2)).is_integer(); };
        int s = (odd(al) ? eta : 1) * (odd(b) ? -1 : 1);
        return ssum_call(ctx, c.args[0], a, s);
    });
}

std::pair<Expr, Expr> ssum_mellin(const SSumIndex& a, const Expr& x) {
    WOLFSYMB_CITE("Vermaseren1999");
    WOLFSYMB_CITE("RemiddiVermaseren2000");
    check_index(a);
    Context* ctx = x.ctx();
    std::lock_guard<std::recursive_mutex> lock(ssum_mu());
    std::vector<Expr> psi[2];
    for (auto& t : rep_of(ctx, a).terms)
        for (size_t i = 0; i <= t.w.size(); ++i) {  // I(uv; x) = sum (-1)^|u| G(u; x) I(v; 0)
            Word u(t.w.begin(), t.w.begin() + (long)i), v(t.w.begin() + (long)i, t.w.end());
            long sg = ((long)u.size() + std::count(u.begin(), u.end(), 1)) % 2 ? -1 : 1;
            Expr h = ctx->one();
            if (!u.empty()) {
                std::vector<Expr> args{x};
                for (int l : u) args.push_back(integer(ctx, l));
                h = call(ctx->function("hpl", -1), args, ctx);
            }
            psi[t.s < 0].push_back(scale(Num(sg), mul(ctx, {reduced(mul(t.g, word_value(v))), h})));
        }
    return {expand(add(ctx, psi[0])), expand(add(ctx, psi[1]))};
}

// ---------------------------------------------------------------- numerics

bool ssum_acb(acb_t out, const SSumIndex& a, int parity, const acb_t z, slong prec) {
    check_index(a);
    if (a.empty()) {
        acb_one(out);
        return true;
    }
    size_t d = a.size();
    // integers: the finite sum
    if (acb_is_int(z) && arf_sgn(arb_midref(acb_realref(z))) >= 0 && arf_cmp_si(arb_midref(acb_realref(z)), 5000) <= 0) {
        long n = arf_get_si(arb_midref(acb_realref(z)), ARF_RND_NEAR);
        if (!alternating(a) || parity == 0 || (n % 2 == 0) == (parity > 0)) {
            slong wp = prec + 20;
            arb_ptr S = _arb_vec_init((slong)d + 1);
            arb_t t;
            arb_init(t);
            arb_one(S + d);
            for (long m = 1; m <= n; ++m)
                for (size_t j = d; j-- > 0;) {
                    arb_set_si(t, m);
                    arb_pow_ui(t, t, (ulong)std::abs(a[j]), wp);
                    arb_div(t, S + j + 1, t, wp);
                    if (a[j] < 0 && m % 2) arb_sub(S + j, S + j, t, wp);
                    else arb_add(S + j, S + j, t, wp);
                }
            acb_set_arb(out, S);
            arb_clear(t);
            _arb_vec_clear(S, (slong)d + 1);
            return true;
        }
    }
    if (alternating(a)) {
        if (!parity) throw UnsupportedDomainError(std::string("evaluate: sSum") + kParityHint);
    } else {
        parity = 1;
    }
    if (!acb_is_finite(z)) {
        acb_indeterminate(out);
        return true;
    }
    Context* ctx = Context::default_context();
    if (acb_is_int(z) && arf_cmp_si(arb_midref(acb_realref(z)), -kMaxShift) >= 0 &&
        arf_cmp_si(arb_midref(acb_realref(z)), kMaxShift) <= 0) {  // poles, removable singularities, the other continuation
        long n = arf_get_si(arb_midref(acb_realref(z)), ARF_RND_NEAR);
        if (n < 0) {
            if (ssum_leading(ctx, a, n, parity) < 0)
                throw UnsupportedDomainError("evaluate: the nested sum has a pole at " + std::to_string(n) + " (use ssum_series)");
            evaluate_acb_at(ssum_laurent_coeff(ctx, a, n, parity, 0), out, prec);
            return true;
        }
    }
    slong wp = prec + 40 + 4 * index_weight(a);
    double re = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    double im = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    double want = 0.25 * (double)wp + 10;
    long shift = re >= want ? 0 : (long)std::ceil(want - re);
    if (shift > 2000000) throw UnsupportedDomainError("evaluate: nested sum too far on the negative axis");
    int eta = shift % 2 ? -parity : parity;  // (-1)^(z + shift)
    double az = std::hypot(re + (double)shift, im);
    // |k! (pi |z|)^-k| < 2^-wp; the singularity nearest to t = 0 is at |t| = pi (letter -1) or 2 pi
    slong K = 4;
    for (double lg = 0; K < 100000; ++K) {
        lg = std::lgamma((double)K + 1) - (double)K * std::log(M_PI * az);
        if (lg < -(double)wp * M_LN2) break;
        if ((double)K > M_PI * az) break;
    }
    std::vector<std::pair<std::pair<int, Word>, const LogPoly*>> data;
    std::vector<Rep> reps;
    std::vector<std::vector<LogPoly>> polys(d);
    {
        std::lock_guard<std::recursive_mutex> lock(ssum_mu());
        for (size_t i = 0; i < d; ++i) {
            reps.push_back(rep_of(ctx, SSumIndex(a.begin() + (long)i, a.end())));
            for (auto& t : reps[i].terms) polys[i].push_back(integrand_cached(t.s, t.w, K));
        }
    }
    size_t J = 0;
    for (auto& v : polys)
        for (auto& f : v) J = std::max(J, f.size());
    slong M = (slong)J + 1;  // powers of s kept: 0..J
    acb_t zs, t, u, iz;
    acb_init(zs);
    acb_init(t);
    acb_init(u);
    acb_init(iz);
    acb_ptr V = _acb_vec_init((slong)d + 1), A = _acb_vec_init(M), B = _acb_vec_init(M);
    fmpq_t q;
    fmpq_init(q);
    auto done = [&] {
        fmpq_clear(q);
        acb_clear(zs);
        acb_clear(t);
        acb_clear(u);
        acb_clear(iz);
        _acb_vec_clear(V, (slong)d + 1);
        _acb_vec_clear(A, M);
        _acb_vec_clear(B, M);
    };
    try {
        acb_add_si(zs, z, shift, wp);
        acb_inv(iz, zs, wp);
        // A = Gamma(1 + s) zs^-s
        {
            acb_ptr g = _acb_vec_init(2), e = _acb_vec_init(M);
            acb_one(g);
            acb_one(g + 1);
            _acb_poly_gamma_series(A, g, 2, M, wp);
            acb_log(t, zs, wp);
            acb_neg(t, t);
            acb_one(e);
            for (slong i = 1; i < M; ++i) {
                acb_mul(e + i, e + i - 1, t, wp);
                acb_div_si(e + i, e + i, i, wp);
            }
            acb_ptr c = _acb_vec_init(M);
            _acb_poly_mullow(c, A, M, e, M, M, wp);
            _acb_vec_set(A, c, M);
            _acb_vec_clear(c, M);
            _acb_vec_clear(e, M);
            _acb_vec_clear(g, 2);
        }
        acb_one(V + d);
        mag_t err, mg;
        mag_init(err);
        mag_init(mg);
        // moments, all terms together while k runs
        std::vector<std::vector<acb_struct>> mom(d);
        for (size_t i = 0; i < d; ++i) {
            mom[i].resize(polys[i].size());
            for (auto& x : mom[i]) acb_init(&x);
        }
        std::vector<std::vector<mag_struct>> tail(d);
        for (size_t i = 0; i < d; ++i) {
            tail[i].resize(polys[i].size());
            for (auto& x : tail[i]) mag_init(&x);
        }
        _acb_vec_set(B, A, M);  // B = A prod_{l < k} (l + s) zs^-k for k >= 1
        for (slong k = 0; k < K; ++k) {
            if (k >= 1) {
                if (k >= 2)
                    for (slong i = M; i-- > 0;) {
                        acb_mul_si(B + i, B + i, k - 1, wp);
                        if (i) acb_add(B + i, B + i, B + i - 1, wp);
                    }
                _acb_vec_scalar_mul(B, B, M, iz, wp);
            }
            for (size_t i = 0; i < d; ++i)
                for (size_t r = 0; r < polys[i].size(); ++r) {
                    acb_zero(u);
                    for (size_t j = 0; j < polys[i][r].size(); ++j) {
                        fmpq_poly_get_coeff_fmpq(q, polys[i][r][j].p, k);
                        if (fmpq_is_zero(q)) continue;
                        fmpq_mul_si(q, q, factorial_si((int)j));
                        arb_t aq;
                        arb_init(aq);
                        arb_set_fmpq(aq, q, wp);
                        acb_addmul_arb(u, k == 0 ? A + j + 1 : B + j, aq, wp);
                        arb_clear(aq);
                    }
                    acb_add(&mom[i][r], &mom[i][r], u, wp);
                    if (k >= K - 4) {
                        acb_get_mag(mg, u);
                        if (mag_cmp(mg, &tail[i][r]) > 0) mag_set(&tail[i][r], mg);
                    }
                }
        }
        for (size_t i = 0; i < d; ++i) {
            evaluate_acb_at(reps[i].c, V + i, wp);
            for (size_t r = 0; r < reps[i].terms.size(); ++r) {
                // the truncation error of the (Borel summable) asymptotic series: of the size of the last terms
                mag_mul_2exp_si(&tail[i][r], &tail[i][r], 4);
                acb_add_error_mag(&mom[i][r], &tail[i][r]);
                evaluate_acb_at(reps[i].terms[r].g, t, wp);
                acb_mul(t, t, &mom[i][r], wp);
                if (reps[i].terms[r].s < 0 && eta < 0) acb_sub(V + i, V + i, t, wp);
                else acb_add(V + i, V + i, t, wp);
            }
        }
        for (auto& v : mom)
            for (auto& x : v) acb_clear(&x);
        for (auto& v : tail)
            for (auto& x : v) mag_clear(&x);
        mag_clear(err);
        mag_clear(mg);
        // S_{a w}(y - 1) = S_{a w}(y) - (+-1)^y y^-|a| S_w(y)
        for (long h = shift; h > 0; --h) {
            acb_add_si(t, z, h, wp);
            acb_inv(t, t, wp);
            for (size_t i = 0; i < d; ++i) {
                acb_pow_ui(u, t, (ulong)std::abs(a[i]), wp);
                acb_mul(u, u, V + i + 1, wp);
                if (a[i] < 0 && eta < 0) acb_add(V + i, V + i, u, wp);
                else acb_sub(V + i, V + i, u, wp);
            }
            eta = -eta;
        }
        acb_set_round(out, V, prec);
        if (acb_is_real(z)) arb_zero(acb_imagref(out));
    } catch (...) {
        done();
        throw;
    }
    done();
    return false;
}

bool zsum_acb(acb_t out, const CallNode& c, const acb_t z, slong prec) {
    std::vector<int> b;
    if (!polylog_indices(c.args, 1, b)) throw UnsupportedDomainError("evaluate: nested sums need integer indices");
    acb_t t;
    acb_init(t);
    acb_zero(out);
    bool proved = true;
    try {
        for (auto& [w, k] : z_to_s(b)) {
            if (!ssum_acb(t, w, 0, z, prec + 10)) proved = false;
            acb_addmul_si(out, t, k, prec);
        }
    } catch (...) {
        acb_clear(t);
        throw;
    }
    acb_clear(t);
    return proved;
}

void register_ssum_head_traits() {
    HeadTraits t;
    t.l0 = ssum_l0;
    t.partial = ssum_partial;
    register_head_traits(Special::SSum, t);
    register_head_traits(Special::SSumEven, t);
    register_head_traits(Special::SSumOdd, t);
}

}  // namespace wolfsymb
