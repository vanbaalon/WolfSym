// Multiple zeta values and alternating (Euler) sums by the Hölder convolution
// at p = 2, summed in fixed point. See polylog.hpp for the conventions.
#include "polylog/polylog.hpp"
#include "core/cite.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <map>
#include <memory>
#include <mutex>
#include <thread>

#include <gmp.h>
#include <flint/fmpz.h>

#include "core/deadline.hpp"
#include "core/pool.hpp"
#include "core/error.hpp"

namespace wolfsymb {
namespace polylog {

// ---------------------------------------------------------------- words

long weight(const SignedWord& s) {
    long w = 0;
    for (int x : s) w += std::abs(x);
    return w;
}

namespace {

void check_word(const SignedWord& s) {
    for (int x : s)
        if (x == 0) throw UnsupportedDomainError("zeta: the indices must be nonzero integers");
    if (!s.empty() && s[0] == 1) throw UnsupportedDomainError("zeta: the word (1, ...) diverges");
    if (weight(s) > 100000) throw UnsupportedDomainError("zeta: the weight is too large");
}

}  // namespace

std::vector<int> mzv_to_letters(const SignedWord& s) {
    // ζ(s; σ) = (-1)^k G(0^{|s1|-1}, b1, ..., 0^{|sk|-1}, bk; 1),  b_j = σ_1 ... σ_j.
    std::vector<int> a;
    int b = 1;
    for (int x : s) {
        if (x < 0) b = -b;
        for (int i = 1; i < std::abs(x); ++i) a.push_back(0);
        a.push_back(b);
    }
    return a;
}

bool letters_to_mzv(const std::vector<int>& a, SignedWord& s, int& sign) {
    s.clear();
    sign = 1;
    if (a.empty()) return true;
    if (a.back() == 0) return false;
    int zeros = 0, prev = 1;
    for (int c : a) {
        if (c == 0) { ++zeros; continue; }
        if (c != 1 && c != -1) return false;
        s.push_back((zeros + 1) * c * prev);  // σ_1 = b_1, σ_j = b_{j-1} b_j
        prev = c;
        zeros = 0;
    }
    sign = s.size() % 2 ? -1 : 1;
    return true;
}

SignedWord mzv_dual(const SignedWord& s) {
    for (int x : s)
        if (x < 1) throw UnsupportedDomainError("zeta: duality needs positive indices");
    std::vector<int> a = mzv_to_letters(s);
    std::reverse(a.begin(), a.end());
    for (int& c : a) c = 1 - c;
    SignedWord d;
    int sign;
    letters_to_mzv(a, d, sign);
    return d;
}

// ---------------------------------------------------------------- fixed-point kernel

namespace {

struct Mpz {
    mpz_t v;
    Mpz() { mpz_init(v); }
    ~Mpz() { mpz_clear(v); }
    Mpz(const Mpz&) = delete;
    Mpz& operator=(const Mpz&) = delete;
};

// A trie of words read from the innermost (last) letter outwards; node i is
// the word made of the letters on the path from the root, outermost last.
// Letters c in {0, 1, -1, 2} are the letters of the two Hölder factors at
// y = 1/2; for c != 0 the series ratio is r = y/c = ±2^-shift.
class FixTrie {
public:
    struct Node {
        int parent;
        int c;
        int depth;
    };
    FixTrie() { add(-1, 0); }
    int child(int p, int c) {
        int slot = c + 1;
        if (kids_[p][slot] < 0) {
            int k = add(p, c);
            kids_[p][slot] = k;
        }
        return kids_[p][slot];
    }
    size_t size() const { return nodes_.size(); }
    const Node& node(size_t i) const { return nodes_[i]; }

private:
    int add(int p, int c) {
        nodes_.push_back({p, c, p < 0 ? 0 : nodes_[p].depth + 1});
        kids_.push_back({-1, -1, -1, -1});
        return (int)nodes_.size() - 1;
    }
    std::vector<Node> nodes_;
    std::vector<std::array<int, 4>> kids_;
};

int letter_shift(int c) { return c == 2 ? 2 : 1; }

// For every node, sum_{n=1..N} e_n with G(word; 1/2) = sum_n e_n, all in fixed
// point scaled by 2^P. Letter by letter from the innermost:
//   zero letter:      e'_n = e_n / n
//   letter c != 0:    e'_n = -Q_n / n,  Q_{n+1} = r (Q_n + e_n),  r = 1/(2c)
// (the innermost letter starts from e_0 = 1). Every nonzero letter has |r| <= 1/2,
// so |e_n| <= 2^-n exactly and the tail beyond N is at most 2^(1-N). Each
// truncating division or shift adds at most one unit; with |r| <= 1/2 the
// error of Q stays below (err e) + 2, so after d letters every e_n is within
// 3d units and the truncated sum within 3 d N units.
// All nodes advance together, one pass over n, parents before children.
void run_trie(const FixTrie& T, slong P, ulong N, std::vector<Mpz>& sum, bool main_thread) {
    size_t M = T.size();
    std::vector<Mpz> Q(M), e(M);
    for (size_t i = 1; i < M; ++i) {
        mpz_set_ui(sum[i].v, 0);
        const auto& nd = T.node(i);
        if (nd.parent == 0) {  // Q_1 = r * 2^P
            mpz_set_ui(Q[i].v, 1);
            mpz_mul_2exp(Q[i].v, Q[i].v, (mp_bitcnt_t)(P - letter_shift(nd.c)));
            if (nd.c < 0) mpz_neg(Q[i].v, Q[i].v);
        }
    }
    for (ulong n = 1; n <= N; ++n) {
        if (main_thread && (n & 127) == 0) check_deadline();
        for (size_t i = 1; i < M; ++i) {
            const auto& nd = T.node(i);
            mpz_srcptr ep = e[nd.parent].v;  // the root's e_n is 0 for n >= 1
            if (nd.c == 0) {
                mpz_tdiv_q_ui(e[i].v, ep, n);
            } else {
                mpz_tdiv_q_ui(e[i].v, Q[i].v, n);
                mpz_neg(e[i].v, e[i].v);
                mpz_add(Q[i].v, Q[i].v, ep);
                mpz_tdiv_q_2exp(Q[i].v, Q[i].v, (mp_bitcnt_t)letter_shift(nd.c));
                if (nd.c < 0) mpz_neg(Q[i].v, Q[i].v);
            }
            mpz_add(sum[i].v, sum[i].v, e[i].v);
        }
    }
}

struct Job {
    std::vector<int> letters;          // G form at y = 1
    std::vector<int> fwd, bwd;         // trie nodes of the suffixes / reflected prefixes
};

// Evaluates ζ for each word at fixed point precision P; the balls are correct.
void kernel(arb_ptr out, const std::vector<SignedWord>& words, slong P) {
    // G(a; 1) = sum_j (-1)^j B_j A_j,  A_j = G(a_{j+1}..a_n; 1/2),  B_j = G(1-a_j..1-a_1; 1/2).
    FixTrie T1, T2;
    std::vector<Job> jobs(words.size());
    long maxlen = 1;
    for (size_t w = 0; w < words.size(); ++w) {
        Job& J = jobs[w];
        J.letters = mzv_to_letters(words[w]);
        size_t n = J.letters.size();
        maxlen = std::max<long>(maxlen, (long)n);
        J.fwd.assign(n + 1, 0);
        int node = 0;
        for (size_t j = n; j-- > 0;) {  // suffix a_{j+1..n} (0-based a[j..n-1]) is fwd[j]
            node = T1.child(node, J.letters[j]);
            J.fwd[j] = node;
        }
        J.bwd.assign(n + 1, 0);
        node = 0;
        for (size_t j = 0; j < n; ++j) {
            node = T2.child(node, 1 - J.letters[j]);
            J.bwd[j + 1] = node;
        }
    }
    ulong N = (ulong)P + 2;  // tail <= 2^(1-N) = 2^-(P+1)
    std::vector<Mpz> A(T1.size()), B(T2.size());
    if (P > 6000 && T1.size() + T2.size() > 2) {
        parallel_for(2, [&](int w) {
            if (w == 0) run_trie(T1, P, N, A, true);
            else run_trie(T2, P, N, B, false);
        });
    } else {
        run_trie(T1, P, N, A, true);
        run_trie(T2, P, N, B, true);
    }
    Mpz one, acc, t;
    mpz_set_ui(one.v, 1);
    mpz_mul_2exp(one.v, one.v, (mp_bitcnt_t)P);
    fmpz_t f;
    fmpz_init(f);
    mag_t rad;
    mag_init(rad);
    for (size_t w = 0; w < words.size(); ++w) {
        const Job& J = jobs[w];
        size_t n = J.letters.size();
        mpz_set_ui(acc.v, 0);
        for (size_t j = 0; j <= n; ++j) {
            mpz_srcptr a = j == n ? one.v : A[J.fwd[j]].v;
            mpz_srcptr b = j == 0 ? one.v : B[J.bwd[j]].v;
            mpz_mul(t.v, a, b);
            if (j % 2) mpz_sub(acc.v, acc.v, t.v);
            else mpz_add(acc.v, acc.v, t.v);
        }
        fmpz_set_mpz(f, acc.v);
        arb_set_fmpz(out + w, f);
        arb_mul_2exp_si(out + w, out + w, -2 * P);
        if ((words[w].size() % 2) == 1) arb_neg(out + w, out + w);
        // |A|, |B| <= 1 with errors of at most 3 n N + 1 units each (the empty
        // words are exact), so each product is within 2 (3 n N + 1) + 1 units.
        double units = (double)(n + 1) * (6.0 * (double)n * (double)N + 3.0);
        mag_set_d(rad, units);
        mag_mul_2exp_si(rad, rad, -P);
        arb_add_error_mag(out + w, rad);
    }
    mag_clear(rad);
    fmpz_clear(f);
}

// ---------------------------------------------------------------- Akhilesh double tails

// Positive MZVs by Akhilesh's double-tail series ("Double tails of multiple
// zeta values", Thm. 6 and Thm. 8 with m = n = 0): for the binary word
// w = ε_1..ε_k of ζ(a) (0 <-> dt/t, 1 <-> dt/(1-t)),
//   ζ(a) = sum_{M=1..N} C(2M, M)^-1 sum_{i=1..k-1} λ(ε_i, ε_{i+1}) φ_M(a_i) φ_M(b_i) + R_N,
// a_i the composition of ε_{i+1}..ε_k, b_i that of the dual of ε_1..ε_i,
// φ_M(a) the coefficient of t^M in Li_a(t), λ = 1, 2, 3 for (1,0), (0,0)/(1,1), (0,1),
// and 0 <= R_N <= #S N^2 4^-N π^2/6 with #S <= k(k+1)/2 (Prop. 7 and Thm. 3).
// The φ_M of all suffixes and reflected prefixes come from the same tries as
// the Hölder convolution, letter by letter at ratio 1:
//   zero letter: e'_n = e_n / n;  one letter: e'_n = Q_n / n,  Q_{n+1} = Q_n + e_n,
// with 0 <= φ <= 1 (Prop. 7). Quantities at step n only enter with weight
// C(2n, n)^-1 <= 4^-n, so the state is kept in units u_n = 2^-(P - 2n): two
// bits are dropped per step and the numbers shrink like those of the Hölder
// series, with half as many steps.
// Errors: every truncation costs at most one unit u_n; Q sums errors of size
// O(u_m), m < n, which is O(u_n / 3), so every φ at depth L is within 3 L u_n.
// With d_n = 4^n / C(2n, n) <= sqrt(π (n + 1)), the sum is within
// 2^-P (N (6k + 2) + (18 k^2 + 3k) sum_n d_n).
void akhilesh_kernel(arb_ptr out, const std::vector<SignedWord>& words, slong P) {
    FixTrie T1, T2;
    struct AJob {
        std::vector<int> letters;
        std::vector<std::pair<int, int>> pairs;  // (product id, λ) for i = 1..k-1
    };
    std::vector<AJob> jobs(words.size());
    std::map<std::pair<int, int>, int> product_id;  // (T1 node, T2 node) -> slot
    std::vector<std::pair<int, int>> products;
    long kmax = 2;
    for (size_t w = 0; w < words.size(); ++w) {
        AJob& J = jobs[w];
        J.letters = mzv_to_letters(words[w]);  // 0/1 word, ε_1 = 0
        size_t k = J.letters.size();
        kmax = std::max<long>(kmax, (long)k);
        std::vector<int> fwd(k + 1, 0), bwd(k + 1, 0);
        int node = 0;
        for (size_t j = k; j-- > 0;) fwd[j] = node = T1.child(node, J.letters[j]);      // a[j..k-1]
        node = 0;
        for (size_t j = 0; j < k; ++j) bwd[j + 1] = node = T2.child(node, 1 - J.letters[j]);  // dual of a[0..j]
        for (size_t i = 1; i < k; ++i) {  // a_i = a[i..], b_i = dual of a[0..i-1]
            int e1 = J.letters[i - 1], e2 = J.letters[i];
            int lam = 1 + (e1 == 0) + (e2 == 1);
            auto key = std::make_pair(fwd[i], bwd[i]);
            auto it = product_id.find(key);
            if (it == product_id.end()) {
                it = product_id.emplace(key, (int)products.size()).first;
                products.push_back(key);
            }
            J.pairs.push_back({it->second, lam});
        }
    }
    // N with #S N^2 4^-N π^2/6 <= 2^-(P+1).
    ulong N = (ulong)(P / 2) + 8;
    while (std::log2((double)kmax * (kmax + 1)) + 2 * std::log2((double)N) - 2.0 * (double)N > -(double)P - 1) ++N;
    std::vector<Mpz> Q1(T1.size()), E1(T1.size()), Q2(T2.size()), E2(T2.size());
    std::vector<Mpz> prod(products.size()), acc(words.size());
    Mpz c, t, T;
    mpz_set_ui(c.v, 1);
    mpz_mul_2exp(c.v, c.v, (mp_bitcnt_t)P);  // C(2n, n)^-1 at the fixed scale 2^-P
    slong cur = P;                             // the state's unit is 2^-cur
    auto init = [&](const FixTrie& Tr, std::vector<Mpz>& Q) {
        for (size_t i = 1; i < Tr.size(); ++i)
            if (Tr.node(i).parent == 0) {  // Q_n = e_0 = 1 for the innermost letter
                mpz_set_ui(Q[i].v, 1);
                mpz_mul_2exp(Q[i].v, Q[i].v, (mp_bitcnt_t)cur);
            }
    };
    init(T1, Q1);
    init(T2, Q2);
    auto advance = [&](const FixTrie& Tr, std::vector<Mpz>& Q, std::vector<Mpz>& E, ulong n) {
        for (size_t i = 1; i < Tr.size(); ++i) {
            const auto& nd = Tr.node(i);
            mpz_srcptr ep = E[nd.parent].v;  // root: 0 for n >= 1
            if (nd.c == 0) {
                mpz_tdiv_q_ui(E[i].v, ep, n);
            } else {
                mpz_tdiv_q_ui(E[i].v, Q[i].v, n);
                mpz_add(Q[i].v, Q[i].v, ep);
            }
        }
    };
    for (ulong n = 1; n <= N; ++n) {
        if ((n & 63) == 0) check_deadline();
        mpz_mul_ui(c.v, c.v, n);
        mpz_tdiv_q_ui(c.v, c.v, 4 * n - 2);
        advance(T1, Q1, E1, n);
        advance(T2, Q2, E2, n);
        for (size_t p = 0; p < products.size(); ++p) {
            mpz_mul(prod[p].v, E1[products[p].first].v, E2[products[p].second].v);
            mpz_tdiv_q_2exp(prod[p].v, prod[p].v, (mp_bitcnt_t)cur);  // unit 2^-cur
        }
        for (size_t w = 0; w < words.size(); ++w) {
            mpz_set_ui(T.v, 0);
            for (auto& [p, lam] : jobs[w].pairs) mpz_addmul_ui(T.v, prod[p].v, (ulong)lam);
            mpz_mul(t.v, T.v, c.v);
            mpz_tdiv_q_2exp(t.v, t.v, (mp_bitcnt_t)cur);  // to the fixed scale 2^-P
            mpz_add(acc[w].v, acc[w].v, t.v);
        }
        if (cur > 66) {  // drop two bits of every running sum
            for (auto* Q : {&Q1, &Q2})
                for (auto& q : *Q) mpz_tdiv_q_2exp(q.v, q.v, 2);
            cur -= 2;
        }
    }
    double D = (double)N * std::sqrt(M_PI * (double)(N + 1));
    fmpz_t f;
    fmpz_init(f);
    mag_t rad, tail;
    mag_init(rad);
    mag_init(tail);
    for (size_t w = 0; w < words.size(); ++w) {
        double k = (double)jobs[w].letters.size();
        fmpz_set_mpz(f, acc[w].v);
        arb_set_fmpz(out + w, f);
        arb_mul_2exp_si(out + w, out + w, -P);
        mag_set_d(rad, (double)N * (6 * k + 2) + (18 * k * k + 3 * k) * D + 2);
        mag_mul_2exp_si(rad, rad, -P);
        // the remainder R_N >= 0 is at most k(k+1)/2 N^2 4^-N π^2/6
        mag_set_d(tail, k * (k + 1) / 2 * (double)N * (double)N * 1.645);
        mag_mul_2exp_si(tail, tail, -2 * (slong)N);
        mag_add(rad, rad, tail);
        arb_add_error_mag(out + w, rad);
    }
    mag_clear(rad);
    mag_clear(tail);
    fmpz_clear(f);
}

slong guard_bits(size_t n, slong prec) {
    double units = (double)(n + 1) * (6.0 * (double)n * (double)(prec + 200) + 3.0);
    return (slong)std::ceil(std::log2(units)) + 12;
}

slong guard_bits_akhilesh(size_t k, slong prec) {
    double N = (double)prec / 2 + 100, kk = (double)k;
    double units = N * (6 * kk + 2) + (18 * kk * kk + 3 * kk) * N * std::sqrt(M_PI * (N + 1));
    return (slong)std::ceil(std::log2(units)) + 12;
}

// Predicted cost (in limb operations) of evaluating a batch of words at P
// bits; calibrated with tests/benchmarks/bench_polylog.py.
double limbs(double bits) { return bits / 64 + 1; }
double mul_cost(double l) { return l <= 24 ? l * l : 576 * std::pow(l / 24, 1.585); }

double predicted_cost(const std::vector<SignedWord>& words, slong P, MzvMethod method) {
    FixTrie T1, T2;
    std::map<std::pair<int, int>, int> pairs;
    double terms = 0;
    for (auto& s : words) {
        std::vector<int> a = mzv_to_letters(s);
        size_t k = a.size();
        std::vector<int> fwd(k + 1, 0), bwd(k + 1, 0);
        int node = 0;
        for (size_t j = k; j-- > 0;) fwd[j] = node = T1.child(node, a[j]);
        node = 0;
        for (size_t j = 0; j < k; ++j) bwd[j + 1] = node = T2.child(node, 1 - a[j]);
        for (size_t i = 1; i < k; ++i) pairs.emplace(std::make_pair(fwd[i], bwd[i]), 0);
        terms += (double)k;
    }
    double nodes = (double)(T1.size() + T2.size() - 2);
    double l = limbs((double)P / 2);
    if (method == MzvMethod::Holder) return (double)P * nodes * (5 * l + 30);
    double steps = (double)P / 2;
    return steps * (nodes * (3 * l + 20) + (double)pairs.size() * (mul_cost(l) + 10) + terms * (2 * l + 10) +
                    (double)words.size() * (mul_cost(l) + 20));
}

// Depth one in closed form: ζ(s) and ζ(-s) = -(1 - 2^(1-s)) ζ(s), ζ(-1) = -log 2.
bool depth_one(arb_t out, const SignedWord& s, slong prec) {
    if (s.size() != 1) return false;
    slong wp = prec + 20;
    long m = std::abs(s[0]);
    if (s[0] > 0) {
        arb_zeta_ui(out, (ulong)m, wp);
    } else if (m == 1) {
        arb_const_log2(out, wp);
        arb_neg(out, out);
    } else {
        arb_t t;
        arb_init(t);
        arb_zeta_ui(out, (ulong)m, wp);
        arb_one(t);
        arb_mul_2exp_si(t, t, 1 - m);
        arb_sub_ui(t, t, 1, wp);  // 2^(1-m) - 1
        arb_mul(out, out, t, wp);
        arb_clear(t);
    }
    arb_set_round(out, out, prec + 8);
    return true;
}

// ---------------------------------------------------------------- cache

struct CacheEntry {
    slong prec;
    arb_t v;
    CacheEntry() { arb_init(v); }
    ~CacheEntry() { arb_clear(v); }
};

// Immortal (never destroyed): a thread that released the GIL (a daemon thread, a pool worker) may still be
// evaluating while exit() runs the static destructors; destroying the cache under it crashed at shutdown.
std::mutex& cache_mu() {
    static std::mutex& m = *new std::mutex;
    return m;
}
std::map<SignedWord, std::unique_ptr<CacheEntry>>& cache() {
    static auto& c = *new std::map<SignedWord, std::unique_ptr<CacheEntry>>;
    return c;
}

bool cache_get(arb_t out, const SignedWord& s, slong prec) {
    std::lock_guard<std::mutex> lock(cache_mu());
    auto it = cache().find(s);
    if (it == cache().end() || it->second->prec < prec) return false;
    arb_set_round(out, it->second->v, prec + 4);
    return true;
}

void cache_put(const SignedWord& s, const arb_t v, slong prec) {
    std::lock_guard<std::mutex> lock(cache_mu());
    if (cache().size() > 200000) cache().clear();
    auto& slot = cache()[s];
    if (!slot) slot = std::make_unique<CacheEntry>();
    else if (slot->prec >= prec) return;
    slot->prec = prec;
    arb_set(slot->v, v);
}

}  // namespace

void clear_cache() {
    std::lock_guard<std::mutex> lock(cache_mu());
    cache().clear();
}

MzvMethod mzv_choose(const std::vector<SignedWord>& words, slong prec) {
    for (auto& s : words)
        for (int x : s)
            if (x < 0) return MzvMethod::Holder;  // Akhilesh's series is for positive indices
    slong P = prec + 32;
    return predicted_cost(words, P, MzvMethod::Akhilesh) < predicted_cost(words, P, MzvMethod::Holder)
               ? MzvMethod::Akhilesh : MzvMethod::Holder;
}

double mzv_cost(const std::vector<SignedWord>& words, slong prec, MzvMethod method) {
    if (method == MzvMethod::Auto) method = mzv_choose(words, prec);
    return predicted_cost(words, prec + 32, method);
}

void mzv_batch(arb_ptr out, const std::vector<SignedWord>& words, slong prec, MzvMethod method) {
    WOLFSYMB_CITE("BBBL2001");
    if (prec < 2) prec = 2;
    std::vector<size_t> pending;
    for (size_t w = 0; w < words.size(); ++w) {
        check_word(words[w]);
        if (words[w].empty()) { arb_one(out + w); continue; }
        if (depth_one(out + w, words[w], prec)) continue;
        if (method == MzvMethod::Auto && cache_get(out + w, words[w], prec)) continue;
        pending.push_back(w);
    }
    // Words whose values are small need more absolute precision: rerun the
    // ones that miss the target with the deficit added.
    // The evaluator: Akhilesh's double tails or the Hölder convolution, by
    // predicted cost unless the caller fixes it (alternating sums: Hölder).
    bool use_cache = method == MzvMethod::Auto;
    if (method == MzvMethod::Auto) {
        std::vector<SignedWord> todo;
        for (size_t w : pending) todo.push_back(words[w]);
        method = todo.empty() ? MzvMethod::Holder : mzv_choose(todo, prec);
    }
    if (method == MzvMethod::Akhilesh)
        for (size_t w : pending)
            for (int x : words[w])
                if (x < 0) throw UnsupportedDomainError("zeta: Akhilesh's series needs positive indices");
    std::vector<slong> need(words.size(), 0);
    for (size_t w : pending) {
        size_t k = mzv_to_letters(words[w]).size();
        need[w] = prec + (method == MzvMethod::Akhilesh ? guard_bits_akhilesh(k, prec) : guard_bits(k, prec));
    }
    for (int attempt = 0; !pending.empty(); ++attempt) {
        if (attempt > 12) throw NumericalPrecisionError("zeta: could not reach the requested accuracy");
        slong P = 0;
        std::vector<SignedWord> batch;
        for (size_t w : pending) {
            P = std::max(P, need[w]);
            batch.push_back(words[w]);
        }
        arb_ptr res = _arb_vec_init((slong)batch.size());
        if (method == MzvMethod::Akhilesh) akhilesh_kernel(res, batch, P);
        else kernel(res, batch, P);
        std::vector<size_t> again;
        for (size_t i = 0; i < pending.size(); ++i) {
            size_t w = pending[i];
            slong acc = arb_rel_accuracy_bits(res + i);
            if (acc >= prec || arb_is_exact(res + i)) {
                arb_set_round(out + w, res + i, prec + 4);
                if (use_cache) cache_put(words[w], res + i, acc);
            } else {
                need[w] = P + (prec - std::max<slong>(acc, 0)) + 16;
                again.push_back(w);
            }
        }
        _arb_vec_clear(res, (slong)batch.size());
        pending.swap(again);
    }
}

void mzv(arb_t out, const SignedWord& s, slong prec, MzvMethod method) { mzv_batch(out, {s}, prec, method); }

}  // namespace polylog
}  // namespace wolfsymb
