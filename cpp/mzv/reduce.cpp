#include "mzv/reduce.hpp"
#include "core/cite.hpp"
#include "core/scope_exit.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <fstream>
#include <functional>
#include <thread>
#include <cstring>
#include <map>
#include <mutex>
#include <string_view>
#include <unordered_map>

#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <flint/nmod.h>
#include <flint/nmod_mat.h>
#include <flint/ulong_extras.h>

#include "core/deadline.hpp"
#include "core/pool.hpp"
#include "core/threads.hpp"
#include "eta/eta.hpp"
#include "eta/packet.hpp"
#include "expr/ops.hpp"
#include "poly/poly.hpp"

namespace wolfsymb {

namespace {

// Iterated-integral words over the alphabet {0, 1, -1}: with signs σ_j (a negative
// index is σ_j = -1) and a_j = σ_1 ... σ_j,
//   ζ(s; σ) = (-1)^k G(0^(|s1|-1), a_1, ..., 0^(|sk|-1), a_k; 1),
// and the G-functions multiply by the shuffle product (for MZVs: x0 = 0, x1 = 1).
using Bits = std::vector<char>;
using Row = std::vector<std::pair<int, long>>;

Bits to_bits(const ZetaWord& w) {
    Bits b;
    char a = 1;
    for (int s : w) {
        if (s < 0) a = (char)-a;
        b.insert(b.end(), (size_t)(std::abs(s) - 1), 0);
        b.push_back(a);
    }
    return b;
}

ZetaWord from_bits(const Bits& b) {
    ZetaWord w;
    int run = 0;
    char prev = 1;
    for (char c : b) {
        ++run;
        if (c) {
            w.push_back(c == prev ? run : -run);
            prev = c;
            run = 0;
        }
    }
    return w;
}

long binom_si(int n, int k) {
    if (k < 0 || k > n) return 0;
    if (k > n - k) k = n - k;
    long r = 1;
    for (int i = 1; i <= k; ++i) r = r * (n - k + i) / i;
    return r;
}

// Fast block-binomial shuffle directly in ZetaWord space: groups consecutive 0-bits
// before each nonzero letter (+-1), avoiding permuting identical 0-bits.
std::map<ZetaWord, long> shuffle_words(const ZetaWord& wa, const ZetaWord& wb) {
    if (wa.empty()) return {{wb, 1}};
    if (wb.empty()) return {{wa, 1}};
    const size_t da = wa.size(), db = wb.size();
    std::vector<int> za(da), zb(db);
    std::vector<char> ea(da), eb(db);
    char ca = 1, cb = 1;
    for (size_t i = 0; i < da; ++i) {
        if (wa[i] < 0) ca = (char)-ca;
        za[i] = std::abs(wa[i]) - 1;
        ea[i] = ca;
    }
    for (size_t j = 0; j < db; ++j) {
        if (wb[j] < 0) cb = (char)-cb;
        zb[j] = std::abs(wb[j]) - 1;
        eb[j] = cb;
    }
    std::map<ZetaWord, long> out;
    ZetaWord cur;
    cur.reserve(da + db);
    std::function<void(size_t, int, size_t, int, char, long)> rec =
        [&](size_t ia, int rza, size_t ib, int rzb, char prev, long mult) {
            if (ia == da) {
                size_t old_sz = cur.size();
                char p = prev;
                for (size_t j = ib; j < db; ++j) {
                    int z = (j == ib) ? rzb : zb[j];
                    int s = z + 1;
                    cur.push_back(eb[j] == p ? s : -s);
                    p = eb[j];
                }
                out[cur] += mult;
                cur.resize(old_sz);
                return;
            }
            if (ib == db) {
                size_t old_sz = cur.size();
                char p = prev;
                for (size_t i = ia; i < da; ++i) {
                    int z = (i == ia) ? rza : za[i];
                    int s = z + 1;
                    cur.push_back(ea[i] == p ? s : -s);
                    p = ea[i];
                }
                out[cur] += mult;
                cur.resize(old_sz);
                return;
            }
            int next_za = (ia + 1 < da) ? za[ia + 1] : 0;
            for (int k = 0; k <= rzb; ++k) {
                int s = rza + k + 1;
                cur.push_back(ea[ia] == prev ? s : -s);
                rec(ia + 1, next_za, ib, rzb - k, ea[ia], mult * binom_si(rza + k, rza));
                cur.pop_back();
            }
            int next_zb = (ib + 1 < db) ? zb[ib + 1] : 0;
            for (int k = 0; k <= rza; ++k) {
                int s = rzb + k + 1;
                cur.push_back(eb[ib] == prev ? s : -s);
                rec(ia, rza - k, ib + 1, next_zb, eb[ib], mult * binom_si(rzb + k, rzb));
                cur.pop_back();
            }
        };
    rec(0, za[0], 0, zb[0], 1, 1);
    return out;
}

bool convergent(const ZetaWord& w) { return !w.empty() && w[0] != 1; }

// Words of weight w (signed at level 2), only convergent ones if asked.
std::vector<ZetaWord> compositions(int w, bool conv, int level) {
    std::vector<ZetaWord> out;
    ZetaWord cur;
    std::function<void(int)> rec = [&](int left) {
        if (left == 0) {
            if (!conv || convergent(cur)) out.push_back(cur);
            return;
        }
        for (int s = 1; s <= left; ++s)
            for (int sign : {1, -1}) {
                if (sign < 0 && level < 2) continue;
                cur.push_back(sign * s);
                rec(left - s);
                cur.pop_back();
            }
    };
    rec(w);
    return out;
}

bool alternating(const ZetaWord& w) {
    for (int s : w)
        if (s < 0) return true;
    return false;
}

// Column order: least preferred irreducible candidates first, so that Gaussian
// elimination (pivots on the leftmost columns) leaves the preferred ones free.
// The MZV Data Mine basis (Blümlein, Broadhurst, Vermaseren) through weight 13,
// as in the z13 tables of the QSC prototypes; preferred over every heuristic.
int datamine_rank(const ZetaWord& w) {
    static const std::vector<ZetaWord>& basis = *new std::vector<ZetaWord>{  // immortal (see reduce_mu)
        {2}, {3}, {5}, {7}, {5, 3}, {9}, {7, 3}, {11}, {5, 3, 3}, {9, 3}, {6, 4, 1, 1}, {13}, {7, 3, 3}, {5, 5, 3}};
    auto it = std::find(basis.begin(), basis.end(), w);
    return it == basis.end() ? -1 : (int)(it - basis.begin());
}

bool less_preferred(const ZetaWord& a, const ZetaWord& b) {
    if (alternating(a) != alternating(b)) return alternating(a);  // MZVs stay in the basis of Euler sums
    int ra = datamine_rank(a), rb = datamine_rank(b);
    if (ra != rb) return ra < rb;  // Data Mine words last (free), others by the heuristic
    if (a.size() != b.size()) return a.size() > b.size();  // lower depth is preferred
    auto negs = [](const ZetaWord& w) { return std::count_if(w.begin(), w.end(), [](int s) { return s < 0; }); };
    if (negs(a) != negs(b)) return negs(a) > negs(b);
    auto odd = [](const ZetaWord& w) {
        for (int s : w)
            if (std::abs(s) % 2 == 0 || std::abs(s) < 3) return false;
        return true;
    };
    if (odd(a) != odd(b)) return !odd(a);
    return a < b;  // larger first entries are preferred: ζ(5,3) over ζ(3,5)
}

// A weight read from the disk cache lazily: the generators at once, the word index on the first lookup of that
// weight, and the coefficients of a word when it is first reduced.
struct LazyWeight {
    std::string path;
    size_t body = 0;                                // offset of the reduction count in the file
    bool indexed = false;
    const char* data = nullptr;                     // the file, memory-mapped once indexed (pages stay file-backed:
    size_t size = 0;                                // a weight-20 table is ~0.8 GB of text)
    std::string fallback;                           // read into memory where mmap is unavailable
    std::unordered_map<std::string, size_t> where;  // word key -> offset of its term count in buf
};

struct State {
    int level = 1;                                  // 1: MZVs, 2: Euler sums
    int done = 0;                                   // weights computed
    std::vector<ZetaWord> gens;                     // generators in order of discovery
    std::map<ZetaWord, std::vector<ZetaTerm>> red;  // reductions of every convergent word computed or parsed
    std::map<int, LazyWeight> lazy;                 // weights loaded from disk, parsed on demand
};

// The tables are immortal (never destroyed): threads that released the GIL may still reduce while exit() runs the
// static destructors.
std::mutex& reduce_mu() {
    static std::mutex& m = *new std::mutex;
    return m;
}

State& state(int level) {
    static State& s1 = *new State;
    static State& s2 = *new State;
    s2.level = 2;
    return level == 1 ? s1 : s2;
}

long fibonacci(int n) {
    long a = 0, b = 1;
    for (int i = 0; i < n; ++i) { long t = a + b; a = b; b = t; }
    return a;
}

// Stuffle regularisation: a word as a polynomial in T = ζ(1) (T = log N + γ for
// the truncated sums) with convergent coefficients (the same algebra as for η_1).
using TPoly = std::map<int, std::map<ZetaWord, Num>>;

TPoly reg_poly(const ZetaWord& w, std::map<ZetaWord, TPoly>&) {
    TPoly out;
    auto parts = eta_regularize(w);
    for (size_t k = 0; k < parts.size(); ++k)
        if (!parts[k].empty()) out[(int)k] = parts[k];
    return out;
}

// Shuffle regularisation (G(1; 1) = 0): (1) ш (1^(j-1) rest) = j (1^j rest) + (fewer leading letters 1).
std::map<ZetaWord, Num> shuffle_reg(const ZetaWord& w, std::map<ZetaWord, std::map<ZetaWord, Num>>& memo) {
    if (w.empty() || w[0] != 1) return {{w, Num(1)}};
    auto it = memo.find(w);
    if (it != memo.end()) return it->second;
    size_t j = 0;
    while (j < w.size() && w[j] == 1) ++j;
    ZetaWord x(w.begin() + 1, w.end());
    std::map<ZetaWord, Num> out;
    for (auto& [y, n] : shuffle_words(ZetaWord{1}, x)) {
        if (y == w) continue;
        for (auto& [z, v] : shuffle_reg(y, memo)) out[z] += -(Num(n) * v);
    }
    for (auto& [z, v] : out) v = v / Num((long)j);
    memo.emplace(w, out);
    return out;
}

// A row with rational coefficients, scaled to integers.
std::map<ZetaWord, long> integer_row(const std::map<ZetaWord, Num>& r) {
    fmpz_t l;
    fmpz_init_set_ui(l, 1);
    for (auto& [z, v] : r) fmpz_lcm(l, l, fmpq_denref(v.re()));
    Num L(l);
    fmpz_clear(l);
    std::map<ZetaWord, long> ri;
    for (auto& [z, v] : r) {
        Num t = v * L;
        if (t.is_zero()) continue;
        if (!t.fits_si()) throw Error("InternalError", "E_INTERNAL", "zeta reduction: coefficient overflow");
        ri[z] = t.get_si();
    }
    return ri;
}

// ---- modular solvers: word column j = sum_f coef[j][f] * (free column f)

constexpr int kSparseColumns = 1500;

struct ModSolution {
    std::vector<int> free_cols;              // increasing
    std::vector<std::vector<ulong>> coef;    // per word column (pivots and free words)
};

ulong to_mod(long v, ulong p) { return v >= 0 ? (ulong)v % p : p - ((ulong)(-v) % p); }

ModSolution extract(const std::vector<int>& pivot_col, const std::vector<std::vector<std::pair<int, ulong>>>& reduced,
                    int C, int nw, ulong p) {
    // reduced[i]: pivot row i, leading 1 at pivot_col[i], other entries in free columns only.
    ModSolution sol;
    std::vector<char> is_pivot(C, 0);
    for (int c : pivot_col) is_pivot[c] = 1;
    for (int j = 0; j < C; ++j)
        if (!is_pivot[j]) sol.free_cols.push_back(j);
    std::vector<int> fpos(C, -1);
    for (size_t f = 0; f < sol.free_cols.size(); ++f) fpos[sol.free_cols[f]] = (int)f;
    sol.coef.assign(nw, std::vector<ulong>(sol.free_cols.size(), 0));
    for (size_t i = 0; i < pivot_col.size(); ++i) {
        int j = pivot_col[i];
        if (j >= nw) continue;
        for (auto& [c, v] : reduced[i])
            if (c != j) sol.coef[j][fpos[c]] = n_negmod(v, p);
    }
    for (size_t f = 0; f < sol.free_cols.size(); ++f)
        if (sol.free_cols[f] < nw) sol.coef[sol.free_cols[f]][f] = 1;
    return sol;
}

ModSolution solve_dense(const std::vector<std::vector<std::pair<int, long>>>& rows, int C, long target_free, ulong p) {
    // Batched elimination: keep an echelon basis, add a batch of rows, re-reduce.
    nmod_mat_t M;
    long rank = 0;
    nmod_mat_init(M, 0, C, p);
    auto clear_m = scope_exit([&] { nmod_mat_clear(M); });  // M is re-initialised in the loop; this clears the last one
    size_t next = 0;
    while (next < rows.size() && C - rank > target_free) {
        check_deadline();
        size_t batch = std::min(rows.size() - next, (size_t)std::max(64, C / 2));
        nmod_mat_t B;
        nmod_mat_init(B, rank + (slong)batch, C, p);
        for (slong i = 0; i < rank; ++i)
            for (slong j = 0; j < C; ++j) nmod_mat_entry(B, i, j) = nmod_mat_entry(M, i, j);
        for (size_t k = 0; k < batch; ++k)
            for (auto& [c, v] : rows[next + k])
                nmod_mat_entry(B, rank + (slong)k, c) = n_addmod(nmod_mat_entry(B, rank + (slong)k, c), to_mod(v, p), p);
        next += batch;
        rank = nmod_mat_rref(B);
        nmod_mat_clear(M);
        nmod_mat_init(M, rank, C, p);
        for (slong i = 0; i < rank; ++i)
            for (slong j = 0; j < C; ++j) nmod_mat_entry(M, i, j) = nmod_mat_entry(B, i, j);
        nmod_mat_clear(B);
    }
    std::vector<int> pivot_col(rank);
    std::vector<std::vector<std::pair<int, ulong>>> reduced(rank);
    for (slong i = 0, j = 0; i < rank; ++i) {
        while (nmod_mat_entry(M, i, j) == 0) ++j;
        pivot_col[i] = (int)j;
        for (slong c = j; c < C; ++c)
            if (nmod_mat_entry(M, i, c)) reduced[i].push_back({(int)c, nmod_mat_entry(M, i, c)});
    }
    int nw = C;  // the caller only reads word columns
    return extract(pivot_col, reduced, C, nw, p);
}

// Online sparse echelon form: each relation is reduced by the pivots met at its
// leading column and becomes a new pivot when something is left. The first prime
// records which rows were independent; later primes process only those.
ModSolution solve_sparse(std::vector<std::vector<std::pair<int, long>>>& rows, int C, long target_free, ulong p,
                         std::vector<size_t>& used, bool first, const std::function<bool(size_t)>& more) {
    nmod_t mod;
    nmod_init(&mod, p);
    using SRow = std::vector<std::pair<int, ulong>>;
    std::vector<int> pivot_of(C, -1);
    std::vector<SRow> piv;
    std::vector<int> pivot_col;
    std::vector<ulong> dense(C, 0);
    std::vector<char> touched(C, 0);
    std::vector<int> nz;
    auto insert = [&](const std::vector<std::pair<int, long>>& row) -> bool {
        nz.clear();
        for (auto& [c, v] : row) {
            ulong x = to_mod(v, p);
            if (!x) continue;
            if (!touched[c]) { touched[c] = 1; nz.push_back(c); }
            dense[c] = n_addmod(dense[c], x, p);
        }
        std::make_heap(nz.begin(), nz.end(), std::greater<int>());
        bool added = false;
        while (!nz.empty()) {
            std::pop_heap(nz.begin(), nz.end(), std::greater<int>());
            int c = nz.back();
            nz.pop_back();
            touched[c] = 0;
            ulong v = dense[c];
            if (!v) continue;
            if (pivot_of[c] >= 0) {  // dense -= v * pivot row (leading 1)
                dense[c] = 0;
                for (auto& [d, x] : piv[pivot_of[c]]) {
                    if (d == c) continue;
                    if (!touched[d]) { touched[d] = 1; nz.push_back(d); std::push_heap(nz.begin(), nz.end(), std::greater<int>()); }
                    dense[d] = nmod_sub(dense[d], nmod_mul(v, x, mod), mod);
                }
                continue;
            }
            // New pivot at c: normalise and store the remaining entries.
            ulong inv = n_invmod(v, p);
            SRow r{{c, 1}};
            dense[c] = 0;
            std::sort(nz.begin(), nz.end());
            for (int d : nz) {
                touched[d] = 0;
                if (dense[d]) r.push_back({d, nmod_mul(dense[d], inv, mod)});
                dense[d] = 0;
            }
            nz.clear();
            pivot_of[c] = (int)piv.size();
            piv.push_back(std::move(r));
            pivot_col.push_back(c);
            added = true;
        }
        return added;
    };
    if (first) {
        used.clear();
        for (size_t k = 0; C - (long)piv.size() > target_free; ++k) {
            if (k == rows.size() && !more((size_t)std::max(256, C / 4))) break;
            if (k >= rows.size()) break;
            check_deadline();
            if (insert(rows[k])) used.push_back(k);
        }
    } else {
        for (size_t k : used) {
            check_deadline();
            insert(rows[k]);
        }
    }
    if (std::getenv("WOLFSYMB_ZETA_DEBUG")) {
        size_t tot = 0, mx = 0;
        for (auto& r : piv) { tot += r.size(); mx = std::max(mx, r.size()); }
        fprintf(stderr, "  pivots %zu, columns %d, mean row %.0f, max %zu\n", piv.size(), C,
                piv.empty() ? 0.0 : (double)tot / piv.size(), mx);
    }
    // Back substitution, right to left: afterwards each pivot row holds its pivot and free columns.
    std::vector<size_t> order(piv.size());
    for (size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return pivot_col[a] > pivot_col[b]; });
    for (size_t i : order) {
        SRow& r = piv[i];
        int c0 = pivot_col[i];
        std::vector<int> cols;
        for (auto& [d, x] : r) { dense[d] = x; cols.push_back(d); }
        for (auto& [d, x] : SRow(r)) {
            if (d == c0 || pivot_of[d] < 0) continue;
            ulong v = dense[d];
            if (!v) continue;
            dense[d] = 0;
            for (auto& [e, y] : piv[pivot_of[d]]) {
                if (e == d) continue;
                if (!dense[e]) cols.push_back(e);
                dense[e] = nmod_sub(dense[e], nmod_mul(v, y, mod), mod);
            }
        }
        std::sort(cols.begin(), cols.end());
        cols.erase(std::unique(cols.begin(), cols.end()), cols.end());
        SRow out;
        for (int d : cols) {
            if (dense[d] && (d == c0 || pivot_of[d] < 0)) out.push_back({d, dense[d]});
            dense[d] = 0;
        }
        r = std::move(out);
    }
    return extract(pivot_col, piv, C, C, p);
}

std::map<ZetaWord, long> word_product(const std::vector<ZetaWord>& factors) {
    std::map<ZetaWord, long> acc{{ZetaWord{}, 1}};
    for (const ZetaWord& f : factors) {
        std::map<ZetaWord, long> next;
        for (auto& [w, n] : acc)
            for (auto& [x, m] : stuffle(w, f)) next[x] += n * m;
        acc = std::move(next);
    }
    return acc;
}

// ---- counters and progress (zeta_stats)
std::mutex& stats_mu() {
    static std::mutex& m = *new std::mutex;
    return m;
}
std::map<std::string, double>& stats_map() {
    static auto& m = *new std::map<std::string, double>;
    return m;
}
void count(const std::string& key, double by = 1) {
    std::lock_guard<std::mutex> lock(stats_mu());
    stats_map()[key] += by;
}
void set_stat(const std::string& key, double v) {
    std::lock_guard<std::mutex> lock(stats_mu());
    stats_map()[key] = v;
}

// Table builds are rare, long and parallel: they use every hardware thread ($WOLFSYMB_TABLE_THREADS overrides),
// whatever the general thread setting (which defaults to at most 8).
int table_threads() {
    if (const char* e = std::getenv("WOLFSYMB_TABLE_THREADS")) {
        int n = std::atoi(e);
        if (n >= 1) return n;
    }
    return std::max({1, get_threads(), (int)std::thread::hardware_concurrency()});
}

// Progress lines on stderr for builds of weight >= 12 ($WOLFSYMB_PROGRESS=0 silences them, =1 shows all weights).
bool progress_on(int w) {
    const char* e = std::getenv("WOLFSYMB_PROGRESS");
    if (e && *e) return e[0] != '0' && (w >= 12 || e[0] == '1');
    return w >= 12;
}
void progress(int level, int w, const char* phase, std::chrono::steady_clock::time_point t0, const std::string& extra = "") {
    set_stat("build_in_progress_weight", w);
    if (!progress_on(w)) return;
    double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    fprintf(stderr, "[wolfsymb] %s table weight %d: %s%s%s (%.1f s, %d threads)\n", level > 1 ? "Euler-sum" : "MZV", w,
            phase, extra.empty() ? "" : ", ", extra.c_str(), s, table_threads());
    fflush(stderr);
}

void compute_weight(State& S, int w) {
    // Columns: words (least preferred first), then products of lower generators.
    const int level = S.level;
    const auto build_t0 = std::chrono::steady_clock::now();
    progress(level, w, "relation generation", build_t0);
    std::vector<ZetaWord> words = compositions(w, true, level);
    if (words.empty()) { return; }
    std::sort(words.begin(), words.end(), less_preferred);
    // Duality (MZVs) merges each word with its dual: one column per pair, represented by
    // the more preferred word; the elimination works on these columns only.
    std::vector<int> repr(words.size());
    {
        std::map<ZetaWord, int> idx;
        for (size_t i = 0; i < words.size(); ++i) idx[words[i]] = (int)i;
        for (size_t i = 0; i < words.size(); ++i) {
            repr[i] = (int)i;
            if (level > 1) continue;
            Bits b = to_bits(words[i]), d(b.rbegin(), b.rend());
            for (auto& c : d) c = (char)(1 - c);
            repr[i] = std::max((int)i, idx.at(from_bits(d)));
        }
    }
    std::vector<int> col_word;  // column -> word index of its representative
    std::vector<int> ccol(words.size());
    for (size_t i = 0; i < words.size(); ++i)
        if (repr[i] == (int)i) { ccol[i] = (int)col_word.size(); col_word.push_back((int)i); }
    for (size_t i = 0; i < words.size(); ++i) ccol[i] = ccol[repr[i]];
    std::map<ZetaWord, int> col;
    for (size_t i = 0; i < words.size(); ++i) col[words[i]] = ccol[i];
    std::vector<std::vector<int>> monos;  // sorted generator indices, total weight w, at least two factors
    std::vector<int> gw;
    for (auto& g : S.gens) gw.push_back((int)eta_weight(g));
    std::vector<int> cur;
    std::function<void(size_t, int)> rec = [&](size_t from, int left) {
        if (left == 0) {
            if (cur.size() >= 2) monos.push_back(cur);
            return;
        }
        for (size_t g = from; g < S.gens.size(); ++g) {
            if (gw[g] > left) continue;
            cur.push_back((int)g);
            rec(g, left - gw[g]);
            cur.pop_back();
        }
    };
    rec(0, w);
    const int nw = (int)col_word.size(), C = nw + (int)monos.size();

    // Relations as integer rows.
    const int n_threads = table_threads();
    std::vector<Row> rows;
    auto make_row = [&](const std::map<ZetaWord, long>& r) -> Row {
        Row row;
        for (auto& [x, n] : r)
            if (n != 0) row.push_back({col.at(x), n});
        return row;
    };
    auto emit = [&](const std::map<ZetaWord, long>& r) {
        Row row = make_row(r);
        if (!row.empty()) rows.push_back(std::move(row));
    };
    if (!monos.empty()) {
        std::vector<Row> mono_rows(monos.size());
        int nt = std::min<int>(n_threads, (int)monos.size());
        std::atomic<size_t> next_i{0};
        parallel_for(nt, [&](int) {
            for (;;) {
                size_t i = next_i.fetch_add(1, std::memory_order_relaxed);
                if (i >= monos.size()) break;
                std::vector<ZetaWord> fs;
                fs.reserve(monos[i].size());
                for (int g : monos[i]) fs.push_back(S.gens[g]);
                Row row{{nw + (int)i, 1}};
                for (auto& [x, n] : word_product(fs)) row.push_back({col.at(x), -n});
                mono_rows[i] = std::move(row);
            }
        });
        for (auto& row : mono_rows) rows.push_back(std::move(row));
    }
    if (level > 1)  // doubling: sum over all signs of ζ(s; σ) = 2^(k - |s|) ζ(s), for s1 >= 2
        for (const ZetaWord& x : compositions(w, true, 1)) {
            std::map<ZetaWord, long> r;
            long scale = 1L << (w - (long)x.size());
            for (long mask = 0; mask < (1L << x.size()); ++mask) {
                ZetaWord y = x;
                for (size_t j = 0; j < x.size(); ++j)
                    if (mask >> j & 1) y[j] = -y[j];
                r[y] += scale;
            }
            r[x] -= 1;
            emit(r);
        }
    {
        std::vector<ZetaWord> hoff_words = compositions(w - 1, true, level);
        std::vector<Row> hoff_rows(hoff_words.size());
        int nt = std::max(1, std::min<int>(n_threads, (int)hoff_words.size()));
        std::atomic<size_t> next_i{0};
        parallel_for(nt, [&](int) {
            for (;;) {
                size_t idx = next_i.fetch_add(1, std::memory_order_relaxed);
                if (idx >= hoff_words.size()) break;
                const ZetaWord& b = hoff_words[idx];
                std::map<ZetaWord, long> r;
                for (auto& [x, n] : stuffle(ZetaWord{1}, b))
                    if (convergent(x)) r[x] += n;
                for (auto& [y, n] : shuffle_words(ZetaWord{1}, b))
                    if (convergent(y)) r[y] -= n;
                hoff_rows[idx] = make_row(r);
            }
        });
        for (auto& row : hoff_rows)
            if (!row.empty()) rows.push_back(std::move(row));
    }

    if (level > 1) {
        // Generalised doubling (regularised distribution): halving the cutoff shifts T -> T - log 2, so
        //   sum_σ reg ζ(s; σ) = 2^(k - |s|) P_s(-log 2),  -log 2 = ζ(-1),  for s1 = 1.
        std::map<ZetaWord, TPoly> memo;
        for (const ZetaWord& x : compositions(w, false, 1)) {
            if (x[0] != 1) continue;
            std::map<ZetaWord, Num> r;
            for (long mask = 0; mask < (1L << x.size()); ++mask) {
                ZetaWord y = x;
                for (size_t j = 0; j < x.size(); ++j)
                    if (mask >> j & 1) y[j] = -y[j];
                TPoly py = reg_poly(y, memo);  // (keep the temporary alive while iterating)
                for (auto& [z, v] : py[0]) r[z] += v;
            }
            Num scale = Num(1) / Num(1L << (w - (long)x.size()));
            for (auto& [k, c] : reg_poly(x, memo))
                for (auto& [z, v] : c) {
                    std::vector<ZetaWord> fs(k, ZetaWord{-1});
                    fs.push_back(z);
                    for (auto& [y, n] : word_product(fs)) r[y] += -(scale * v * Num(n));
                }
            emit(integer_row(r));
        }
        // Regularised double shuffle (Ihara–Kaneko–Zagier): reg_ш(w1 ш w0 - w1 * w0) = 0 for divergent w1
        // and convergent w0 (w1 = (1) is Hoffman's relation, emitted above).
        std::map<ZetaWord, std::map<ZetaWord, Num>> smemo;
        for (int wa = 2; wa < w; ++wa)
            for (const ZetaWord& a : compositions(wa, false, level)) {
                if (a[0] != 1) continue;
                for (const ZetaWord& b : compositions(w - wa, true, level)) {
                    check_deadline();
                    std::map<ZetaWord, Num> r;
                    for (auto& [x, n] : shuffle_words(a, b))
                        for (auto& [z, v] : shuffle_reg(x, smemo)) r[z] += Num(n) * v;
                    for (auto& [x, n] : stuffle(a, b))
                        for (auto& [z, v] : shuffle_reg(x, smemo)) r[z] += -(Num(n) * v);
                    emit(integer_row(r));
                }
            }
    }
    // Double shuffle relations, generated lazily with short first factors first: the
    // sparse solver asks for more only while the rank is short.
    std::vector<std::vector<ZetaWord>> comps(w + 1);
    for (int k = 1; k <= w; ++k) comps[k] = compositions(k, true, level);
    int ds_wa = level > 1 ? 1 : 2;
    size_t ds_ia = 0, ds_ib = 0;
    std::function<bool(size_t)> more_rows = [&](size_t want) -> bool {
        size_t start = rows.size();
        const size_t chunk_cap = std::min<size_t>(want, 16384);
        while (rows.size() - start < want) {
            check_deadline();
            size_t need = std::min<size_t>(want - (rows.size() - start), chunk_cap);
            std::vector<std::pair<const ZetaWord*, const ZetaWord*>> batch_pairs;
            batch_pairs.reserve(need);
            while (batch_pairs.size() < need) {
                if (2 * ds_wa > w) break;
                const auto& A = comps[ds_wa];
                const auto& B = comps[w - ds_wa];
                if (ds_ia >= A.size()) { ++ds_wa; ds_ia = ds_ib = 0; continue; }
                if (ds_ib >= B.size()) { ++ds_ia; ds_ib = 0; continue; }
                const ZetaWord& a = A[ds_ia];
                const ZetaWord& b = B[ds_ib++];
                if (ds_wa * 2 == w && b < a) continue;
                batch_pairs.push_back({&a, &b});
            }
            if (batch_pairs.empty()) return rows.size() > start;
            std::vector<Row> batch_rows(batch_pairs.size());
            int nt = std::max(1, std::min<int>(n_threads, (int)batch_pairs.size()));
            std::atomic<size_t> next_i{0};
            parallel_for(nt, [&](int) {
                for (;;) {
                    size_t idx = next_i.fetch_add(1, std::memory_order_relaxed);
                    if (idx >= batch_pairs.size()) break;
                    const ZetaWord& a = *batch_pairs[idx].first;
                    const ZetaWord& b = *batch_pairs[idx].second;
                    std::map<ZetaWord, long> r;
                    for (auto& [x, n] : stuffle(a, b)) r[x] += n;
                    for (auto& [x, n] : shuffle_words(a, b)) r[x] -= n;
                    batch_rows[idx] = make_row(r);
                }
            });
            for (auto& row : batch_rows)
                if (!row.empty()) rows.push_back(std::move(row));
            if (2 * ds_wa > w) return rows.size() > start;
        }
        return true;
    };

    progress(level, w, "row reduction", build_t0,
             std::to_string(rows.size()) + " rows so far, " + std::to_string(C) + " columns");
    // Row reduction modulo primes; CRT and rational reconstruction of the
    // pivot words as combinations of the free columns; exact check over Q.
    const long target_free = level > 1 ? fibonacci(w + 1) : zeta_dimension(w);
    std::vector<int> free_cols;
    std::vector<std::vector<fmpz>> res;  // per word column, per free column: CRT residue
    fmpz_t modulus;
    fmpz_init_set_ui(modulus, 1);
    std::vector<std::vector<Num>> last;  // previous reconstruction
    ulong p = (UWORD(1) << 62);
    std::vector<std::vector<Num>> result;
    std::vector<size_t> used;  // independent rows found by the first prime (sparse path)
    const bool sparse = C > kSparseColumns;
    if (!sparse)
        while (more_rows(SIZE_MAX)) {}
    // Round 0 fixes the independent rows (sparse path); later primes run in parallel batches.
    auto absorb = [&](const ModSolution& sol, ulong pr, bool first_round) -> bool {
        const std::vector<int>& fc = sol.free_cols;
        for (int j = nw; j < C; ++j)
            if (!std::binary_search(fc.begin(), fc.end(), j))
                throw Error("InternalError", "E_INTERNAL", "zeta reduction: products of generators are dependent");
        if (first_round) {
            free_cols = fc;
            res.assign(nw, std::vector<fmpz>(fc.size()));
            for (auto& r : res)
                for (auto& x : r) fmpz_init(&x);
        } else if (fc != free_cols) {
            return false;  // an unlucky prime: skip it
        }
        fmpz_t r;
        fmpz_init(r);
        for (int j = 0; j < nw; ++j)
            for (size_t f = 0; f < fc.size(); ++f) {
                fmpz_CRT_ui(r, &res[j][f], modulus, sol.coef[j][f], pr, 0);  // non-negative residues for reconstruction
                fmpz_set(&res[j][f], r);
            }
        fmpz_clear(r);
        fmpz_mul_ui(modulus, modulus, pr);
        // Reconstruct; stop when two successive reconstructions agree.
        std::vector<std::vector<Num>> now(nw, std::vector<Num>(fc.size()));
        fmpq_t q;
        fmpq_init(q);
        bool ok = true;
        for (int j = 0; j < nw && ok; ++j)
            for (size_t f = 0; f < fc.size() && ok; ++f) {
                if (!fmpq_reconstruct_fmpz(q, &res[j][f], modulus)) { ok = false; break; }
                fmpq_t zero;
                fmpq_init(zero);
                now[j][f] = Num(q, zero);
                fmpq_clear(zero);
            }
        fmpq_clear(q);
        if (ok && !last.empty() && now == last) { result = std::move(now); return true; }
        if (ok) last = std::move(now);
        return false;
    };
    auto solve = [&](ulong pr, bool first_round) {
        auto t0 = std::chrono::steady_clock::now();
        ModSolution sol = sparse ? solve_sparse(rows, C, target_free, pr, used, first_round, more_rows)
                                 : solve_dense(rows, C, target_free, pr);
        if (std::getenv("WOLFSYMB_ZETA_DEBUG"))
            fprintf(stderr, "weight %d prime: %.2f s, rows %zu used %zu\n", w,
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(), rows.size(), used.size());
        return sol;
    };
    p = n_nextprime(p, 1);
    bool done = absorb(solve(p, true), p, true);
    progress(level, w, "first prime done; reconstructing over further primes", build_t0);
    const int T = std::max(1, std::min(table_threads(), 16));
    for (int batch = 0; !done && batch < 32; ++batch) {
        std::vector<ulong> primes;
        for (int t = 0; t < T; ++t) primes.push_back(p = n_nextprime(p, 1));
        std::vector<ModSolution> sols(T);
        parallel_for(T, [&](int t) { sols[t] = solve(primes[t], false); });
        for (int t = 0; t < T && !done; ++t) done = absorb(sols[t], primes[t], false);
    }
    if (!result.empty() && (long)free_cols.size() == target_free) {
        // Certificate: the map satisfies every independent relation exactly over Q (rows are
        // theorems and determine the pivots, so the reduction is proved).
        std::vector<int> fpos(C, -1);
        for (size_t f = 0; f < free_cols.size(); ++f) fpos[free_cols[f]] = (int)f;
        auto value = [&](int c, size_t f) -> Num {
            if (c < nw) return result[c][f];
            return Num(fpos[c] == (int)f ? 1 : 0);  // a product column is its own basis element
        };
        const std::vector<size_t>* check = sparse ? &used : nullptr;
        size_t count = check ? check->size() : rows.size();
        for (size_t k = 0; k < count; ++k) {
            const Row& row = rows[check ? (*check)[k] : k];
            for (size_t f = 0; f < free_cols.size(); ++f) {
                Num acc(0);
                for (auto& [c, v] : row) acc += Num(v) * value(c, f);
                if (!acc.is_zero())
                    throw Error("InternalError", "E_INTERNAL", "zeta reduction: exact verification failed");
            }
        }
    }
    for (auto& r : res)
        for (auto& x : r) fmpz_clear(&x);
    fmpz_clear(modulus);
    if (result.empty()) throw Error("InternalError", "E_INTERNAL", "zeta reduction: reconstruction did not converge");
    if ((long)free_cols.size() != target_free)
        throw UnsupportedDomainError("zeta reduction: weight " + std::to_string(w) + " has " +
                                     std::to_string(free_cols.size()) + " basis elements, the dimension conjecture says " +
                                     std::to_string(target_free) + " (missing relations)");
    progress(level, w, "done", build_t0);
    set_stat("build_in_progress_weight", 0);
    // New generators: the free word columns.
    std::map<int, int> gen_of_col;
    for (int c : free_cols)
        if (c < nw) {
            gen_of_col[c] = (int)S.gens.size();
            S.gens.push_back(words[col_word[c]]);
        }
    for (size_t wi = 0; wi < words.size(); ++wi) {
        int j = ccol[wi];
        std::vector<ZetaTerm> terms;
        for (size_t f = 0; f < free_cols.size(); ++f) {
            if (result[j][f].is_zero()) continue;
            int c = free_cols[f];
            ZetaTerm t;
            t.gens = c < nw ? std::vector<int>{gen_of_col.at(c)} : monos[c - nw];
            t.coeff = result[j][f];
            terms.push_back(std::move(t));
        }
        S.red[words[wi]] = std::move(terms);
    }
}

// ---- disk cache: one text file per (level, weight), written once per machine.
// Directory: $WOLFSYMB_CACHE_DIR, else ~/.cache/wolfsymb; WOLFSYMB_NO_CACHE disables it.
// The format version changes whenever the basis choice or the relations change.
constexpr const char* kCacheVersion = "zeta-v1";

std::string cache_path(int level, int w) {
    if (std::getenv("WOLFSYMB_NO_CACHE")) return "";
    std::string dir;
    if (const char* d = std::getenv("WOLFSYMB_CACHE_DIR")) dir = d;
    else if (const char* h = std::getenv("HOME")) dir = std::string(h) + "/.cache/wolfsymb";
    else return "";
    std::error_code ec;
    std::filesystem::create_directories(dir, ec);
    if (ec) return "";
    return dir + "/" + kCacheVersion + "-L" + std::to_string(level) + "-w" + std::to_string(w) + ".txt";
}

void write_word(std::ostream& o, const ZetaWord& w) {
    o << w.size();
    for (int x : w) o << ' ' << x;
}

ZetaWord read_word(std::istream& in) {
    size_t n = 0;
    in >> n;
    ZetaWord w(n);
    for (auto& x : w) in >> x;
    return w;
}

void save_weight(const State& S, int w, size_t first_gen) {
    std::string path = cache_path(S.level, w);
    if (path.empty()) return;
    std::string tmp = path + ".tmp" + std::to_string((unsigned long)std::hash<std::thread::id>()(std::this_thread::get_id()));
    {
        std::ofstream o(tmp);
        if (!o) return;
        o << kCacheVersion << ' ' << S.level << ' ' << w << ' ' << first_gen << '\n';
        o << S.gens.size() - first_gen << '\n';
        for (size_t g = first_gen; g < S.gens.size(); ++g) { write_word(o, S.gens[g]); o << '\n'; }
        size_t count = 0;
        for (auto& [word, terms] : S.red)
            if ((int)eta_weight(word) == w) ++count;
        o << count << '\n';
        for (auto& [word, terms] : S.red) {
            if ((int)eta_weight(word) != w) continue;
            write_word(o, word);
            o << ' ' << terms.size();
            for (auto& t : terms) {
                o << ' ' << t.coeff.rational_str(t.coeff.re()) << ' ' << t.gens.size();
                for (int g : t.gens) o << ' ' << g;
            }
            o << '\n';
        }
        if (!o) return;
    }
    std::error_code ec;
    std::filesystem::rename(tmp, path, ec);
}

// ---- fast text parsing of the cache files (the iostream reader took 4 s for weights 10-18)
struct Cursor {
    const char* p;
    const char* end;
    void skip() { while (p < end && (*p == ' ' || *p == '\n' || *p == '\r' || *p == '\t')) ++p; }
    bool integer(long& v) {
        skip();
        bool neg = p < end && *p == '-';
        if (neg) ++p;
        if (p >= end || *p < '0' || *p > '9') return false;
        long x = 0;
        while (p < end && *p >= '0' && *p <= '9') x = x * 10 + (*p++ - '0');
        v = neg ? -x : x;
        return true;
    }
    std::string_view token() {
        skip();
        const char* s = p;
        while (p < end && *p != ' ' && *p != '\n' && *p != '\r' && *p != '\t') ++p;
        return {s, (size_t)(p - s)};
    }
    bool word(ZetaWord& w) {
        long n = 0;
        if (!integer(n) || n < 0 || n > 64) return false;
        w.resize((size_t)n);
        for (auto& x : w) {
            long v = 0;
            if (!integer(v)) return false;
            x = (int)v;
        }
        return true;
    }
};

std::string word_key(const ZetaWord& w) {
    return std::string(reinterpret_cast<const char*>(w.data()), w.size() * sizeof(int));
}

bool parse_terms(Cursor& c, std::vector<ZetaTerm>& terms) {
    long nt = 0;
    if (!c.integer(nt) || nt < 0) return false;
    terms.resize((size_t)nt);
    std::string num;
    for (auto& t : terms) {
        std::string_view q = c.token();
        num.assign(q.data(), q.size());
        fmpq_t v, zero;
        fmpq_init(v);
        fmpq_init(zero);
        bool bad = fmpq_set_str(v, num.c_str(), 10) != 0;
        t.coeff = Num(v, zero);
        fmpq_clear(v);
        fmpq_clear(zero);
        if (bad) return false;
        long m = 0;
        if (!c.integer(m) || m < 0) return false;
        t.gens.resize((size_t)m);
        for (auto& g : t.gens) {
            long x = 0;
            if (!c.integer(x)) return false;
            g = (int)x;
        }
    }
    return true;
}

bool read_file(const std::string& path, std::string& out, size_t limit = SIZE_MAX) {
    FILE* f = std::fopen(path.c_str(), "rb");
    if (!f) return false;
    std::fseek(f, 0, SEEK_END);
    long size = std::ftell(f);
    std::fseek(f, 0, SEEK_SET);
    size_t n = std::min((size_t)std::max(0L, size), limit);
    out.resize(n);
    size_t got = n ? std::fread(out.data(), 1, n, f) : 0;
    std::fclose(f);
    return got == n;
}

// The whole file mapped read-only (never unmapped: the tables are immortal).
bool map_file(const std::string& path, const char*& data, size_t& size) {
    int fd = ::open(path.c_str(), O_RDONLY);
    if (fd < 0) return false;
    struct stat st;
    if (::fstat(fd, &st) != 0 || st.st_size <= 0) { ::close(fd); return false; }
    void* p = ::mmap(nullptr, (size_t)st.st_size, PROT_READ, MAP_PRIVATE, fd, 0);
    ::close(fd);
    if (p == MAP_FAILED) return false;
    data = static_cast<const char*>(p);
    size = (size_t)st.st_size;
    return true;
}

// The header and the generators only (a few lines); the reductions are indexed on first use.
bool load_weight(State& S, int w) {
    std::string path = cache_path(S.level, w);
    if (path.empty()) return false;
    std::string head;
    // the generators of one weight (a few dozen short words) are in the first few KiB
    if (!read_file(path, head, 1 << 20)) return false;
    Cursor c{head.data(), head.data() + head.size()};
    std::string_view version = c.token();
    long level = 0, weight = 0, first_gen = 0, ng = 0;
    if (version != kCacheVersion || !c.integer(level) || !c.integer(weight) || !c.integer(first_gen)) return false;
    if (level != S.level || weight != w || first_gen != (long)S.gens.size() || !c.integer(ng) || ng < 0) return false;
    std::vector<ZetaWord> gens((size_t)ng);
    for (auto& g : gens)
        if (!c.word(g)) return false;
    c.skip();
    LazyWeight L;
    L.path = path;
    L.body = (size_t)(c.p - head.data());
    for (auto& g : gens) S.gens.push_back(std::move(g));
    S.lazy[w] = std::move(L);
    count("table_loads_lazy");
    return true;
}

// Read and index a lazily loaded weight (the words only; coefficients stay text).
void index_weight(State& S, int w) {
    LazyWeight& L = S.lazy.at(w);
    if (L.indexed) return;
    auto t0 = std::chrono::steady_clock::now();
    if (!map_file(L.path, L.data, L.size)) {
        if (!read_file(L.path, L.fallback))
            throw Error("InternalError", "E_ETA_TABLES", "zeta reduction: cannot read " + L.path);
        L.data = L.fallback.data();
        L.size = L.fallback.size();
    }
    Cursor c{L.data + L.body, L.data + L.size};
    long nr = 0;
    if (!c.integer(nr) || nr < 0) throw Error("InternalError", "E_ETA_TABLES", "zeta reduction: corrupt table " + L.path);
    L.where.reserve((size_t)nr);
    ZetaWord word;
    for (long k = 0; k < nr; ++k) {
        if (!c.word(word)) throw Error("InternalError", "E_ETA_TABLES", "zeta reduction: corrupt table " + L.path);
        L.where.emplace(word_key(word), (size_t)(c.p - L.data));
        const char* nl = (const char*)std::memchr(c.p, '\n', (size_t)(c.end - c.p));
        c.p = nl ? nl + 1 : c.end;
    }
    L.indexed = true;
    count("table_index_seconds", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
}

// The reduction of a word: computed, or parsed from its lazily loaded table.
const std::vector<ZetaTerm>& reduction_of(State& S, const ZetaWord& w) {
    auto it = S.red.find(w);
    if (it != S.red.end()) return it->second;
    int weight = (int)eta_weight(w);
    auto lz = S.lazy.find(weight);
    if (lz == S.lazy.end()) return S.red.at(w);  // throws: not a word of a loaded weight
    index_weight(S, weight);
    auto at = lz->second.where.find(word_key(w));
    if (at == lz->second.where.end()) return S.red.at(w);
    Cursor c{lz->second.data + at->second, lz->second.data + lz->second.size};
    std::vector<ZetaTerm> terms;
    if (!parse_terms(c, terms)) throw Error("InternalError", "E_ETA_TABLES", "zeta reduction: corrupt table " + lz->second.path);
    return S.red.emplace(w, std::move(terms)).first->second;
}

std::atomic<int>& max_weight_slot() {
    static std::atomic<int> v{[] {
        int w = kMaxZetaWeight;
        if (const char* e = std::getenv("WOLFSYMB_MAX_ZETA_WEIGHT")) {
            int x = std::atoi(e);
            if (x >= 2 && x <= kHardMaxZetaWeight) w = x;
        }
        return w;
    }()};
    return v;
}
std::atomic<bool>& builds_slot() {
    static std::atomic<bool> v{true};
    return v;
}

void ensure_weight(State& S, int w) {
    int cap = S.level > 1 ? kMaxEulerWeight : zeta_max_weight();
    if (w > cap) {
        count("refused_E_ETA_WEIGHT");
        throw Error("UnsupportedDomainError", "E_ETA_WEIGHT",
                    "zeta reduction: weight " + std::to_string(w) + " is above the supported maximum " +
                        std::to_string(cap) + (S.level > 1 ? " for alternating sums" : " (raise it with set_zeta_max_weight)"));
    }
    while (S.done < w) {
        int next = S.done + 1;
        size_t first_gen = S.gens.size();
        // small weights are faster to recompute; Euler sums take 1 s at weight 7 and 9 s at weight 8
        bool on_disk = next >= (S.level > 1 ? 7 : 10);
        bool loaded = on_disk && load_weight(S, next);
        if (loaded) {
            count("table_loads");
        } else {
            if (next >= 10 && !builds_slot().load()) {
                count("refused_E_ETA_TABLES");
                throw Error("UnsupportedDomainError", "E_ETA_TABLES",
                            "zeta reduction: the weight-" + std::to_string(next) + " reduction table is not cached (" +
                                cache_path(S.level, next) + ") and table builds are disabled; build it once with "
                                "`wolfsymb zeta-tables build " + std::to_string(w) + "` (or allow builds)");
            }
            auto t0 = std::chrono::steady_clock::now();
            compute_weight(S, next);
            if (on_disk) {
                save_weight(S, next, first_gen);
                count("table_builds");
                count("table_build_seconds_w" + std::to_string(next),
                      std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
            }
        }
        S.done = next;
        set_stat(S.level > 1 ? "euler_weight_loaded" : "mzv_weight_loaded", next);
    }
}

}  // namespace

long zeta_dimension(int w) {
    std::vector<long> d{1, 0, 1};
    for (int k = 3; k <= w; ++k) d.push_back(d[k - 2] + d[k - 3]);
    return d[w];
}

int zeta_max_weight() { return max_weight_slot().load(); }

void set_zeta_max_weight(int w) {
    if (w < 2 || w > kHardMaxZetaWeight)
        throw UnsupportedDomainError("set_zeta_max_weight: the cap must be between 2 and " +
                                     std::to_string(kHardMaxZetaWeight));
    max_weight_slot().store(w);
}

void set_zeta_table_builds(bool allowed) { builds_slot().store(allowed); }
bool zeta_table_builds() { return builds_slot().load(); }

std::string zeta_table_path(int w) { return cache_path(1, w); }

bool zeta_tables_cached(int w) {
    {
        std::lock_guard<std::mutex> lock(reduce_mu());
        if (state(1).done >= w) return true;
    }
    if (std::getenv("WOLFSYMB_NO_CACHE")) return w < 10;
    for (int k = 10; k <= w; ++k) {
        std::string path = cache_path(1, k);
        std::error_code ec;
        if (path.empty() || !std::filesystem::exists(path, ec)) return false;
    }
    return true;
}

std::vector<std::pair<std::string, double>> zeta_stats() {
    std::lock_guard<std::mutex> lock(stats_mu());
    std::vector<std::pair<std::string, double>> out(stats_map().begin(), stats_map().end());
    out.push_back({"max_weight", (double)zeta_max_weight()});
    out.push_back({"table_builds_allowed", builds_slot().load() ? 1.0 : 0.0});
    return out;
}

void zeta_stats_reset() {
    std::lock_guard<std::mutex> lock(stats_mu());
    stats_map().clear();
}

void zeta_stats_count(const std::string& key, double by) { count(key, by); }

std::vector<std::map<ZetaWord, Num>> zeta_regularize(const ZetaWord& w, const std::string& scheme) {
    if (scheme == "stuffle") return eta_regularize(w);
    if (scheme != "shuffle") throw UnsupportedDomainError("zeta_regularize: scheme must be 'stuffle' or 'shuffle'");
    for (int s : w)
        if (s < 0) throw UnsupportedDomainError("zeta_regularize: shuffle regularisation of alternating sums is not provided");
    // (1) ш (1^(j-1) x) = j (1^j x) + (words with fewer leading 1s): with ζ(1) = T,
    //   ζ(1^j x) = (T ζ(1^(j-1) x) - sum_{y != w} n_y ζ(y)) / j.
    static auto& cache = *new std::map<ZetaWord, std::vector<std::map<ZetaWord, Num>>>;
    static std::mutex& mu = *new std::mutex;
    if (w.empty() || w[0] != 1) return {{{w, Num(1)}}};
    {
        std::lock_guard<std::mutex> lock(mu);
        auto it = cache.find(w);
        if (it != cache.end()) return it->second;
    }
    size_t j = 0;
    while (j < w.size() && w[j] == 1) ++j;
    ZetaWord x(w.begin() + 1, w.end());
    auto px = zeta_regularize(x, scheme);
    std::vector<std::map<ZetaWord, Num>> out(px.size() + 1);
    for (size_t k = 0; k < px.size(); ++k)
        for (auto& [y, v] : px[k]) out[k + 1][y] += v;
    for (auto& [y, n] : shuffle_words(ZetaWord{1}, x)) {
        if (y == w) continue;
        auto py = zeta_regularize(y, scheme);
        if (py.size() > out.size()) out.resize(py.size());
        for (size_t k = 0; k < py.size(); ++k)
            for (auto& [z, v] : py[k]) out[k][z] += -(Num(n) * v);
    }
    for (auto& m : out)
        for (auto it = m.begin(); it != m.end();) {
            it->second = it->second / Num((long)j);
            it = it->second.is_zero() ? m.erase(it) : std::next(it);
        }
    while (out.size() > 1 && out.back().empty()) out.pop_back();
    std::lock_guard<std::mutex> lock(mu);
    cache.emplace(w, out);
    return out;
}

Expr zeta_reduce_regularized(const Expr& e, const std::string& scheme, const Expr& T, const std::string& even_basis) {
    if (scheme != "stuffle" && scheme != "shuffle")
        throw UnsupportedDomainError("zeta_reduce: regularization must be 'stuffle' or 'shuffle'");
    Context* ctx = e.ctx();
    ExprMap<Expr> sub;
    for (const Expr& n : postorder(e)) {
        if (n.kind() != Kind::Call) continue;
        auto& c = as<CallNode>(n);
        ZetaWord w;
        if (c.head->builtin == Builtin::Zeta) {
            if (!is_integer_number(c.args[0]) || !num_of(c.args[0]).is_one()) continue;
            w = {1};
        } else if (c.head->special == Special::MZV && !c.head->is_derivative()) {
            w = eta_indices(n, 0);
            if (w.empty() || w[0] != 1) continue;
        } else {
            continue;
        }
        auto parts = zeta_regularize(w, scheme);
        std::vector<Expr> terms;
        for (size_t k = 0; k < parts.size(); ++k)
            for (auto& [y, v] : parts[k]) terms.push_back(mul(ctx, {number(ctx, v), pow_si(T, (long)k), mzv_expr(ctx, y)}));
        sub.emplace(n, add(ctx, terms));
    }
    count("regularized_words", (double)sub.size());
    if (sub.empty()) return zeta_reduce(e, even_basis);
    ExprMap<Expr> done;
    for (const Expr& n : postorder(e)) {
        auto it = sub.find(n);
        if (it != sub.end()) { done.emplace(n, it->second); continue; }
        std::vector<Expr> kids = children(n);
        if (kids.empty()) { done.emplace(n, n); continue; }
        for (auto& k : kids) k = done.at(k);
        done.emplace(n, rebuild(n, kids));
    }
    return zeta_reduce(done.at(e), even_basis);
}

const std::vector<ZetaWord>& zeta_generators(int max_weight, int level) {
    if (level != 1 && level != 2) throw UnsupportedDomainError("zeta reduction: level must be 1 (MZVs) or 2 (Euler sums)");
    std::lock_guard<std::mutex> lock(reduce_mu());
    State& S = state(level);
    ensure_weight(S, max_weight);
    return S.gens;
}

std::vector<ZetaTerm> zeta_reduce_word(const ZetaWord& w, int level) {
    if (!convergent(w))
        throw Error("UnsupportedDomainError", "E_ETA_DIVERGENT",
                    "zeta: the word starts with the index 1 (divergent); reduce it with a regularization "
                    "('stuffle', zeta(1) = T, or 'shuffle')");
    count("words_reduced");
    if (alternating(w)) level = 2;
    std::lock_guard<std::mutex> lock(reduce_mu());
    State& S = state(level);
    ensure_weight(S, (int)eta_weight(w));
    return reduction_of(S, w);
}

Expr zeta_reduce(const Expr& e, const std::string& even_basis) {
    WOLFSYMB_CITE("BluemleinBroadhurstVermaseren2010");
    if (even_basis != "pi" && even_basis != "zeta")
        throw UnsupportedDomainError("zeta_reduce: even_basis must be 'pi' or 'zeta'");
    {
        Expr fast = zeta_reduce_ring(e, even_basis);
        if (fast.get()) return fast;
    }
    Context* ctx = e.ctx();
    std::vector<std::pair<Expr, ZetaWord>> found;
    int level = 1;  // a single alternating sum puts every value in the basis of Euler sums
    for (const Expr& n : postorder(e)) {
        if (n.kind() != Kind::Call) continue;
        auto& c = as<CallNode>(n);
        ZetaWord w;
        if (c.head->builtin == Builtin::Zeta) {
            if (!is_integer_number(c.args[0]) || !num_of(c.args[0]).fits_si() || num_of(c.args[0]).get_si() < 2) continue;
            w = {(int)num_of(c.args[0]).get_si()};
        } else if (c.head->special == Special::MZV && !c.head->is_derivative()) {
            w = eta_indices(n, 0);
        } else {
            continue;
        }
        if (alternating(w)) level = 2;
        found.push_back({n, w});
    }
    ExprMap<Expr> sub;
    for (auto& [n, w] : found) {
        std::vector<ZetaTerm> terms = zeta_reduce_word(w, level);
        std::vector<ZetaWord> gens;
        {
            std::lock_guard<std::mutex> lock(reduce_mu());
            gens = state(level).gens;
        }
        std::vector<Expr> parts;
        for (const ZetaTerm& t : terms) {
            std::vector<Expr> f{number(ctx, t.coeff)};
            for (int g : t.gens) {
                const ZetaWord& gw = gens[g];
                if (gw == ZetaWord{2} && even_basis == "pi")
                    f.push_back(mul(number(ctx, Num(1, 6)), pow_si(constant(ctx, ConstantId::Pi), 2)));
                else if (gw == ZetaWord{-1})  // ζ(-1) (alternating) = -log 2
                    f.push_back(neg(call(ctx->builtin(Builtin::Log), {integer(ctx, 2)}, ctx)));
                else
                    f.push_back(mzv_expr(ctx, gw));
            }
            parts.push_back(mul(ctx, f));
        }
        sub.emplace(n, add(ctx, parts));
    }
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

}  // namespace wolfsymb
