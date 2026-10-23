#include "mzv/reduce.hpp"

#include <algorithm>
#include <functional>
#include <map>
#include <mutex>

#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <flint/nmod_mat.h>
#include <flint/ulong_extras.h>

#include "core/deadline.hpp"
#include "eta/eta.hpp"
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

std::map<Bits, long> shuffle(const Bits& a, const Bits& b) {
    // All interleavings: choose the positions of a's letters among |a| + |b|.
    std::map<Bits, long> out;
    size_t m = a.size(), n = b.size();
    std::vector<char> pick(m + n, 0);
    std::fill(pick.begin(), pick.begin() + (long)m, 1);
    std::sort(pick.begin(), pick.end());
    do {
        Bits w(m + n);
        size_t i = 0, j = 0;
        for (size_t k = 0; k < m + n; ++k) w[k] = pick[k] ? a[i++] : b[j++];
        out[w] += 1;
    } while (std::next_permutation(pick.begin(), pick.end()));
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
    static const std::vector<ZetaWord> basis = {{2}, {3}, {5}, {7}, {5, 3}, {9}, {7, 3}, {11}, {5, 3, 3}, {9, 3},
                                                {6, 4, 1, 1}, {13}, {7, 3, 3}, {5, 5, 3}};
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

struct State {
    int level = 1;                                  // 1: MZVs, 2: Euler sums
    int done = 0;                                   // weights computed
    std::vector<ZetaWord> gens;                     // generators in order of discovery
    std::map<ZetaWord, std::vector<ZetaTerm>> red;  // reductions of every convergent word computed
};

std::mutex& reduce_mu() {
    static std::mutex m;
    return m;
}

State& state(int level) {
    static State s1, s2;
    s2.level = 2;
    return level == 1 ? s1 : s2;
}

long fibonacci(int n) {
    long a = 0, b = 1;
    for (int i = 0; i < n; ++i) { long t = a + b; a = b; b = t; }
    return a;
}

// Stuffle regularisation: a word as a polynomial in T = ζ(1) (T = log N + γ for
// the truncated sums) with convergent coefficients, from
//   (1) * (1^(j-1), v) = j (1^j, v) + (words with fewer leading ones).
using TPoly = std::map<int, std::map<ZetaWord, Num>>;

TPoly reg_poly(const ZetaWord& w, std::map<ZetaWord, TPoly>& memo) {
    if (w.empty() || w[0] != 1) return {{0, {{w, Num(1)}}}};
    auto it = memo.find(w);
    if (it != memo.end()) return it->second;
    size_t j = 0;
    while (j < w.size() && w[j] == 1) ++j;
    ZetaWord x(w.begin() + 1, w.end());
    TPoly px = x.empty() ? TPoly{{0, {{ZetaWord{}, Num(1)}}}} : reg_poly(x, memo);
    TPoly out;
    for (auto& [k, c] : px)  // T * P_x
        for (auto& [y, v] : c) out[k + 1][y] += v;
    for (auto& [y, n] : stuffle(ZetaWord{1}, x)) {
        if (y == w) continue;  // its j copies are the left-hand side
        for (auto& [k, c] : reg_poly(y, memo))
            for (auto& [z, v] : c) out[k][z] += -(Num(n) * v);
    }
    for (auto& [k, c] : out)
        for (auto& [z, v] : c) v = v / Num((long)j);
    memo.emplace(w, out);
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
    for (auto& [b, n] : shuffle(Bits{1}, to_bits(x))) {
        ZetaWord y = from_bits(b);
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

void compute_weight(State& S, int w) {
    // Columns: words (least preferred first), then products of lower generators.
    const int level = S.level;
    std::vector<ZetaWord> words = compositions(w, true, level);
    if (words.empty()) { return; }
    std::sort(words.begin(), words.end(), less_preferred);
    std::map<ZetaWord, int> col;
    for (size_t i = 0; i < words.size(); ++i) col[words[i]] = (int)i;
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
    const int nw = (int)words.size(), C = nw + (int)monos.size();

    // Relations as integer rows.
    std::vector<Row> rows;
    auto emit = [&](const std::map<ZetaWord, long>& r) {
        Row row;
        for (auto& [x, n] : r)
            if (n != 0) row.push_back({col.at(x), n});
        if (!row.empty()) rows.push_back(std::move(row));
    };
    for (size_t i = 0; i < monos.size(); ++i) {  // m - (its word expansion) = 0
        std::vector<ZetaWord> fs;
        for (int g : monos[i]) fs.push_back(S.gens[g]);
        Row row{{nw + (int)i, 1}};
        for (auto& [x, n] : word_product(fs)) row.push_back({col.at(x), -n});
        rows.push_back(std::move(row));
    }
    for (const ZetaWord& x : words) {  // duality (MZVs)
        if (level > 1) break;
        Bits b = to_bits(x), d(b.rbegin(), b.rend());
        for (auto& c : d) c = (char)(1 - c);
        ZetaWord y = from_bits(d);
        if (x < y) emit({{x, 1}, {y, -1}});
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
    for (const ZetaWord& b : compositions(w - 1, true, level)) {  // Hoffman: st((1), b) - sh(x1, b), convergent part
        std::map<ZetaWord, long> r;
        for (auto& [x, n] : stuffle(ZetaWord{1}, b))
            if (convergent(x)) r[x] += n;
        for (auto& [x, n] : shuffle(Bits{1}, to_bits(b))) {
            ZetaWord y = from_bits(x);
            if (convergent(y)) r[y] -= n;
        }
        emit(r);
    }
    for (int wa = level > 1 ? 1 : 2; 2 * wa <= w; ++wa)  // double shuffle
        for (const ZetaWord& a : compositions(wa, true, level))
            for (const ZetaWord& b : compositions(w - wa, true, level)) {
                if (wa * 2 == w && b < a) continue;
                check_deadline();
                std::map<ZetaWord, long> r;
                for (auto& [x, n] : stuffle(a, b)) r[x] += n;
                for (auto& [x, n] : shuffle(to_bits(a), to_bits(b))) r[from_bits(x)] -= n;
                emit(r);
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
                    for (auto& [x, n] : shuffle(to_bits(a), to_bits(b)))
                        for (auto& [z, v] : shuffle_reg(from_bits(x), smemo)) r[z] += Num(n) * v;
                    for (auto& [x, n] : stuffle(a, b))
                        for (auto& [z, v] : shuffle_reg(x, smemo)) r[z] += -(Num(n) * v);
                    emit(integer_row(r));
                }
            }
    }
    // Row reduction modulo primes; CRT and rational reconstruction of the
    // pivot words as combinations of the free columns.
    const long target_free = level > 1 ? fibonacci(w + 1) : zeta_dimension(w);
    std::vector<int> free_cols;
    std::vector<std::vector<fmpz>> res;  // per word column, per free column: CRT residue
    fmpz_t modulus;
    fmpz_init_set_ui(modulus, 1);
    std::vector<std::vector<Num>> last;  // previous reconstruction
    ulong p = (UWORD(1) << 62);
    std::vector<std::vector<Num>> result;
    for (int round = 0; round < 64; ++round) {
        p = n_nextprime(p, 1);
        nmod_mat_t M;
        // Batched elimination: keep an echelon basis, add a batch of rows, re-reduce.
        long rank = 0;
        nmod_mat_init(M, 0, C, p);
        size_t next = 0;
        while (next < rows.size() && C - rank > target_free) {
            check_deadline();
            size_t batch = std::min(rows.size() - next, (size_t)std::max(64, C / 2));
            nmod_mat_t B;
            nmod_mat_init(B, rank + (slong)batch, C, p);
            for (slong i = 0; i < rank; ++i)
                for (slong j = 0; j < C; ++j) nmod_mat_entry(B, i, j) = nmod_mat_entry(M, i, j);
            for (size_t k = 0; k < batch; ++k)
                for (auto& [c, v] : rows[next + k]) {
                    ulong x = v >= 0 ? (ulong)v % p : p - ((ulong)(-v) % p);
                    nmod_mat_entry(B, rank + (slong)k, c) = n_addmod(nmod_mat_entry(B, rank + (slong)k, c), x % p, p);
                }
            next += batch;
            rank = nmod_mat_rref(B);
            nmod_mat_clear(M);
            nmod_mat_init(M, rank, C, p);
            for (slong i = 0; i < rank; ++i)
                for (slong j = 0; j < C; ++j) nmod_mat_entry(M, i, j) = nmod_mat_entry(B, i, j);
            nmod_mat_clear(B);
        }
        // Pivots and free columns.
        std::vector<int> pivot_of_row(rank), is_pivot(C, 0);
        for (slong i = 0, j = 0; i < rank; ++i) {
            while (nmod_mat_entry(M, i, j) == 0) ++j;
            pivot_of_row[i] = (int)j;
            is_pivot[j] = 1;
        }
        std::vector<int> fc;
        for (int j = 0; j < C; ++j)
            if (!is_pivot[j]) fc.push_back(j);
        for (int j = nw; j < C; ++j)
            if (is_pivot[j]) {
                nmod_mat_clear(M);
                fmpz_clear(modulus);
                throw Error("InternalError", "E_INTERNAL", "zeta reduction: products of generators are dependent");
            }
        if (round == 0) {
            free_cols = fc;
            res.assign(nw, std::vector<fmpz>(fc.size()));
            for (auto& r : res)
                for (auto& x : r) fmpz_init(&x);
        } else if (fc != free_cols) {
            nmod_mat_clear(M);
            continue;  // an unlucky prime: skip it
        }
        // Word column j = -sum_f M[i, f] f for its pivot row i.
        std::vector<long> row_of(C, -1);
        for (slong i = 0; i < rank; ++i) row_of[pivot_of_row[i]] = i;
        fmpz_t r;
        fmpz_init(r);
        for (int j = 0; j < nw; ++j) {
            for (size_t f = 0; f < fc.size(); ++f) {
                ulong v;
                if (row_of[j] < 0) v = (fc[f] == j) ? 1 : 0;
                else v = n_negmod(nmod_mat_entry(M, row_of[j], fc[f]), p);
                fmpz_CRT_ui(r, &res[j][f], modulus, v, p, 0);  // non-negative residues for reconstruction
                fmpz_set(&res[j][f], r);
            }
        }
        fmpz_clear(r);
        fmpz_mul_ui(modulus, modulus, p);
        nmod_mat_clear(M);
        // Reconstruct; stop when two successive reconstructions agree.
        bool ok = true;
        std::vector<std::vector<Num>> now(nw, std::vector<Num>(fc.size()));
        fmpq_t q;
        fmpq_init(q);
        for (int j = 0; j < nw && ok; ++j)
            for (size_t f = 0; f < fc.size() && ok; ++f) {
                if (!fmpq_reconstruct_fmpz(q, &res[j][f], modulus)) { ok = false; break; }
                fmpq_t zero;
                fmpq_init(zero);
                now[j][f] = Num(q, zero);
                fmpq_clear(zero);
            }
        fmpq_clear(q);
        if (ok && !last.empty() && now == last) { result = std::move(now); break; }
        if (ok) last = std::move(now);
    }
    for (auto& r : res)
        for (auto& x : r) fmpz_clear(&x);
    fmpz_clear(modulus);
    if (result.empty()) throw Error("InternalError", "E_INTERNAL", "zeta reduction: reconstruction did not converge");
    if ((long)free_cols.size() != target_free)
        throw UnsupportedDomainError("zeta reduction: weight " + std::to_string(w) + " has " +
                                     std::to_string(free_cols.size()) + " basis elements, the dimension conjecture says " +
                                     std::to_string(target_free) + " (missing relations)");
    // New generators: the free word columns.
    std::map<int, int> gen_of_col;
    for (int c : free_cols)
        if (c < nw) {
            gen_of_col[c] = (int)S.gens.size();
            S.gens.push_back(words[c]);
        }
    for (int j = 0; j < nw; ++j) {
        std::vector<ZetaTerm> terms;
        for (size_t f = 0; f < free_cols.size(); ++f) {
            if (result[j][f].is_zero()) continue;
            int c = free_cols[f];
            ZetaTerm t;
            t.gens = c < nw ? std::vector<int>{gen_of_col.at(c)} : monos[c - nw];
            t.coeff = result[j][f];
            terms.push_back(std::move(t));
        }
        S.red[words[j]] = std::move(terms);
    }
}

void ensure_weight(State& S, int w) {
    int cap = S.level > 1 ? kMaxEulerWeight : kMaxZetaWeight;
    if (w > cap)
        throw UnsupportedDomainError("zeta reduction: weight " + std::to_string(w) + " is above the supported maximum " +
                                     std::to_string(cap) + (S.level > 1 ? " for alternating sums" : ""));
    while (S.done < w) compute_weight(S, ++S.done);
}

}  // namespace

long zeta_dimension(int w) {
    std::vector<long> d{1, 0, 1};
    for (int k = 3; k <= w; ++k) d.push_back(d[k - 2] + d[k - 3]);
    return d[w];
}

const std::vector<ZetaWord>& zeta_generators(int max_weight, int level) {
    if (level != 1 && level != 2) throw UnsupportedDomainError("zeta reduction: level must be 1 (MZVs) or 2 (Euler sums)");
    std::lock_guard<std::mutex> lock(reduce_mu());
    State& S = state(level);
    ensure_weight(S, max_weight);
    return S.gens;
}

std::vector<ZetaTerm> zeta_reduce_word(const ZetaWord& w, int level) {
    if (!convergent(w)) throw UnsupportedDomainError("zeta: the word must not start with the index 1");
    if (alternating(w)) level = 2;
    std::lock_guard<std::mutex> lock(reduce_mu());
    State& S = state(level);
    ensure_weight(S, (int)eta_weight(w));
    return S.red.at(w);
}

Expr zeta_reduce(const Expr& e, const std::string& even_basis) {
    if (even_basis != "pi" && even_basis != "zeta")
        throw UnsupportedDomainError("zeta_reduce: even_basis must be 'pi' or 'zeta'");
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
        } else if (c.head->arity < 0 && c.head->name == "mzv" && !c.head->is_derivative()) {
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
