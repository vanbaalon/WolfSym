// Internal: the F4 machinery over F_p (monomial table, matrices, trace), shared by the
// Groebner driver (f4.cpp) and the zero-dimensional solver (rur.cpp). Not a public header.
#pragma once

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <exception>
#include <cmath>
#include <map>
#include <random>
#include <string>
#include <thread>
#include <unordered_set>
#include <vector>

#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <flint/ulong_extras.h>

#include "core/deadline.hpp"
#include "core/pool.hpp"
#include "core/error.hpp"
#include "groebner/f4.hpp"
#include "num/num.hpp"

namespace wolfsymb::gb::detail {

using Mon = uint32_t;

inline double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

// ---------------------------------------------------------------- monomials

// Interned monomials: exponent vectors (16 bits per variable), total degree, a
// divisibility mask and a linear hash (hash(a b) = hash(a) + hash(b)).
// acc[cl[k]] -= r * cf[k] mod p for k >= 1 (the leading entry is cleared by the caller), the
// kernel of every row reduction. Entries stay in [0, 2^63): with p < 2^31 the subtraction is
// corrected by p^2 when negative; with p < 2^16 the products are below 2^32 and (p - r) * cf
// is added instead, without correction (2^31 additions cannot overflow), as msolve's 16-bit
// kernel. Unrolled by 8: the columns are distinct, the updates independent.
inline void axpy_mod(int64_t* acc, const uint32_t* cl, const uint32_t* cf, size_t len, uint64_t r, uint32_t p, int64_t p2) {
    size_t k = 1;
    if (p < (1u << 16)) {
        const uint64_t m = p - r;
        for (; k + 8 <= len; k += 8)
            for (int u = 0; u < 8; ++u) acc[cl[k + u]] += (int64_t)(m * cf[k + u]);
        for (; k < len; ++k) acc[cl[k]] += (int64_t)(m * cf[k]);
        return;
    }
    for (; k + 8 <= len; k += 8) {
        int64_t x[8];
        for (int u = 0; u < 8; ++u) x[u] = acc[cl[k + u]] - (int64_t)(r * cf[k + u]);
        for (int u = 0; u < 8; ++u) acc[cl[k + u]] = x[u] + ((x[u] >> 63) & p2);
    }
    for (; k < len; ++k) {
        int64_t x = acc[cl[k]] - (int64_t)(r * cf[k]);
        acc[cl[k]] = x + ((x >> 63) & p2);
    }
}

// Memory budgets of one F4 run (the lex closure of a positive-dimensional ideal grows without
// bound: a run used to reach 1.5 GB in seconds, or run minutes and end in "exponent above
// 65535"). They fail fast with ExpansionBudgetExceeded instead. WOLFSYMB_GB_BUDGET_SCALE
// scales them (tests use a small value).
inline double budget_scale() {
    static const double v = [] {
        const char* e = std::getenv("WOLFSYMB_GB_BUDGET_SCALE");
        double x = e ? std::atof(e) : 1.0;
        return x > 0 ? x : 1.0;
    }();
    return v;
}
inline size_t max_monomials() { return (size_t)(4e6 * budget_scale()); }      // a few hundred MB of table at 5 variables
inline size_t max_matrix_rows() { return (size_t)(2e6 * budget_scale()); }
inline size_t max_dense_terms() { return (size_t)(3e7 * budget_scale()); }    // entries of the reduced rows of one matrix
inline size_t max_trace_entries() { return (size_t)(3e7 * budget_scale()); }  // column indices recorded for replay (4 bytes each)
inline size_t max_matrix_terms() { return (size_t)(2.5e7 * budget_scale()); }   // 8 bytes per term (monomial, column)

class MonTable {
public:
    MonTable(int n, OrderSpec ord) : n_(n), ord_(ord.order), block_(ord.block > 0 && ord.block < n ? ord.block : 0), tmp_(n) {
        uint64_t s = 0x9E3779B97F4A7C15ull;
        rnd_.resize(n);
        for (int i = 0; i < n; ++i) {
            s ^= s << 13; s ^= s >> 7; s ^= s << 17;
            rnd_[i] = s | 1;
        }
        table_.assign(1u << 12, 0);
    }

    int n() const { return n_; }
    size_t size() const { return deg_.size(); }
    const uint16_t* exp(Mon m) const { return exps_.data() + (size_t)m * n_; }
    uint32_t deg(Mon m) const { return deg_[m]; }

    Mon insert(const uint32_t* e) {
        uint64_t h = 0;
        uint32_t d = 0;
        for (int i = 0; i < n_; ++i) {
            if (e[i] > 65535) throw ExpansionBudgetExceeded("groebner: exponent above 65535");
            tmp_[i] = (uint16_t)e[i];
            h += rnd_[i] * e[i];
            d += e[i];
        }
        return put(h, d);
    }
    Mon one() {
        std::fill(tmp_.begin(), tmp_.end(), 0);
        return put(0, 0);
    }
    bool divides(Mon a, Mon b) const {
        if ((sev_[a] & ~sev_[b]) || deg_[a] > deg_[b]) return false;
        const uint16_t *x = exp(a), *y = exp(b);
        for (int i = 0; i < n_; ++i)
            if (x[i] > y[i]) return false;
        return true;
    }
    bool coprime(Mon a, Mon b) const {
        const uint16_t *x = exp(a), *y = exp(b);
        for (int i = 0; i < n_; ++i)
            if (x[i] && y[i]) return false;
        return true;
    }
    Mon mul(Mon a, Mon b) {
        const uint16_t *x = exp(a), *y = exp(b);
        for (int i = 0; i < n_; ++i) {
            uint32_t s = (uint32_t)x[i] + y[i];
            if (s > 65535) throw ExpansionBudgetExceeded("groebner: exponent above 65535");
            tmp_[i] = (uint16_t)s;
        }
        return put(hash_[a] + hash_[b], deg_[a] + deg_[b]);
    }
    Mon quot(Mon b, Mon a) {  // b / a, a | b
        const uint16_t *x = exp(a), *y = exp(b);
        for (int i = 0; i < n_; ++i) tmp_[i] = (uint16_t)(y[i] - x[i]);
        return put(hash_[b] - hash_[a], deg_[b] - deg_[a]);
    }
    Mon lcm(Mon a, Mon b) {
        const uint16_t *x = exp(a), *y = exp(b);
        uint64_t h = 0;
        uint32_t d = 0;
        for (int i = 0; i < n_; ++i) {
            tmp_[i] = std::max(x[i], y[i]);
            h += rnd_[i] * tmp_[i];
            d += tmp_[i];
        }
        return put(h, d);
    }
    // Monomial order: > 0 when a > b.
    int cmp(Mon a, Mon b) const {
        if (a == b) return 0;
        if (key_[a] != key_[b]) return key_[a] > key_[b] ? 1 : -1;
        const uint16_t *x = exp(a), *y = exp(b);
        if (block_) {
            int r = cmp_range(x, y, 0, block_, ord_);
            return r ? r : cmp_range(x, y, block_, n_, Order::DegRevLex);
        }
        if (ord_ != Order::Lex && deg_[a] != deg_[b]) return deg_[a] > deg_[b] ? 1 : -1;
        if (ord_ == Order::DegRevLex) {
            for (int i = n_ - 1; i >= 0; --i)
                if (x[i] != y[i]) return x[i] < y[i] ? 1 : -1;
            return 0;
        }
        for (int i = 0; i < n_; ++i)
            if (x[i] != y[i]) return x[i] > y[i] ? 1 : -1;
        return 0;
    }

private:
    // A prefix of the order as one integer (larger key: larger monomial; equal keys are
    // compared in full): the degree, then three exponents in the order's priority.
    uint64_t order_key(uint32_t d) const {
        if (block_) return 0;
        auto at = [&](int i) -> uint64_t { return i >= 0 && i < n_ ? tmp_[i] : 0; };
        if (ord_ == Order::Lex) return at(0) << 48 | at(1) << 32 | at(2) << 16 | at(3);
        if (d > 0xFFFF) return ~0ull;  // saturated: ties with all large degrees
        if (ord_ == Order::DegLex) return (uint64_t)d << 48 | at(0) << 32 | at(1) << 16 | at(2);
        auto rev = [&](int i) -> uint64_t { return i >= 0 ? 0xFFFF - tmp_[i] : 0; };
        return (uint64_t)d << 48 | rev(n_ - 1) << 32 | rev(n_ - 2) << 16 | rev(n_ - 3);
    }

    static int cmp_range(const uint16_t* x, const uint16_t* y, int lo, int hi, Order ord) {
        if (ord != Order::Lex) {
            uint32_t dx = 0, dy = 0;
            for (int i = lo; i < hi; ++i) { dx += x[i]; dy += y[i]; }
            if (dx != dy) return dx > dy ? 1 : -1;
        }
        if (ord == Order::DegRevLex) {
            for (int i = hi - 1; i >= lo; --i)
                if (x[i] != y[i]) return x[i] < y[i] ? 1 : -1;
            return 0;
        }
        for (int i = lo; i < hi; ++i)
            if (x[i] != y[i]) return x[i] > y[i] ? 1 : -1;
        return 0;
    }

    Mon put(uint64_t h, uint32_t d) {
        size_t mask = table_.size() - 1;
        size_t i = (size_t)(h ^ (h >> 29)) & mask;
        while (uint32_t v = table_[i]) {
            Mon m = v - 1;
            if (hash_[m] == h && std::memcmp(exp(m), tmp_.data(), sizeof(uint16_t) * n_) == 0) return m;
            i = (i + 1) & mask;
        }
        Mon id = (Mon)deg_.size();
        if (id >= max_monomials()) throw ExpansionBudgetExceeded("groebner: monomial budget exceeded (the computation grows too large)");
        exps_.insert(exps_.end(), tmp_.begin(), tmp_.end());
        deg_.push_back(d);
        hash_.push_back(h);
        uint64_t sev = 0;
        for (int k = 0; k < n_; ++k) {
            if (n_ <= 32) {
                if (tmp_[k] > 0) sev |= 1ull << k;
                if (tmp_[k] > 1) sev |= 1ull << (32 + k);
            } else if (tmp_[k] > 0) {
                sev |= 1ull << (k % 64);
            }
        }
        sev_.push_back(sev);
        key_.push_back(order_key(d));
        table_[i] = id + 1;
        if (2 * deg_.size() > table_.size()) rehash();
        return id;
    }
    void rehash() {
        std::vector<uint32_t> t(table_.size() * 2, 0);
        size_t mask = t.size() - 1;
        for (Mon m = 0; m < (Mon)deg_.size(); ++m) {
            uint64_t h = hash_[m];
            size_t i = (size_t)(h ^ (h >> 29)) & mask;
            while (t[i]) i = (i + 1) & mask;
            t[i] = m + 1;
        }
        table_.swap(t);
    }

    int n_;
    Order ord_;
    int block_;
    std::vector<uint16_t> tmp_;
    std::vector<uint64_t> rnd_;
    std::vector<uint64_t> key_;  // order_key per monomial
    std::vector<uint16_t> exps_;
    std::vector<uint32_t> deg_;
    std::vector<uint64_t> hash_, sev_;
    std::vector<uint32_t> table_;
};

// ---------------------------------------------------------------- F4 over F_p

struct Poly {
    std::vector<Mon> m;        // decreasing
    std::vector<uint32_t> c;   // c[0] = 1
};

inline uint32_t inv_mod(uint32_t a, uint32_t p) { return (uint32_t)n_invmod(a, p); }

// What a run over one prime learned, replayed for the other primes (Traverso's trace
// algorithm), compiled to pure linear algebra: every basis element is a coefficient vector
// aligned with its support in the learning run, and every recorded row is (element, column
// of each of its terms). Per step only the reducer rows in the closure of the S-pair rows
// that produced new elements are kept (zero reductions are skipped), with columns renumbered
// to that closure; a replay must reproduce the new leading columns and stay inside the
// recorded supports.
struct CRow {
    uint32_t g;
    std::vector<uint32_t> cols;
};
struct CStep {
    uint32_t ncols = 0;
    std::vector<CRow> piv;
    std::vector<CRow> src;  // rows combined into the rows to reduce
    // Rows to reduce: integer combinations (coefficient, src index) of source rows; single
    // rows with coefficient 1, or the random combinations of Monte-Carlo elimination (small
    // integers, valid modulo every prime).
    std::vector<std::vector<std::pair<uint32_t, uint32_t>>> combos;
    std::vector<std::vector<uint32_t>> supports;  // new elements (smallest lead first): their columns
};
struct Trace {
    std::vector<std::vector<std::vector<uint32_t>>> inputs;  // input supports (exponents), learning order
    std::vector<CStep> steps;
    std::vector<uint32_t> minimal;                           // final elements, in output order
    std::vector<CRow> final_rows;                            // reducers of the final interreduction
    std::vector<CRow> final_heads;                           // the minimal elements as rows
    uint32_t final_ncols = 0;
    std::vector<std::vector<uint32_t>> final_supports;       // output supports (columns), output order
    std::vector<std::vector<uint32_t>> final_colexps;        // exponents of the final columns
    // The run was lex on the homogenized input (positive-dimensional lex, see homogenized_lex):
    // final_* describe the homogeneous basis (one more variable); inputs are the original supports.
    bool homogenized = false;
    int homogenized_block = 0;  // the lex block of the requested order (0: plain lex)
};
struct TraceMismatch {};

class F4 {
public:
    F4(int n, OrderSpec ord, uint32_t p, Trace* record = nullptr)
        : T(n, ord), p_(p), p2_((int64_t)p * p), rec_(record) {}

    MonTable T;
    std::vector<Poly> G;
    F4Stats st;

    void set_threads(int n) { threads_ = std::max(1, n); }
    // Monte-Carlo elimination (random combinations of blocks of S-pair rows; a combination
    // vanishes by accident with probability about 1/p).
    void set_monte_carlo(bool on) { mc_ = on; }

    void add(Poly f) {
        make_monic(f);
        G.push_back(std::move(f));
        active_.push_back(1);
        update((uint32_t)G.size() - 1);
        if (rec_) {
            std::vector<std::vector<uint32_t>> sup;
            for (Mon m : G.back().m) sup.push_back(exps(m));
            rec_->inputs.push_back(std::move(sup));
        }
    }

    void run() {
        while (!B_.empty()) {
            check_deadline();
            step();
        }
    }

    // A known Groebner basis (monic), used for normal forms; no pairs are formed.
    void set_basis(std::vector<Poly> basis) {
        G = std::move(basis);
        active_.assign(G.size(), 1);
        B_.clear();
    }

    // Normal forms of monomials modulo the basis G (a Groebner basis): for each monomial,
    // the (standard monomial, coefficient) terms of its remainder, in decreasing order.
    // One matrix: the monomials as rows to reduce, reducer rows by symbolic preprocessing.
    std::vector<std::vector<std::pair<Mon, uint32_t>>> normal_forms(const std::vector<Mon>& ms) {
        std::vector<uint32_t> reducers;
        for (uint32_t i = 0; i < G.size(); ++i)
            if (active_[i]) reducers.push_back(i);
        const uint32_t one = (uint32_t)G.size();
        G.push_back(Poly{{T.one()}, {1}});  // the polynomial 1: rows (m, one) are the monomials
        active_.push_back(0);
        Matrix M;
        start_matrix(M);
        std::vector<int32_t> row_of(ms.size(), -1);
        for (size_t k = 0; k < ms.size(); ++k) {
            size_t before = M.rows.size();
            if (add_row(M, ms[k], one, false)) row_of[k] = (int32_t)before;
        }
        preprocess(M, reducers);
        finish_columns(M);
        std::vector<std::vector<std::pair<Mon, uint32_t>>> out(ms.size());
        std::vector<int64_t> acc(M.cols.size(), 0);
        std::vector<uint32_t> oc, ov;
        std::map<Mon, size_t> first;  // duplicate monomials share a row
        for (size_t k = 0; k < ms.size(); ++k) {
            check_deadline();
            if (row_of[k] < 0) {
                out[k] = out[first.at(ms[k])];
                continue;
            }
            first.emplace(ms[k], k);
            const Row& row = M.rows[row_of[k]];
            acc[row.col[0]] = 1;
            oc.clear();
            ov.clear();
            sweep(M, acc, row.col[0], nullptr, oc, ov);
            for (size_t j = 0; j < oc.size(); ++j) out[k].push_back({M.cols[oc[j]], ov[j]});
        }
        G.pop_back();
        active_.pop_back();
        return out;
    }

    // Reduced basis: the minimal active elements with fully reduced tails.
    std::vector<Poly> reduced() {
        double t0 = now();
        std::vector<uint32_t> minimal;
        {
            std::vector<uint32_t> A;
            for (uint32_t i = 0; i < G.size(); ++i)
                if (active_[i]) A.push_back(i);
            for (uint32_t i : A) {
                bool redundant = false;
                for (uint32_t j : A)
                    if (j != i && T.divides(G[j].m[0], G[i].m[0]) && (G[j].m[0] != G[i].m[0] || j < i)) {
                        redundant = true;
                        break;
                    }
                if (!redundant) minimal.push_back(i);
            }
        }
        // Rows: the minimal elements themselves, plus reducers for their tails.
        Matrix M;
        start_matrix(M);
        for (uint32_t i : minimal) add_row(M, T.one(), i, true);
        preprocess(M, minimal);
        finish_columns(M);
        std::vector<Poly> out;
        std::vector<int64_t> acc(M.cols.size(), 0);
        std::vector<uint32_t> oc, ov;
        for (size_t r = 0; r < minimal.size(); ++r) {
            const Row& row = M.rows[r];
            const Poly& g = G[row.g];
            for (size_t k = 1; k < row.col.size(); ++k) acc[row.col[k]] = g.c[k];
            oc.clear();
            ov.clear();
            if (row.col.size() > 1) sweep(M, acc, row.col[1], nullptr, oc, ov);
            Poly f;
            f.m.push_back(g.m[0]);
            f.c.push_back(1);
            for (size_t k = 0; k < oc.size(); ++k) {
                f.m.push_back(M.cols[oc[k]]);
                f.c.push_back(ov[k]);
            }
            out.push_back(std::move(f));
        }
        std::vector<size_t> perm(out.size());
        for (size_t k = 0; k < perm.size(); ++k) perm[k] = k;
        std::sort(perm.begin(), perm.end(), [&](size_t a, size_t b) { return T.cmp(out[a].m[0], out[b].m[0]) > 0; });
        if (rec_) {
            rec_->final_ncols = (uint32_t)M.cols.size();
            for (Mon m : M.cols) rec_->final_colexps.push_back(exps(m));
            for (size_t r = minimal.size(); r < M.rows.size(); ++r) rec_->final_rows.push_back({M.rows[r].g, M.rows[r].col});
            for (size_t k : perm) {
                rec_->minimal.push_back(minimal[k]);
                rec_->final_heads.push_back({M.rows[k].g, M.rows[k].col});
                std::vector<uint32_t> sup;
                for (Mon m : out[k].m) sup.push_back(colidx_[m]);
                rec_->final_supports.push_back(std::move(sup));
            }
        }
        std::vector<Poly> sorted;
        for (size_t k : perm) sorted.push_back(std::move(out[k]));
        st.t_final += now() - t0;
        return sorted;
    }

private:
    struct Pair {
        uint32_t i, j;
        Mon lcm;
        uint32_t deg;
    };
    struct Row {
        Mon u;
        uint32_t g;
        std::vector<Mon> mon;        // u * terms of G[g]
        std::vector<uint32_t> col;   // column indices (increasing)
    };
    struct Matrix {
        std::vector<Row> rows;               // pivot rows and rows to reduce
        std::vector<uint32_t> reduce;        // indices of rows to reduce
        std::vector<Mon> cols;               // column -> monomial (decreasing)
        std::vector<int32_t> piv;            // column -> pivot row or -1
        std::vector<Mon> seen;               // monomials of the matrix
        std::vector<Mon> todo;
        std::unordered_set<uint64_t> keys;   // (u, g) already present
        size_t terms = 0;                    // total length of the rows (budget)
    };
    struct DRow {
        std::vector<uint32_t> col, val;
    };

    uint32_t p_;
    int64_t p2_;
    int threads_ = 1;
    bool mc_ = false;
    Trace* rec_;
    size_t trace_entries_ = 0;
    size_t nstep_ = 0;
    std::vector<Pair> B_;
    std::vector<char> active_;
    // Per monomial marks (epoch-stamped): in the current matrix, has a pivot, column index.
    std::vector<uint32_t> mark_, pivmark_, colidx_;
    uint32_t epoch_ = 0;

    std::vector<uint32_t> exps(Mon m) const {
        const uint16_t* e = T.exp(m);
        return std::vector<uint32_t>(e, e + T.n());
    }

    void make_monic(Poly& f) {
        uint32_t inv = inv_mod(f.c[0], p_);
        for (auto& c : f.c) c = (uint32_t)((uint64_t)c * inv % p_);
    }

    void grow_marks() {
        if (mark_.size() < T.size()) {
            size_t n = std::max(T.size(), 2 * mark_.size());
            mark_.resize(n, 0);
            pivmark_.resize(n, 0);
            colidx_.resize(n, 0);
        }
    }

    // Gebauer-Moller update for the new element k (Becker-Weispfenning, UPDATE).
    void update(uint32_t k) {
        Mon h = G[k].m[0];
        struct Cand {
            uint32_t i;
            Mon lcm;
            bool coprime, alive;
        };
        std::vector<Cand> C;
        for (uint32_t i = 0; i < k; ++i)
            if (active_[i]) C.push_back({i, T.lcm(h, G[i].m[0]), T.coprime(h, G[i].m[0]), true});
        for (size_t a = 0; a < C.size(); ++a) {
            if (C[a].coprime) continue;
            for (size_t b = 0; b < C.size(); ++b)
                if (b != a && C[b].alive && T.divides(C[b].lcm, C[a].lcm)) {
                    C[a].alive = false;
                    break;
                }
        }
        size_t w = 0;
        for (size_t q = 0; q < B_.size(); ++q) {
            const Pair& pr = B_[q];
            bool drop = T.divides(h, pr.lcm) && T.lcm(G[pr.i].m[0], h) != pr.lcm && T.lcm(G[pr.j].m[0], h) != pr.lcm;
            if (!drop) B_[w++] = pr;
        }
        B_.resize(w);
        for (uint32_t i = 0; i < k; ++i)
            if (active_[i] && T.divides(h, G[i].m[0])) active_[i] = 0;
        for (const Cand& c : C)
            if (c.alive && !c.coprime) B_.push_back({c.i, k, c.lcm, T.deg(c.lcm)});
    }

    void start_matrix(Matrix& M) {
        ++epoch_;
        M = Matrix{};
        grow_marks();
    }

    // Adds the row u * G[g] (if new); a pivot row claims its leading monomial.
    bool add_row(Matrix& M, Mon u, uint32_t g, bool pivot) {
        uint64_t key = ((uint64_t)u << 32) | g;
        if (!M.keys.insert(key).second) return false;
        Row r{u, g, {}, {}};
        const Poly& f = G[g];
        M.terms += f.m.size();
        if (M.terms > max_matrix_terms() || M.rows.size() >= max_matrix_rows())
            throw ExpansionBudgetExceeded("groebner: matrix budget exceeded (the computation grows too large)");
        r.mon.resize(f.m.size());
        for (size_t k = 0; k < f.m.size(); ++k) r.mon[k] = T.mul(u, f.m[k]);
        grow_marks();
        for (Mon m : r.mon)
            if (mark_[m] != epoch_) {
                mark_[m] = epoch_;
                M.seen.push_back(m);
                M.todo.push_back(m);
            }
        if (pivot) pivmark_[r.mon[0]] = epoch_;
        else M.reduce.push_back((uint32_t)M.rows.size());
        M.rows.push_back(std::move(r));
        return true;
    }

    // Symbolic preprocessing: a reducer row for every monomial divisible by a leading
    // monomial and not yet led by a pivot row.
    void preprocess(Matrix& M, std::vector<uint32_t> reducers) {
        std::stable_sort(reducers.begin(), reducers.end(), [&](uint32_t a, uint32_t b) { return G[a].m.size() < G[b].m.size(); });
        size_t visited = 0;
        while (!M.todo.empty()) {
            if ((++visited & 4095) == 0) check_deadline();  // a closure can be very large (lex orders)
            Mon m = M.todo.back();
            M.todo.pop_back();
            if (pivmark_[m] == epoch_) continue;
            int best = -1;
            for (uint32_t g : reducers) {  // sorted by length: the first divisor is the shortest
                if (T.divides(G[g].m[0], m)) { best = (int)g; break; }
            }
            if (best < 0) continue;
            add_row(M, T.quot(m, G[best].m[0]), (uint32_t)best, true);
        }
    }

    void finish_columns(Matrix& M) {
        M.cols = M.seen;
        std::sort(M.cols.begin(), M.cols.end(), [&](Mon a, Mon b) { return T.cmp(a, b) > 0; });
        for (uint32_t c = 0; c < M.cols.size(); ++c) colidx_[M.cols[c]] = c;
        M.piv.assign(M.cols.size(), -1);
        std::vector<char> is_reduce(M.rows.size(), 0);
        for (uint32_t r : M.reduce) is_reduce[r] = 1;
        for (uint32_t r = 0; r < M.rows.size(); ++r) {
            Row& row = M.rows[r];
            row.col.resize(row.mon.size());
            for (size_t k = 0; k < row.mon.size(); ++k) row.col[k] = colidx_[row.mon[k]];
            if (!is_reduce[r]) M.piv[row.col[0]] = (int32_t)r;
        }
        st.rows += (long)M.rows.size();
        st.columns += (long)M.cols.size();
    }

    void axpy(int64_t* acc, const uint32_t* cl, const uint32_t* cf, size_t len, uint64_t r) const {
        axpy_mod(acc, cl, cf, len, r, p_, p2_);
    }

    // Reduces the dense row acc (entries in [0, p^2)) from column `from` on by the pivot
    // rows of M and the extra pivots `dpiv` (column -> monic row). Entries left in columns
    // without a pivot go to (oc, ov); acc is zero afterwards.
    void sweep(const Matrix& M, std::vector<int64_t>& acc, uint32_t from, const std::vector<DRow*>* dpiv,
               std::vector<uint32_t>& oc, std::vector<uint32_t>& ov) {
        const uint32_t n = (uint32_t)acc.size();
        for (uint32_t c = from; c < n; ++c) {
            int64_t v = acc[c];
            if (!v) continue;
            acc[c] = 0;
            uint64_t r = (uint64_t)v % p_;
            if (!r) continue;
            int32_t pr = M.piv[c];
            if (pr >= 0) {
                const Row& row = M.rows[pr];
                const uint32_t* cf = G[row.g].c.data();
                const uint32_t* cl = row.col.data();
                axpy(acc.data(), cl, cf, row.col.size(), r);
                continue;
            }
            if (dpiv && (*dpiv)[c]) {
                const DRow& d = *(*dpiv)[c];
                axpy(acc.data(), d.col.data(), d.val.data(), d.col.size(), r);
                continue;
            }
            oc.push_back(c);
            ov.push_back((uint32_t)r);
        }
    }

    // Learning: select the pairs of lowest degree and build the matrix by symbolic
    // preprocessing. Replay: rebuild the recorded rows.
    void build(Matrix& M) {
        uint32_t d = B_[0].deg;
        for (const Pair& pr : B_) d = std::min(d, pr.deg);
        std::vector<Pair> P;
        size_t w = 0;
        for (const Pair& pr : B_) {
            if (pr.deg == d) P.push_back(pr);
            else B_[w++] = pr;
        }
        B_.resize(w);
        st.pairs += (long)P.size();
        std::sort(P.begin(), P.end(), [](const Pair& a, const Pair& b) { return a.lcm < b.lcm; });
        for (size_t q = 0; q < P.size(); ++q) {
            const Pair& pr = P[q];
            bool first = q == 0 || P[q - 1].lcm != pr.lcm;
            Mon ui = T.quot(pr.lcm, G[pr.i].m[0]), uj = T.quot(pr.lcm, G[pr.j].m[0]);
            grow_marks();
            bool claim = first && pivmark_[pr.lcm] != epoch_;
            if (add_row(M, ui, pr.i, claim)) claim = false;
            add_row(M, uj, pr.j, claim);
        }
        std::vector<uint32_t> act;
        for (uint32_t i = 0; i < G.size(); ++i)
            if (active_[i]) act.push_back(i);
        preprocess(M, act);
    }

    void step() {
        ++nstep_;
        ++st.steps;
        Matrix M;
        start_matrix(M);
        double t0 = now();
        build(M);
        double t1 = now();
        finish_columns(M);
        double t2 = now();
        st.t_symbolic += t1 - t0;
        st.t_columns += t2 - t1;

        // The rows to reduce are combinations of S-pair rows: single rows (exact), or random
        // combinations of blocks (Monte-Carlo: per block, combinations until one vanishes).
        // Every thread reduces by the pivot rows and by the new rows found so far by all
        // threads, installed per leading column by compare-and-swap (Monagan-Pearce); a
        // thread that loses the race keeps reducing with the winner's row. The new rows are
        // then in echelon form; back-substitution makes them reduced.
        const uint32_t ncols = (uint32_t)M.cols.size();
        const size_t nred = M.reduce.size();
        using Combo = std::vector<std::pair<uint32_t, uint32_t>>;  // (coefficient, row of M)
        const bool mc = mc_ && nred >= 64;
        const size_t bl = mc ? std::min<size_t>(2048, std::max<size_t>(8, (size_t)std::ceil(std::sqrt((double)nred)))) : 1;
        const size_t nblocks = (nred + bl - 1) / bl;
        // Monte-Carlo: a block stops after `zeros_needed` consecutive random combinations reduce
        // to zero; each does so early with probability at most 1/p, so (1/p)^zeros_needed <=
        // 1e-12 per block.
        const int zeros_needed = mc ? (int)std::ceil(12.0 / std::log10((double)p_)) : 1;
        std::vector<std::atomic<DRow*>> gpiv(ncols);
        for (auto& a : gpiv) a.store(nullptr, std::memory_order_relaxed);
        struct Found {
            DRow* row;
            Combo combo;
        };
        int nt = 1;
        {
            size_t work = 0;
            for (uint32_t r : M.reduce) work += M.rows[r].col.size();
            nt = (threads_ > 1 && nblocks >= 2 && work >= 20000) ? threads_ : 1;
        }
        std::vector<std::deque<DRow>> store(nt);
        std::vector<std::vector<Found>> found(nt);
        // Reduces acc from `from` on by the pivot rows and the installed new rows.
        auto reduce_acc = [&](std::vector<int64_t>& acc, uint32_t from, std::vector<uint32_t>& oc, std::vector<uint32_t>& ov) {
            for (uint32_t c = from; c < ncols; ++c) {
                int64_t v = acc[c];
                if (!v) continue;
                acc[c] = 0;
                uint64_t r = (uint64_t)v % p_;
                if (!r) continue;
                const uint32_t *cl, *cf;
                size_t len;
                int32_t pr = M.piv[c];
                if (pr >= 0) {
                    const Row& row = M.rows[pr];
                    cl = row.col.data();
                    cf = G[row.g].c.data();
                    len = row.col.size();
                } else if (DRow* d = gpiv[c].load(std::memory_order_acquire)) {
                    cl = d->col.data();
                    cf = d->val.data();
                    len = d->col.size();
                } else {
                    oc.push_back(c);
                    ov.push_back((uint32_t)r);
                    continue;
                }
                axpy(acc.data(), cl, cf, len, r);
            }
        };
        std::atomic<size_t> next{0};
        std::atomic<size_t> dense_terms{0};
        auto run_blocks = [&](int t) {
            std::vector<int64_t> acc(ncols, 0);
            std::vector<uint32_t> oc, ov;
            for (size_t b; (b = next.fetch_add(1)) < nblocks;) {
                if ((b & 7) == 0) check_deadline();
                const size_t q0 = b * bl, q1 = std::min(nred, q0 + bl);
                std::mt19937_64 rng(0x9e3779b97f4a7c15ull ^ ((uint64_t)nstep_ << 32) ^ b);
                const size_t tries_max = mc ? q1 - q0 + (size_t)zeros_needed : 1;
                int zeros = 0;
                for (size_t tries = 0; tries < tries_max; ++tries) {
                    Combo cb;
                    uint32_t from = ncols;
                    for (size_t q = q0; q < q1; ++q) {
                        uint32_t c = mc ? (uint32_t)(rng() % ((1u << 20) - 1)) + 1 : 1;  // < 2^20: sums stay below 2^62
                        const Row& row = M.rows[M.reduce[q]];
                        const uint32_t* cf = G[row.g].c.data();
                        for (size_t k = 0; k < row.col.size(); ++k) acc[row.col[k]] += (int64_t)c * cf[k];
                        from = std::min(from, row.col[0]);
                        cb.push_back({c, M.reduce[q]});
                    }
                    bool zero = false;
                    while (true) {
                        oc.clear();
                        ov.clear();
                        reduce_acc(acc, from, oc, ov);
                        if (oc.empty()) { zero = true; break; }
                        if (dense_terms.fetch_add(oc.size(), std::memory_order_relaxed) + oc.size() > max_dense_terms())
                            throw ExpansionBudgetExceeded("groebner: reduced matrix budget exceeded (the computation grows too large)");
                        store[t].push_back(DRow{oc, ov});
                        DRow* dr = &store[t].back();
                        uint32_t inv = inv_mod(dr->val[0], p_);
                        for (auto& v : dr->val) v = (uint32_t)((uint64_t)v * inv % p_);
                        DRow* expected = nullptr;
                        if (gpiv[dr->col[0]].compare_exchange_strong(expected, dr, std::memory_order_acq_rel)) {
                            found[t].push_back({dr, cb});
                            break;
                        }
                        // Another thread installed a row at this column first: reduce further.
                        for (size_t k = 0; k < dr->col.size(); ++k) acc[dr->col[k]] = dr->val[k];
                        from = dr->col[0];
                        store[t].pop_back();
                    }
                    if (zero && ++zeros >= zeros_needed) break;  // the rank is exhausted
                    if (!zero) zeros = 0;
                }
            }
        };
        parallel_for(nt, run_blocks);
        double t3 = now();
        st.t_reduce += t3 - t2;
        // The new rows (echelon form, matrix columns), in compact non-pivot columns for the
        // back-substitution.
        std::vector<uint32_t> npcol;  // compact index -> column
        std::vector<uint32_t> npidx(ncols, 0);
        for (uint32_t c = 0; c < ncols; ++c)
            if (M.piv[c] < 0) {
                npidx[c] = (uint32_t)npcol.size();
                npcol.push_back(c);
            }
        const uint32_t nnp = (uint32_t)npcol.size();
        Matrix none;  // no pivot rows: only the new rows reduce
        none.piv.assign(nnp, -1);
        std::vector<DRow> D;
        std::vector<Combo> survivors;  // the combinations that gave new elements
        for (int t = 0; t < nt; ++t)
            for (auto& f : found[t]) {
                DRow d = std::move(*f.row);
                for (auto& c : d.col) c = npidx[c];
                D.push_back(std::move(d));
                survivors.push_back(std::move(f.combo));
            }
        std::vector<int64_t> acc(nnp, 0);
        std::vector<uint32_t> oc, ov;
        st.zero_rows += (long)(nred - D.size());
        std::vector<DRow*> order;
        for (auto& dr : D) order.push_back(&dr);
        std::sort(order.begin(), order.end(), [](DRow* a, DRow* b) { return a->col[0] > b->col[0]; });
        std::vector<DRow*> right(nnp, nullptr);
        for (DRow* dr : order) {
            if (dr->col.size() > 1) {
                for (size_t k = 1; k < dr->col.size(); ++k) acc[dr->col[k]] = dr->val[k];
                oc.clear();
                ov.clear();
                sweep(none, acc, dr->col[1], &right, oc, ov);
                dr->col.resize(1);
                dr->val.resize(1);
                dr->col.insert(dr->col.end(), oc.begin(), oc.end());
                dr->val.insert(dr->val.end(), ov.begin(), ov.end());
            }
            right[dr->col[0]] = dr;
        }
        for (auto& dr : D)
            for (auto& c : dr.col) c = npcol[c];  // back to matrix columns
        double t4 = now();
        st.t_echelon += t4 - t3;
        if (rec_) {
            // Only the pivot rows in the closure of the surviving rows are kept: the others
            // served rows that reduced to zero (msolve's pruning). Columns are renumbered to
            // the closure.
            CStep t;
            std::vector<char> need(M.rows.size(), 0), col_seen(ncols, 0);
            std::vector<uint32_t> stack;
            for (const auto& cb : survivors)
                for (auto& [c0, r] : cb)
                    for (uint32_t c : M.rows[r].col) stack.push_back(c);
            while (!stack.empty()) {
                uint32_t c = stack.back();
                stack.pop_back();
                if (col_seen[c]) continue;
                col_seen[c] = 1;
                int32_t pr = M.piv[c];
                if (pr >= 0 && !need[pr]) {
                    need[pr] = 1;
                    for (uint32_t c2 : M.rows[pr].col) stack.push_back(c2);
                }
            }
            std::vector<uint32_t> renum(ncols, 0);
            uint32_t used = 0;
            for (uint32_t c = 0; c < ncols; ++c)
                if (col_seen[c]) renum[c] = used++;
            t.ncols = used;
            auto crow = [&](uint32_t r) {
                CRow cr{M.rows[r].g, M.rows[r].col};
                for (auto& c : cr.cols) c = renum[c];
                return cr;
            };
            for (uint32_t r = 0; r < M.rows.size(); ++r)
                if (need[r]) t.piv.push_back(crow(r));
            std::map<uint32_t, uint32_t> srcidx;
            for (const auto& cb : survivors) {
                std::vector<std::pair<uint32_t, uint32_t>> cc;
                for (auto& [c0, r] : cb) {
                    auto it = srcidx.find(r);
                    if (it == srcidx.end()) {
                        it = srcidx.emplace(r, (uint32_t)t.src.size()).first;
                        t.src.push_back(crow(r));
                    }
                    cc.push_back({c0, it->second});
                }
                t.combos.push_back(std::move(cc));
            }
            for (DRow* dr : order) {
                std::vector<uint32_t> sup;
                for (uint32_t c : dr->col) sup.push_back(renum[c]);
                t.supports.push_back(std::move(sup));
            }
            for (const CRow& cr : t.piv) trace_entries_ += cr.cols.size();
            for (const CRow& cr : t.src) trace_entries_ += cr.cols.size();
            for (const auto& sp : t.supports) trace_entries_ += sp.size();
            if (trace_entries_ > max_trace_entries())
                throw ExpansionBudgetExceeded("groebner: trace budget exceeded (the computation grows too large)");
            rec_->steps.push_back(std::move(t));
        }
        // New basis elements, smallest leading monomial first.
        for (DRow* dr : order) {
            Poly f;
            f.m.reserve(dr->col.size());
            for (uint32_t c : dr->col) f.m.push_back(M.cols[c]);
            f.c = std::move(dr->val);
            G.push_back(std::move(f));
            active_.push_back(1);
            update((uint32_t)G.size() - 1);
        }
        st.t_update += now() - t4;
    }
};


// Replays a compiled trace modulo p: pure linear algebra on coefficient vectors aligned with
// the learning supports. Throws TraceMismatch when p breaks the learned structure.
class Replayer {
public:
    Replayer(const Trace& T, uint32_t p) : T_(T), p_(p), p2_((int64_t)p * p) {}

    // inputs[i]: coefficients of input i aligned with T.inputs[i] (all nonzero mod p).
    // Returns the reduced basis as (support index into final_colexps, coefficient) lists.
    std::vector<std::vector<std::pair<uint32_t, uint32_t>>> run(std::vector<std::vector<uint32_t>> inputs) {
        E_ = std::move(inputs);
        for (auto& e : E_) monic(e);
        for (const CStep& st : T_.steps) {
            check_deadline();
            step(st);
        }
        return final_reduction();
    }

private:
    const Trace& T_;
    uint32_t p_;
    int64_t p2_;
    std::vector<std::vector<uint32_t>> E_;  // element coefficients, aligned with learning supports

    void monic(std::vector<uint32_t>& c) {
        if (c.empty() || c[0] == 0) throw TraceMismatch();
        uint64_t inv = n_invmod(c[0], p_);
        for (auto& v : c) v = (uint32_t)((uint64_t)v * inv % p_);
    }

    // Reduces acc from column `from` on: rows piv[c] (element coefficients, columns) and the
    // monic sparse rows drow[c]; leftovers in columns without either go to (oc, ov).
    struct Sp {
        std::vector<uint32_t> col, val;
    };
    void sweep(std::vector<int64_t>& acc, uint32_t from, const std::vector<const CRow*>& piv,
               const std::vector<const Sp*>& drow, std::vector<uint32_t>& oc, std::vector<uint32_t>& ov) {
        const uint32_t n = (uint32_t)acc.size();
        for (uint32_t c = from; c < n; ++c) {
            int64_t v = acc[c];
            if (!v) continue;
            acc[c] = 0;
            uint64_t r = (uint64_t)v % p_;
            if (!r) continue;
            if (const CRow* pr = piv[c]) {
                axpy_mod(acc.data(), pr->cols.data(), E_[pr->g].data(), pr->cols.size(), r, p_, p2_);
                continue;
            }
            if (const Sp* d = drow[c]) {
                axpy_mod(acc.data(), d->col.data(), d->val.data(), d->col.size(), r, p_, p2_);
                continue;
            }
            oc.push_back(c);
            ov.push_back((uint32_t)r);
        }
    }

    void load(std::vector<int64_t>& acc, const CRow& row, size_t from) {
        const auto& c = E_[row.g];
        if (c.size() != row.cols.size()) throw TraceMismatch();
        for (size_t k = from; k < row.cols.size(); ++k) acc[row.cols[k]] = c[k];
    }

    void step(const CStep& st) {
        const uint32_t n = st.ncols;
        std::vector<const CRow*> piv(n, nullptr);
        for (const CRow& r : st.piv) piv[r.cols[0]] = &r;
        std::vector<const Sp*> drow(n, nullptr);
        std::vector<Sp> D;
        D.reserve(st.combos.size());
        std::vector<int64_t> acc(n, 0);
        std::vector<uint32_t> oc, ov;
        for (const auto& cb : st.combos) {
            uint32_t from = n;
            for (auto& [c0, si] : cb) {
                const CRow& r = st.src[si];
                const auto& cf = E_[r.g];
                if (cf.size() != r.cols.size()) throw TraceMismatch();
                for (size_t k = 0; k < r.cols.size(); ++k) acc[r.cols[k]] += (int64_t)c0 * cf[k];
                from = std::min(from, r.cols[0]);
            }
            oc.clear();
            ov.clear();
            sweep(acc, from, piv, drow, oc, ov);
            if (oc.empty()) throw TraceMismatch();  // the row survived in the learning run
            Sp d{oc, ov};
            uint64_t inv = n_invmod(d.val[0], p_);
            for (auto& v : d.val) v = (uint32_t)((uint64_t)v * inv % p_);
            D.push_back(std::move(d));
            if (drow[D.back().col[0]]) throw TraceMismatch();
            drow[D.back().col[0]] = &D.back();
        }
        // Back-substitution from the rightmost pivot, then the new elements, smallest first.
        std::vector<Sp*> order;
        for (auto& d : D) order.push_back(&d);
        std::sort(order.begin(), order.end(), [](Sp* a, Sp* b) { return a->col[0] > b->col[0]; });
        if (order.size() != st.supports.size()) throw TraceMismatch();
        std::vector<const CRow*> nopiv(n, nullptr);
        std::vector<const Sp*> right(n, nullptr);
        for (size_t k = 0; k < order.size(); ++k) {
            Sp* d = order[k];
            if (d->col.size() > 1) {
                for (size_t j = 1; j < d->col.size(); ++j) acc[d->col[j]] = d->val[j];
                oc.clear();
                ov.clear();
                sweep(acc, d->col[1], nopiv, right, oc, ov);
                d->col.resize(1);
                d->val.resize(1);
                d->col.insert(d->col.end(), oc.begin(), oc.end());
                d->val.insert(d->val.end(), ov.begin(), ov.end());
            }
            right[d->col[0]] = d;
            // Aligned with the learning support (a column outside it means a different structure).
            const auto& sup = st.supports[k];
            if (sup.empty() || sup[0] != d->col[0]) throw TraceMismatch();
            std::vector<uint32_t> c(sup.size(), 0);
            size_t j = 0;
            for (size_t t = 0; t < d->col.size(); ++t) {
                while (j < sup.size() && sup[j] < d->col[t]) ++j;
                if (j == sup.size() || sup[j] != d->col[t]) throw TraceMismatch();
                c[j] = d->val[t];
            }
            E_.push_back(std::move(c));
        }
    }

    std::vector<std::vector<std::pair<uint32_t, uint32_t>>> final_reduction() {
        const uint32_t n = T_.final_ncols;
        std::vector<const CRow*> piv(n, nullptr);
        for (const CRow& r : T_.final_rows) piv[r.cols[0]] = &r;
        for (const CRow& r : T_.final_heads) piv[r.cols[0]] = &r;
        std::vector<const Sp*> none(n, nullptr);
        std::vector<int64_t> acc(n, 0);
        std::vector<uint32_t> oc, ov;
        std::vector<std::vector<std::pair<uint32_t, uint32_t>>> out;
        for (size_t k = 0; k < T_.final_heads.size(); ++k) {
            const CRow& h = T_.final_heads[k];
            if (E_[h.g].empty() || E_[h.g][0] != 1) throw TraceMismatch();
            load(acc, h, 1);
            oc.clear();
            ov.clear();
            if (h.cols.size() > 1) sweep(acc, h.cols[1], piv, none, oc, ov);
            const auto& sup = T_.final_supports[k];
            std::vector<std::pair<uint32_t, uint32_t>> f{{h.cols[0], 1}};
            size_t j = 1;
            for (size_t t = 0; t < oc.size(); ++t) {
                while (j < sup.size() && sup[j] < oc[t]) ++j;
                if (j == sup.size() || sup[j] != oc[t]) throw TraceMismatch();
                f.push_back({oc[t], ov[t]});
            }
            out.push_back(std::move(f));
        }
        return out;
    }
};

// ---------------------------------------------------------------- one prime

inline uint32_t mod_rational(const fmpq* q, uint32_t p) {
    ulong n = fmpz_fdiv_ui(fmpq_numref(q), p);
    ulong d = fmpz_fdiv_ui(fmpq_denref(q), p);
    if (d == 0) throw DivisionByZeroError("groebner: a coefficient's denominator is divisible by the prime");
    return (uint32_t)n_mulmod2_preinv(n, n_invmod(d, p), p, n_preinvert_limb(p));
}

// The image of c in F_p, with i mapped to s (s^2 = -1 mod p; s = 0 for real c only).
inline uint32_t mod_coeff(const Num& c, uint32_t p, uint32_t s = 0) {
    uint32_t a = mod_rational(c.re(), p);
    if (c.is_real()) return a;
    if (!s) throw UnsupportedDomainError("groebner: non-real coefficient");
    uint64_t b = mod_rational(c.im(), p);
    return (uint32_t)((a + b * s) % p);
}

inline int default_threads() { return pool_width(8); }

// Standard monomials of a zero-dimensional leading ideal, breadth-first from 1; false when
// infinitely many (or more than limit, unless throw_on_limit). Defined in fglm.cpp.
bool standard_monomials(const std::vector<std::vector<uint32_t>>& leads, int n, std::vector<std::vector<uint32_t>>& out,
                        size_t limit, bool throw_on_limit = true);
// The reduced lex basis modulo p from the reduced grevlex basis G (monic, decreasing leads);
// false when the ideal is not zero-dimensional or has more than limit standard monomials.
bool fglm_lex(const std::vector<ModPoly>& G, int n, uint32_t p, std::vector<ModPoly>& out, size_t limit = 4096);

inline std::vector<ModPoly> run_mod(const std::vector<QPoly>& input, int nvars, OrderSpec order, uint32_t p, F4Stats* stats,
                             Trace* record = nullptr, const Trace* replay = nullptr, int threads = 1, uint32_t sqrt_m1 = 0,
                             bool monte_carlo = false) {
    F4 f(nvars, order, p, record);
    f.set_threads(threads);
    f.set_monte_carlo(monte_carlo);
    for (const QPoly& q : input) {
        std::vector<std::pair<Mon, uint32_t>> terms;
        for (const Term& t : q) {
            uint32_t c = mod_coeff(t.coeff, p, sqrt_m1);
            if (c) terms.push_back({f.T.insert(t.exp.data()), c});
        }
        std::sort(terms.begin(), terms.end(), [&](auto& a, auto& b) { return f.T.cmp(a.first, b.first) > 0; });
        Poly g;
        for (auto& [m, c] : terms) {
            if (!g.m.empty() && g.m.back() == m) {
                g.c.back() = (uint32_t)(((uint64_t)g.c.back() + c) % p);
                if (!g.c.back()) { g.m.pop_back(); g.c.pop_back(); }
                continue;
            }
            g.m.push_back(m);
            g.c.push_back(c);
        }
        if (!g.m.empty()) f.add(std::move(g));
    }
    f.run();
    std::vector<Poly> R = f.reduced();
    if (stats) *stats = f.st;
    std::vector<ModPoly> out;
    for (const Poly& g : R) {
        ModPoly mp;
        for (size_t k = 0; k < g.m.size(); ++k) {
            const uint16_t* e = f.T.exp(g.m[k]);
            mp.push_back({std::vector<uint32_t>(e, e + nvars), g.c[k]});
        }
        out.push_back(std::move(mp));
    }
    return out;
}


// Lex on a zero-dimensional ideal is computed as grevlex followed by FGLM.
inline bool lex_via_fglm(OrderSpec order, int nvars) { return order.order == Order::Lex && order.block == 0 && nvars > 1; }

// ---------------------------------------------------------------- lex through homogenization

// The input homogenized with a new last variable h (index nvars): every term times h^(d - |e|),
// d the total degree of its polynomial. The map is injective on the terms of a polynomial.
inline std::vector<QPoly> homogenize(const std::vector<QPoly>& input, int nvars) {
    std::vector<QPoly> out;
    out.reserve(input.size());
    for (const QPoly& q : input) {
        uint32_t d = 0;
        for (const Term& t : q) {
            uint32_t s = 0;
            for (uint32_t k : t.exp) s += k;
            d = std::max(d, s);
        }
        QPoly h;
        h.reserve(q.size());
        for (const Term& t : q) {
            std::vector<uint32_t> e(t.exp.begin(), t.exp.end());
            uint32_t s = 0;
            for (uint32_t k : e) s += k;
            e.resize((size_t)nvars + 1, 0);
            e[nvars] = d - s;
            h.push_back({std::move(e), t.coeff});
        }
        out.push_back(std::move(h));
    }
    return out;
}

// The reduced lex basis of I modulo p from the reduced lex basis GH (monic, decreasing leads) of
// the ideal generated by the homogenized input, h smallest: setting h = 1 gives a lex basis of I
// (for f in I, h^k f^h lies in that ideal for some k and its lex leading monomial is
// LM(f) h^j, while a homogeneous g keeps its leading x-part when h = 1; Cox, Little, O'Shea,
// "Ideals, Varieties, and Algorithms", ch. 8 §4), which is then made minimal and reduced.
// The same holds for the block order lex(x) then degrevlex(t) with h last in the second block:
// on homogeneous polynomials with equal x-parts, degrevlex in (t, h) compares the t-parts by
// degree and then by degrevlex, as the dehomogenized order does. False when an element is not monic.
inline bool dehomogenized_lex(const std::vector<ModPoly>& gh, int nvars, uint32_t p, std::vector<ModPoly>& out, int block = 0) {
    F4 f(nvars, OrderSpec(Order::Lex, block), p);
    std::vector<Poly> basis;
    basis.reserve(gh.size());
    for (const ModPoly& g : gh) {
        if (g.empty() || g[0].coeff != 1) return false;
        std::vector<std::pair<Mon, uint32_t>> terms;
        terms.reserve(g.size());
        for (const ModTerm& t : g) terms.push_back({f.T.insert(t.exp.data()), t.coeff});  // the first nvars exponents
        std::sort(terms.begin(), terms.end(), [&](auto& a, auto& b) { return f.T.cmp(a.first, b.first) > 0; });
        Poly q;
        for (auto& [m, c] : terms) {
            if (!q.m.empty() && q.m.back() == m) return false;  // a homogeneous element has distinct x-parts
            q.m.push_back(m);
            q.c.push_back(c);
        }
        if (q.c[0] != 1) return false;
        basis.push_back(std::move(q));
    }
    f.set_basis(std::move(basis));
    std::vector<Poly> R = f.reduced();
    out.clear();
    for (const Poly& g : R) {
        ModPoly mp;
        for (size_t k = 0; k < g.m.size(); ++k) {
            const uint16_t* e = f.T.exp(g.m[k]);
            mp.push_back({std::vector<uint32_t>(e, e + nvars), g.c[k]});
        }
        out.push_back(std::move(mp));
    }
    return true;
}

// Lex on a positive-dimensional ideal. Direct F4 in lex is unusable there: a reducer's tail can
// have a higher total degree than its leading term, so the symbolic-preprocessing closure (and
// the exponents) grow without bound; three random quadrics in four variables ran for minutes and
// ended with "exponent above 65535". On the homogenized input every matrix is homogeneous of one
// degree, so F4 proceeds degree by degree like grevlex. The trace records the homogeneous run;
// its inputs are rewritten to the original supports (the coefficients are the same), so a replay
// takes the original input.
inline std::vector<ModPoly> homogenized_lex(const std::vector<QPoly>& input, int nvars, uint32_t p, Trace* rec, int threads,
                                            uint32_t sqrt_m1, bool monte_carlo, int block = 0) {
    std::vector<ModPoly> gh = run_mod(homogenize(input, nvars), nvars + 1, OrderSpec(Order::Lex, block), p, nullptr, rec, nullptr,
                                      threads, sqrt_m1, monte_carlo);
    if (rec) {
        rec->homogenized = true;
        rec->homogenized_block = block;
        for (auto& sup : rec->inputs)
            for (auto& e : sup) e.resize((size_t)nvars);
    }
    std::vector<ModPoly> out;
    if (!dehomogenized_lex(gh, nvars, p, out, block)) throw UnsupportedDomainError("groebner: homogenized lex basis is not monic");
    return out;
}

// The reduced basis modulo p in the requested order. With fglm set (lex_via_fglm), F4 runs in
// grevlex (recording into rec) and FGLM converts; when the ideal turns out positive-dimensional,
// fglm is cleared and F4 runs in lex on the homogenized input (rec restarted; homogenized_lex),
// as for every plain lex call made with fglm already cleared.
inline std::vector<ModPoly> run_mod_target(const std::vector<QPoly>& input, int nvars, OrderSpec order, uint32_t p, Trace* rec,
                                           int threads, uint32_t sqrt_m1, bool monte_carlo, bool& fglm) {
    if (fglm) {
        std::vector<ModPoly> g = run_mod(input, nvars, OrderSpec(Order::DegRevLex), p, nullptr, rec, nullptr, threads, sqrt_m1,
                                         monte_carlo),
                             lex;
        if (fglm_lex(g, nvars, p, lex)) return lex;
        fglm = false;
        if (rec) *rec = Trace();
    }
    // fglm cleared (now or by a caller that learned it): lex on a positive-dimensional ideal.
    if (lex_via_fglm(order, nvars)) return homogenized_lex(input, nvars, p, rec, threads, sqrt_m1, monte_carlo);
    // Lex on the generators, degrevlex on the parameters: the ideal is positive-dimensional.
    if (order.order == Order::Lex && order.block > 0 && order.block < nvars)
        return homogenized_lex(input, nvars, p, rec, threads, sqrt_m1, monte_carlo, order.block);
    return run_mod(input, nvars, order, p, nullptr, rec, nullptr, threads, sqrt_m1, monte_carlo);
}

// A replayed grevlex image (aligned with the trace's final supports) converted to lex by FGLM,
// or, for a homogenized trace, the replayed homogeneous lex basis dehomogenized and reduced.
inline bool fglm_replayed(const Trace& T, const std::vector<std::vector<uint32_t>>& img, int nvars, uint32_t p,
                          std::vector<ModPoly>& lex) {
    std::vector<ModPoly> g(img.size());
    for (size_t k = 0; k < img.size(); ++k) {
        for (size_t j = 0; j < img[k].size(); ++j)
            if (img[k][j]) g[k].push_back({T.final_colexps[T.final_supports[k][j]], img[k][j]});
        if (g[k].empty() || g[k][0].coeff != 1) return false;
    }
    if (T.homogenized) return dehomogenized_lex(g, nvars, p, lex, T.homogenized_block);
    return fglm_lex(g, nvars, p, lex);
}

// Coefficients of g at the positions of a learned layout (per element, term exponents).
inline bool align_exps(const std::vector<std::vector<std::vector<uint32_t>>>& exps, const std::vector<ModPoly>& g,
                       std::vector<std::vector<uint32_t>>& out) {
    if (g.size() != exps.size()) return false;
    out.assign(g.size(), {});
    for (size_t k = 0; k < g.size(); ++k) {
        if (g[k].empty() || g[k][0].exp != exps[k][0]) return false;
        out[k].assign(exps[k].size(), 0);
        size_t j = 0;
        for (const ModTerm& t : g[k]) {  // both in decreasing order
            while (j < exps[k].size() && exps[k][j] != t.exp) ++j;
            if (j == exps[k].size()) return false;
            out[k][j] = t.coeff;
        }
    }
    return true;
}

// ---------------------------------------------------------------- lifting over Q

struct Z {
    fmpz_t v;
    Z() { fmpz_init(v); }
    Z(const Z& o) { fmpz_init_set(v, o.v); }
    Z& operator=(const Z& o) { fmpz_set(v, o.v); return *this; }
    ~Z() { fmpz_clear(v); }
};

// Coefficient arrays aligned with a fixed structure (the same positions for every prime).
using Aligned = std::vector<std::vector<uint32_t>>;

// Chinese remaindering of aligned images, a batch of primes at a time: the batch residues
// are combined modulo the batch product first (small numbers, precomputed idempotents),
// then one big step per coefficient; parallel over elements.
class Lift {
public:
    void add_batch(const std::vector<const Aligned*>& imgs, const std::vector<uint32_t>& ps, int threads) {
        if (imgs.empty()) return;
        if (vals_.empty()) {
            vals_.resize(imgs[0]->size());
            for (size_t k = 0; k < vals_.size(); ++k) vals_[k].resize((*imgs[0])[k].size());
        }
        const size_t b = ps.size();
        // Batch product Pb, idempotents e_t (e_t = 1 mod p_t, 0 mod the others), and
        // inv = M^-1 mod Pb (M: the modulus so far).
        Z Pb;
        fmpz_one(Pb.v);
        for (uint32_t p : ps) fmpz_mul_ui(Pb.v, Pb.v, p);
        std::vector<Z> e(b);
        Z q, t;
        for (size_t i = 0; i < b; ++i) {
            fmpz_divexact_ui(q.v, Pb.v, ps[i]);
            ulong r = fmpz_fdiv_ui(q.v, ps[i]);
            fmpz_mul_ui(e[i].v, q.v, n_invmod(r, ps[i]));
        }
        Z inv;
        bool first = fmpz_is_zero(M_.v);
        if (!first) {
            fmpz_mod(t.v, M_.v, Pb.v);
            fmpz_invmod(inv.v, t.v, Pb.v);
        }
        const size_t nk = vals_.size();
        std::atomic<size_t> next{0};
        auto work = [&]() {
            Z r, d;
            for (size_t k; (k = next.fetch_add(1)) < nk;) {
                for (size_t j = 0; j < vals_[k].size(); ++j) {
                    fmpz_zero(r.v);
                    for (size_t i = 0; i < b; ++i) fmpz_addmul_ui(r.v, e[i].v, (*imgs[i])[k][j]);
                    fmpz_mod(r.v, r.v, Pb.v);
                    if (first) {
                        fmpz_swap(vals_[k][j].v, r.v);
                        continue;
                    }
                    // v += M ((r - v) inv mod Pb)
                    fmpz_mod(d.v, vals_[k][j].v, Pb.v);
                    fmpz_sub(d.v, r.v, d.v);
                    fmpz_mul(d.v, d.v, inv.v);
                    fmpz_mod(d.v, d.v, Pb.v);
                    fmpz_addmul(vals_[k][j].v, M_.v, d.v);
                }
            }
        };
        run_parallel(work, threads, nk);
        if (first) fmpz_set(M_.v, Pb.v);
        else fmpz_mul(M_.v, M_.v, Pb.v);
        primes_ += (long)b;
    }

    // Coefficient reconstruction. Per element, Delta is the lcm of the denominators found so
    // far; Delta c is tried as an integer first (accepted when it is 64 bits below the
    // modulus: a random residue lands there with probability 2^-64), which needs about half
    // the primes of rational reconstruction once the denominators are known.
    bool reconstruct(std::vector<std::vector<Num>>& out, int threads) const {
        out.assign(vals_.size(), {});
        std::atomic<bool> ok{true};
        std::atomic<size_t> next{0};
        auto work = [&]() {
            fmpq_t q;
            fmpz_t delta, x;
            fmpq_init(q);
            fmpz_init(delta);
            fmpz_init(x);
            for (size_t k; ok && (k = next.fetch_add(1)) < vals_.size();) {
                fmpz_one(delta);
                out[k].reserve(vals_[k].size());
                for (size_t j = 0; j < vals_[k].size(); ++j) {
                    if (fmpz_is_zero(vals_[k][j].v)) { out[k].push_back(Num(0)); continue; }
                    if (!coefficient(q, vals_[k][j].v, delta, x)) { ok = false; break; }
                    out[k].push_back(Num::take_real(q));
                }
            }
            fmpq_clear(q);
            fmpz_clear(delta);
            fmpz_clear(x);
        };
        run_parallel(work, threads, vals_.size());
        return ok;
    }

    // A few witness coefficients (the last terms of the last elements and of the first): the
    // full reconstruction is attempted only when they reconstruct and agree with the previous
    // attempt.
    bool witnesses_stable() {
        std::vector<std::string> now;
        fmpq_t q;
        fmpz_t delta, x;
        fmpq_init(q);
        fmpz_init(delta);
        fmpz_init(x);
        bool ok = true;
        std::vector<size_t> ks;
        for (size_t k = vals_.size(); k-- > 0 && ks.size() < 3;) ks.push_back(k);
        if (!vals_.empty()) ks.push_back(0);
        for (size_t k : ks) {
            if (vals_[k].empty()) continue;
            fmpz_one(delta);
            if (!coefficient(q, vals_[k].back().v, delta, x)) { ok = false; break; }
            char* str = fmpq_get_str(nullptr, 10, q);
            now.push_back(str);
            flint_free(str);
        }
        fmpq_clear(q);
        fmpz_clear(delta);
        fmpz_clear(x);
        bool stable = ok && now == witnesses_;
        witnesses_ = ok ? now : std::vector<std::string>{};
        return stable;
    }

    long primes() const { return primes_; }

private:
    template <class F>
    static void run_parallel(F& work, int threads, size_t items) {
        int nt = (int)std::min<size_t>((size_t)std::max(1, threads), std::max<size_t>(1, items / 4));
        parallel_for(nt, [&](int) { work(); });
    }
    bool coefficient(fmpq_t q, const fmpz_t a, fmpz_t delta, fmpz_t x) const {
        fmpz_mul(x, delta, a);
        fmpz_smod(x, x, M_.v);
        if ((slong)fmpz_bits(x) + 64 < (slong)fmpz_bits(M_.v)) {
            fmpq_set_fmpz_frac(q, x, delta);
            return true;
        }
        if (!fmpq_reconstruct_fmpz(q, a, M_.v)) return false;
        fmpz_lcm(delta, delta, fmpq_denref(q));
        return true;
    }

    std::vector<std::vector<Z>> vals_;
    Z M_;
    long primes_ = 0;
    std::vector<std::string> witnesses_;
};


}  // namespace wolfsymb::gb::detail
