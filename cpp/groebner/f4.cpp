#include "groebner/f4.hpp"

#include <algorithm>
#include <cstring>
#include <exception>
#include <atomic>
#include <chrono>
#include <map>
#include <mutex>
#include <thread>
#include <unordered_set>

#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <flint/ulong_extras.h>

#include "core/deadline.hpp"
#include "core/error.hpp"

namespace wolfsymb::gb {

namespace {

using Mon = uint32_t;

double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

// ---------------------------------------------------------------- monomials

// Interned monomials: exponent vectors (16 bits per variable), total degree, a
// divisibility mask and a linear hash (hash(a b) = hash(a) + hash(b)).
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

uint32_t inv_mod(uint32_t a, uint32_t p) { return (uint32_t)n_invmod(a, p); }

// What a run over one prime learned, replayed for the other primes (Traverso's trace
// algorithm): per step, the reducer rows and only those S-pair rows that produced new
// basis elements (zero reductions are skipped), the number of columns and the new
// leading monomials, which a replay must reproduce.
struct TraceStep {
    std::vector<std::pair<std::vector<uint32_t>, uint32_t>> pivots, reduce;  // (multiplier, element)
    size_t ncols = 0;
    std::vector<std::vector<uint32_t>> leads;
};
struct Trace {
    std::vector<TraceStep> steps;
    std::vector<uint32_t> minimal;
    TraceStep final_rows;  // reducers of the final interreduction
};
struct TraceMismatch {};

class F4 {
public:
    F4(int n, OrderSpec ord, uint32_t p, Trace* record = nullptr, const Trace* replay = nullptr)
        : T(n, ord), p_(p), p2_((int64_t)p * p), rec_(record), play_(replay) {}

    MonTable T;
    std::vector<Poly> G;
    F4Stats st;

    void set_threads(int n) { threads_ = std::max(1, n); }

    void add(Poly f) {
        make_monic(f);
        G.push_back(std::move(f));
        active_.push_back(1);
        if (!play_) update((uint32_t)G.size() - 1);
    }

    void run() {
        if (play_) {
            for (size_t s = 0; s < play_->steps.size(); ++s) {
                check_deadline();
                step();
            }
            return;
        }
        while (!B_.empty()) {
            check_deadline();
            step();
        }
    }

    // Reduced basis: the minimal active elements with fully reduced tails.
    std::vector<Poly> reduced() {
        double t0 = now();
        std::vector<uint32_t> minimal;
        if (play_) {
            minimal = play_->minimal;
        } else {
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
        if (play_) {
            for (auto& [u, g] : play_->final_rows.pivots) add_row(M, T.insert(u.data()), g, true);
            if (M.seen.size() != play_->final_rows.ncols) throw TraceMismatch();
        } else {
            size_t first = M.rows.size();
            preprocess(M, minimal);
            if (rec_) {
                rec_->minimal = minimal;
                for (size_t r = first; r < M.rows.size(); ++r) rec_->final_rows.pivots.push_back({exps(M.rows[r].u), M.rows[r].g});
                rec_->final_rows.ncols = M.seen.size();
            }
        }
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
        std::sort(out.begin(), out.end(), [&](const Poly& a, const Poly& b) { return T.cmp(a.m[0], b.m[0]) > 0; });
        st.t_final += now() - t0;
        return out;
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
    };
    struct DRow {
        std::vector<uint32_t> col, val;
    };

    uint32_t p_;
    int64_t p2_;
    int threads_ = 1;
    Trace* rec_;
    const Trace* play_;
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
    void preprocess(Matrix& M, const std::vector<uint32_t>& reducers) {
        while (!M.todo.empty()) {
            Mon m = M.todo.back();
            M.todo.pop_back();
            if (pivmark_[m] == epoch_) continue;
            int best = -1;
            for (uint32_t g : reducers) {
                if (!T.divides(G[g].m[0], m)) continue;
                if (best < 0 || G[g].m.size() < G[best].m.size()) best = (int)g;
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
                for (size_t k = 1, len = row.col.size(); k < len; ++k) {
                    int64_t x = acc[cl[k]] - (int64_t)(r * cf[k]);
                    acc[cl[k]] = x < 0 ? x + p2_ : x;
                }
                continue;
            }
            if (dpiv && (*dpiv)[c]) {
                const DRow& d = *(*dpiv)[c];
                for (size_t k = 1, len = d.col.size(); k < len; ++k) {
                    int64_t x = acc[d.col[k]] - (int64_t)(r * d.val[k]);
                    acc[d.col[k]] = x < 0 ? x + p2_ : x;
                }
                continue;
            }
            oc.push_back(c);
            ov.push_back((uint32_t)r);
        }
    }

    // Learning: select the pairs of lowest degree and build the matrix by symbolic
    // preprocessing. Replay: rebuild the recorded rows.
    void build(Matrix& M, const TraceStep* S) {
        if (S) {
            for (auto& [u, g] : S->pivots) add_row(M, T.insert(u.data()), g, true);
            for (auto& [u, g] : S->reduce) add_row(M, T.insert(u.data()), g, false);
            if (M.seen.size() != S->ncols) throw TraceMismatch();
            return;
        }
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
        const TraceStep* S = play_ ? &play_->steps[nstep_] : nullptr;
        ++nstep_;
        ++st.steps;
        Matrix M;
        start_matrix(M);
        double t0 = now();
        build(M, S);
        double t1 = now();
        finish_columns(M);
        double t2 = now();
        st.t_symbolic += t1 - t0;
        st.t_columns += t2 - t1;

        // Phase 1 (parallel): each S-pair row reduced by the pivot rows; what is left lives
        // in the non-pivot columns, renumbered compactly.
        const uint32_t ncols = (uint32_t)M.cols.size();
        std::vector<uint32_t> npcol;  // compact index -> column
        std::vector<uint32_t> npidx(ncols, 0);
        for (uint32_t c = 0; c < ncols; ++c)
            if (M.piv[c] < 0) {
                npidx[c] = (uint32_t)npcol.size();
                npcol.push_back(c);
            }
        const size_t nred = M.reduce.size();
        std::vector<DRow> R(nred);
        auto reduce_range = [&](std::atomic<size_t>& next) {
            std::vector<int64_t> acc(ncols, 0);
            std::vector<uint32_t> oc, ov;
            for (size_t q; (q = next.fetch_add(1)) < nred;) {
                if ((q & 15) == 0) check_deadline();
                const Row& row = M.rows[M.reduce[q]];
                const Poly& g = G[row.g];
                for (size_t k = 0; k < row.col.size(); ++k) acc[row.col[k]] = g.c[k];
                oc.clear();
                ov.clear();
                sweep(M, acc, row.col[0], nullptr, oc, ov);
                for (auto& c : oc) c = npidx[c];
                R[q].col = oc;
                R[q].val = ov;
            }
        };
        std::atomic<size_t> next{0};
        size_t work = 0;
        for (uint32_t r : M.reduce) work += M.rows[r].col.size();
        int nt = (threads_ > 1 && nred >= 64 && work >= 20000) ? threads_ : 1;
        if (nt == 1) {
            reduce_range(next);
        } else {
            CancelToken token = cancel_token();
            std::vector<std::exception_ptr> err(nt);
            std::vector<std::thread> pool;
            for (int t = 0; t < nt; ++t)
                pool.emplace_back([&, t]() {
                    try {
                        WorkerScope scope(token);
                        reduce_range(next);
                    } catch (...) {
                        err[t] = std::current_exception();
                    }
                });
            for (auto& th : pool) th.join();
            for (auto& e : err)
                if (e) std::rethrow_exception(e);
        }

        double t3 = now();
        st.t_reduce += t3 - t2;
        // Phase 2: echelon form of the leftovers (compact columns), then back-substitution.
        // With threads, each chunk of rows is echelonized on its own first (most rows are
        // dependent and vanish there), and the chunk results are merged sequentially.
        const uint32_t nnp = (uint32_t)npcol.size();
        Matrix none;  // no pivot rows: only the new rows reduce
        none.piv.assign(nnp, -1);
        // Echelonizes rows idx (in order) against `piv`, appending the new monic rows to out.
        auto echelon = [&](std::vector<DRow>& rows, const std::vector<size_t>& idx, std::vector<DRow*>& piv,
                           std::vector<DRow>& out, std::vector<size_t>& origin, std::vector<int64_t>& acc) {
            std::vector<uint32_t> oc, ov;
            for (size_t q : idx) {
                DRow& in = rows[q];
                if (in.col.empty()) continue;
                for (size_t k = 0; k < in.col.size(); ++k) acc[in.col[k]] = in.val[k];
                oc.clear();
                ov.clear();
                sweep(none, acc, in.col[0], &piv, oc, ov);
                in = DRow{};
                if (oc.empty()) continue;
                DRow dr{oc, ov};
                uint32_t inv = inv_mod(dr.val[0], p_);
                for (auto& v : dr.val) v = (uint32_t)((uint64_t)v * inv % p_);
                out.push_back(std::move(dr));
                origin.push_back(q);
                piv[out.back().col[0]] = &out.back();
            }
        };
        std::vector<int64_t> acc(nnp, 0);
        std::vector<DRow> D;
        D.reserve(nred);
        std::vector<size_t> Dorigin;
        std::vector<DRow*> dpiv(nnp, nullptr);
        std::vector<uint32_t> oc, ov, survivors;
        int nt2 = (threads_ > 1 && nred >= 256) ? threads_ : 1;
        if (nt2 == 1) {
            std::vector<size_t> all(nred);
            for (size_t q = 0; q < nred; ++q) all[q] = q;
            echelon(R, all, dpiv, D, Dorigin, acc);
        } else {
            std::vector<std::vector<DRow>> local(nt2);
            std::vector<std::vector<size_t>> lorigin(nt2);
            CancelToken token = cancel_token();
            std::vector<std::exception_ptr> err(nt2);
            std::vector<std::thread> pool;
            for (int t = 0; t < nt2; ++t)
                pool.emplace_back([&, t]() {
                    try {
                        WorkerScope scope(token);
                        std::vector<size_t> idx;
                        for (size_t q = (size_t)t; q < nred; q += (size_t)nt2) idx.push_back(q);
                        std::vector<DRow*> piv(nnp, nullptr);
                        std::vector<int64_t> a(nnp, 0);
                        local[t].reserve(idx.size());
                        echelon(R, idx, piv, local[t], lorigin[t], a);
                    } catch (...) {
                        err[t] = std::current_exception();
                    }
                });
            for (auto& th : pool) th.join();
            for (auto& e : err)
                if (e) std::rethrow_exception(e);
            // Merge: chunk results in order of their original rows.
            std::vector<std::pair<size_t, DRow*>> cand;
            for (int t = 0; t < nt2; ++t)
                for (size_t k = 0; k < local[t].size(); ++k) cand.push_back({lorigin[t][k], &local[t][k]});
            std::sort(cand.begin(), cand.end(), [](auto& a, auto& b) { return a.first < b.first; });
            std::vector<DRow> merged(cand.size());
            std::vector<size_t> idx(cand.size());
            for (size_t k = 0; k < cand.size(); ++k) {
                merged[k] = std::move(*cand[k].second);
                idx[k] = k;
            }
            std::vector<size_t> morigin;
            echelon(merged, idx, dpiv, D, morigin, acc);
            for (size_t k : morigin) Dorigin.push_back(cand[k].first);
        }
        st.zero_rows += (long)(nred - D.size());
        for (size_t k : Dorigin) survivors.push_back(M.reduce[k]);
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
        if (S) {
            if (order.size() != S->leads.size()) throw TraceMismatch();
            for (size_t k = 0; k < order.size(); ++k)
                if (exps(M.cols[order[k]->col[0]]) != S->leads[k]) throw TraceMismatch();
        } else if (rec_) {
            TraceStep t;
            std::vector<char> is_reduce(M.rows.size(), 0);
            for (uint32_t r : M.reduce) is_reduce[r] = 1;
            for (uint32_t r = 0; r < M.rows.size(); ++r)
                if (!is_reduce[r]) t.pivots.push_back({exps(M.rows[r].u), M.rows[r].g});
            for (uint32_t r : survivors) t.reduce.push_back({exps(M.rows[r].u), M.rows[r].g});
            t.ncols = M.seen.size();
            for (DRow* dr : order) t.leads.push_back(exps(M.cols[dr->col[0]]));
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
            if (!play_) update((uint32_t)G.size() - 1);
        }
        st.t_update += now() - t4;
    }
};

uint32_t mod_rational(const fmpq* q, uint32_t p) {
    ulong n = fmpz_fdiv_ui(fmpq_numref(q), p);
    ulong d = fmpz_fdiv_ui(fmpq_denref(q), p);
    if (d == 0) throw DivisionByZeroError("groebner: a coefficient's denominator is divisible by the prime");
    return (uint32_t)n_mulmod2_preinv(n, n_invmod(d, p), p, n_preinvert_limb(p));
}

// The image of c in F_p, with i mapped to s (s^2 = -1 mod p; s = 0 for real c only).
uint32_t mod_coeff(const Num& c, uint32_t p, uint32_t s = 0) {
    uint32_t a = mod_rational(c.re(), p);
    if (c.is_real()) return a;
    if (!s) throw UnsupportedDomainError("groebner: non-real coefficient");
    uint64_t b = mod_rational(c.im(), p);
    return (uint32_t)((a + b * s) % p);
}

int default_threads() { return (int)std::min(8u, std::max(1u, std::thread::hardware_concurrency())); }

std::vector<ModPoly> run_mod(const std::vector<QPoly>& input, int nvars, OrderSpec order, uint32_t p, F4Stats* stats,
                             Trace* record = nullptr, const Trace* replay = nullptr, int threads = 1, uint32_t sqrt_m1 = 0) {
    F4 f(nvars, order, p, record, replay);
    f.set_threads(threads);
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

// ---------------------------------------------------------------- multi-modular driver

struct Z {
    fmpz_t v;
    Z() { fmpz_init(v); }
    Z(const Z& o) { fmpz_init_set(v, o.v); }
    Z& operator=(const Z& o) { fmpz_set(v, o.v); return *this; }
    ~Z() { fmpz_clear(v); }
};

using Signature = std::vector<std::vector<uint32_t>>;

Signature signature(const std::vector<ModPoly>& g) {
    Signature s;
    for (const ModPoly& f : g) s.push_back(f[0].exp);
    return s;
}

// Chinese remaindering of the bases modulo the accepted primes.
class Lift {
public:
    void add(const std::vector<ModPoly>& g, uint32_t p) {
        if (polys_.empty()) polys_.resize(g.size());
        for (size_t k = 0; k < g.size(); ++k) {
            auto& P = polys_[k];
            std::vector<char> hit(P.vals.size(), 0);
            for (const ModTerm& t : g[k]) {
                auto it = P.index.find(t.exp);
                size_t i;
                if (it == P.index.end()) {
                    i = P.vals.size();
                    P.index.emplace(t.exp, i);
                    P.vals.emplace_back();  // zero modulo all earlier primes
                    hit.push_back(0);
                } else {
                    i = it->second;
                }
                if (primes_ == 0) fmpz_set_ui(P.vals[i].v, t.coeff);
                else fmpz_CRT_ui(P.vals[i].v, P.vals[i].v, M_.v, t.coeff, p, 0);
                hit[i] = 1;
            }
            if (primes_ > 0)
                for (size_t i = 0; i < hit.size(); ++i)
                    if (!hit[i]) fmpz_CRT_ui(P.vals[i].v, P.vals[i].v, M_.v, 0, p, 0);
        }
        if (fmpz_is_zero(M_.v)) fmpz_set_ui(M_.v, p);
        else fmpz_mul_ui(M_.v, M_.v, p);
        ++primes_;
    }

    // Rational reconstruction of every coefficient; false if one fails.
    bool reconstruct(std::vector<QPoly>& out) const {
        out.clear();
        fmpq_t q;
        fmpq_init(q);
        bool ok = true;
        for (const auto& P : polys_) {
            QPoly f;
            for (const auto& [e, i] : P.index) {
                if (fmpz_is_zero(P.vals[i].v)) continue;
                if (!fmpq_reconstruct_fmpz(q, P.vals[i].v, M_.v)) { ok = false; break; }
                f.push_back({e, Num::take_real(q)});
            }
            if (!ok) break;
            out.push_back(std::move(f));
        }
        fmpq_clear(q);
        return ok;
    }

    long primes() const { return primes_; }

private:
    struct PolyData {
        std::map<std::vector<uint32_t>, size_t> index;
        std::vector<Z> vals;
    };
    std::vector<PolyData> polys_;
    Z M_;
    long primes_ = 0;
};

bool same_mod(const std::vector<QPoly>& q, const std::vector<ModPoly>& g, uint32_t p, uint32_t s) {
    if (q.size() != g.size()) return false;
    for (size_t k = 0; k < q.size(); ++k) {
        std::map<std::vector<uint32_t>, uint32_t> a, b;
        for (const Term& t : q[k]) {
            if (fmpz_fdiv_ui(fmpq_denref(t.coeff.re()), p) == 0 || fmpz_fdiv_ui(fmpq_denref(t.coeff.im()), p) == 0) return false;
            uint32_t c = mod_coeff(t.coeff, p, s);
            if (c) a[t.exp] = c;
        }
        for (const ModTerm& t : g[k]) b[t.exp] = t.coeff;
        if (a != b) return false;
    }
    return true;
}

// A square root of -1 modulo p (p = 1 mod 4).
uint32_t gaussian_sqrt_m1(uint32_t p) {
    return (uint32_t)n_sqrtmod(p - 1, p);
}

// The basis modulo one prime: one embedding for real input; for Gaussian input the real
// and imaginary parts recovered from the embeddings i -> s and i -> -s.
struct Image {
    std::vector<ModPoly> re, im, plus;  // plus: the basis under i -> s (for verification)
    bool ok = true;
};

Image combine(std::vector<ModPoly> g1, const std::vector<ModPoly>& g2, uint32_t p, uint32_t s) {
    Image img;
    if (signature(g1) != signature(g2)) {
        img.ok = false;
        return img;
    }
    uint64_t inv2 = n_invmod(2, p), inv2s = n_invmod((2ull * s) % p, p);
    for (size_t k = 0; k < g1.size(); ++k) {
        std::map<std::vector<uint32_t>, std::pair<uint32_t, uint32_t>> terms;
        for (const ModTerm& t : g1[k]) terms[t.exp].first = t.coeff;
        for (const ModTerm& t : g2[k]) terms[t.exp].second = t.coeff;
        ModPoly re, im;
        for (auto& [e, c] : terms) {
            uint64_t a = ((uint64_t)c.first + c.second) % p * inv2 % p;
            uint64_t b = ((uint64_t)c.first + p - c.second) % p * inv2s % p;
            if (a) re.push_back({e, (uint32_t)a});
            if (b) im.push_back({e, (uint32_t)b});
        }
        img.re.push_back(std::move(re));
        img.im.push_back(std::move(im));
    }
    img.plus = std::move(g1);
    return img;
}

}  // namespace

std::vector<ModPoly> groebner_mod(const std::vector<QPoly>& input, int nvars, OrderSpec order, uint32_t p, F4Stats* stats) {
    if (p < 3 || p >= (1u << 31) || !n_is_prime(p)) throw UnsupportedDomainError("groebner: the modulus must be a prime below 2^31");
    return run_mod(input, nvars, order, p, stats, nullptr, nullptr, default_threads());
}

std::vector<QPoly> groebner_q(const std::vector<QPoly>& input, int nvars, OrderSpec order, const QOptions& opt) {
    // Integer inputs: each polynomial times the lcm of its denominators (real and imaginary parts).
    std::vector<QPoly> in;
    std::vector<Z> coeffs;
    bool gaussian = false;
    for (const QPoly& q : input) {
        fmpz_t L;
        fmpz_init_set_ui(L, 1);
        for (const Term& t : q) {
            fmpz_lcm(L, L, fmpq_denref(t.coeff.re()));
            fmpz_lcm(L, L, fmpq_denref(t.coeff.im()));
        }
        QPoly z;
        fmpq_t re, im;
        fmpq_init(re);
        fmpq_init(im);
        for (const Term& t : q) {
            if (t.coeff.is_zero()) continue;
            fmpq_mul_fmpz(re, t.coeff.re(), L);
            fmpq_mul_fmpz(im, t.coeff.im(), L);
            gaussian = gaussian || !fmpq_is_zero(im);
            z.push_back({t.exp, Num(re, im)});
            for (const fmpq* part : {(const fmpq*)re, (const fmpq*)im})
                if (!fmpq_is_zero(part)) {
                    Z c;
                    fmpz_set(c.v, fmpq_numref(part));
                    coeffs.push_back(c);  // a prime dividing an input coefficient is skipped
                }
        }
        fmpq_clear(re);
        fmpq_clear(im);
        fmpz_clear(L);
        if (!z.empty()) in.push_back(std::move(z));
    }
    if (in.empty()) return {};

    int threads = opt.threads > 0 ? opt.threads : default_threads();
    ulong next = (1ul << 31) - 1;  // a prime
    auto take_prime = [&]() {
        while (true) {
            ulong p = next;
            do next -= 2; while (!n_is_prime(next));
            if (gaussian && p % 4 != 1) continue;  // F_p needs a square root of -1
            bool bad = false;
            for (const Z& c : coeffs)
                if (fmpz_fdiv_ui(c.v, p) == 0) { bad = true; break; }
            if (!bad) return (uint32_t)p;
        }
    };
    auto sqrt_m1 = [](uint32_t p) { return gaussian_sqrt_m1(p); };

    std::map<Signature, std::vector<std::pair<uint32_t, Image>>> by_sig;
    Signature current;
    Lift lift_re, lift_im;
    std::vector<QPoly> candidate;
    bool have_candidate = false;
    long used = 0;
    CancelToken token = cancel_token();
    Trace trace;
    // The basis modulo p under i -> s, replaying the trace (a full run if the prime breaks it).
    auto run_one = [&](uint32_t p, uint32_t s) {
        try {
            return run_mod(in, nvars, order, p, nullptr, nullptr, &trace, 1, s);
        } catch (const TraceMismatch&) {
            return run_mod(in, nvars, order, p, nullptr, nullptr, nullptr, 1, s);
        }
    };
    auto image = [&](uint32_t p, std::vector<ModPoly> g1) {
        if (!gaussian) {
            Image img;
            img.re = g1;
            img.plus = std::move(g1);
            return img;
        }
        uint32_t s = sqrt_m1(p);
        return combine(std::move(g1), run_one(p, p - s), p, s);
    };
    auto keep = [&](uint32_t p, Image img) {
        if (img.ok) by_sig[signature(img.plus)].push_back({p, std::move(img)});
    };
    // Learning run on the first prime; the other primes replay its trace.
    {
        uint32_t p0 = take_prime();
        uint32_t s0 = gaussian ? sqrt_m1(p0) : 0;
        std::vector<ModPoly> g0 = run_mod(in, nvars, order, p0, nullptr, &trace, nullptr, threads, s0);
        keep(p0, image(p0, std::move(g0)));
        used = 1;
    }
    while (used < opt.max_primes) {
        check_deadline();
        int batch = threads;
        std::vector<uint32_t> ps(batch);
        for (auto& p : ps) p = take_prime();
        std::vector<Image> res(batch);
        std::vector<std::exception_ptr> err(batch);
        auto work = [&](int k) {
            try {
                WorkerScope scope(token);
                uint32_t s = gaussian ? sqrt_m1(ps[k]) : 0;
                res[k] = image(ps[k], run_one(ps[k], s));
            } catch (...) {
                err[k] = std::current_exception();
            }
        };
        if (batch == 1) {
            work(0);
        } else {
            std::vector<std::thread> pool;
            for (int k = 0; k < batch; ++k) pool.emplace_back(work, k);
            for (auto& t : pool) t.join();
        }
        for (auto& e : err)
            if (e) std::rethrow_exception(e);
        used += batch;
        for (int k = 0; k < batch; ++k) {
            if (!res[k].ok) continue;
            // A reconstruction that reproduces the basis modulo a new prime is accepted.
            uint32_t s = gaussian ? sqrt_m1(ps[k]) : 0;
            if (have_candidate && signature(res[k].plus) == current && same_mod(candidate, res[k].plus, ps[k], s))
                return candidate;
            keep(ps[k], std::move(res[k]));
        }
        if (by_sig.empty()) continue;
        // The majority leading-monomial set; unlucky primes are discarded.
        const Signature* best = nullptr;
        size_t count = 0;
        for (auto& [sg, v] : by_sig)
            if (v.size() > count) { best = &sg; count = v.size(); }
        auto& v = by_sig[*best];
        if (*best != current) {
            current = *best;
            lift_re = Lift();
            lift_im = Lift();
        }
        for (size_t k = (size_t)lift_re.primes(); k < v.size(); ++k) {
            lift_re.add(v[k].second.re, v[k].first);
            if (gaussian) lift_im.add(v[k].second.im, v[k].first);
        }
        std::vector<QPoly> re, im;
        have_candidate = lift_re.reconstruct(re) && (!gaussian || lift_im.reconstruct(im));
        if (have_candidate) {
            // Real and imaginary parts merged, in the order of the modular basis.
            candidate.clear();
            for (size_t k = 0; k < re.size(); ++k) {
                std::map<std::vector<uint32_t>, std::pair<Num, Num>> terms;
                for (auto& t : re[k]) terms[t.exp].first = t.coeff;
                if (gaussian)
                    for (auto& t : im[k]) terms[t.exp].second = t.coeff;
                QPoly f;
                for (auto& [e, c] : terms) f.push_back({e, Num(c.first.re(), c.second.re())});
                candidate.push_back(std::move(f));
            }
        }
    }
    throw UnsupportedDomainError("groebner: no stable reconstruction within the prime limit");
}

}  // namespace wolfsymb::gb
