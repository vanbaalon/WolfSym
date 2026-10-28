#include "linear/solve.hpp"
#include "poly/ratrecon.hpp"
#include "core/scope_exit.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cmath>
#include <map>
#include <memory>
#include <optional>
#include <queue>

#include <flint/fmpq_poly.h>
#include <flint/fmpq_mat.h>
#include <flint/fmpz_mat.h>
#include <flint/nmod.h>
#include <flint/nmod_poly.h>
#include <flint/ulong_extras.h>

#include "core/deadline.hpp"
#include "expr/ops.hpp"
#include "poly/poly.hpp"
#include "poly/rational.hpp"
#include "zerotest/zerotest.hpp"

namespace wolfsymb {

namespace {

using namespace poly_detail;

// ---------------------------------------------------------------- the system as rows

struct Entry {
    uint32_t col;  // unknown index, or n for the right-hand side
    RF value;      // in Q(i)(parameters)
    bool numeric = false;
    Num num;       // the value when numeric
};

struct System {
    std::unique_ptr<Space> space;  // variables: unknowns, then parameters, then I
    std::unique_ptr<RationalConverter> conv;
    size_t n = 0;                  // number of unknowns
    std::vector<std::vector<Entry>> rows;  // sum a_j x_j = b  (b stored at column n)
    std::vector<Expr> params;
    bool gaussian = false;
};

// The value of an RF without variables (other than I) as a Gaussian rational.
bool rf_constant_value(const Space& s, const RF& x, Num& out) {
    auto constant_of = [&](const MP& p, Num& v) {
        std::vector<ulong> e(s.nv());
        fmpq_t c, zero;
        fmpq_init(c);
        fmpq_init(zero);
        v = Num(0);
        bool ok = true;
        for (slong t = 0; t < p.length() && ok; ++t) {
            fmpq_mpoly_get_term_exp_ui(e.data(), p.get(), t, s.ctx());
            for (slong k = 0; k < s.iv() && ok; ++k) ok = e[k] == 0;
            fmpq_mpoly_get_term_coeff_fmpq(c, p.get(), t, s.ctx());
            v = v + (e[s.iv()] ? Num(zero, c) : Num(c, zero));
        }
        fmpq_clear(c);
        fmpq_clear(zero);
        return ok;
    };
    Num n, d;
    if (!constant_of(x.n, n) || !constant_of(x.d, d)) return false;
    out = n / d;
    return true;
}

System build_system(const std::vector<Expr>& eqs, const std::vector<Expr>& unknowns) {
    System S;
    S.n = unknowns.size();
    if (unknowns.empty()) throw UnsupportedDomainError("solve_linear: no unknowns");
    ExprSet atoms, unk(unknowns.begin(), unknowns.end());
    for (const Expr& u : unknowns)
        if (u.kind() != Kind::Symbol) throw UnsupportedDomainError("solve_linear: unknowns must be symbols");
    if (unk.size() != unknowns.size()) throw UnsupportedDomainError("solve_linear: repeated unknown");
    for (const Expr& e : eqs) collect_gens(e, Mode::Rational, atoms);
    for (const Expr& a : atoms) {
        if (unk.count(a)) continue;
        for (const Expr& u : unknowns)
            if (depends_on(a, u)) throw UnsupportedDomainError("solve_linear: an unknown appears inside a function");
        S.params.push_back(a);
    }
    std::sort(S.params.begin(), S.params.end(), [](const Expr& a, const Expr& b) { return compare(a, b) < 0; });
    std::vector<Expr> vars = unknowns;
    vars.insert(vars.end(), S.params.begin(), S.params.end());
    Context* ctx = eqs.empty() ? unknowns[0].ctx() : eqs[0].ctx();
    S.space = std::make_unique<Space>(ctx, std::move(vars));
    S.conv = std::make_unique<RationalConverter>(*S.space);
    const Space& sp = *S.space;
    slong nv = sp.nv();
    std::vector<ulong> e(nv);
    fmpq_t c;
    fmpq_init(c);
    auto clear_c = scope_exit([&] { fmpq_clear(c); });
    ExprMap<uint32_t> col_of;
    for (size_t j = 0; j < S.n; ++j) col_of.emplace(unknowns[j], (uint32_t)j);
    // Fast path: a sum of number * unknown terms and a number is read
    // directly from the expression (the common shape of large systems).
    auto direct = [&](const Expr& eq, std::vector<Entry>& row) -> bool {
        std::map<uint32_t, Num> acc;
        auto term = [&](const Num& k, const Expr& t) -> bool {
            auto it = col_of.find(t);
            if (it == col_of.end()) return false;
            auto [pos, inserted] = acc.emplace(it->second, k);
            if (!inserted) pos->second += k;
            return true;
        };
        Num rhs(0);
        if (eq.kind() == Kind::Add) {
            auto& a = as<AddNode>(eq);
            rhs = -a.constant;
            for (size_t i = 0; i < a.terms.size(); ++i)
                if (!term(a.coeffs[i], a.terms[i])) return false;
        } else if (eq.kind() == Kind::Mul) {
            auto& m = as<MulNode>(eq);
            if (m.factors.size() != 1 || !term(m.coeff, m.factors[0])) return false;
        } else if (!term(Num(1), eq)) {
            return false;
        }
        for (auto& [col, k] : acc) {
            if (k.is_zero()) continue;
            if (!k.is_real()) S.gaussian = true;
            row.push_back(Entry{col, RF{sp.constant(k), sp.one()}, true, k});
        }
        if (!rhs.is_zero()) {
            if (!rhs.is_real()) S.gaussian = true;
            row.push_back(Entry{(uint32_t)S.n, RF{sp.constant(rhs), sp.one()}, true, rhs});
        }
        return true;
    };
    for (const Expr& eq : eqs) {
        check_deadline();
        {
            std::vector<Entry> row;
            if (direct(eq, row)) {
                if (!row.empty()) S.rows.push_back(std::move(row));
                continue;
            }
        }
        RF r = S.conv->canonicalize(S.conv->convert(eq));
        if (!fmpq_mpoly_is_fmpq(r.d.get(), sp.ctx()))
            for (size_t j = 0; j < S.n; ++j)
                if (fmpq_mpoly_degree_si(r.d.get(), (slong)j, sp.ctx()) > 0)
                    throw UnsupportedDomainError("solve_linear: an unknown appears in a denominator");
        if (sp.has_I(r.n) || sp.has_I(r.d)) S.gaussian = true;
        // Group the numerator by the unknown it contains (degree <= 1).
        std::map<uint32_t, TermSink*> parts;
        for (slong t = 0; t < r.n.length(); ++t) {
            fmpq_mpoly_get_term_exp_ui(e.data(), r.n.get(), t, sp.ctx());
            fmpq_mpoly_get_term_coeff_fmpq(c, r.n.get(), t, sp.ctx());
            uint32_t col = (uint32_t)S.n;
            long deg = 0;
            for (size_t j = 0; j < S.n; ++j)
                if (e[j]) {
                    deg += (long)e[j];
                    col = (uint32_t)j;
                    e[j] = 0;
                }
            if (deg > 1) throw UnsupportedDomainError("solve_linear: the equations are not linear in the unknowns");
            if (col == S.n) fmpq_neg(c, c);  // constant term moves to the right-hand side
            auto it = parts.find(col);
            if (it == parts.end()) it = parts.emplace(col, new TermSink(sp.ctx())).first;
            it->second->add(c, e.data());
        }
        std::vector<Entry> row;
        for (auto& [col, sink] : parts) {
            MP num = sink->finish();
            delete sink;
            if (num.is_zero()) continue;
            RF v = S.conv->canonicalize(RF{num, r.d});
            Entry en{col, v, false, Num(0)};
            if (rf_constant_value(sp, v, en.num)) en.numeric = true;
            row.push_back(std::move(en));
        }
        if (!row.empty()) S.rows.push_back(std::move(row));
    }
    return S;
}

// ---------------------------------------------------------------- sparse elimination modulo p

using ModRow = std::vector<std::pair<uint32_t, ulong>>;  // sorted by column; column n is the rhs

struct ModEchelon {
    bool consistent = true;
    std::vector<uint32_t> pivots;  // increasing
    std::vector<ModRow> rows;      // fully reduced, pivot coefficient 1, aligned with pivots
};

// Reduced row echelon form of the rows (columns 0..n-1 unknowns, n the rhs).
ModEchelon eliminate_mod(const std::vector<ModRow>& input, uint32_t n, nmod_t mod) {
    std::vector<long> pivot_of(n + 1, -1);
    std::vector<ModRow> prows;
    std::vector<uint32_t> pcols;
    std::vector<ulong> acc(n + 1, 0);
    std::vector<char> in_heap(n + 1, 0);
    bool consistent = true;
    for (const ModRow& row : input) {
        check_deadline();
        std::priority_queue<uint32_t, std::vector<uint32_t>, std::greater<uint32_t>> heap;
        std::vector<uint32_t> touched;
        for (auto& [col, v] : row) {
            acc[col] = v;
            if (!in_heap[col]) { in_heap[col] = 1; heap.push(col); touched.push_back(col); }
        }
        bool placed = false;
        while (!heap.empty()) {
            uint32_t c = heap.top();
            heap.pop();
            in_heap[c] = 0;
            if (acc[c] == 0) continue;
            if (c == n) {  // only the rhs is left
                consistent = false;
                break;
            }
            long pr = pivot_of[c];
            if (pr >= 0) {
                ulong f = acc[c];
                for (auto& [col, v] : prows[pr]) {
                    acc[col] = nmod_sub(acc[col], nmod_mul(f, v, mod), mod);
                    if (!in_heap[col] && col != c) { in_heap[col] = 1; heap.push(col); touched.push_back(col); }
                }
                acc[c] = 0;
                continue;
            }
            // New pivot at c: the remaining entries form the row.
            ulong inv = nmod_inv(acc[c], mod);
            ModRow nr;
            nr.push_back({c, 1});
            acc[c] = 0;
            std::vector<uint32_t> rest;
            while (!heap.empty()) {
                rest.push_back(heap.top());
                in_heap[heap.top()] = 0;
                heap.pop();
            }
            for (uint32_t col : rest)
                if (acc[col]) nr.push_back({col, nmod_mul(acc[col], inv, mod)});
            pivot_of[c] = (long)prows.size();
            prows.push_back(std::move(nr));
            pcols.push_back(c);
            placed = true;
            break;
        }
        (void)placed;
        for (uint32_t col : touched) { acc[col] = 0; in_heap[col] = 0; }
        while (!heap.empty()) heap.pop();
    }
    // Back substitution: process pivots from the right so each row is reduced
    // by rows that are already fully reduced.
    std::vector<size_t> order(prows.size());
    for (size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return pcols[a] > pcols[b]; });
    for (size_t idx : order) {
        check_deadline();
        ModRow& r = prows[idx];
        bool needs = false;
        for (size_t k = 1; k < r.size() && !needs; ++k) needs = r[k].first < n && pivot_of[r[k].first] >= 0;
        if (!needs) continue;
        std::map<uint32_t, ulong> m(r.begin(), r.end());
        for (auto it = std::next(m.begin()); it != m.end();) {
            uint32_t col = it->first;
            if (col == n || pivot_of[col] < 0 || it->second == 0) { ++it; continue; }
            ulong f = it->second;
            for (auto& [c2, v] : prows[pivot_of[col]]) {
                ulong& slot = m[c2];
                slot = nmod_sub(slot, nmod_mul(f, v, mod), mod);
            }
            it = m.find(col);
            it->second = 0;
            ++it;
        }
        ModRow out;
        for (auto& [col, v] : m)
            if (v) out.push_back({col, v});
        r = std::move(out);
    }
    ModEchelon E;
    E.consistent = consistent;
    std::vector<size_t> byc(prows.size());
    for (size_t i = 0; i < byc.size(); ++i) byc[i] = i;
    std::sort(byc.begin(), byc.end(), [&](size_t a, size_t b) { return pcols[a] < pcols[b]; });
    for (size_t i : byc) {
        E.pivots.push_back(pcols[i]);
        E.rows.push_back(std::move(prows[i]));
    }
    return E;
}

// A Gaussian rational modulo p under i -> r; nullopt if a denominator vanishes.
std::optional<ulong> num_mod(const Num& v, ulong r, nmod_t mod) {
    auto q = [&](const fmpq* x) -> std::optional<ulong> {
        ulong d = fmpz_fdiv_ui(fmpq_denref(x), mod.n);
        if (d == 0) return std::nullopt;
        return nmod_mul(fmpz_fdiv_ui(fmpq_numref(x), mod.n), nmod_inv(d, mod), mod);
    };
    auto re = q(v.re());
    if (!re) return std::nullopt;
    if (v.is_real()) return re;
    auto im = q(v.im());
    if (!im) return std::nullopt;
    return nmod_add(*re, nmod_mul(*im, r, mod), mod);
}

// Value of a constant RF (no parameters) as a Gaussian rational.
Num rf_number(const Space& s, const RF& x) {
    Expr e = s.to_expr(x.n);
    Expr d = s.to_expr(x.d);
    return num_of(e) / num_of(d);
}

bool rf_is_constant(const Space& s, const MP& p) {
    for (slong v = 0; v < s.iv(); ++v)
        if (fmpq_mpoly_degree_si(p.get(), v, s.ctx()) > 0) return false;
    return true;
}

struct Accum {
    std::vector<uint32_t> pivots;
    std::vector<uint32_t> frees;
    // value[i][k]: for pivot i, column frees[k] (k < nfree) or the rhs (k = nfree); re and im parts.
    std::vector<std::vector<std::pair<fmpz*, fmpz*>>> value;
    fmpz_t M;
    bool have = false;
    Accum() { fmpz_init_set_ui(M, 1); }
    ~Accum() {
        clear();
        fmpz_clear(M);
    }
    void clear() {
        for (auto& row : value)
            for (auto& [a, b] : row) {
                fmpz_clear(a);
                fmpz_clear(b);
                delete a;
                delete b;
            }
        value.clear();
        fmpz_one(M);
        have = false;
    }
};

LinearSolution finish(const System& S, const std::vector<Expr>& unknowns, const std::vector<uint32_t>& pivots,
                      const std::vector<uint32_t>& frees, const std::vector<std::vector<RF>>& coef, bool consistent,
                      const char* method) {
    LinearSolution out;
    out.method = method;
    out.unknowns = unknowns;
    out.consistent = consistent;
    out.rank = (long)pivots.size();
    Context* ctx = unknowns[0].ctx();
    for (uint32_t f : frees) out.free.push_back(unknowns[f]);
    out.values = unknowns;
    if (!consistent) return out;
    auto to_expr = [&](const RF& x) {
        Expr n = S.space->to_expr(x.n);
        return x.d.is_one() ? n : mul(n, pow(S.space->to_expr(x.d), ctx->minus_one()));
    };
    for (size_t i = 0; i < pivots.size(); ++i) {
        // x_c = b_c - sum_f a_{c,f} x_f
        std::vector<Expr> parts{to_expr(coef[i][frees.size()])};
        for (size_t k = 0; k < frees.size(); ++k)
            if (!coef[i][k].n.is_zero()) parts.push_back(neg(mul(to_expr(coef[i][k]), unknowns[frees[k]])));
        out.values[pivots[i]] = add(ctx, parts);
    }
    return out;
}

// Exact check: every equation holds for the solution (as identities in the
// free unknowns). coef[i][k] as in finish().
bool verify(const System& S, const std::vector<uint32_t>& pivots, const std::vector<uint32_t>& frees,
            const std::vector<std::vector<RF>>& coef) {
    std::vector<long> pivot_index(S.n + 1, -1), free_index(S.n + 1, -1);
    for (size_t i = 0; i < pivots.size(); ++i) pivot_index[pivots[i]] = (long)i;
    for (size_t k = 0; k < frees.size(); ++k) free_index[frees[k]] = (long)k;
    RationalConverter& K = *S.conv;
    const Space& sp = *S.space;
    for (const auto& row : S.rows) {
        check_deadline();
        // sum_j a_j x_j - b with x_pivot = b_c - sum a_{c,f} x_f: collect per free column and constant.
        std::vector<RF> tot(frees.size() + 1, RF{sp.zero(), sp.one()});
        for (const Entry& en : row) {
            if (en.col == S.n) {
                tot[frees.size()] = K.add(tot[frees.size()], RF{en.value.n.neg(), en.value.d});
            } else if (pivot_index[en.col] >= 0) {
                const auto& c = coef[pivot_index[en.col]];
                for (size_t k = 0; k <= frees.size(); ++k) {
                    if (c[k].n.is_zero()) continue;
                    RF term = K.times(en.value, c[k]);
                    if (k < frees.size()) term.n = term.n.neg();
                    tot[k] = K.add(tot[k], term);
                }
            } else {
                long k = free_index[en.col];
                tot[k] = K.add(tot[k], en.value);
            }
        }
        for (const RF& t : tot)
            if (!t.n.is_zero()) return false;
    }
    return true;
}

// Exact check for real numeric systems in integer arithmetic: each equation
// row and each solution column is put over a common denominator, so the
// check is integer dot products (no gcds). Returns nullopt when the system
// has parameters or non-real numbers (use verify()).
std::optional<bool> verify_numeric(const System& S, const std::vector<uint32_t>& pivots, const std::vector<uint32_t>& frees,
                                   const std::vector<std::vector<RF>>& coef) {
    const Space& sp = *S.space;
    if (S.gaussian) return std::nullopt;
    size_t nf = frees.size();
    std::vector<long> pivot_index(S.n + 1, -1), free_index(S.n + 1, -1);
    for (size_t i = 0; i < pivots.size(); ++i) pivot_index[pivots[i]] = (long)i;
    for (size_t k = 0; k < nf; ++k) free_index[frees[k]] = (long)k;
    // Solution columns: N[i][k] / D[k].
    std::vector<fmpz*> D(nf + 1);
    std::vector<std::vector<fmpz*>> N(pivots.size(), std::vector<fmpz*>(nf + 1));
    auto newz = []() { auto* z = new fmpz; fmpz_init(z); return z; };
    std::vector<std::vector<Num>> val(pivots.size(), std::vector<Num>(nf + 1, Num(0)));
    for (size_t i = 0; i < pivots.size(); ++i)
        for (size_t k = 0; k <= nf; ++k) {
            const RF& c = coef[i][k];
            if (c.n.is_zero()) continue;
            if (!rf_constant_value(sp, c, val[i][k]) || !val[i][k].is_real()) return std::nullopt;
        }
    for (size_t k = 0; k <= nf; ++k) {
        D[k] = newz();
        fmpz_one(D[k]);
        for (size_t i = 0; i < pivots.size(); ++i) fmpz_lcm(D[k], D[k], fmpq_denref(val[i][k].re()));
        for (size_t i = 0; i < pivots.size(); ++i) {
            N[i][k] = newz();
            fmpz_divexact(N[i][k], D[k], fmpq_denref(val[i][k].re()));
            fmpz_mul(N[i][k], N[i][k], fmpq_numref(val[i][k].re()));
        }
    }
    bool ok = true;
    fmpz_t L, a, tot, t;
    fmpz_init(L);
    fmpz_init(a);
    fmpz_init(tot);
    fmpz_init(t);
    for (const auto& row : S.rows) {
        if (!ok) break;
        check_deadline();
        std::vector<std::pair<uint32_t, Num>> r;
        fmpz_one(L);
        for (const Entry& en : row) {
            if (!en.numeric || !en.num.is_real()) { ok = false; break; }
            fmpz_lcm(L, L, fmpq_denref(en.num.re()));
            r.push_back({en.col, en.num});
        }
        if (!ok) break;
        // For each column k (free coefficients and the rhs) the row must vanish:
        // sum_pivots a_j x_j(k) + [a_k if free] - [b if rhs] = 0, with x_j = b_j - sum a_{j,f} x_f.
        for (size_t k = 0; k <= nf && ok; ++k) {
            fmpz_zero(tot);
            for (auto& [col, v] : r) {
                fmpz_divexact(a, L, fmpq_denref(v.re()));
                fmpz_mul(a, a, fmpq_numref(v.re()));  // integer row entry
                if (col == S.n) {
                    if (k == nf) fmpz_submul(tot, a, D[k]);
                } else if (pivot_index[col] >= 0) {
                    fmpz_mul(t, a, N[pivot_index[col]][k]);
                    if (k < nf) fmpz_sub(tot, tot, t);
                    else fmpz_add(tot, tot, t);
                } else if (free_index[col] == (long)k) {
                    fmpz_addmul(tot, a, D[k]);
                }
            }
            if (!fmpz_is_zero(tot)) ok = false;
        }
    }
    for (auto* z : {L, a, tot, t}) fmpz_clear(z);
    for (auto* z : D) { fmpz_clear(z); delete z; }
    for (auto& row : N)
        for (auto* z : row) { fmpz_clear(z); delete z; }
    return ok;
}

// The exact check for real systems in one parameter t: each row's residual as a univariate
// fraction over Q[t], summed without gcds (N/D + n/d = (N d + n D)/(D d)): only N = 0 is
// tested, so no reduction is needed. Falls back to verify() for Gaussian coefficients.
bool verify_one_parameter(const System& S, const std::vector<uint32_t>& pivots, const std::vector<uint32_t>& frees,
                          const std::vector<std::vector<RF>>& coef, slong tv) {
    const Space& sp = *S.space;
    const slong nv = sp.nv();
    std::vector<slong> e(nv);
    // MP in the space -> fmpq_poly in t (false if another variable, or I, occurs)
    auto to_upoly = [&](fmpq_poly_t out, const MP& m) {
        fmpq_poly_zero(out);
        fmpq_t c;
        fmpq_init(c);
        bool ok = true;
        for (slong k = 0; k < m.length() && ok; ++k) {
            fmpq_mpoly_get_term_exp_si(e.data(), m.get(), k, sp.ctx());
            for (slong v = 0; v < nv; ++v)
                if (v != tv && e[v] != 0) ok = false;
            if (!ok) break;
            fmpq_mpoly_get_term_coeff_fmpq(c, m.get(), k, sp.ctx());
            fmpq_poly_set_coeff_fmpq(out, e[tv], c);
        }
        fmpq_clear(c);
        return ok;
    };
    struct UP {
        fmpq_poly_t p;
        UP() { fmpq_poly_init(p); }
        ~UP() { fmpq_poly_clear(p); }
    };
    std::vector<long> pivot_index(S.n + 1, -1), free_index(S.n + 1, -1);
    for (size_t i = 0; i < pivots.size(); ++i) pivot_index[pivots[i]] = (long)i;
    for (size_t k = 0; k < frees.size(); ++k) free_index[frees[k]] = (long)k;
    // The solution coefficients as univariate fractions.
    const size_t nf = frees.size();
    std::vector<std::vector<std::pair<UP*, UP*>>> uc(pivots.size());
    std::vector<std::unique_ptr<UP>> owner;
    auto make = [&](const RF& r, std::pair<UP*, UP*>& out) {
        owner.push_back(std::make_unique<UP>());
        owner.push_back(std::make_unique<UP>());
        out = {owner[owner.size() - 2].get(), owner.back().get()};
        return to_upoly(out.first->p, r.n) && to_upoly(out.second->p, r.d);
    };
    for (size_t i = 0; i < pivots.size(); ++i) {
        uc[i].resize(nf + 1);
        for (size_t k = 0; k <= nf; ++k)
            if (!make(coef[i][k], uc[i][k])) return verify(S, pivots, frees, coef);
    }
    UP n, d, N, D, t1, t2;
    for (const auto& row : S.rows) {
        check_deadline();
        std::vector<std::unique_ptr<UP>> accN, accD;
        for (size_t k = 0; k <= nf; ++k) {
            accN.push_back(std::make_unique<UP>());
            accD.push_back(std::make_unique<UP>());
            fmpq_poly_one(accD.back()->p);
        }
        auto add_to = [&](size_t k, const fmpq_poly_t a, const fmpq_poly_t b, bool negate) {
            // acc_k += (negate ? -1 : 1) a / b
            fmpq_poly_mul(t1.p, accN[k]->p, b);
            fmpq_poly_mul(t2.p, a, accD[k]->p);
            if (negate) fmpq_poly_sub(accN[k]->p, t1.p, t2.p);
            else fmpq_poly_add(accN[k]->p, t1.p, t2.p);
            fmpq_poly_mul(accD[k]->p, accD[k]->p, b);
        };
        for (const Entry& en : row) {
            if (!to_upoly(n.p, en.value.n) || !to_upoly(d.p, en.value.d)) return verify(S, pivots, frees, coef);
            if (en.col == S.n) {
                add_to(nf, n.p, d.p, true);
            } else if (pivot_index[en.col] >= 0) {
                const auto& c = uc[pivot_index[en.col]];
                for (size_t k = 0; k <= nf; ++k) {
                    if (fmpq_poly_is_zero(c[k].first->p)) continue;
                    fmpq_poly_mul(N.p, n.p, c[k].first->p);
                    fmpq_poly_mul(D.p, d.p, c[k].second->p);
                    add_to(k, N.p, D.p, k < nf);
                }
            } else {
                add_to((size_t)free_index[en.col], n.p, d.p, false);
            }
        }
        for (size_t k = 0; k <= nf; ++k)
            if (!fmpq_poly_is_zero(accN[k]->p)) return false;
    }
    return true;
}

bool verify_any(const System& S, const std::vector<uint32_t>& pivots, const std::vector<uint32_t>& frees,
                const std::vector<std::vector<RF>>& coef) {
    if (auto v = verify_numeric(S, pivots, frees, coef)) return *v;
    return verify(S, pivots, frees, coef);
}

// ---------------------------------------------------------------- numeric systems: modular

std::optional<LinearSolution> solve_modular(const System& S, const std::vector<Expr>& unknowns) {
    const Space& sp = *S.space;
    uint32_t n = (uint32_t)S.n;
    // Exact numeric entries.
    std::vector<std::vector<std::pair<uint32_t, Num>>> rows;
    for (const auto& row : S.rows) {
        std::vector<std::pair<uint32_t, Num>> r;
        for (const Entry& en : row) {
            if (!en.numeric) return std::nullopt;
            r.push_back({en.col, en.num});
        }
        rows.push_back(std::move(r));
    }
    Accum acc;
    int inconsistent_votes = 0;
    long best_rank = -1;
    ulong p = (UWORD(1) << 62) - 1;
    for (int round = 0; round < 200; ++round) {
        check_deadline();
        do { p = n_nextprime(p, 1); } while (p % 4 != 1);
        nmod_t mod;
        nmod_init(&mod, p);
        ulong r = n_sqrtmod(p - 1, p);
        int nemb = S.gaussian ? 2 : 1;
        std::vector<ModEchelon> E;
        bool bad = false;
        for (int k = 0; k < nemb && !bad; ++k) {
            ulong root = k == 0 ? r : p - r;
            std::vector<ModRow> mrows;
            for (const auto& row : rows) {
                ModRow m;
                for (auto& [col, v] : row) {
                    auto x = num_mod(v, root, mod);
                    if (!x) { bad = true; break; }
                    if (*x) m.push_back({col, *x});
                }
                if (bad) break;
                mrows.push_back(std::move(m));
            }
            if (!bad) E.push_back(eliminate_mod(mrows, n, mod));
        }
        if (bad) continue;
        if (nemb == 2 && (E[0].pivots != E[1].pivots || E[0].consistent != E[1].consistent)) continue;
        const ModEchelon& e0 = E[0];
        long rank = (long)e0.pivots.size();
        if (!e0.consistent) {
            // Unlucky primes lower ranks; inconsistency at the largest rank seen twice is accepted.
            if (rank >= best_rank) {
                if (rank > best_rank) inconsistent_votes = 0;
                best_rank = rank;
                if (++inconsistent_votes >= 2)
                    return finish(S, unknowns, {}, {}, {}, false, "modular");
            }
            continue;
        }
        if (rank < best_rank) continue;
        std::vector<uint32_t> frees;
        {
            std::vector<char> isp(n, 0);
            for (uint32_t c : e0.pivots) isp[c] = 1;
            for (uint32_t j = 0; j < n; ++j)
                if (!isp[j]) frees.push_back(j);
        }
        if (acc.have && (rank > (long)acc.pivots.size() || e0.pivots < acc.pivots)) acc.clear();
        if (acc.have && e0.pivots != acc.pivots) continue;  // unlucky prime
        best_rank = rank;
        inconsistent_votes = 0;
        size_t nf = frees.size();
        if (!acc.have) {
            acc.pivots = e0.pivots;
            acc.frees = frees;
            acc.value.assign(rank, {});
            for (auto& row : acc.value)
                for (size_t k = 0; k <= nf; ++k) {
                    auto* a = new fmpz;
                    auto* b = new fmpz;
                    fmpz_init(a);
                    fmpz_init(b);
                    row.push_back({a, b});
                }
            acc.have = true;
        }
        std::vector<long> free_index(n + 1, -1);
        for (size_t k = 0; k < nf; ++k) free_index[frees[k]] = (long)k;
        free_index[n] = (long)nf;
        // Values per embedding, then the Gaussian parts.
        std::vector<std::vector<std::vector<ulong>>> vals(nemb, std::vector<std::vector<ulong>>(rank, std::vector<ulong>(nf + 1, 0)));
        for (int k = 0; k < nemb; ++k)
            for (long i = 0; i < rank; ++i)
                for (size_t q = 1; q < E[k].rows[i].size(); ++q) {
                    auto [col, v] = E[k].rows[i][q];
                    if (free_index[col] >= 0) vals[k][i][free_index[col]] = v;
                }
        ulong inv2 = nmod_inv(2, mod), inv2r = nmod_inv(nmod_mul(2, r, mod), mod);
        for (long i = 0; i < rank; ++i)
            for (size_t q = 0; q <= nf; ++q) {
                ulong re, im = 0;
                if (nemb == 1) re = vals[0][i][q];
                else {
                    re = nmod_mul(nmod_add(vals[0][i][q], vals[1][i][q], mod), inv2, mod);
                    im = nmod_mul(nmod_sub(vals[0][i][q], vals[1][i][q], mod), inv2r, mod);
                }
                fmpz_CRT_ui(acc.value[i][q].first, acc.value[i][q].first, acc.M, re, p, 0);
                fmpz_CRT_ui(acc.value[i][q].second, acc.value[i][q].second, acc.M, im, p, 0);
            }
        fmpz_mul_ui(acc.M, acc.M, p);
        // Rational reconstruction and exact check.
        std::vector<std::vector<RF>> coef(rank, std::vector<RF>(nf + 1, RF{sp.zero(), sp.one()}));
        bool ok = true;
        fmpq_t a, b, zero;
        fmpq_init(a);
        fmpq_init(b);
        fmpq_init(zero);
        for (long i = 0; i < rank && ok; ++i)
            for (size_t q = 0; q <= nf && ok; ++q) {
                if (!fmpq_reconstruct_fmpz(a, acc.value[i][q].first, acc.M) ||
                    !fmpq_reconstruct_fmpz(b, acc.value[i][q].second, acc.M)) {
                    ok = false;
                    break;
                }
                Num v(a, b);
                coef[i][q] = RF{sp.constant(v), sp.one()};
            }
        fmpq_clear(a);
        fmpq_clear(b);
        fmpq_clear(zero);
        if (ok && verify_any(S, acc.pivots, acc.frees, coef))
            return finish(S, unknowns, acc.pivots, acc.frees, coef, true, "modular");
    }
    throw UnsupportedDomainError("solve_linear: modular solution did not converge");
}

// ---------------------------------------------------------------- dense square real systems: Dixon lifting

// FLINT's p-adic (Dixon) solver for square, real, numeric systems; nullopt
// when singular or not applicable.
std::optional<LinearSolution> solve_dixon(const System& S, const std::vector<Expr>& unknowns) {
    const Space& sp = *S.space;
    size_t n = S.n;
    if (S.gaussian || S.rows.size() != n || n < 2) return std::nullopt;
    fmpz_mat_t A, B;
    fmpz_mat_init(A, (slong)n, (slong)n);
    fmpz_mat_init(B, (slong)n, 1);
    fmpq_t q;
    fmpq_init(q);
    fmpz_t L, m;
    fmpz_init(L);
    fmpz_init(m);
    bool ok = true;
    for (size_t i = 0; i < n && ok; ++i) {
        std::vector<std::pair<uint32_t, Num>> row;
        fmpz_one(L);
        for (const Entry& en : S.rows[i]) {
            if (!en.numeric || !en.num.is_real()) { ok = false; break; }
            fmpz_lcm(L, L, fmpq_denref(en.num.re()));
            row.push_back({en.col, en.num});
        }
        for (auto& [col, v] : row) {
            fmpz_divexact(m, L, fmpq_denref(v.re()));
            fmpz_mul(m, m, fmpq_numref(v.re()));
            if (col == n) fmpz_set(fmpz_mat_entry(B, (slong)i, 0), m);
            else fmpz_set(fmpz_mat_entry(A, (slong)i, (slong)col), m);
        }
    }
    std::optional<LinearSolution> out;
    if (ok) {
        fmpq_mat_t X;
        fmpq_mat_init(X, (slong)n, 1);
        if (fmpq_mat_solve_fmpz_mat_dixon(X, A, B)) {
            std::vector<uint32_t> pivots;
            std::vector<std::vector<RF>> coef(n, std::vector<RF>(1, RF{sp.zero(), sp.one()}));
            fmpq_t zero;
            fmpq_init(zero);
            for (size_t j = 0; j < n; ++j) {
                pivots.push_back((uint32_t)j);
                coef[j][0] = RF{sp.constant(Num(fmpq_mat_entry(X, (slong)j, 0), zero)), sp.one()};
            }
            fmpq_clear(zero);
            if (verify_any(S, pivots, {}, coef)) out = finish(S, unknowns, pivots, {}, coef, true, "dixon");
        }
        fmpq_mat_clear(X);
    }
    fmpz_mat_clear(A);
    fmpz_mat_clear(B);
    fmpq_clear(q);
    fmpz_clear(L);
    fmpz_clear(m);
    return out;
}

// ---------------------------------------------------------------- sparse square real systems: p-adic lifting

// Sparse LU modulo p in elimination order: each input row is reduced by the
// earlier pivot rows (the multipliers are recorded), so any right-hand side
// can be solved by replaying the multipliers and back substituting.
struct SparseLU {
    uint32_t n = 0;
    nmod_t mod;
    std::vector<uint32_t> pivot_col;                            // per stored row
    std::vector<std::vector<std::pair<uint32_t, ulong>>> U;     // pivot rows: (col, value) with the pivot first (value 1)
    std::vector<std::vector<std::pair<uint32_t, ulong>>> ops;   // per input row: (pivot row index, factor)
    std::vector<long> row_of_input;                             // input row -> stored pivot row (or -1)
    std::vector<ulong> inv_pivot;                               // normalisation of each input row that became a pivot
};

std::optional<SparseLU> sparse_lu(const std::vector<ModRow>& input, uint32_t n, nmod_t mod) {
    SparseLU F;
    F.n = n;
    F.mod = mod;
    std::vector<long> pivot_of(n, -1);
    std::vector<ulong> acc(n, 0);
    std::vector<char> in_heap(n, 0);
    F.ops.resize(input.size());
    F.row_of_input.assign(input.size(), -1);
    F.inv_pivot.assign(input.size(), 0);
    for (size_t r = 0; r < input.size(); ++r) {
        check_deadline();
        std::priority_queue<uint32_t, std::vector<uint32_t>, std::greater<uint32_t>> heap;
        std::vector<uint32_t> touched;
        for (auto& [col, v] : input[r]) {
            if (col >= n) continue;  // the rhs is replayed separately
            acc[col] = v;
            if (!in_heap[col]) { in_heap[col] = 1; heap.push(col); touched.push_back(col); }
        }
        while (!heap.empty()) {
            uint32_t c = heap.top();
            heap.pop();
            in_heap[c] = 0;
            if (acc[c] == 0) continue;
            long pr = pivot_of[c];
            if (pr >= 0) {
                ulong f = acc[c];
                F.ops[r].push_back({(uint32_t)pr, f});
                for (auto& [col, v] : F.U[pr]) {
                    acc[col] = nmod_sub(acc[col], nmod_mul(f, v, mod), mod);
                    if (!in_heap[col] && col != c) { in_heap[col] = 1; heap.push(col); touched.push_back(col); }
                }
                acc[c] = 0;
                continue;
            }
            ulong inv = nmod_inv(acc[c], mod);
            std::vector<std::pair<uint32_t, ulong>> row{{c, 1}};
            acc[c] = 0;
            std::vector<uint32_t> rest;
            while (!heap.empty()) { rest.push_back(heap.top()); in_heap[heap.top()] = 0; heap.pop(); }
            for (uint32_t col : rest)
                if (acc[col]) row.push_back({col, nmod_mul(acc[col], inv, mod)});
            pivot_of[c] = (long)F.U.size();
            F.row_of_input[r] = (long)F.U.size();
            F.inv_pivot[r] = inv;
            F.U.push_back(std::move(row));
            F.pivot_col.push_back(c);
            break;
        }
        for (uint32_t col : touched) { acc[col] = 0; in_heap[col] = 0; }
    }
    if (F.U.size() != n) return std::nullopt;  // singular modulo p
    return F;
}

// x with A x = b modulo p.
std::vector<ulong> lu_solve(const SparseLU& F, const std::vector<ulong>& b) {
    const nmod_t& mod = F.mod;
    std::vector<ulong> y(F.U.size(), 0);
    for (size_t r = 0; r < F.ops.size(); ++r) {
        ulong v = b[r];
        for (auto& [pr, f] : F.ops[r]) v = nmod_sub(v, nmod_mul(f, y[pr], mod), mod);
        if (F.row_of_input[r] >= 0) y[F.row_of_input[r]] = nmod_mul(v, F.inv_pivot[r], mod);
    }
    std::vector<ulong> x(F.n, 0);
    std::vector<size_t> order(F.U.size());
    for (size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b2) { return F.pivot_col[a] > F.pivot_col[b2]; });
    for (size_t i : order) {
        ulong v = y[i];
        for (size_t k = 1; k < F.U[i].size(); ++k) v = nmod_sub(v, nmod_mul(F.U[i][k].second, x[F.U[i][k].first], mod), mod);
        x[F.pivot_col[i]] = v;
    }
    return x;
}

std::optional<LinearSolution> solve_dixon_sparse(const System& S, const std::vector<Expr>& unknowns) {
    const Space& sp = *S.space;
    size_t n = S.n;
    if (S.gaussian || S.rows.size() != n || n < 2) return std::nullopt;
    // Integer rows: clear each row's denominators.
    std::vector<std::vector<std::pair<uint32_t, fmpz*>>> A(n);
    std::vector<fmpz*> B(n);
    auto newz = []() { auto* z = new fmpz; fmpz_init(z); return z; };
    auto cleanup = [&]() {
        for (auto& row : A)
            for (auto& [c, z] : row) { fmpz_clear(z); delete z; }
        for (auto* z : B) if (z) { fmpz_clear(z); delete z; }
    };
    fmpz_t L, m;
    fmpz_init(L);
    fmpz_init(m);
    bool ok = true;
    for (size_t i = 0; i < n && ok; ++i) {
        fmpz_one(L);
        for (const Entry& en : S.rows[i]) {
            if (!en.numeric || !en.num.is_real()) { ok = false; break; }
            fmpz_lcm(L, L, fmpq_denref(en.num.re()));
        }
        B[i] = newz();
        for (const Entry& en : S.rows[i]) {
            if (!ok) break;
            fmpz_divexact(m, L, fmpq_denref(en.num.re()));
            fmpz_mul(m, m, fmpq_numref(en.num.re()));
            if (en.col == n) fmpz_set(B[i], m);
            else { fmpz* z = newz(); fmpz_set(z, m); A[i].push_back({en.col, z}); }
        }
    }
    fmpz_clear(L);
    if (!ok) { fmpz_clear(m); cleanup(); return std::nullopt; }
    // LU modulo a prime that keeps A nonsingular.
    ulong p = (UWORD(1) << 62) - 1;
    std::optional<SparseLU> F;
    nmod_t mod;
    for (int tries = 0; tries < 4 && !F; ++tries) {
        p = n_nextprime(p, 1);
        nmod_init(&mod, p);
        std::vector<ModRow> rows(n);
        for (size_t i = 0; i < n; ++i) {
            for (auto& [c, z] : A[i]) {
                ulong v = fmpz_fdiv_ui(z, p);
                if (v) rows[i].push_back({c, v});
            }
            std::sort(rows[i].begin(), rows[i].end());
        }
        F = sparse_lu(rows, (uint32_t)n, mod);
    }
    if (!F) { fmpz_clear(m); cleanup(); return std::nullopt; }  // singular: the general path decides
    // Hadamard-type bound on numerators and the common denominator: the
    // lifting runs until p^k exceeds 2 N D, then reconstruction is tried.
    double logbound = 0;
    for (size_t i = 0; i < n; ++i) {
        double rowsq = 0;
        for (auto& [c, z] : A[i]) rowsq += std::pow(fmpz_get_d(z), 2.0);
        rowsq += std::pow(fmpz_get_d(B[i]), 2.0);
        logbound += 0.5 * std::log2(std::max(rowsq, 1.0));
    }
    long steps_needed = (long)((2 * logbound + 64) / std::log2((double)p)) + 2;
    // Lifting: x = sum p^k x_k with A x_k = r_k (mod p), r_{k+1} = (r_k - A x_k) / p.
    std::vector<fmpz*> X(n), R(n);
    for (size_t i = 0; i < n; ++i) { X[i] = newz(); R[i] = newz(); fmpz_set(R[i], B[i]); }
    fmpz_t pk, t;
    fmpz_init_set_ui(pk, 1);
    fmpz_init(t);
    auto clear_pk_t = scope_exit([&] { fmpz_clear(pk); fmpz_clear(t); });
    std::vector<ulong> rhs(n);
    std::optional<LinearSolution> out;
    for (long step = 0; step < steps_needed + 64 && !out; ++step) {
        check_deadline();
        for (size_t i = 0; i < n; ++i) rhs[i] = fmpz_fdiv_ui(R[i], p);
        std::vector<ulong> xk = lu_solve(*F, rhs);
        for (size_t j = 0; j < n; ++j) fmpz_addmul_ui(X[j], pk, xk[j]);
        // r <- (r - A xk) / p
        for (size_t i = 0; i < n; ++i) {
            for (auto& [c, z] : A[i]) fmpz_submul_ui(R[i], z, xk[c]);
            fmpz_divexact_ui(R[i], R[i], p);
        }
        fmpz_mul_ui(pk, pk, p);
        if (step + 1 < steps_needed && (step + 1) % 16 != 0) continue;
        // Reconstruction with a common denominator, then the exact check.
        fmpq_t q;
        fmpq_init(q);
        fmpz_t den;
        fmpz_init_set_ui(den, 1);
        bool rec = true;
        std::vector<std::vector<RF>> coef(n, std::vector<RF>(1, RF{sp.zero(), sp.one()}));
        fmpq_t zero;
        fmpq_init(zero);
        for (size_t j = 0; j < n && rec; ++j) {
            // Reconstruct den * x_j first (its denominator divides the remaining part).
            fmpz_mul(t, X[j], den);
            fmpz_mod(t, t, pk);
            if (!fmpq_reconstruct_fmpz(q, t, pk)) { rec = false; break; }
            fmpz_mul(den, den, fmpq_denref(q));
            fmpq_t v;
            fmpq_init(v);
            fmpq_set_fmpz_frac(v, fmpq_numref(q), den);  // x_j = q / den_old = num / (den_old * den_q)
            coef[j][0] = RF{sp.constant(Num(v, zero)), sp.one()};
            fmpq_clear(v);
        }
        fmpq_clear(q);
        fmpq_clear(zero);
        fmpz_clear(den);
        if (!rec) continue;
        std::vector<uint32_t> pivots(n);
        for (size_t j = 0; j < n; ++j) pivots[j] = (uint32_t)j;
        if (verify_any(S, pivots, {}, coef)) out = finish(S, unknowns, pivots, {}, coef, true, "dixon");
    }
    fmpz_clear(m);
    for (auto* z : X) { fmpz_clear(z); delete z; }
    for (auto* z : R) { fmpz_clear(z); delete z; }
    cleanup();
    return out;
}

// ---------------------------------------------------------------- exact elimination over Q(i)(parameters)

// ---------------------------------------------------------------- relations among the generators

// The elimination treats every atom of the coefficients (cos(2), sin(2), exp(1), log(2), sqrt(2), sin(a), ...) as an
// independent ring variable, but they may satisfy relations that the kernel does not apply (sin(2)^2 + cos(2)^2 = 1,
// cos(4) = 2 cos(2)^2 - 1, log(4) = 2 log(2), sqrt(2)^2 = 2 inside a polynomial). A nonzero ring element can then be
// zero as a value. A pivot (or a leftover right-hand side that proves "no solution") is therefore tested with the zero
// test of cpp/zerotest when it involves such an atom: nonzero is certified (generic point, Arb enclosure, Calcium), zero
// removes the entry, and an undecided answer is an error, never a guess. Plain symbols are independent of everything
// and of each other, so systems whose parameters are all symbols pay nothing.
enum class Zero3 { NonZero, Zero, Unknown };

struct RelationGuard {
    std::vector<slong> vars;  // ring variables of the atoms that are not plain symbols
    RelationGuard(const std::vector<Expr>& params, slong offset) {
        for (size_t k = 0; k < params.size(); ++k)
            if (params[k].kind() != Kind::Symbol) vars.push_back(offset + (slong)k);
    }
    // p is a nonzero polynomial of the ring: is its value nonzero?
    Zero3 test(const Space& sp, const MP& p) const {
        if (vars.empty()) return Zero3::NonZero;
        bool involved = false;
        for (slong v : vars)
            if (fmpq_mpoly_degree_si(p.get(), v, sp.ctx()) > 0) { involved = true; break; }
        if (!involved) return Zero3::NonZero;
        try {
            Expr e = sp.to_expr(p);
            if (zt::point_nonzero(e)) return Zero3::NonZero;
            zt::ZeroVerdict z = zt::zero_test(e, 5.0);
            if (z.value == zt::Tri::True) return Zero3::Zero;
            if (z.value == zt::Tri::False) return Zero3::NonZero;
        } catch (const zt::Fallback&) {
        }
        return Zero3::Unknown;
    }
};

[[noreturn]] void undecided_error() {
    throw UnsupportedDomainError(
        "solve_linear: cannot decide whether an entry built from transcendental constants vanishes (relations among them)");
}

using GRow = std::map<uint32_t, RF>;

// The row for the pivot of column c: among the unused rows that begin at c, the shortest entry (Markowitz-like) whose
// value is certified nonzero. Entries found to be zero are removed. -1: none.
long select_pivot(std::vector<GRow>& rows, const std::vector<char>& used, uint32_t c, const RelationGuard& g,
                  const Space& sp) {
    std::vector<char> skipped;
    bool undecided = false;
    for (;;) {
        long best = -1;
        size_t best_len = SIZE_MAX;
        for (size_t i = 0; i < rows.size(); ++i) {
            if (used[i] || (!skipped.empty() && skipped[i])) continue;
            auto it = rows[i].find(c);
            if (it == rows[i].end()) continue;
            if (rows[i].begin()->first != c) continue;
            size_t len = rows[i].size() * 4 + (size_t)it->second.n.length() + (size_t)it->second.d.length();
            if (len < best_len) { best_len = len; best = (long)i; }
        }
        if (best < 0) break;
        switch (g.test(sp, rows[best].at(c).n)) {
            case Zero3::NonZero: return best;
            case Zero3::Zero: rows[best].erase(c); break;
            case Zero3::Unknown:
                if (skipped.empty()) skipped.assign(rows.size(), 0);
                skipped[best] = 1;
                undecided = true;
                break;
        }
    }
    if (undecided) undecided_error();
    return -1;
}

// A row reduced to the right-hand side alone (column n): true when it is certified nonzero (0 = b: no solution); a
// right-hand side that is zero as a value is removed.
bool rhs_contradiction(GRow& row, uint32_t n, const RelationGuard& g, const Space& sp) {
    if (row.size() != 1 || row.begin()->first != n) return true;
    switch (g.test(sp, row.begin()->second.n)) {
        case Zero3::NonZero: return true;
        case Zero3::Zero: row.clear(); return false;
        case Zero3::Unknown: undecided_error();
    }
    return true;
}

// The only parameter t of a system: is Q(t) a purely transcendental extension of Q (no relation can involve t)? A plain
// symbol or an atom that contains a symbol is not algebraic over Q. A closed atom must be provably transcendental:
// pi, e, exp/sin/cos/tan/sinh/cosh/tanh of a nonzero rational (Lindemann-Weierstrass), log of a positive rational
// other than 1 (Lindemann-Weierstrass for exp). Anything else (sqrt(2), 2^(1/3), ...) is handled by the guarded elimination.
bool lone_atom_transcendental(const Expr& a) {
    if (a.kind() == Kind::Symbol) return true;
    if (!free_symbols(a).empty()) return true;
    if (a.kind() == Kind::Constant) return as<ConstantNode>(a).id == ConstantId::Pi || as<ConstantNode>(a).id == ConstantId::E;
    if (a.kind() != Kind::Call) return false;
    auto& c = as<CallNode>(a);
    if (c.args.size() != 1 || !is_number(c.args[0])) return false;
    const Num& v = num_of(c.args[0]);
    if (!v.is_real() || v.is_zero()) return false;
    static const char* const heads[] = {"exp", "sin", "cos", "tan", "sinh", "cosh", "tanh"};
    for (const char* h : heads)
        if (c.head->name == h) return true;
    if (c.head->name == "log") return v.is_positive_real() && !v.is_one();
    return false;
}

LinearSolution solve_elimination(const System& S, const std::vector<Expr>& unknowns) {
    const Space& sp = *S.space;
    RationalConverter& K = *S.conv;
    uint32_t n = (uint32_t)S.n;
    using Row = std::map<uint32_t, RF>;
    RelationGuard guard(S.params, (slong)S.n);
    std::vector<Row> rows;
    for (const auto& r : S.rows) {
        Row m;
        for (const Entry& en : r) m.emplace(en.col, en.value);
        rows.push_back(std::move(m));
    }
    auto inv = [&](const RF& x) { return K.power(x, -1); };
    auto sub_mul = [&](Row& target, const Row& src, const RF& f) {
        for (const auto& [col, v] : src) {
            RF t = K.times(f, v);
            auto it = target.find(col);
            if (it == target.end()) target.emplace(col, RF{t.n.neg(), t.d});
            else {
                it->second = K.add(it->second, RF{t.n.neg(), t.d});
                if (it->second.n.is_zero()) target.erase(it);
            }
        }
    };
    std::vector<uint32_t> pivots;
    std::vector<Row> prow;
    std::vector<Expr> nonzero_pivots;
    std::vector<char> used(rows.size(), 0);
    bool consistent = true;
    for (uint32_t c = 0; c < n; ++c) {
        check_deadline();
        // Pivot: the shortest remaining row with an entry in column c (Markowitz-like), certified nonzero.
        long best = select_pivot(rows, used, c, guard, sp);
        if (best < 0) continue;
        used[best] = 1;
        Row pr = rows[best];
        if (!S.params.empty()) {
            nonzero_pivots.push_back(sp.to_expr(pr.at(c).n));
            nonzero_pivots.push_back(sp.to_expr(pr.at(c).d));
        }
        RF pinv = inv(pr.at(c));
        for (auto& [col, v] : pr) v = K.times(v, pinv);
        for (size_t i = 0; i < rows.size(); ++i) {
            if (used[i]) continue;
            auto it = rows[i].find(c);
            if (it == rows[i].end()) continue;
            RF f = it->second;
            sub_mul(rows[i], pr, f);
        }
        pivots.push_back(c);
        prow.push_back(std::move(pr));
    }
    for (size_t i = 0; i < rows.size(); ++i)
        if (!used[i] && !rows[i].empty() && rhs_contradiction(rows[i], n, guard, sp)) consistent = false;  // only the rhs can be left
    if (!consistent) return finish(S, unknowns, {}, {}, {}, false, "elimination");
    // Back substitution.
    for (size_t i = pivots.size(); i-- > 0;) {
        for (size_t j = i + 1; j < pivots.size(); ++j) {
            auto it = prow[i].find(pivots[j]);
            if (it == prow[i].end()) continue;
            RF f = it->second;
            sub_mul(prow[i], prow[j], f);
        }
    }
    std::vector<uint32_t> frees;
    std::vector<char> isp(n, 0);
    for (uint32_t c : pivots) isp[c] = 1;
    for (uint32_t j = 0; j < n; ++j)
        if (!isp[j]) frees.push_back(j);
    std::vector<std::vector<RF>> coef(pivots.size(), std::vector<RF>(frees.size() + 1, RF{sp.zero(), sp.one()}));
    for (size_t i = 0; i < pivots.size(); ++i) {
        for (size_t k = 0; k < frees.size(); ++k) {
            auto it = prow[i].find(frees[k]);
            if (it != prow[i].end()) coef[i][k] = it->second;
        }
        auto it = prow[i].find(n);
        if (it != prow[i].end()) coef[i][frees.size()] = it->second;
    }
    auto out = finish(S, unknowns, pivots, frees, coef, true, "elimination");
    out.nonzero_pivots = std::move(nonzero_pivots);
    return out;
}

// ---------------------------------------------------------------- several parameters: elimination in the parameter ring

// The same exact Gauss-Jordan elimination as solve_elimination, but in the ring Q[parameters, I] alone:
// the system's space has every unknown as a variable too (hundreds in the Risch-Norman systems), which
// makes each of the many gcds slower, and the unknowns' exponents are always 0 in the entries.
LinearSolution solve_elimination_params(const System& S, const std::vector<Expr>& unknowns) {
    const Space& sp = *S.space;
    uint32_t n = (uint32_t)S.n;
    size_t np = S.params.size();
    Space ps(unknowns[0].ctx(), std::vector<Expr>(S.params.begin(), S.params.end()));
    RationalConverter K(ps);
    auto move_poly = [&](const MP& p, const Space& from, const Space& to, bool down) {
        TermSink sink(to.ctx());
        std::vector<ulong> e(from.nv()), f(to.nv(), 0);
        fmpq_t c;
        fmpq_init(c);
        for (slong t = 0; t < p.length(); ++t) {
            fmpq_mpoly_get_term_exp_ui(e.data(), p.get(), t, from.ctx());
            fmpq_mpoly_get_term_coeff_fmpq(c, p.get(), t, from.ctx());
            for (size_t k = 0; k < np; ++k) {
                if (down) f[k] = e[n + k];
                else f[n + k] = e[k];
            }
            f[to.iv()] = e[from.iv()];
            sink.add(c, f.data());
        }
        fmpq_clear(c);
        return sink.finish();
    };
    using Row = std::map<uint32_t, RF>;
    RelationGuard guard(S.params, 0);
    std::vector<Row> rows;
    for (const auto& r : S.rows) {
        Row m;
        for (const Entry& en : r) m.emplace(en.col, RF{move_poly(en.value.n, sp, ps, true), move_poly(en.value.d, sp, ps, true)});
        rows.push_back(std::move(m));
    }
    auto inv = [&](const RF& x) { return K.power(x, -1); };
    auto sub_mul = [&](Row& target, const Row& src, const RF& f) {
        for (const auto& [col, v] : src) {
            RF t = K.times(f, v);
            auto it = target.find(col);
            if (it == target.end()) target.emplace(col, RF{t.n.neg(), t.d});
            else {
                it->second = K.add(it->second, RF{t.n.neg(), t.d});
                if (it->second.n.is_zero()) target.erase(it);
            }
        }
    };
    std::vector<uint32_t> pivots;
    std::vector<Row> prow;
    std::vector<Expr> nonzero_pivots;
    std::vector<char> used(rows.size(), 0);
    for (uint32_t c = 0; c < n; ++c) {
        check_deadline();
        long best = select_pivot(rows, used, c, guard, ps);
        if (best < 0) continue;
        used[best] = 1;
        Row pr = rows[best];
        nonzero_pivots.push_back(ps.to_expr(pr.at(c).n));
        nonzero_pivots.push_back(ps.to_expr(pr.at(c).d));
        RF pinv = inv(pr.at(c));
        for (auto& [col, v] : pr) v = K.times(v, pinv);
        for (size_t i = 0; i < rows.size(); ++i) {
            if (used[i]) continue;
            auto it = rows[i].find(c);
            if (it == rows[i].end()) continue;
            RF f = it->second;
            sub_mul(rows[i], pr, f);
            // only the right-hand side left: 0 = nonzero, a proof that the system has no solution
            if (rows[i].size() == 1 && rows[i].begin()->first == n && rhs_contradiction(rows[i], n, guard, ps))
                return finish(S, unknowns, {}, {}, {}, false, "elimination");
        }
        pivots.push_back(c);
        prow.push_back(std::move(pr));
    }
    for (size_t i = 0; i < rows.size(); ++i)
        if (!used[i] && !rows[i].empty() && rhs_contradiction(rows[i], n, guard, ps))
            return finish(S, unknowns, {}, {}, {}, false, "elimination");
    for (size_t i = pivots.size(); i-- > 0;) {
        check_deadline();
        for (size_t j = i + 1; j < pivots.size(); ++j) {
            auto it = prow[i].find(pivots[j]);
            if (it == prow[i].end()) continue;
            RF f = it->second;
            sub_mul(prow[i], prow[j], f);
        }
    }
    std::vector<uint32_t> frees;
    std::vector<char> isp(n, 0);
    for (uint32_t c : pivots) isp[c] = 1;
    for (uint32_t j = 0; j < n; ++j)
        if (!isp[j]) frees.push_back(j);
    std::vector<std::vector<RF>> coef(pivots.size(), std::vector<RF>(frees.size() + 1, RF{sp.zero(), sp.one()}));
    for (size_t i = 0; i < pivots.size(); ++i) {
        auto put = [&](uint32_t col, size_t k) {
            auto it = prow[i].find(col);
            if (it != prow[i].end()) coef[i][k] = RF{move_poly(it->second.n, ps, sp, false), move_poly(it->second.d, ps, sp, false)};
        };
        for (size_t k = 0; k < frees.size(); ++k) put(frees[k], k);
        put(n, frees.size());
    }
    auto out = finish(S, unknowns, pivots, frees, coef, true, "elimination");
    out.nonzero_pivots = std::move(nonzero_pivots);
    return out;
}

// ---------------------------------------------------------------- one parameter: evaluation and interpolation

struct UPolyMod {  // numerator or denominator of an entry in F_p[t]
    nmod_poly_t p;
    explicit UPolyMod(ulong m) { nmod_poly_init(p, m); }
    ~UPolyMod() { nmod_poly_clear(p); }
    UPolyMod(const UPolyMod&) = delete;
};


std::optional<LinearSolution> solve_interpolation(const System& S, const std::vector<Expr>& unknowns) {
    if (S.params.size() != 1 || S.params[0].kind() != Kind::Symbol) return std::nullopt;
    const Space& sp = *S.space;
    uint32_t n = (uint32_t)S.n;
    slong tv = (slong)S.n;  // the parameter's variable index in the space
    int nemb = S.gaussian ? 2 : 1;
    // Accumulators: per (pivot, column) the numerator and denominator
    // coefficients (re, im) modulo the product of primes.
    struct Coeffs {
        std::vector<std::pair<fmpz*, fmpz*>> num, den;
    };
    std::vector<std::vector<Coeffs>> acc;
    std::vector<uint32_t> apivots, afrees;
    std::vector<std::vector<std::pair<long, long>>> degs;  // (deg num, deg den) per entry
    fmpz_t M;
    fmpz_init_set_ui(M, 1);
    auto clear_acc = [&]() {
        for (auto& row : acc)
            for (auto& c : row)
                for (auto* v : {&c.num, &c.den})
                    for (auto& [a, b] : *v) {
                        fmpz_clear(a); fmpz_clear(b); delete a; delete b;
                    }
        acc.clear();
        fmpz_one(M);
    };
    ulong p = (UWORD(1) << 61) - 1;
    std::optional<LinearSolution> result;
    for (int round = 0; round < 60 && !result; ++round) {
        check_deadline();
        do { p = n_nextprime(p, 1); } while (p % 4 != 1);
        nmod_t mod;
        nmod_init(&mod, p);
        ulong r = n_sqrtmod(p - 1, p);
        // Each embedding: entries as univariate polynomials in t over F_p.
        bool bad = false;
        std::vector<std::vector<std::vector<std::pair<uint32_t, std::pair<std::shared_ptr<UPolyMod>, std::shared_ptr<UPolyMod>>>>>> ent(nemb);
        for (int k = 0; k < nemb && !bad; ++k) {
            ulong root = k == 0 ? r : p - r;
            for (const auto& row : S.rows) {
                std::vector<std::pair<uint32_t, std::pair<std::shared_ptr<UPolyMod>, std::shared_ptr<UPolyMod>>>> mr;
                for (const Entry& en : row) {
                    auto conv = [&](const MP& m) {
                        auto out = std::make_shared<UPolyMod>(p);
                        const fmpz_mpoly_struct* z = m.get()->zpoly;
                        const fmpz_mpoly_ctx_struct* zc = sp.ctx()->zctx;
                        std::vector<ulong> e(sp.nv());
                        fmpz_t c;
                        fmpz_init(c);
                        ulong cn = fmpz_fdiv_ui(fmpq_numref(m.get()->content), p);
                        ulong cd = fmpz_fdiv_ui(fmpq_denref(m.get()->content), p);
                        if (cd == 0) bad = true;
                        ulong cont = cd ? nmod_mul(cn, nmod_inv(cd, mod), mod) : 0;
                        for (slong t = 0; t < fmpz_mpoly_length(z, zc); ++t) {
                            fmpz_mpoly_get_term_coeff_fmpz(c, z, t, zc);
                            fmpz_mpoly_get_term_exp_ui(e.data(), z, t, zc);
                            ulong v = nmod_mul(fmpz_fdiv_ui(c, p), cont, mod);
                            if (e[sp.iv()] & 1) v = nmod_mul(v, root, mod);
                            ulong cur = nmod_poly_get_coeff_ui(out->p, (slong)e[tv]);
                            nmod_poly_set_coeff_ui(out->p, (slong)e[tv], nmod_add(cur, v, mod));
                        }
                        fmpz_clear(c);
                        return out;
                    };
                    mr.push_back({en.col, {conv(en.value.n), conv(en.value.d)}});
                }
                ent[k].push_back(std::move(mr));
            }
        }
        if (bad) continue;
        // Sample points until every coefficient's rational reconstruction is stable.
        std::vector<ulong> xs;
        std::vector<std::vector<std::vector<std::vector<ulong>>>> ys(nemb);  // [emb][pivot][col] values
        std::vector<uint32_t> pivots, frees;
        bool fail = false;
        int inconsistent_samples = 0, tries = 0;
        ulong next_x = 1 + (ulong)round * 7919;
        auto sample = [&](ulong x) -> bool {
            std::vector<ModEchelon> E;
            for (int k = 0; k < nemb; ++k) {
                std::vector<ModRow> mrows;
                for (const auto& row : ent[k]) {
                    ModRow m;
                    for (auto& [col, nd] : row) {
                        ulong nv = nmod_poly_evaluate_nmod(nd.first->p, x);
                        ulong dv = nmod_poly_evaluate_nmod(nd.second->p, x);
                        if (dv == 0) return false;
                        ulong v = nmod_mul(nv, nmod_inv(dv, mod), mod);
                        if (v) m.push_back({col, v});
                    }
                    std::sort(m.begin(), m.end());
                    mrows.push_back(std::move(m));
                }
                E.push_back(eliminate_mod(mrows, n, mod));
            }
            for (auto& e : E)
                if (!e.consistent) {
                    ++inconsistent_samples;
                    return false;
                }
            if (nemb == 2 && E[0].pivots != E[1].pivots) return false;
            if (pivots.empty() && frees.empty()) {
                pivots = E[0].pivots;
                std::vector<char> isp(n, 0);
                for (uint32_t c : pivots) isp[c] = 1;
                for (uint32_t j = 0; j < n; ++j)
                    if (!isp[j]) frees.push_back(j);
                for (int k = 0; k < nemb; ++k)
                    ys[k].assign(pivots.size(), std::vector<std::vector<ulong>>(frees.size() + 1));
            } else if (E[0].pivots != pivots) {
                if (E[0].pivots.size() > pivots.size()) fail = true;  // the first point was unlucky
                return false;
            }
            std::vector<long> fidx(n + 1, -1);
            for (size_t q = 0; q < frees.size(); ++q) fidx[frees[q]] = (long)q;
            fidx[n] = (long)frees.size();
            for (int k = 0; k < nemb; ++k)
                for (size_t i = 0; i < pivots.size(); ++i) {
                    std::vector<ulong> row(frees.size() + 1, 0);
                    for (size_t q = 1; q < E[k].rows[i].size(); ++q) {
                        auto [col, v] = E[k].rows[i][q];
                        if (fidx[col] >= 0) row[fidx[col]] = v;
                    }
                    for (size_t q = 0; q <= frees.size(); ++q) ys[k][i][q].push_back(row[q]);
                }
            xs.push_back(x);
            return true;
        };
        size_t target = 6;
        std::vector<std::vector<std::vector<std::pair<std::vector<ulong>, std::vector<ulong>>>>> rec;  // [emb][i][q] (num coeffs, den coeffs)
        bool stable = false;
        while (!stable && !fail && xs.size() < 400) {
            check_deadline();
            while (xs.size() < target && !fail) {
                ulong x = next_x++ % p;
                sample(x);
                if (++tries > 4 * (int)target + 40) fail = true;
            }
            if (xs.empty() && inconsistent_samples >= 3) {  // inconsistent at every point tried
                clear_acc();
                fmpz_clear(M);
                return finish(S, unknowns, {}, {}, {}, false, "interpolation");
            }
            if (fail) break;
            // Reconstruct from all but two points; check the last two.
            stable = true;
            rec.assign(nemb, {});
            for (int k = 0; k < nemb && stable; ++k) {
                rec[k].assign(pivots.size(), std::vector<std::pair<std::vector<ulong>, std::vector<ulong>>>(frees.size() + 1));
                for (size_t i = 0; i < pivots.size() && stable; ++i)
                    for (size_t q = 0; q <= frees.size() && stable; ++q) {
                        std::vector<ulong> X(xs.begin(), xs.end() - 2), Y(ys[k][i][q].begin(), ys[k][i][q].end() - 2);
                        nmod_poly_t a, b;
                        nmod_poly_init(a, p);
                        nmod_poly_init(b, p);
                        if (!rational_reconstruct(a, b, X, Y, p)) stable = false;
                        for (size_t z = xs.size() - 2; stable && z < xs.size(); ++z) {
                            ulong bv = nmod_poly_evaluate_nmod(b, xs[z]);
                            if (bv == 0 || nmod_mul(nmod_poly_evaluate_nmod(a, xs[z]), nmod_inv(bv, mod), mod) != ys[k][i][q][z])
                                stable = false;
                        }
                        if (stable) {
                            std::vector<ulong> av(nmod_poly_length(a)), bvv(nmod_poly_length(b));
                            for (slong d = 0; d < nmod_poly_length(a); ++d) av[d] = nmod_poly_get_coeff_ui(a, d);
                            for (slong d = 0; d < nmod_poly_length(b); ++d) bvv[d] = nmod_poly_get_coeff_ui(b, d);
                            rec[k][i][q] = {av, bvv};
                        }
                        nmod_poly_clear(a);
                        nmod_poly_clear(b);
                    }
            }
            if (!stable) target = target * 2;
        }
        if (fail || !stable) continue;
        // Degrees must agree between the embeddings and with earlier primes.
        size_t nf = frees.size();
        if (nemb == 2)
            for (size_t i = 0; i < pivots.size(); ++i)
                for (size_t q = 0; q <= nf; ++q)
                    if (rec[0][i][q].first.size() != rec[1][i][q].first.size() ||
                        rec[0][i][q].second.size() != rec[1][i][q].second.size())
                        fail = true;
        if (fail) continue;
        if (!acc.empty() && (pivots != apivots)) {
            if (pivots.size() > apivots.size()) clear_acc();
            else continue;
        }
        if (acc.empty()) {
            apivots = pivots;
            afrees = frees;
            acc.assign(pivots.size(), std::vector<Coeffs>(nf + 1));
            degs.assign(pivots.size(), std::vector<std::pair<long, long>>(nf + 1));
            for (size_t i = 0; i < pivots.size(); ++i)
                for (size_t q = 0; q <= nf; ++q) {
                    degs[i][q] = {(long)rec[0][i][q].first.size(), (long)rec[0][i][q].second.size()};
                    for (auto [vec, len] : {std::make_pair(&acc[i][q].num, rec[0][i][q].first.size()),
                                            std::make_pair(&acc[i][q].den, rec[0][i][q].second.size())})
                        for (size_t d = 0; d < len; ++d) {
                            auto* a = new fmpz;
                            auto* b = new fmpz;
                            fmpz_init(a);
                            fmpz_init(b);
                            vec->push_back({a, b});
                        }
                }
        } else {
            bool mismatch = false;
            for (size_t i = 0; i < pivots.size() && !mismatch; ++i)
                for (size_t q = 0; q <= nf && !mismatch; ++q)
                    if (degs[i][q] != std::make_pair((long)rec[0][i][q].first.size(), (long)rec[0][i][q].second.size()))
                        mismatch = true;
            if (mismatch) continue;
        }
        ulong inv2 = nmod_inv(2, mod), inv2r = nmod_inv(nmod_mul(2, r, mod), mod);
        for (size_t i = 0; i < pivots.size(); ++i)
            for (size_t q = 0; q <= nf; ++q)
                for (int part = 0; part < 2; ++part) {
                    auto& dst = part == 0 ? acc[i][q].num : acc[i][q].den;
                    for (size_t d = 0; d < dst.size(); ++d) {
                        ulong v0 = part == 0 ? rec[0][i][q].first[d] : rec[0][i][q].second[d];
                        ulong re = v0, im = 0;
                        if (nemb == 2) {
                            ulong v1 = part == 0 ? rec[1][i][q].first[d] : rec[1][i][q].second[d];
                            re = nmod_mul(nmod_add(v0, v1, mod), inv2, mod);
                            im = nmod_mul(nmod_sub(v0, v1, mod), inv2r, mod);
                        }
                        fmpz_CRT_ui(dst[d].first, dst[d].first, M, re, p, 0);
                        fmpz_CRT_ui(dst[d].second, dst[d].second, M, im, p, 0);
                    }
                }
        fmpz_mul_ui(M, M, p);
        // Rational reconstruction of all coefficients, then the exact check.
        bool ok = true;
        std::vector<std::vector<RF>> coef(pivots.size(), std::vector<RF>(nf + 1, RF{sp.zero(), sp.one()}));
        fmpq_t a, b;
        fmpq_init(a);
        fmpq_init(b);
        MP tgen = sp.gen(tv);
        for (size_t i = 0; i < pivots.size() && ok; ++i)
            for (size_t q = 0; q <= nf && ok; ++q) {
                MP parts[2] = {sp.zero(), sp.zero()};
                for (int part = 0; part < 2 && ok; ++part) {
                    auto& src = part == 0 ? acc[i][q].num : acc[i][q].den;
                    MP poly = sp.zero();
                    for (size_t d = 0; d < src.size(); ++d) {
                        if (!fmpq_reconstruct_fmpz(a, src[d].first, M) || !fmpq_reconstruct_fmpz(b, src[d].second, M)) {
                            ok = false;
                            break;
                        }
                        Num c(a, b);
                        if (!c.is_zero()) poly = poly + sp.constant(c) * tgen.pow((ulong)d);
                    }
                    parts[part] = sp.reduce(poly);
                }
                if (ok) {
                    if (parts[1].is_zero()) ok = false;
                    else coef[i][q] = S.conv->canonicalize(RF{parts[0], parts[1]});
                }
            }
        fmpq_clear(a);
        fmpq_clear(b);
        if (ok && verify_one_parameter(S, apivots, afrees, coef, tv)) result = finish(S, unknowns, apivots, afrees, coef, true, "interpolation");
    }
    clear_acc();
    fmpz_clear(M);
    return result;
}

}  // namespace

LinearSolution solve_linear_mod(const std::vector<Expr>& equations, const std::vector<Expr>& unknowns, uint64_t p) {
    if (p < 2 || !n_is_prime(p)) throw UnsupportedDomainError("solve_linear: modulus must be a word-size prime");
    System S = build_system(equations, unknowns);
    if (!S.params.empty()) throw UnsupportedDomainError("solve_linear: parameters are not supported modulo p");
    if (S.gaussian) throw UnsupportedDomainError("solve_linear: the imaginary unit is not supported modulo p");
    nmod_t mod;
    nmod_init(&mod, p);
    uint32_t n = (uint32_t)S.n;
    std::vector<ModRow> rows;
    for (const auto& row : S.rows) {
        ModRow m;
        for (const Entry& en : row) {
            Num v;
            if (!en.numeric && !rf_constant_value(*S.space, en.value, v)) throw UnsupportedDomainError("solve_linear: non-numeric coefficient");
            auto x = num_mod(en.numeric ? en.num : v, 0, mod);
            if (!x) throw DivisionByZeroError("solve_linear: denominator divisible by the modulus");
            if (*x) m.push_back({en.col, *x});
        }
        std::sort(m.begin(), m.end());
        rows.push_back(std::move(m));
    }
    ModEchelon E = eliminate_mod(rows, n, mod);
    if (!E.consistent) return finish(S, unknowns, {}, {}, {}, false, "modular");
    std::vector<uint32_t> frees;
    std::vector<char> isp(n, 0);
    for (uint32_t c : E.pivots) isp[c] = 1;
    for (uint32_t j = 0; j < n; ++j)
        if (!isp[j]) frees.push_back(j);
    std::vector<long> fidx(n + 1, -1);
    for (size_t k = 0; k < frees.size(); ++k) fidx[frees[k]] = (long)k;
    fidx[n] = (long)frees.size();
    const Space& sp = *S.space;
    std::vector<std::vector<RF>> coef(E.pivots.size(), std::vector<RF>(frees.size() + 1, RF{sp.zero(), sp.one()}));
    for (size_t i = 0; i < E.pivots.size(); ++i)
        for (size_t q = 1; q < E.rows[i].size(); ++q) {
            auto [col, v] = E.rows[i][q];
            if (fidx[col] >= 0) {
                // x_c = b_c - sum a_{c,f} x_f: store a_{c,f} so that -a reads as p - a.
                ulong stored = (col == n) ? v : v;
                coef[i][fidx[col]] = RF{sp.constant(Num((long)stored)), sp.one()};
            }
        }
    LinearSolution out = finish(S, unknowns, E.pivots, frees, coef, true, "modular");
    // Bring every coefficient into 0 .. p-1.
    Context* ctx = unknowns[0].ctx();
    for (auto& v : out.values) {
        Expr ex = expand(v);
        std::vector<Expr> parts;
        auto reduce_num = [&](const Num& c) { return integer(ctx, (long)*num_mod(c, 0, mod)); };
        if (ex.kind() == Kind::Add) {
            auto& a = as<AddNode>(ex);
            parts.push_back(reduce_num(a.constant));
            for (size_t i = 0; i < a.terms.size(); ++i) parts.push_back(mul(reduce_num(a.coeffs[i]), a.terms[i]));
        } else if (ex.kind() == Kind::Number) {
            parts.push_back(reduce_num(num_of(ex)));
        } else if (ex.kind() == Kind::Mul) {
            auto& m = as<MulNode>(ex);
            parts.push_back(mul(reduce_num(m.coeff), make_mul_l0(ctx, Num(1), m.factors)));
        } else {
            parts.push_back(ex);
        }
        v = add(ctx, parts);
    }
    out.method = "modular";
    return out;
}

LinearSolution solve_linear(const std::vector<Expr>& equations, const std::vector<Expr>& unknowns,
                            const std::string& method) {
    System S = build_system(equations, unknowns);
    if (S.rows.empty()) return finish(S, unknowns, {}, [&] {
        std::vector<uint32_t> f;
        for (uint32_t j = 0; j < S.n; ++j) f.push_back(j);
        return f;
    }(), {}, true, "modular");
    bool numeric = S.params.empty();
    if (method == "dixon" || (method == "auto" && numeric && S.rows.size() == S.n && S.n >= 30)) {
        size_t nnz = 0;
        for (const auto& r : S.rows) nnz += r.size();
        if (method == "dixon" || nnz * 5 >= S.n * S.n) {  // dense: at least 20% filled
            if (auto r = solve_dixon(S, unknowns)) return *r;
        } else if (auto r = solve_dixon_sparse(S, unknowns)) {
            return *r;
        }
    }
    if (method == "modular" || method == "dixon" || (method == "auto" && numeric)) {
        if (!numeric) throw UnsupportedDomainError("solve_linear: modular method needs numeric coefficients");
        return *solve_modular(S, unknowns);
    }
    // Interpolation treats the lone parameter as an independent transcendental; an atom that may be algebraic
    // (sqrt(2)) or whose relations are unknown goes to the guarded elimination instead.
    bool interp_ok = S.params.size() == 1 && lone_atom_transcendental(S.params[0]);
    if (method == "interpolation" || (method == "auto" && S.params.size() == 1 && S.rows.size() > 8 && interp_ok)) {
        if (S.params.size() == 1 && !interp_ok) throw UnsupportedDomainError("solve_linear: interpolation needs a parameter that is provably transcendental");
        if (auto r = solve_interpolation(S, unknowns)) return *r;
        if (method == "interpolation") throw UnsupportedDomainError("solve_linear: interpolation needs exactly one parameter");
    }
    if (method == "paramring" || (method == "auto" && !S.params.empty())) return solve_elimination_params(S, unknowns);
    if (method == "auto" || method == "elimination" || method == "interpolation") return solve_elimination(S, unknowns);
    throw UnsupportedDomainError("solve_linear: unknown method '" + method + "'");
}

}  // namespace wolfsymb
