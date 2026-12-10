#include "numeric/lattice.hpp"

#include <algorithm>
#include <cmath>
#include <flint/fmpq.h>
#include <flint/fmpq_mat.h>
#include <flint/fmpz.h>
#include <flint/fmpz_lll.h>
#include <flint/fmpz_mat.h>
#include <memory>
#include <random>
#include <set>
#include <string>
#include <vector>

#include "core/deadline.hpp"
#include "core/error.hpp"
#include "core/scope_exit.hpp"
#include "numeric/relation.hpp"

namespace wolfsymb {

namespace {

struct ZMat {
    fmpz_mat_t m;
    ZMat(slong r, slong c) { fmpz_mat_init(m, r, c); }
    ~ZMat() { fmpz_mat_clear(m); }
    ZMat(const ZMat&) = delete;
};

struct QMat {
    fmpq_mat_t m;
    QMat(slong r, slong c) { fmpq_mat_init(m, r, c); }
    ~QMat() { fmpq_mat_clear(m); }
    QMat(const QMat&) = delete;
};

slong columns(const Rows& a, const char* where) {
    if (a.empty() || a[0].empty()) throw UnsupportedDomainError(std::string(where) + ": expected a nonempty matrix");
    const slong n = a[0].size();
    for (const auto& row : a)
        if ((slong)row.size() != n) throw UnsupportedDomainError(std::string(where) + ": ragged matrix");
    return n;
}

const fmpq* rational(const Expr& x, const char* where) {
    if (!is_number(x) || !num_of(x).is_real() || x.ctx()->settings().characteristic != 0)
        throw UnsupportedDomainError(std::string(where) + ": entries must be exact rational numbers");
    return num_of(x).re();
}

void to_fmpz(fmpz_mat_t out, const Rows& a, const char* where) {
    for (slong i = 0; i < out->r; ++i)
        for (slong j = 0; j < out->c; ++j) {
            const fmpq* q = rational(a[i][j], where);
            if (!fmpz_is_one(fmpq_denref(q)))
                throw UnsupportedDomainError(std::string(where) + ": entries must be integers");
            fmpz_set(fmpz_mat_entry(out, i, j), fmpq_numref(q));
        }
}

void positive_integer(fmpz_t out, const Expr& m, const char* where) {
    const fmpq* q = rational(m, where);
    if (!fmpz_is_one(fmpq_denref(q)) || fmpz_sgn(fmpq_numref(q)) <= 0)
        throw UnsupportedDomainError(std::string(where) + ": the modulus must be a positive integer");
    fmpz_set(out, fmpq_numref(q));
}

Rows from_fmpz(const fmpz_mat_t m, slong rows, Context* ctx) {
    Rows out(rows);
    for (slong i = 0; i < rows; ++i) {
        out[i].reserve(m->c);
        for (slong j = 0; j < m->c; ++j) out[i].push_back(number(ctx, Num(fmpz_mat_entry(m, i, j))));
    }
    return out;
}

bool zero_row(const fmpz_mat_t m, slong i, slong c0, slong c1) {
    for (slong j = c0; j < c1; ++j)
        if (!fmpz_is_zero(fmpz_mat_entry(m, i, j))) return false;
    return true;
}

// Howell form of A (r x c) over Z/m, in place in a square working matrix; returns the number of nonzero rows.
slong howell(fmpz_mat_t w, const fmpz_t m) {
    for (slong i = 0; i < w->r; ++i)
        for (slong j = 0; j < w->c; ++j) fmpz_mod(fmpz_mat_entry(w, i, j), fmpz_mat_entry(w, i, j), m);
    return fmpz_mat_howell_form_mod(w, m);   // FLINT needs rows >= columns: callers pad with zero rows
}

// Z-basis (HNF, r x r) of { z : z.A = 0 mod m } for the r x c integer matrix A.
void congruence_kernel_z(fmpz_mat_t out, const fmpz_mat_t a, const fmpz_t m) {
    const slong r = a->r, c = a->c, side = c + r;
    ZMat w(side, side);
    for (slong i = 0; i < r; ++i) {
        for (slong j = 0; j < c; ++j) fmpz_set(fmpz_mat_entry(w.m, i, j), fmpz_mat_entry(a, i, j));
        fmpz_one(fmpz_mat_entry(w.m, i, c + i));
    }
    check_deadline();
    slong rows = howell(w.m, m);
    check_deadline();
    std::vector<slong> kernel;
    for (slong i = 0; i < rows; ++i)
        if (zero_row(w.m, i, 0, c)) kernel.push_back(i);
    ZMat g(kernel.size() + r, r), h(kernel.size() + r, r);
    for (slong k = 0; k < (slong)kernel.size(); ++k)
        for (slong j = 0; j < r; ++j) fmpz_set(fmpz_mat_entry(g.m, k, j), fmpz_mat_entry(w.m, kernel[k], c + j));
    for (slong j = 0; j < r; ++j) fmpz_set(fmpz_mat_entry(g.m, kernel.size() + j, j), m);
    fmpz_mat_hnf(h.m, g.m);
    check_deadline();
    for (slong i = 0; i < r; ++i)
        for (slong j = 0; j < r; ++j) fmpz_set(fmpz_mat_entry(out, i, j), fmpz_mat_entry(h.m, i, j));
}

}  // namespace

Rows howell_form(const Rows& a, const Expr& m) {
    const slong r = a.size(), c = columns(a, "HowellForm");
    fmpz_t mod;
    fmpz_init(mod);
    auto clear = scope_exit([&] { fmpz_clear(mod); });
    positive_integer(mod, m, "HowellForm");
    ZMat w(std::max(r, c), c);
    {
        ZMat in(r, c);
        to_fmpz(in.m, a, "HowellForm");
        for (slong i = 0; i < r; ++i)
            for (slong j = 0; j < c; ++j) fmpz_set(fmpz_mat_entry(w.m, i, j), fmpz_mat_entry(in.m, i, j));
    }
    slong rows = howell(w.m, mod);
    return from_fmpz(w.m, rows, a[0][0].ctx());
}

Rows congruence_kernel(const Rows& a, const Expr& m) {
    const slong r = a.size(), c = columns(a, "CongruenceKernel");
    fmpz_t mod;
    fmpz_init(mod);
    auto clear = scope_exit([&] { fmpz_clear(mod); });
    positive_integer(mod, m, "CongruenceKernel");
    ZMat in(r, c), out(r, r);
    to_fmpz(in.m, a, "CongruenceKernel");
    congruence_kernel_z(out.m, in.m, mod);
    return from_fmpz(out.m, r, a[0][0].ctx());
}

Rows saturate(const Rows& a) {
    const slong r = a.size(), n = columns(a, "Saturate");
    Context* ctx = a[0][0].ctx();
    QMat q(r, n), rr(r, n);
    for (slong i = 0; i < r; ++i)
        for (slong j = 0; j < n; ++j) fmpq_set(fmpq_mat_entry(q.m, i, j), rational(a[i][j], "Saturate"));
    check_deadline();
    // Gauss-Jordan over Q: inputs are often already close to RREF (a basis in RREF plus a few rows), where it
    // touches only the new pivots; FLINT's default fraction-free route multiplies everything up (79 s against 0.3 s
    // on the A3 bootstrap system)
    const slong rank = fmpq_mat_rref_classical(rr.m, q.m);
    check_deadline();
    if (rank == 0) return {};
    std::vector<slong> piv, nonpiv;
    for (slong j = 0, i = 0; j < n; ++j) {
        if (i < rank && !fmpq_is_zero(fmpq_mat_entry(rr.m, i, j))) { piv.push_back(j); ++i; }
        else nonpiv.push_back(j);
    }
    // D: common denominator of the non-pivot columns; integer points are u.R with u in Z^rank, u.(D R_np) = 0 mod D
    fmpz_t d;
    fmpz_init(d);
    auto clear = scope_exit([&] { fmpz_clear(d); });
    fmpz_one(d);
    for (slong i = 0; i < rank; ++i)
        for (slong j : nonpiv) fmpz_lcm(d, d, fmpq_denref(fmpq_mat_entry(rr.m, i, j)));
    ZMat u(rank, rank);
    if (fmpz_is_one(d) || nonpiv.empty()) {
        fmpz_mat_one(u.m);
    } else {
        ZMat h(rank, nonpiv.size());
        fmpz_t t;
        fmpz_init(t);
        auto clear_t = scope_exit([&] { fmpz_clear(t); });
        for (slong i = 0; i < rank; ++i)
            for (slong k = 0; k < (slong)nonpiv.size(); ++k) {
                const fmpq* x = fmpq_mat_entry(rr.m, i, nonpiv[k]);
                fmpz_divexact(t, d, fmpq_denref(x));
                fmpz_mul(fmpz_mat_entry(h.m, i, k), t, fmpq_numref(x));
            }
        congruence_kernel_z(u.m, h.m, d);
    }
    // the basis u.R (integral by construction), returned in Hermite normal form
    ZMat s(rank, n), hs(rank, n);
    fmpq_t acc, tmp;
    fmpq_init(acc); fmpq_init(tmp);
    auto clear_q = scope_exit([&] { fmpq_clear(acc); fmpq_clear(tmp); });
    for (slong i = 0; i < rank; ++i) {
        check_deadline();
        for (slong j = 0; j < n; ++j) {
            fmpq_zero(acc);
            for (slong k = 0; k < rank; ++k) {
                if (fmpz_is_zero(fmpz_mat_entry(u.m, i, k))) continue;
                fmpq_mul_fmpz(tmp, fmpq_mat_entry(rr.m, k, j), fmpz_mat_entry(u.m, i, k));
                fmpq_add(acc, acc, tmp);
            }
            if (!fmpz_is_one(fmpq_denref(acc))) throw UnsupportedDomainError("Saturate: internal check failed (non-integral)");
            fmpz_set(fmpz_mat_entry(s.m, i, j), fmpq_numref(acc));
        }
    }
    fmpz_mat_hnf(hs.m, s.m);
    return from_fmpz(hs.m, rank, ctx);
}

Rows hnf_modular(const Rows& a, const Expr& dexpr) {
    const slong m = a.size(), n = columns(a, "HermiteNormalForm");
    if (m < n) throw UnsupportedDomainError("HermiteNormalForm: modulus= needs at least as many rows as columns");
    fmpz_t d, prod;
    fmpz_init(d); fmpz_init(prod);
    auto clear = scope_exit([&] { fmpz_clear(d); fmpz_clear(prod); });
    positive_integer(d, dexpr, "HermiteNormalForm");
    ZMat in(m, n), h(m, n);
    to_fmpz(in.m, a, "HermiteNormalForm");
    if (fmpz_mat_rank(in.m) != n) throw UnsupportedDomainError("HermiteNormalForm: modulus= needs full column rank");
    fmpz_mat_hnf_modular(h.m, in.m, d);
    check_deadline();
    // necessary conditions only: a wrong D gives the Hermite form of L + D Z^n, which cannot be told apart cheaply
    fmpz_one(prod);
    for (slong i = 0; i < n; ++i) fmpz_mul(prod, prod, fmpz_mat_entry(h.m, i, i));
    if (!fmpz_mat_is_in_hnf(h.m) || fmpz_is_zero(prod) || !fmpz_divisible(d, prod))
        throw UnsupportedDomainError("HermiteNormalForm: modulus is not a multiple of the lattice determinant");
    return from_fmpz(h.m, m, a[0][0].ctx());
}

Rows integer_kernel(const Rows& a) {
    columns(a, "IntegerKernel");
    auto uh = hermite_decomposition(a, true);
    const Rows& u = uh[0];
    const Rows& h = uh[1];
    slong rank = 0;
    for (const auto& row : h) {
        bool zero = true;
        for (const auto& x : row) zero = zero && is_number(x) && num_of(x).is_zero();
        if (!zero) ++rank;
    }
    return Rows(u.begin() + rank, u.end());
}

std::vector<Rows> lattice_reduce_params(const Rows& a, double delta, double eta, const Expr& removal_bound_sq) {
    const slong m = a.size(), n = columns(a, "LatticeReduce");
    if (!(delta > 0.25 && delta <= 1.0) || !(eta >= 0.5 && eta < std::sqrt(delta)))
        throw UnsupportedDomainError("LatticeReduce: need 1/4 < delta <= 1 and 1/2 <= eta < sqrt(delta)");
    ZMat b(m, n), u(m, m), a0(m, n), prod(m, n);
    to_fmpz(b.m, a, "LatticeReduce");
    fmpz_mat_set(a0.m, b.m);
    fmpz_mat_one(u.m);
    fmpz_lll_t fl;
    fmpz_lll_context_init(fl, delta, eta, Z_BASIS, APPROX);
    slong keep = m;
    const fmpq* bound = rational(removal_bound_sq, "LatticeReduce");
    if (fmpz_sgn(fmpq_numref(bound)) > 0) {
        fmpz_t gs;
        fmpz_init(gs);
        auto clear = scope_exit([&] { fmpz_clear(gs); });
        fmpz_fdiv_q(gs, fmpq_numref(bound), fmpq_denref(bound));
        keep = fmpz_lll_with_removal(b.m, u.m, gs, fl);
    } else {
        fmpz_lll(b.m, u.m, fl);
    }
    check_deadline();
    fmpz_mat_mul(prod.m, u.m, a0.m);
    if (!fmpz_mat_equal(prod.m, b.m)) throw UnsupportedDomainError("LatticeReduce: internal check failed (U.A != B)");
    Context* ctx = a[0][0].ctx();
    return {from_fmpz(b.m, keep, ctx), from_fmpz(u.m, keep, ctx)};
}

// ---------------------------------------------------------------------------------------------------------------
// BKZ: block enumeration and insertion on top of FLINT's LLL.

namespace {

// Gram-Schmidt data of the leading h x h block of the exact Gram matrix g, in doubles: r[i] = |b_i*|^2 and
// mu[i*h+l], after scaling by a common power of two (so huge entries do not overflow).
void gso_doubles(const fmpz_mat_t g, slong h, std::vector<double>& r, std::vector<double>& mu) {
    slong emax = 0;
    for (slong i = 0; i < h; ++i) emax = std::max(emax, (slong)fmpz_bits(fmpz_mat_entry(g, i, i)));
    r.assign(h, 0.0);
    mu.assign(h * h, 0.0);
    std::vector<double> rr(h * h, 0.0);
    for (slong i = 0; i < h; ++i)
        for (slong j = 0; j <= i; ++j) {
            slong e;
            double d = fmpz_get_d_2exp(&e, fmpz_mat_entry(g, i, j));
            double v = std::ldexp(d, (int)(e - emax));
            for (slong l = 0; l < j; ++l) v -= mu[j * h + l] * rr[i * h + l];
            rr[i * h + j] = v;
            if (j < i) mu[i * h + j] = v / r[j];
            else r[i] = v;
        }
}

// Pruning: the fraction of R^2 allowed to the projected norm of the top d of m levels: p[ceil(d L / m) - 1] for
// coefficients p_0..p_{L-1} (nondecreasing, last 1); no coefficients means no pruning.
double prune_factor(const std::vector<double>& p, slong d, slong m) {
    if (p.empty()) return 1.0;
    const slong L = p.size();
    slong idx = (d * L + m - 1) / m - 1;
    return p[std::min(std::max<slong>(idx, 0), L - 1)];
}

// Shortest nonzero vector of the projected block lattice (levels 0..m-1 with r, mu local), Schnorr-Euchner with
// the +-v symmetry removed; only vectors with squared norm below R count, and with pruning the top d levels must
// stay below prune_factor(d) R. Returns false when none was found.
bool block_svp(slong m, const double* r, const double* mu, slong ld, double R, long max_nodes,
               const std::vector<double>& prune, std::vector<long>& best, long& nodes) {
    std::vector<double> part(m + 1, 0.0), ctr(m, 0.0), pf(m);
    for (slong l = 0; l < m; ++l) pf[l] = prune_factor(prune, m - l, m);
    std::vector<long> x(m, 0), step(m, 0), dir(m, 1);
    std::vector<char> top(m, 0);   // top[i]: every x_l with l > i is zero (then x_i >= 0 only, increasing)
    bool found = false;
    slong i = m - 1;
    top[i] = 1;
    auto enter = [&](slong lvl) {
        if (top[lvl]) {
            ctr[lvl] = 0;
            x[lvl] = 0;
        } else {
            double c = 0;
            for (slong l = lvl + 1; l < m; ++l) c -= mu[l * ld + lvl] * x[l];
            ctr[lvl] = c;
            x[lvl] = std::lround(c);
            dir[lvl] = (c - x[lvl] >= 0) ? 1 : -1;
        }
        step[lvl] = 0;
    };
    enter(i);
    long local = 0;
    while (true) {
        if (++local > max_nodes) break;
        if ((local & 0xffff) == 0) check_deadline();
        const double diff = x[i] - ctr[i];
        const double val = part[i + 1] + diff * diff * r[i];
        if (val < R * pf[i]) {
            if (i == 0) {
                if (!(top[0] && x[0] == 0)) {
                    R = val;
                    best.assign(x.begin(), x.end());
                    found = true;
                }
            } else {
                part[i] = val;
                --i;
                top[i] = top[i + 1] && x[i + 1] == 0;
                enter(i);
                continue;
            }
        } else {
            ++i;
            if (i >= m) break;
        }
        if (top[i]) {
            ++x[i];
        } else {
            ++step[i];
            const long sgn = (step[i] % 2 == 1) ? dir[i] : -dir[i];
            x[i] = std::lround(ctr[i]) + sgn * ((step[i] + 1) / 2);
        }
    }
    nodes += local;
    return found;
}

// rows p, q of b: (b_p, b_q) <- (a b_p + c b_q, d b_p + e b_q); with cols, the same on columns p, q
void combine(fmpz_mat_t b, slong p, slong q, const fmpz_t a, const fmpz_t c, const fmpz_t d, const fmpz_t e,
             bool cols) {
    fmpz_t x, y;
    fmpz_init(x); fmpz_init(y);
    const slong len = cols ? b->r : b->c;
    for (slong l = 0; l < len; ++l) {
        fmpz* bp = cols ? fmpz_mat_entry(b, l, p) : fmpz_mat_entry(b, p, l);
        fmpz* bq = cols ? fmpz_mat_entry(b, l, q) : fmpz_mat_entry(b, q, l);
        fmpz_mul(x, a, bp); fmpz_addmul(x, c, bq);
        fmpz_mul(y, d, bp); fmpz_addmul(y, e, bq);
        fmpz_swap(bp, x); fmpz_swap(bq, y);
    }
    fmpz_clear(x); fmpz_clear(y);
}

// LLL (FLINT, Gram representation) of the lattice of the first h basis vectors, given by the Gram matrix g
// (k x k): g <- V g V^T and t <- V t with V = diag(W, I), W the h x h transform.
void lll_gram(fmpz_mat_t g, fmpz_mat_t t, slong h, const fmpz_lll_t fl) {
    const slong k = g->r;
    ZMat gh(h, h), w(h, h);
    for (slong i = 0; i < h; ++i)
        for (slong j = 0; j < h; ++j) fmpz_set(fmpz_mat_entry(gh.m, i, j), fmpz_mat_entry(g, i, j));
    fmpz_mat_one(w.m);
    fmpz_lll(gh.m, w.m, fl);
    if (fmpz_mat_is_one(w.m)) return;
    // t rows and the off-diagonal block g[0:h, h:k]
    ZMat tr(h, t->c), tp(h, t->c);
    for (slong i = 0; i < h; ++i)
        for (slong c = 0; c < t->c; ++c) fmpz_swap(fmpz_mat_entry(tr.m, i, c), fmpz_mat_entry(t, i, c));
    fmpz_mat_mul(tp.m, w.m, tr.m);
    for (slong i = 0; i < h; ++i)
        for (slong c = 0; c < t->c; ++c) fmpz_swap(fmpz_mat_entry(tp.m, i, c), fmpz_mat_entry(t, i, c));
    if (h < k) {
        ZMat off(h, k - h), op(h, k - h);
        for (slong i = 0; i < h; ++i)
            for (slong c = h; c < k; ++c) fmpz_set(fmpz_mat_entry(off.m, i, c - h), fmpz_mat_entry(g, i, c));
        fmpz_mat_mul(op.m, w.m, off.m);
        for (slong i = 0; i < h; ++i)
            for (slong c = h; c < k; ++c) {
                fmpz_set(fmpz_mat_entry(g, i, c), fmpz_mat_entry(op.m, i, c - h));
                fmpz_set(fmpz_mat_entry(g, c, i), fmpz_mat_entry(op.m, i, c - h));
            }
    }
    for (slong i = 0; i < h; ++i)
        for (slong j = 0; j < h; ++j) fmpz_set(fmpz_mat_entry(g, i, j), fmpz_mat_entry(gh.m, i, j));
}

// LLL (FLINT, delta) of the rows of b, then BKZ with the given block size when it is at least 2, in place, with
// the same row operations on u (so b = u.A is kept). Zero rows (dependent input) come first; returns their number.
slong reduce_inplace(fmpz_mat_t b, fmpz_mat_t u, long block_size, double delta, long max_tours, long max_nodes,
                     const std::vector<double>& prune) {
    const slong k0 = b->r, n = b->c;
    fmpz_lll_t fl, flg;
    fmpz_lll_context_init(fl, delta, 0.51, Z_BASIS, APPROX);
    fmpz_lll_context_init(flg, delta, 0.51, GRAM, APPROX);
    fmpz_lll(b, u, fl);
    slong first = 0;
    while (first < k0 && zero_row(b, first, 0, n)) ++first;
    const slong k = k0 - first;
    if (k < 2 || block_size < 2) return first;
    // the nonzero rows' Gram matrix g and the transform t (k x k) relative to them: BKZ never touches b itself
    ZMat bn(k, n), bt(n, k), g(k, k), t(k, k);
    for (slong i = 0; i < k; ++i)
        for (slong c = 0; c < n; ++c) fmpz_set(fmpz_mat_entry(bn.m, i, c), fmpz_mat_entry(b, first + i, c));
    fmpz_mat_transpose(bt.m, bn.m);
    fmpz_mat_mul(g.m, bn.m, bt.m);
    fmpz_mat_one(t.m);
    fmpz_t gc, s, tt, p, q, mq;
    fmpz_init(gc); fmpz_init(s); fmpz_init(tt); fmpz_init(p); fmpz_init(q); fmpz_init(mq);
    auto clear = scope_exit([&] {
        fmpz_clear(gc); fmpz_clear(s); fmpz_clear(tt); fmpz_clear(p); fmpz_clear(q); fmpz_clear(mq);
    });
    std::vector<double> r, mu;
    std::vector<long> best;
    std::vector<fmpz> cf;
    auto clear_cf = scope_exit([&] { for (auto& z : cf) fmpz_clear(&z); });
    for (long tour = 0; max_tours == 0 || tour < max_tours; ++tour) {
        bool changed = false;
        for (slong j = 0; j + 1 < k; ++j) {
            check_deadline();
            const slong h = std::min<slong>(j + block_size, k);
            gso_doubles(g.m, h, r, mu);
            if (!(r[j] > 0) || !std::isfinite(r[j])) continue;
            long nodes = 0;
            const double R = delta * r[j] * (1 - 1e-9);
            if (!block_svp(h - j, r.data() + j, mu.data() + j * h + j, h, R, max_nodes, prune, best, nodes)) continue;
            // insert v = sum best[i] b_{j+i}: gcd row operations make it a basis vector, then move it to j
            const slong m = h - j;
            for (auto& z : cf) fmpz_clear(&z);
            cf.assign(m, fmpz{});
            for (slong i = 0; i < m; ++i) { fmpz_init(&cf[i]); fmpz_set_si(&cf[i], best[i]); }
            slong piv = -1;
            for (slong i = 0; i < m; ++i) {
                if (fmpz_is_zero(&cf[i])) continue;
                if (piv < 0) { piv = i; continue; }
                // (c_p, c_q) -> (g, 0): (b_p, b_q) <- (p' b_p + q' b_q, -t b_p + s b_q), s c_p + t c_q = g
                fmpz_xgcd(gc, s, tt, &cf[piv], &cf[i]);
                fmpz_divexact(p, &cf[piv], gc);
                fmpz_divexact(q, &cf[i], gc);
                fmpz_neg(mq, tt);
                combine(t.m, j + piv, j + i, p, q, mq, s, false);
                combine(g.m, j + piv, j + i, p, q, mq, s, false);
                combine(g.m, j + piv, j + i, p, q, mq, s, true);
                fmpz_set(&cf[piv], gc);
                fmpz_zero(&cf[i]);
            }
            if (piv < 0) continue;
            for (slong i = j + piv; i > j; --i) {          // rotate row j+piv to j
                fmpz_mat_swap_rows(t.m, nullptr, i, i - 1);
                fmpz_mat_swap_rows(g.m, nullptr, i, i - 1);
                for (slong l = 0; l < k; ++l) fmpz_swap(fmpz_mat_entry(g.m, l, i), fmpz_mat_entry(g.m, l, i - 1));
            }
            lll_gram(g.m, t.m, h, flg);
            changed = true;
        }
        if (!changed) break;
    }
    // b[first:] = t.bn, u[first:] = t.u[first:]
    const slong uc = u->c;
    ZMat un(k, uc), nb(k, n), nu(k, uc);
    for (slong i = 0; i < k; ++i)
        for (slong c = 0; c < uc; ++c) fmpz_set(fmpz_mat_entry(un.m, i, c), fmpz_mat_entry(u, first + i, c));
    fmpz_mat_mul(nb.m, t.m, bn.m);
    fmpz_mat_mul(nu.m, t.m, un.m);
    for (slong i = 0; i < k; ++i) {
        for (slong c = 0; c < n; ++c) fmpz_swap(fmpz_mat_entry(b, first + i, c), fmpz_mat_entry(nb.m, i, c));
        for (slong c = 0; c < uc; ++c) fmpz_swap(fmpz_mat_entry(u, first + i, c), fmpz_mat_entry(nu.m, i, c));
    }
    return first;
}

void check_prune(const std::vector<double>& p, const char* where) {
    for (size_t i = 0; i < p.size(); ++i)
        if (!(p[i] > 0 && p[i] <= 1) || (i && p[i] < p[i - 1]))
            throw UnsupportedDomainError(std::string(where) + ": pruning coefficients must be nondecreasing in (0, 1]");
    if (!p.empty() && p.back() != 1.0)
        throw UnsupportedDomainError(std::string(where) + ": the last pruning coefficient must be 1");
}

// a random unimodular change of basis: a row permutation, then row i += c row j (c in {-1, 0, 1}, j = i+1..i+3)
void rerandomize(fmpz_mat_t b, fmpz_mat_t u, std::mt19937_64& rng) {
    const slong k = b->r;
    for (slong i = k - 1; i > 0; --i) {
        const slong j = (slong)(rng() % (uint64_t)(i + 1));
        if (j != i) { fmpz_mat_swap_rows(b, nullptr, i, j); fmpz_mat_swap_rows(u, nullptr, i, j); }
    }
    for (slong i = 0; i + 1 < k; ++i)
        for (slong j = i + 1; j < std::min<slong>(i + 4, k); ++j) {
            const long c = (long)(rng() % 3) - 1;
            if (!c) continue;
            for (slong col = 0; col < b->c; ++col)
                fmpz_addmul_si(fmpz_mat_entry(b, i, col), fmpz_mat_entry(b, j, col), c);
            for (slong col = 0; col < u->c; ++col)
                fmpz_addmul_si(fmpz_mat_entry(u, i, col), fmpz_mat_entry(u, j, col), c);
        }
}

}  // namespace

std::vector<Rows> bkz_reduce(const Rows& a, long block_size, double delta, long max_tours, long max_nodes,
                             const std::vector<double>& prune) {
    const slong k0 = a.size(), n = columns(a, "BKZ");
    if (block_size < 2) throw UnsupportedDomainError("BKZ: the block size must be at least 2");
    if (!(delta > 0.25 && delta < 1.0)) throw UnsupportedDomainError("BKZ: need 1/4 < delta < 1");
    if (max_tours < 0 || max_nodes < 1) throw UnsupportedDomainError("BKZ: bad max_tours or max_nodes");
    check_prune(prune, "BKZ");
    ZMat b(k0, n), u(k0, k0), a0(k0, n), prod(k0, n);
    to_fmpz(b.m, a, "BKZ");
    fmpz_mat_set(a0.m, b.m);
    fmpz_mat_one(u.m);
    reduce_inplace(b.m, u.m, block_size, delta, max_tours, max_nodes, prune);
    check_deadline();
    fmpz_mat_mul(prod.m, u.m, a0.m);
    if (!fmpz_mat_equal(prod.m, b.m)) throw UnsupportedDomainError("BKZ: internal check failed (U.A != B)");
    Context* ctx = a[0][0].ctx();
    return {from_fmpz(b.m, k0, ctx), from_fmpz(u.m, k0, ctx)};
}

// ---------------------------------------------------------------------------------------------------------------
// Schnorr-Euchner enumeration (C. P. Schnorr, M. Euchner, Math. Programming 66 (1994)) on a reduced basis, with
// optional pruning and re-randomized trials (extreme pruning: N. Gama, P. Q. Nguyen, O. Regev, Eurocrypt 2010).

namespace {

struct Hit {
    fmpq_t d;
    std::vector<fmpz> v, c;
    Hit(slong n, slong k0) : v(n), c(k0) {
        fmpq_init(d);
        for (auto& z : v) fmpz_init(&z);
        for (auto& z : c) fmpz_init(&z);
    }
    ~Hit() {
        fmpq_clear(d);
        for (auto& z : v) fmpz_clear(&z);
        for (auto& z : c) fmpz_clear(&z);
    }
    Hit(const Hit&) = delete;
    std::string key() const {
        std::string s;
        for (const auto& z : v) {
            char* t = fmpz_get_str(nullptr, 36, &z);
            s += t;
            s += ',';
            flint_free(t);
        }
        return s;
    }
};

}  // namespace

std::vector<Rows> enumerate_lattice(const Rows& basis, const std::vector<Expr>* target, const Expr& radius_sq,
                                    long max_count, long max_nodes, const std::vector<double>& prune, long trials,
                                    long preprocess, unsigned long seed) {
    const char* where = target ? "ClosestVector" : "ShortVectors";
    const slong k0 = basis.size(), n = columns(basis, where);
    if (target && (slong)target->size() != n) throw UnsupportedDomainError("ClosestVector: the target has the wrong length");
    if (max_count < 1 || max_nodes < 1) throw UnsupportedDomainError(std::string(where) + ": max_count and max_nodes must be positive");
    if (trials < 1) throw UnsupportedDomainError(std::string(where) + ": trials must be positive");
    if (preprocess == 1 || preprocess < 0) throw UnsupportedDomainError(std::string(where) + ": the preprocessing block size must be 0 or at least 2");
    check_prune(prune, where);
    Context* ctx = basis[0][0].ctx();
    ZMat a(k0, n), u0(k0, k0);
    to_fmpz(a.m, basis, where);
    fmpz_mat_one(u0.m);
    const slong first = reduce_inplace(a.m, u0.m, preprocess, 0.99, 0, 1000000, {});
    const slong k = k0 - first;
    if (k == 0) return {{}, {}};
    ZMat b0(k, n), ub0(k, k0);
    for (slong i = 0; i < k; ++i) {
        for (slong j = 0; j < n; ++j) fmpz_set(fmpz_mat_entry(b0.m, i, j), fmpz_mat_entry(a.m, first + i, j));
        for (slong j = 0; j < k0; ++j) fmpz_set(fmpz_mat_entry(ub0.m, i, j), fmpz_mat_entry(u0.m, first + i, j));
    }
    std::vector<fmpq> tq(n);
    for (auto& x : tq) fmpq_init(&x);
    auto clear_tq = scope_exit([&] { for (auto& x : tq) fmpq_clear(&x); });
    if (target)
        for (slong j = 0; j < n; ++j) fmpq_set(&tq[j], rational((*target)[j], "ClosestVector"));
    fmpq_t rcur, s, t, off, babai, budget_q;
    fmpz_t acc;
    fmpq_init(rcur); fmpq_init(s); fmpq_init(t); fmpq_init(off); fmpq_init(babai); fmpq_init(budget_q); fmpz_init(acc);
    auto clear_q = scope_exit([&] {
        fmpq_clear(rcur); fmpq_clear(s); fmpq_clear(t); fmpq_clear(off); fmpq_clear(babai); fmpq_clear(budget_q);
        fmpz_clear(acc);
    });
    const fmpq* rq0 = rational(radius_sq, where);
    const bool babai_radius = fmpq_sgn(rq0) < 0;
    if (babai_radius && !target) throw UnsupportedDomainError("ShortVectors: the radius must be non-negative");
    fmpq_set(rcur, rq0);
    std::vector<std::unique_ptr<Hit>> hits;
    std::set<std::string> seen;
    std::mt19937_64 rng(seed);
    long nodes = 0;
    for (long trial = 0; trial < trials; ++trial) {
        ZMat b(k, n), ub(k, k0);
        fmpz_mat_set(b.m, b0.m);
        fmpz_mat_set(ub.m, ub0.m);
        if (trial > 0) {
            rerandomize(b.m, ub.m, rng);
            reduce_inplace(b.m, ub.m, preprocess, 0.99, 0, 1000000, {});
        }
        // Gram-Schmidt: for close vectors exact in rationals (the target's offset from the span needs it), for short
        // vectors in doubles from the exact Gram matrix; both scaled by 2^-escale so huge lattices do not overflow
        QMat mu(target ? k : 1, target ? k : 1);
        std::vector<fmpq> bq(target ? k : 0), cq(target ? k : 0);
        for (auto& x : bq) fmpq_init(&x);
        for (auto& x : cq) fmpq_init(&x);
        auto clear_bq = scope_exit([&] {
            for (auto& x : bq) fmpq_clear(&x);
            for (auto& x : cq) fmpq_clear(&x);
        });
        std::vector<double> B(k), M(k * k, 0.0), center(k, 0.0), pf(k);
        slong escale = 0;
        if (target) {
            for (slong i = 0; i < k; ++i) {
                check_deadline();
                for (slong j = 0; j <= i; ++j) {
                    fmpz_zero(acc);
                    for (slong c = 0; c < n; ++c) fmpz_addmul(acc, fmpz_mat_entry(b.m, i, c), fmpz_mat_entry(b.m, j, c));
                    fmpq_set_fmpz(s, acc);
                    for (slong l = 0; l < j; ++l) {
                        fmpq_mul(t, fmpq_mat_entry(mu.m, j, l), fmpq_mat_entry(mu.m, i, l));
                        fmpq_submul(s, t, &bq[l]);
                    }
                    if (j < i) fmpq_div(fmpq_mat_entry(mu.m, i, j), s, &bq[j]);
                    else fmpq_set(&bq[i], s);
                }
            }
            for (slong i = 0; i < k; ++i)
                escale = std::max(escale, (slong)fmpz_bits(fmpq_numref(&bq[i])) - (slong)fmpz_bits(fmpq_denref(&bq[i])));
        } else {
            ZMat bt(n, k), g(k, k);
            fmpz_mat_transpose(bt.m, b.m);
            fmpz_mat_mul(g.m, b.m, bt.m);
            for (slong i = 0; i < k; ++i) escale = std::max(escale, (slong)fmpz_bits(fmpz_mat_entry(g.m, i, i)));
            std::vector<double> mu_d;
            gso_doubles(g.m, k, B, mu_d);                 // scaled by 2^-escale, the same escale as here
            for (slong i = 0; i < k; ++i)
                for (slong j = 0; j < i; ++j) M[i * k + j] = mu_d[i * k + j];
        }
        auto scaled = [&](const fmpq_t q) {
            fmpq_t w;
            fmpq_init(w);
            fmpq_div_2exp(w, q, (ulong)escale);
            double d = fmpq_get_d(w);
            fmpq_clear(w);
            return d;
        };
        for (slong i = 0; i < k; ++i) {
            pf[i] = prune_factor(prune, k - i, k);
            if (!target) continue;
            B[i] = scaled(&bq[i]);
            for (slong j = 0; j < i; ++j) M[i * k + j] = fmpq_get_d(fmpq_mat_entry(mu.m, i, j));
        }
        if (!target)
            for (slong i = 0; i < k; ++i)
                if (!(B[i] > 0) || !std::isfinite(B[i]))
                    throw UnsupportedDomainError("ShortVectors: Gram-Schmidt norms out of double range; reduce the lattice first");
        // target: coordinates c_i = <t, b_i*>/B_i, and its squared distance to the span (exact)
        double tproj = 0;
        if (target) {
            fmpq_zero(off);
            for (slong j = 0; j < n; ++j) fmpq_addmul(off, &tq[j], &tq[j]);   // |t|^2 - sum c_i^2 B_i
            for (slong i = 0; i < k; ++i) {
                fmpq_zero(s);
                for (slong c = 0; c < n; ++c) {
                    fmpq_mul_fmpz(t, &tq[c], fmpz_mat_entry(b.m, i, c));
                    fmpq_add(s, s, t);
                }
                for (slong l = 0; l < i; ++l) {                 // <t, b_i*> = <t, b_i> - sum_l mu_il <t, b_l*>
                    fmpq_mul(t, fmpq_mat_entry(mu.m, i, l), &cq[l]);
                    fmpq_mul(t, t, &bq[l]);
                    fmpq_sub(s, s, t);
                }
                fmpq_div(&cq[i], s, &bq[i]);
                center[i] = fmpq_get_d(&cq[i]);
                tproj += center[i] * center[i] * B[i];
                fmpq_mul(t, &cq[i], &cq[i]);
                fmpq_submul(off, t, &bq[i]);
            }
        }
        // a negative radius: the distance of Babai's nearest-plane point, so the closest vector is always found
        std::vector<long> xb;
        if (trial == 0 && babai_radius) {
            xb.assign(k, 0);
            for (slong lvl = k - 1; lvl >= 0; --lvl) {
                double c = center[lvl];
                for (slong j = lvl + 1; j < k; ++j) c -= M[j * k + lvl] * xb[j];
                xb[lvl] = std::lround(c);
            }
            fmpq_zero(babai);
            for (slong c = 0; c < n; ++c) {
                fmpz_zero(acc);
                for (slong j = 0; j < k; ++j)
                    if (xb[j]) fmpz_addmul_si(acc, fmpz_mat_entry(b.m, j, c), xb[j]);
                fmpq_set_fmpz(s, acc);
                fmpq_sub(s, s, &tq[c]);
                fmpq_addmul(babai, s, s);
            }
            fmpq_set(rcur, babai);
        }
        fmpq_sub(budget_q, rcur, off);                      // the part of the radius left for the span
        if (fmpq_sgn(budget_q) < 0) break;
        // slack: relative 1e-9 of the radius, plus the rounding of the centers, which scales with the target's
        // projection; everything found is checked exactly
        double R = scaled(budget_q) * (1 + 1e-9) + 1e-12 * (double)(k + 1) * tproj;
        // depth-first Schnorr-Euchner zig-zag over coefficient vectors x (in this basis)
        std::vector<double> partial(k + 1, 0.0), ctr(k, 0.0);
        std::vector<long> x(k, 0), step(k, 0), dir(k, 0);
        std::vector<std::pair<double, std::vector<long>>> found;
        if (!xb.empty()) found.emplace_back(0.0, xb);       // pruning may cut Babai's point: keep it
        slong i = k - 1;
        auto center_at = [&](slong level) {
            double c = center[level];
            for (slong j = level + 1; j < k; ++j) c -= M[j * k + level] * x[j];
            return c;
        };
        ctr[i] = center_at(i);
        x[i] = std::lround(ctr[i]);
        step[i] = 0;
        dir[i] = (ctr[i] - x[i] >= 0) ? 1 : -1;
        while (true) {
            if (++nodes > max_nodes)
                throw UnsupportedDomainError(std::string(where) + ": more than " + std::to_string(max_nodes) +
                                             " enumeration nodes; lower the radius, prune, or raise max_nodes");
            if ((nodes & 0xffff) == 0) check_deadline();
            double diff = x[i] - ctr[i];
            double val = partial[i + 1] + diff * diff * B[i];
            if (val <= R * pf[i]) {
                if (i == 0) {
                    bool nonzero = target != nullptr;
                    for (slong j = 0; j < k && !nonzero; ++j) nonzero = x[j] != 0;
                    // one of +-v: the last nonzero coefficient positive
                    bool canonical = true;
                    if (!target) {
                        for (slong j = k - 1; j >= 0; --j)
                            if (x[j] != 0) { canonical = x[j] > 0; break; }
                    }
                    if (nonzero && canonical) {
                        found.emplace_back(val, std::vector<long>(x.begin(), x.end()));
                        // keep the max_count best so far and shrink the radius to the worst of them
                        if ((long)found.size() > 4 * max_count + 1000) {
                            std::nth_element(found.begin(), found.begin() + max_count - 1, found.end(),
                                             [](const auto& p, const auto& q) { return p.first < q.first; });
                            found.resize(max_count);
                            double worst = 0;
                            for (const auto& f : found) worst = std::max(worst, f.first);
                            R = std::min(R, worst * (1 + 1e-9) + 1e-12 * (double)(k + 1) * tproj);
                        }
                    }
                } else {
                    partial[i] = val;
                    --i;
                    ctr[i] = center_at(i);
                    x[i] = std::lround(ctr[i]);
                    step[i] = 0;
                    dir[i] = (ctr[i] - x[i] >= 0) ? 1 : -1;
                    continue;
                }
            } else {
                ++i;
                if (i >= k) break;
            }
            ++step[i];
            long sgn = (step[i] % 2 == 1) ? dir[i] : -dir[i];
            x[i] = std::lround(ctr[i]) + sgn * ((step[i] + 1) / 2);
        }
        // exact vectors, coefficients on the input rows and norms or distances; for short vectors one of +-v with
        // its first nonzero entry positive (the same choice in every basis), duplicates across trials dropped
        for (const auto& fx : found) {
            const auto& xs = fx.second;
            check_deadline();
            auto h = std::make_unique<Hit>(n, k0);
            for (slong c = 0; c < n; ++c)
                for (slong j = 0; j < k; ++j)
                    if (xs[j]) fmpz_addmul_si(&h->v[c], fmpz_mat_entry(b.m, j, c), xs[j]);
            for (slong c = 0; c < k0; ++c)
                for (slong j = 0; j < k; ++j)
                    if (xs[j]) fmpz_addmul_si(&h->c[c], fmpz_mat_entry(ub.m, j, c), xs[j]);
            for (slong c = 0; c < n; ++c) {
                fmpq_set_fmpz(s, &h->v[c]);
                if (target) fmpq_sub(s, s, &tq[c]);
                fmpq_addmul(h->d, s, s);
            }
            if (fmpq_cmp(h->d, rcur) > 0) continue;
            if (!target) {
                slong c = 0;
                while (c < n && fmpz_is_zero(&h->v[c])) ++c;
                if (c < n && fmpz_sgn(&h->v[c]) < 0) {
                    for (auto& z : h->v) fmpz_neg(&z, &z);
                    for (auto& z : h->c) fmpz_neg(&z, &z);
                }
            }
            if (!seen.insert(h->key()).second) continue;
            hits.push_back(std::move(h));
        }
        // keep the max_count best; later trials search only within the worst of them
        std::stable_sort(hits.begin(), hits.end(), [](const auto& p, const auto& q) { return fmpq_cmp(p->d, q->d) < 0; });
        if ((long)hits.size() >= max_count) {
            hits.resize(max_count);
            fmpq_set(rcur, hits.back()->d);
        }
    }
    Rows vs, cs;
    for (const auto& h : hits) {
        std::vector<Expr> v, c;
        for (auto& z : h->v) v.push_back(number(ctx, Num(&z)));
        for (auto& z : h->c) c.push_back(number(ctx, Num(&z)));
        vs.push_back(std::move(v));
        cs.push_back(std::move(c));
    }
    return {vs, cs};
}

}  // namespace wolfsymb
