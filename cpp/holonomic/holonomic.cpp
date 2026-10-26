// Certified holonomic continuation (see holonomic.hpp for the design and the references).
#include "holonomic/holonomic.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <sstream>
#include <cstdio>
#include <cstdlib>

#include <flint/acb_hypgeom.h>
#include <flint/arb.h>
#include <flint/arf.h>
#include <flint/fmpz.h>
#include <flint/mag.h>

#include "core/deadline.hpp"
#include "core/error.hpp"

namespace wolfsymb::holo {

namespace {

// ------------------------------------------------------------------ RAII wrappers

struct Acb {
    acb_t v;
    Acb() { acb_init(v); }
    ~Acb() { acb_clear(v); }
    Acb(const Acb& o) { acb_init(v); acb_set(v, o.v); }
    Acb& operator=(const Acb& o) {
        if (this != &o) acb_set(v, o.v);
        return *this;
    }
};

struct Arb {
    arb_t v;
    Arb() { arb_init(v); }
    explicit Arb(double d) { arb_init(v); arb_set_d(v, d); }
    ~Arb() { arb_clear(v); }
    Arb(const Arb& o) { arb_init(v); arb_set(v, o.v); }
    Arb& operator=(const Arb& o) {
        if (this != &o) arb_set(v, o.v);
        return *this;
    }
};

struct Poly {
    acb_poly_t v;
    Poly() { acb_poly_init(v); }
    ~Poly() { acb_poly_clear(v); }
    Poly(const Poly& o) { acb_poly_init(v); acb_poly_set(v, o.v); }
    Poly& operator=(const Poly& o) {
        if (this != &o) acb_poly_set(v, o.v);
        return *this;
    }
};

struct Mat {
    acb_mat_t v;
    Mat(slong r, slong c) { acb_mat_init(v, r, c); }
    ~Mat() { acb_mat_clear(v); }
    Mat(const Mat& o) { acb_mat_init(v, acb_mat_nrows(o.v), acb_mat_ncols(o.v)); acb_mat_set(v, o.v); }
    Mat& operator=(const Mat&) = delete;
    slong rows() const { return acb_mat_nrows(v); }
    slong cols() const { return acb_mat_ncols(v); }
};

// Thrown when the working precision is insufficient (a ball containing zero where a nonzero value is
// needed, a matrix that cannot be inverted, ...): the driver retries at a higher precision.
struct Retry {};

constexpr double LOG2_10 = 3.3219280948873623;

// Upper / lower bounds of a real ball as exact arbs (radius zero).
void ubound(arb_t out, const arb_t x) {
    arf_t t;
    arf_init(t);
    arb_get_ubound_arf(t, x, MAG_BITS);
    arb_set_arf(out, t);
    arf_clear(t);
}
void lbound(arb_t out, const arb_t x) {
    arf_t t;
    arf_init(t);
    arb_get_lbound_arf(t, x, MAG_BITS);
    arb_set_arf(out, t);
    arf_clear(t);
}
void abs_ubound(arb_t out, const acb_t z) {
    Arb t;
    acb_abs(t.v, z, MAG_BITS * 2);
    ubound(out, t.v);
}
double to_d(const arb_t x) { return arf_get_d(arb_midref(x), ARF_RND_NEAR); }
// log2 of an upper bound of |z| (very negative for 0).
double log2_abs(const acb_t z) {
    mag_t m, t;
    mag_init(m);
    mag_init(t);
    arb_get_mag(m, acb_realref(z));
    arb_get_mag(t, acb_imagref(z));
    mag_max(m, m, t);
    double r = mag_is_zero(m) ? -1e300 : mag_get_d_log2_approx(m);
    mag_clear(m);
    mag_clear(t);
    return r;
}

void eval_source(acb_t out, const Source& s, slong prec) {
    s(out, prec);
    if (!acb_is_finite(out)) throw Retry();
}

// A polynomial from coefficient sources (trailing exact zeros dropped).
void eval_poly(acb_poly_t out, const std::vector<Source>& c, slong prec) {
    acb_poly_zero(out);
    Acb t;
    for (slong i = 0; i < (slong)c.size(); ++i) {
        eval_source(t.v, c[i], prec);
        acb_poly_set_coeff_acb(out, i, t.v);
    }
    // acb_poly_set_coeff_acb normalises exact zeros away; a leading ball containing zero is ambiguous
    slong len = acb_poly_length(out);
    if (len > 0 && acb_contains_zero(acb_poly_get_coeff_ptr(out, len - 1))) throw Retry();
}

// ------------------------------------------------------------------ the singular set

// Certified enclosure of the zeros of p (Braess-Hadeler / Weierstrass inclusion): every zero lies in the
// union of the disks D(x_i, n |W_i|), W_i = p(x_i) / (lc prod_{j != i} (x_i - x_j)), and a connected
// component of m disks contains exactly m zeros (counted with multiplicity).
struct SingSet {
    std::vector<Acb> centre;
    std::vector<Arb> radius;           // upper bounds
    std::vector<std::vector<int>> comp;  // connected components (indices)
    Acb lc;
    int deg = 0;
};

SingSet singular_set(const acb_poly_t p, slong prec) {
    SingSet S;
    S.deg = (int)acb_poly_degree(p);
    if (S.deg < 0) throw UnsupportedDomainError("holonomic: the leading coefficient of the ODE is zero");
    acb_set(S.lc.v, acb_poly_get_coeff_ptr(p, S.deg));
    if (S.deg == 0) return S;
    int n = S.deg;
    acb_ptr roots = _acb_vec_init(n);
    acb_poly_find_roots(roots, p, nullptr, 0, prec);
    S.centre.resize(n);
    for (int i = 0; i < n; ++i) acb_get_mid(S.centre[i].v, roots + i);
    _acb_vec_clear(roots, n);
    // distinct centres (a multiple zero gives nearby or equal approximations)
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < i; ++j)
            if (acb_equal(S.centre[i].v, S.centre[j].v)) {
                Arb eps;
                arb_one(eps.v);
                arb_mul_2exp_si(eps.v, eps.v, -prec / 2 - i);
                arb_add(acb_realref(S.centre[i].v), acb_realref(S.centre[i].v), eps.v, prec);
                acb_get_mid(S.centre[i].v, S.centre[i].v);
            }
    S.radius.resize(n);
    for (int i = 0; i < n; ++i) {
        Acb num, den, d;
        acb_poly_evaluate(num.v, p, S.centre[i].v, prec);
        acb_set(den.v, S.lc.v);
        for (int j = 0; j < n; ++j) {
            if (j == i) continue;
            acb_sub(d.v, S.centre[i].v, S.centre[j].v, prec);
            acb_mul(den.v, den.v, d.v, prec);
        }
        if (acb_contains_zero(den.v)) throw Retry();
        acb_div(num.v, num.v, den.v, prec);
        Arb a;
        abs_ubound(a.v, num.v);
        arb_mul_ui(a.v, a.v, n, prec);
        ubound(S.radius[i].v, a.v);
    }
    // components: disks that may overlap are merged
    std::vector<int> parent(n);
    for (int i = 0; i < n; ++i) parent[i] = i;
    std::function<int(int)> find = [&](int i) { return parent[i] == i ? i : parent[i] = find(parent[i]); };
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < i; ++j) {
            Acb d;
            Arb dist, rr;
            acb_sub(d.v, S.centre[i].v, S.centre[j].v, prec);
            acb_abs(dist.v, d.v, prec);
            arb_add(rr.v, S.radius[i].v, S.radius[j].v, prec);
            lbound(dist.v, dist.v);
            if (arb_le(dist.v, rr.v)) parent[find(i)] = find(j);
        }
    std::vector<int> idx(n, -1);
    for (int i = 0; i < n; ++i) {
        int root = find(i);
        if (idx[root] < 0) {
            idx[root] = (int)S.comp.size();
            S.comp.emplace_back();
        }
        S.comp[idx[root]].push_back(i);
    }
    return S;
}

// Lower bound of the distance from z to the singular set (+inf when there is none).
void sing_distance(arb_t out, const SingSet& S, const acb_t z, slong prec) {
    if (S.deg == 0) {
        arb_pos_inf(out);
        return;
    }
    Arb best, d;
    arb_pos_inf(best.v);
    Acb w;
    for (size_t i = 0; i < S.centre.size(); ++i) {
        acb_sub(w.v, z, S.centre[i].v, prec);
        acb_abs(d.v, w.v, prec);
        arb_sub(d.v, d.v, S.radius[i].v, prec);
        lbound(d.v, d.v);
        if (arb_lt(d.v, best.v)) arb_set(best.v, d.v);
    }
    arb_set(out, best.v);
}

// Lower bound of min |p(z)| on the circle |z - z0| = rho (rho below the distance to the singular set):
// |lc| prod over components (min_{j in comp} |z0 - c_j| - R_j - rho)^(size of comp).
void min_on_circle(arb_t out, const SingSet& S, const acb_t z0, const arb_t rho, slong prec) {
    Arb res;
    acb_abs(res.v, S.lc.v, prec);
    lbound(res.v, res.v);
    Acb w;
    Arb d, best;
    for (const auto& comp : S.comp) {
        arb_pos_inf(best.v);
        for (int j : comp) {
            acb_sub(w.v, z0, S.centre[j].v, prec);
            acb_abs(d.v, w.v, prec);
            arb_sub(d.v, d.v, S.radius[j].v, prec);
            arb_sub(d.v, d.v, rho, prec);
            lbound(d.v, d.v);
            if (arb_lt(d.v, best.v)) arb_set(best.v, d.v);
        }
        if (!arb_is_positive(best.v)) throw Retry();
        arb_pow_ui(best.v, best.v, comp.size(), prec);
        arb_mul(res.v, res.v, best.v, prec);
        lbound(res.v, res.v);
    }
    arb_set(out, res.v);
}

// ------------------------------------------------------------------ ordinary Taylor steps

enum class StepStatus { Ok, TooLong };

// X <- T(z1 <- z0) X for the ODE sum_k P[k] D^k, |z1 - z0| below the distance to the singular set.
//
// Basis solutions f_j (jet e_j at z0) are summed to N terms by the recurrence
//   c_{r,0} (n+1)_r u_{n+r} = - sum_{(k,i) != (r,0)} c_{k,i} (n-i+1)_k u_{n-i+k},  c_{k,i} = [t^i] p_k(z0+t).
// Tail: the error e = f - f_N solves L e = -q (q = L f_N: rounding errors plus terms of degree >= N - r) with zero
// initial jet; in the scaled jet E_i = s^i e^(i) it solves E' = A E + R. With the Cauchy majorant
// A << M / (1 - t/rho') (row sums, rho' between |h| and the distance rho to the singular set) and
// R << s^(r-1) B |q|(t) / (1 - t/rho') (B >= max 1/|p_r| on the circle), the majorant equation gives
//   |E_i(h)| <= (1 - |h|/rho')^(-K) s^(r-1) B sum_m |q_m| |h|^(m+1) / (m+1),  K = max(M rho', 1).
StepStatus ordinary_step(Mat& X, const std::vector<Poly>& P, const SingSet& S, const acb_t z0, const acb_t z1,
                         slong prec, long& terms_out) {
    const int r = (int)P.size() - 1;
    Acb h;
    acb_sub(h.v, z1, z0, prec);
    if (acb_is_zero(h.v)) return StepStatus::Ok;
    Arb hmag, rho, rhop, s, B, M, K, tmp, tmp2;
    abs_ubound(hmag.v, h.v);
    sing_distance(rho.v, S, z0, prec);
    if (arb_is_finite(rho.v)) {
        if (!arb_lt(hmag.v, rho.v)) throw UnsupportedDomainError("holonomic: a Taylor step reaches a singular point");
        arb_add(rhop.v, hmag.v, rho.v, prec);
        arb_mul_2exp_si(rhop.v, rhop.v, -1);
    } else {
        arb_mul_2exp_si(rhop.v, hmag.v, 1);
    }
    lbound(rhop.v, rhop.v);
    if (!arb_gt(rhop.v, hmag.v)) throw Retry();
    arb_set(s.v, rhop.v);

    // shifted coefficients
    std::vector<Poly> c(r + 1);
    for (int k = 0; k <= r; ++k) acb_poly_taylor_shift(c[k].v, P[k].v, z0, prec);
    const acb_srcptr lead = acb_poly_get_coeff_ptr(c[r].v, 0);
    if (lead == nullptr || acb_contains_zero(lead)) throw Retry();

    // B = 1 / min |p_r| on the circle
    if (S.deg == 0) {
        acb_abs(tmp.v, S.lc.v, prec);
        lbound(tmp.v, tmp.v);
    } else {
        min_on_circle(tmp.v, S, z0, rhop.v, prec);
    }
    arb_inv(B.v, tmp.v, prec);
    ubound(B.v, B.v);
    // M = max(1/s, B sum_k A_k s^(r-1-k)), A_k = sum_i |c_{k,i}| rho'^i
    arb_zero(M.v);
    for (int k = 0; k < r; ++k) {
        Arb A, pw;
        arb_one(pw.v);
        for (slong i = 0; i < acb_poly_length(c[k].v); ++i) {
            abs_ubound(tmp.v, acb_poly_get_coeff_ptr(c[k].v, i));
            arb_addmul(A.v, tmp.v, pw.v, prec);
            arb_mul(pw.v, pw.v, rhop.v, prec);
        }
        arb_pow_ui(pw.v, s.v, r - 1 - k, prec);
        arb_addmul(M.v, A.v, pw.v, prec);
    }
    arb_mul(M.v, M.v, B.v, prec);
    arb_inv(tmp.v, s.v, prec);
    arb_max(M.v, M.v, tmp.v, prec);
    arb_mul(K.v, M.v, rhop.v, prec);
    ubound(K.v, K.v);
    if (arb_lt(K.v, Arb(1.0).v)) arb_one(K.v);
    // amplification (rho'/(rho'-|h|))^K: reject steps that would cost more than about prec/2 bits
    double ampl = to_d(K.v) * std::log2(to_d(rhop.v) / (to_d(rhop.v) - to_d(hmag.v)));
    if (!(ampl < 0.5 * (double)prec + 64)) return StepStatus::TooLong;

    // recurrence, all r columns at once
    std::vector<std::vector<Acb>> u(r);  // u[j][n]
    for (int j = 0; j < r; ++j) {
        u[j].resize(r);
        for (int i = 0; i < r; ++i) acb_zero(u[j][i].v);
        acb_one(u[j][j].v);  // Taylor coefficient basis: u_i = delta_ij (exact); columns rescaled by 1/j! below
    }
    // The coefficients are computed in floating point (midpoints only): ball arithmetic on the recurrence
    // overestimates badly for complex expansion points, and the residual bound below accounts for every
    // rounding error anyway (the bound holds for any polynomial f_N with the exact initial jet).
    std::vector<Poly> cm(r + 1);
    for (int k = 0; k <= r; ++k) {
        acb_poly_set(cm[k].v, c[k].v);
        for (slong i = 0; i < acb_poly_length(cm[k].v); ++i) acb_get_mid(cm[k].v->coeffs + i, cm[k].v->coeffs + i);
    }
    const acb_srcptr lead_mid = acb_poly_get_coeff_ptr(cm[r].v, 0);
    double lh = std::log2(to_d(hmag.v));
    double top = 0;  // log2 of the largest term seen
    int small_run = 0;
    Acb sum, t, poch, inv;
    std::vector<slong> deg(r + 1);
    slong dmax = 0;
    for (int k = 0; k <= r; ++k) {
        deg[k] = acb_poly_degree(c[k].v);
        dmax = std::max(dmax, deg[k]);
    }
    const long NMAX = 2000000;
    Arb E;  // the tail bound on |E_i(h)|
    long n = 0;  // next equation index: computes u_{n+r}
    long checkpoint = r + 4;
    for (;;) {
        // one more coefficient u_{n+r}
        for (int j = 0; j < r; ++j) {
            acb_zero(sum.v);
            for (int k = 0; k <= r; ++k)
                for (slong i = 0; i <= deg[k]; ++i) {
                    if (k == r && i == 0) continue;
                    long idx = n - i + k;
                    if (n - i < 0) break;
                    const acb_srcptr cki = acb_poly_get_coeff_ptr(cm[k].v, i);
                    if (acb_is_zero(cki) || acb_is_zero(u[j][idx].v)) continue;
                    acb_one(poch.v);
                    for (int q = 1; q <= k; ++q) acb_mul_ui(poch.v, poch.v, (ulong)(n - i + q), prec);
                    acb_mul(t.v, cki, poch.v, prec);
                    acb_addmul(sum.v, t.v, u[j][idx].v, prec);
                }
            acb_one(poch.v);
            for (int q = 1; q <= r; ++q) acb_mul_ui(poch.v, poch.v, (ulong)(n + q), prec);
            acb_mul(poch.v, poch.v, lead_mid, prec);
            acb_div(t.v, sum.v, poch.v, prec);
            acb_neg(t.v, t.v);
            acb_get_mid(t.v, t.v);
            u[j].push_back(t);
        }
        ++n;
        if ((n & 255) == 0) check_deadline();
        long N = n + r;  // coefficients 0..N-1 known
        double mx = -1e300;
        for (int j = 0; j < r; ++j) mx = std::max(mx, log2_abs(u[j][N - 1].v) + (N - 1) * lh);
        top = std::max(top, mx);
        small_run = (mx < top - prec - 8) ? small_run + 1 : 0;
        if (N >= NMAX) throw NumericalPrecisionError("holonomic: Taylor step needs too many terms");
        if (!(small_run >= r + 1 || (N >= checkpoint && small_run > 0))) continue;
        // rigorous bound: residual q_m, m in [N-r, N-1+dmax]
        Arb Sq;
        for (int j = 0; j < r; ++j) {
            Arb Sj;
            for (long m = 0; m <= N - 1 + dmax; ++m) {
                acb_zero(sum.v);
                for (int k = 0; k <= r; ++k)
                    for (slong i = 0; i <= deg[k]; ++i) {
                        long base = m - i;
                        long idx = base + k;
                        if (base < 0 || idx >= N) continue;
                        const acb_srcptr cki = acb_poly_get_coeff_ptr(c[k].v, i);
                        if (acb_is_zero(cki) || acb_is_zero(u[j][idx].v)) continue;
                        acb_one(poch.v);
                        for (int q = 1; q <= k; ++q) acb_mul_ui(poch.v, poch.v, (ulong)(base + q), prec);
                        acb_mul(t.v, cki, poch.v, prec);
                        acb_addmul(sum.v, t.v, u[j][idx].v, prec);
                    }
                abs_ubound(tmp.v, sum.v);
                arb_pow_ui(tmp2.v, hmag.v, m + 1, prec);
                arb_mul(tmp.v, tmp.v, tmp2.v, prec);
                arb_div_ui(tmp.v, tmp.v, m + 1, prec);
                arb_add(Sj.v, Sj.v, tmp.v, prec);
            }
            arb_max(Sq.v, Sq.v, Sj.v, prec);
        }
        // E = (1 - |h|/rho')^(-K) s^(r-1) B Sq
        arb_div(tmp.v, hmag.v, rhop.v, prec);
        arb_sub_ui(tmp.v, tmp.v, 1, prec);
        arb_neg(tmp.v, tmp.v);
        lbound(tmp.v, tmp.v);
        if (!arb_is_positive(tmp.v)) throw Retry();
        arb_log(tmp.v, tmp.v, prec);
        arb_mul(tmp.v, tmp.v, K.v, prec);
        arb_neg(tmp.v, tmp.v);
        arb_exp(E.v, tmp.v, prec);
        arb_pow_ui(tmp.v, s.v, r - 1, prec);
        arb_mul(E.v, E.v, tmp.v, prec);
        arb_mul(E.v, E.v, B.v, prec);
        arb_mul(E.v, E.v, Sq.v, prec);
        ubound(E.v, E.v);
        // accept when E / s^(r-1) is below 2^(top - prec + ampl + 32): rounding errors (part of the residual)
        // are amplified by the same factor, so the working precision must exceed the target by that much
        Arb goal;
        arb_one(goal.v);
        arb_mul_2exp_si(goal.v, goal.v, (slong)std::floor(std::max(top, 0.0)) - prec + (slong)std::ceil(ampl) + 32);
        arb_pow_ui(tmp.v, s.v, r - 1, prec);
        arb_div(tmp2.v, E.v, tmp.v, prec);
        Arb tmp3;
        arb_set(tmp3.v, E.v);
        arb_max(tmp2.v, tmp2.v, tmp3.v, prec);
        if (arb_le(tmp2.v, goal.v) || N > 4 * prec + 64 * r + 4000) {
            if (!arb_is_finite(E.v)) throw Retry();
            terms_out = std::max(terms_out, N);
            break;
        }
        checkpoint = N + std::max<long>(8, N / 4);
    }

    // T[i][j] = f_j^(i)(h) +- E / s^i
    const long N = (long)u[0].size();
    Mat T(r, r);
    Poly f, df;
    Arb err;
    for (int j = 0; j < r; ++j) {
        acb_poly_fit_length(f.v, N);
        for (long q = 0; q < N; ++q) acb_poly_set_coeff_acb(f.v, q, u[j][q].v);
        acb_poly_set(df.v, f.v);
        for (int i = 0; i < r; ++i) {
            acb_ptr e = acb_mat_entry(T.v, i, j);
            acb_poly_evaluate(e, df.v, h.v, prec);
            arb_pow_ui(tmp.v, s.v, i, prec);
            arb_div(err.v, E.v, tmp.v, prec);
            ubound(err.v, err.v);
            arb_add_error(acb_realref(e), err.v);
            arb_add_error(acb_imagref(e), err.v);
            acb_poly_derivative(df.v, df.v, prec);
        }
        if (j >= 2) {  // column j had jet j! e_j
            Acb fj;
            acb_set_ui(fj.v, 1);
            for (int m = 2; m <= j; ++m) acb_mul_ui(fj.v, fj.v, m, prec);
            for (int i = 0; i < r; ++i) acb_div(acb_mat_entry(T.v, i, j), acb_mat_entry(T.v, i, j), fj.v, prec);
        }
    }
    Mat Y(X.rows(), X.cols());
    acb_mat_mul(Y.v, T.v, X.v, prec);
    acb_mat_set(X.v, Y.v);
    return StepStatus::Ok;
}

// ------------------------------------------------------------------ Frobenius bases

struct FrobData {
    std::vector<Poly> Q;  // Q_j(theta)
    struct Group {
        Acb lambda;
        std::vector<long> offsets;
        std::vector<int> mult;
        int dim = 0;  // sum of multiplicities = log vector length
    };
    std::vector<Group> groups;
    Acb sigma, point;
    bool inf = false;
    int r = 0;
};

FrobData eval_frob(const LocalBasis& lb, slong prec) {
    FrobData F;
    F.Q.resize(lb.Q.size());
    for (size_t j = 0; j < lb.Q.size(); ++j) eval_poly(F.Q[j].v, lb.Q[j], prec);
    if (F.Q.empty() || acb_poly_length(F.Q[0].v) == 0)
        throw UnsupportedDomainError("holonomic: empty indicial polynomial");
    F.r = (int)acb_poly_degree(F.Q[0].v);
    for (size_t j = 1; j < F.Q.size(); ++j)
        if (acb_poly_degree(F.Q[j].v) > F.r)
            throw UnsupportedDomainError("holonomic: the point is an irregular singular point (Fuchs' criterion fails)");
    for (const auto& g : lb.groups) {
        FrobData::Group G;
        eval_source(G.lambda.v, g.leader, prec);
        G.offsets = g.offsets;
        G.mult = g.mult;
        for (int m : g.mult) G.dim += m;
        if (g.offsets.empty() || g.offsets[0] != 0 || g.offsets.size() != g.mult.size())
            throw UnsupportedDomainError("holonomic: malformed root group");
        F.groups.push_back(G);
    }
    int dim = 0;
    for (auto& G : F.groups) dim += G.dim;
    if (dim != F.r) throw UnsupportedDomainError("holonomic: the indicial roots do not match the order");
    F.inf = lb.at_infinity;
    eval_source(F.sigma.v, lb.sigma, prec);
    if (!F.inf) eval_source(F.point.v, lb.point, prec);
    return F;
}

// Coefficient vectors of the basis elements of a group up to n < N (extends u in place).
// u[e][n][l]: element e (in the order (root index i, k < mult_i)), log power l.
struct GroupSeries {
    std::vector<std::vector<std::vector<Acb>>> u;
    long N = 0;
};

void extend_group(GroupSeries& gs, const FrobData& F, const FrobData::Group& G, long N, slong prec) {
    const int K = G.dim;  // log vector length
    const int J = (int)F.Q.size() - 1;
    if (gs.u.empty()) gs.u.resize(K);
    Poly sh;
    Acb x, t;
    std::vector<Acb> v(K), q;
    for (long n = gs.N; n < N; ++n) {
        // which root (if any) sits at offset n
        int ridx = -1;
        for (size_t i = 0; i < G.offsets.size(); ++i)
            if (G.offsets[i] == n) ridx = (int)i;
        int mu = ridx >= 0 ? G.mult[ridx] : 0;
        // Taylor coefficients of Q_0 at lambda + n
        acb_add_si(x.v, G.lambda.v, n, prec);
        acb_poly_taylor_shift(sh.v, F.Q[0].v, x.v, prec);
        q.assign(K + mu + 1, Acb());
        for (int p = 0; p < K + mu + 1; ++p) acb_poly_get_coeff_acb(q[p].v, sh.v, p);
        for (int p = 0; p < mu; ++p) {
            if (!acb_contains_zero(q[p].v))
                throw UnsupportedDomainError("holonomic: the declared indicial root multiplicities are inconsistent");
            acb_zero(q[p].v);
        }
        if (acb_contains_zero(q[mu].v)) throw Retry();
        int e = 0;
        for (size_t i = 0; i < G.offsets.size(); ++i)
            for (int k = 0; k < G.mult[i]; ++k, ++e) {
                auto& ue = gs.u[e];
                // v = - sum_{j>=1} Q_j(lambda + n - j + S) u_{n-j}
                for (int l = 0; l < K; ++l) acb_zero(v[l].v);
                for (int j = 1; j <= J && j <= n; ++j) {
                    const auto& up = ue[n - j];
                    bool nz = false;
                    for (int l = 0; l < K; ++l) nz = nz || !acb_is_zero(up[l].v);
                    if (!nz || acb_poly_length(F.Q[j].v) == 0) continue;
                    acb_add_si(x.v, G.lambda.v, n - j, prec);
                    acb_poly_taylor_shift(sh.v, F.Q[j].v, x.v, prec);
                    for (int l = 0; l < K; ++l)
                        for (int p = 0; l + p < K; ++p) {
                            acb_poly_get_coeff_acb(t.v, sh.v, p);
                            acb_submul(v[l].v, t.v, up[l + p].v, prec);
                        }
                }
                std::vector<Acb> un(K);
                // (S^mu W u)_l = v_l: u_m for m >= mu from w_{m} = v_{m-mu}; u_l (l < mu) free
                for (int m = K - 1; m >= mu; --m) {
                    acb_set(t.v, v[m - mu].v);
                    for (int p = 1; m + p < K; ++p) acb_submul(t.v, q[mu + p].v, un[m + p].v, prec);
                    acb_div(un[m].v, t.v, q[mu].v, prec);
                }
                for (int l = 0; l < mu; ++l) {
                    if (ridx == (int)i && l == k) acb_one(un[l].v);
                    else acb_zero(un[l].v);
                }
                ue.push_back(un);
            }
    }
    gs.N = std::max(gs.N, N);
}

// Tail bound of a group's series beyond N for |t| <= Rw: returns false if not available.
// ||u_n|| <= C alpha^n for n >= N, with beta_j = [sum_m |g_{j,m}| (N + |lambda| + j + 1)^m] /
// [|lc Q_0| prod_i (N - c_i - 1)] (c_i = |lambda - rho_i| over all indicial roots rho_i; decreasing in n)
// and sum_j beta_j alpha^(-j) <= 1.
struct TailBound {
    Arb alpha;  // geometric rate
    Arb C;
};

bool group_tail(TailBound& out, const GroupSeries& gs, const FrobData& F, const FrobData::Group& G, slong prec) {
    const long N = gs.N;
    const int J = (int)F.Q.size() - 1;
    for (long off : G.offsets)
        if (N <= off) return false;
    Arb lam, den, tmp, tmp2, Nb;
    acb_abs(lam.v, G.lambda.v, prec);
    ubound(lam.v, lam.v);
    acb_abs(den.v, acb_poly_get_coeff_ptr(F.Q[0].v, F.r), prec);
    lbound(den.v, den.v);
    arb_set_si(Nb.v, N);
    Acb d;
    for (const auto& H : F.groups)
        for (size_t i = 0; i < H.offsets.size(); ++i) {
            acb_add_si(d.v, H.lambda.v, H.offsets[i], prec);
            acb_sub(d.v, G.lambda.v, d.v, prec);
            abs_ubound(tmp.v, d.v);
            arb_sub(tmp2.v, Nb.v, tmp.v, prec);
            arb_sub_ui(tmp2.v, tmp2.v, 1, prec);
            lbound(tmp2.v, tmp2.v);
            if (!arb_is_positive(tmp2.v)) return false;
            arb_pow_ui(tmp2.v, tmp2.v, H.mult[i], prec);
            arb_mul(den.v, den.v, tmp2.v, prec);
            lbound(den.v, den.v);
        }
    if (!arb_is_positive(den.v)) return false;
    std::vector<Arb> beta(J + 1);
    std::vector<double> bd(J + 1, 0.0);
    bool any = false;
    for (int j = 1; j <= J; ++j) {
        Arb num, base, pw;
        arb_add_si(base.v, lam.v, N + j + 1, prec);
        arb_one(pw.v);
        for (slong m = 0; m < acb_poly_length(F.Q[j].v); ++m) {
            abs_ubound(tmp.v, acb_poly_get_coeff_ptr(F.Q[j].v, m));
            arb_addmul(num.v, tmp.v, pw.v, prec);
            arb_mul(pw.v, pw.v, base.v, prec);
        }
        arb_div(beta[j].v, num.v, den.v, prec);
        ubound(beta[j].v, beta[j].v);
        bd[j] = to_d(beta[j].v);
        any = any || bd[j] > 0;
    }
    if (!any) {  // the series terminates: no tail
        arb_zero(out.alpha.v);
        arb_zero(out.C.v);
        return true;
    }
    // alpha: sum_j beta_j alpha^-j = 1, by bisection in doubles, then a certified check
    auto f = [&](double a) {
        double s = 0;
        for (int j = 1; j <= J; ++j) s += bd[j] * std::pow(a, -j);
        return s;
    };
    double lo = 0, hi = 1;
    while (f(hi) > 1) hi *= 2;
    for (int it = 0; it < 100; ++it) {
        double mid = 0.5 * (lo + hi);
        if (f(mid) > 1) lo = mid;
        else hi = mid;
    }
    double a = hi * (1 + 1e-12);
    for (int attempt = 0; attempt < 60; ++attempt, a *= 1.0001) {
        Arb s, al, p;
        arb_set_d(al.v, a);
        for (int j = 1; j <= J; ++j) {
            arb_pow_ui(p.v, al.v, j, prec);
            arb_div(p.v, beta[j].v, p.v, prec);
            arb_add(s.v, s.v, p.v, prec);
        }
        if (arb_le(s.v, Arb(1.0).v)) {
            arb_set(out.alpha.v, al.v);
            break;
        }
        if (attempt == 59) return false;
    }
    // C = max_{N-J <= m < N} ||u_m|| alpha^(-m)
    arb_zero(out.C.v);
    for (const auto& ue : gs.u)
        for (long m = std::max<long>(0, N - J); m < N; ++m) {
            Arb nrm;
            for (const auto& c : ue[m]) {
                abs_ubound(tmp.v, c.v);
                arb_max(nrm.v, nrm.v, tmp.v, prec);
            }
            arb_pow_ui(tmp.v, out.alpha.v, m, prec);
            arb_div(nrm.v, nrm.v, tmp.v, prec);
            arb_max(out.C.v, out.C.v, nrm.v, prec);
        }
    ubound(out.C.v, out.C.v);
    return true;
}

// The jets (with respect to z) at z_e of all Frobenius basis elements: an r x r matrix (columns = elements).
Mat frobenius_matrix(const FrobData& F, const acb_t ze, slong prec, long& terms_out) {
    const int r = F.r;
    Acb te;
    if (F.inf) {
        if (acb_contains_zero(ze)) throw UnsupportedDomainError("holonomic: evaluation point 0 for the basis at infinity");
        acb_div(te.v, F.sigma.v, ze, prec);
    } else {
        acb_sub(te.v, ze, F.point.v, prec);
        acb_mul(te.v, te.v, F.sigma.v, prec);
    }
    if (acb_contains_zero(te.v)) throw UnsupportedDomainError("holonomic: the evaluation point is the singular point");
    Arb tabs, tmp, tmp2;
    abs_ubound(tabs.v, te.v);
    // local log and the map from z to t
    Poly lin, L, eps;
    acb_poly_set_coeff_acb(lin.v, 0, te.v);
    acb_poly_set_coeff_si(lin.v, 1, 1);
    acb_poly_log_series(L.v, lin.v, r, prec);
    if (F.inf) {  // eps(d) = sigma/(z_e + d) - sigma/z_e = sigma sum_{m>=1} (-1)^m d^m / z_e^(m+1)
        Acb zi, pw, c;
        acb_inv(zi.v, ze, prec);
        acb_mul(pw.v, zi.v, zi.v, prec);
        for (int m = 1; m < r; ++m) {
            acb_mul(c.v, pw.v, F.sigma.v, prec);
            if (m % 2) acb_neg(c.v, c.v);
            acb_poly_set_coeff_acb(eps.v, m, c.v);
            acb_mul(pw.v, pw.v, zi.v, prec);
        }
    }
    Mat Phi(r, r);
    int col = 0;
    Poly fe, tl, acc, Lp, term, y, yz;
    for (const auto& G : F.groups) {
        GroupSeries gs;
        TailBound tb;
        long N = 8;
        for (long off : G.offsets) N = std::max(N, off + 2);
        Arb Rw, delta, bound;
        for (;;) {
            extend_group(gs, F, G, N, prec);
            if (group_tail(tb, gs, F, G, prec)) {
                if (arb_is_zero(tb.alpha.v)) {
                    arb_zero(bound.v);
                    arb_set(delta.v, tabs.v);
                    break;
                }
                // need alpha |t_e| < 1
                arb_mul(tmp.v, tb.alpha.v, tabs.v, prec);
                if (arb_lt(tmp.v, Arb(0.98).v)) {
                    // Cauchy radius for the derivatives: a quarter of the gap to 1/alpha, at most max(|t|, 1/8)/2
                    // (a large gap, e.g. an entire function, must not inflate the circle and the bound)
                    arb_inv(delta.v, tb.alpha.v, prec);
                    arb_sub(delta.v, delta.v, tabs.v, prec);
                    arb_mul_2exp_si(delta.v, delta.v, -2);
                    {
                        Arb cap;
                        arb_set_d(cap.v, std::max(to_d(tabs.v), 0.125) * 0.5);
                        arb_min(delta.v, delta.v, cap.v, prec);
                    }
                    lbound(delta.v, delta.v);
                    arb_add(Rw.v, tabs.v, delta.v, prec);
                    arb_mul(tmp.v, tb.alpha.v, Rw.v, prec);  // q = alpha Rw < 1
                    ubound(tmp.v, tmp.v);
                    arb_pow_ui(bound.v, tmp.v, gs.N, prec);
                    arb_mul(bound.v, bound.v, tb.C.v, prec);
                    arb_sub_ui(tmp2.v, tmp.v, 1, prec);
                    arb_neg(tmp2.v, tmp2.v);
                    lbound(tmp2.v, tmp2.v);
                    arb_div(bound.v, bound.v, tmp2.v, prec);
                    // derivative of order r-1 via Cauchy: bound / delta^(r-1); goal 2^-prec relative to C-ish
                    arb_pow_ui(tmp.v, delta.v, std::max(r - 1, 0), prec);
                    arb_div(tmp.v, bound.v, tmp.v, prec);
                    Arb goal;
                    arb_one(goal.v);
                    arb_mul_2exp_si(goal.v, goal.v, -prec);
                    if (arb_le(tmp.v, goal.v)) break;
                } else if (gs.N > 64 + 8 * prec) {
                    throw UnsupportedDomainError(
                        "holonomic: the evaluation point is outside the certified disk of the local Frobenius basis");
                }
            }
            if (gs.N > 200000) throw NumericalPrecisionError("holonomic: Frobenius series needs too many terms");
            check_deadline();
            N = gs.N + std::max<long>(16, gs.N / 3);
        }
        terms_out = std::max(terms_out, gs.N);
        const int K = G.dim;
        // t^lambda series
        Poly tl0;
        acb_poly_scalar_mul(tl0.v, L.v, G.lambda.v, prec);
        acb_poly_exp_series(tl.v, tl0.v, r, prec);
        for (int e = 0; e < K; ++e, ++col) {
            acb_poly_zero(acc.v);
            Acb fact;
            acb_one(fact.v);
            acb_poly_one(Lp.v);  // L^l / l!
            for (int l = 0; l < K; ++l) {
                // phi_l(t_e + eps) truncated at length r, with the tail error
                Poly ph, dph;
                acb_poly_fit_length(ph.v, gs.N);
                for (long n = 0; n < gs.N; ++n) acb_poly_set_coeff_acb(ph.v, n, gs.u[e][n][l].v);
                acb_poly_zero(fe.v);
                acb_poly_set(dph.v, ph.v);
                Acb val;
                Arb fac, err;
                arb_one(fac.v);
                for (int i = 0; i < r; ++i) {
                    acb_poly_evaluate(val.v, dph.v, te.v, prec);
                    acb_div_arb(val.v, val.v, fac.v, prec);
                    arb_pow_ui(tmp.v, delta.v, i, prec);
                    arb_div(err.v, bound.v, tmp.v, prec);
                    ubound(err.v, err.v);
                    arb_add_error(acb_realref(val.v), err.v);
                    arb_add_error(acb_imagref(val.v), err.v);
                    acb_poly_set_coeff_acb(fe.v, i, val.v);
                    acb_poly_derivative(dph.v, dph.v, prec);
                    arb_mul_ui(fac.v, fac.v, i + 1, prec);
                }
                acb_poly_mullow(term.v, fe.v, Lp.v, r, prec);
                acb_poly_add(acc.v, acc.v, term.v, prec);
                acb_poly_mullow(Lp.v, Lp.v, L.v, r, prec);
                Acb inv_l;
                acb_set_si(inv_l.v, l + 1);
                acb_inv(inv_l.v, inv_l.v, prec);
                acb_poly_scalar_mul(Lp.v, Lp.v, inv_l.v, prec);
            }
            acb_poly_mullow(y.v, tl.v, acc.v, r, prec);
            if (F.inf) {
                acb_poly_compose_series(yz.v, y.v, eps.v, r, prec);
            } else {
                acb_poly_set(yz.v, y.v);
                Acb pw;
                acb_one(pw.v);
                for (int i = 0; i < r; ++i) {
                    Acb c;
                    acb_poly_get_coeff_acb(c.v, yz.v, i);
                    acb_mul(c.v, c.v, pw.v, prec);
                    acb_poly_set_coeff_acb(yz.v, i, c.v);
                    acb_mul(pw.v, pw.v, F.sigma.v, prec);
                }
            }
            Acb fact2;
            acb_one(fact2.v);
            for (int i = 0; i < r; ++i) {
                acb_ptr ent = acb_mat_entry(Phi.v, i, col);
                acb_poly_get_coeff_acb(ent, yz.v, i);
                acb_mul(ent, ent, fact2.v, prec);
                acb_mul_ui(fact2.v, fact2.v, i + 1, prec);
            }
        }
    }
    return Phi;
}

// ------------------------------------------------------------------ helpers for the drivers

slong want_bits(long digits) {
    if (digits < 1 || digits > 100000) throw UnsupportedDomainError("holonomic: digits must be between 1 and 100000");
    return (slong)std::ceil(digits * LOG2_10) + 8;
}

std::string display(const acb_t z, long digits) {
    char* re = arb_get_str(acb_realref(z), digits, 0);
    char* im = arb_get_str(acb_imagref(z), digits, 0);
    std::string s = std::string(re) + " + " + std::string(im) + "*I";
    flint_free(re);
    flint_free(im);
    return s;
}

// accuracy of a matrix: relative per entry, or absolute below 2^(-1.5 want) of the column maximum
bool mat_accurate(const Mat& X, slong want) {
    for (slong j = 0; j < X.cols(); ++j) {
        double colmax = -1e300;
        for (slong i = 0; i < X.rows(); ++i) colmax = std::max(colmax, log2_abs(acb_mat_entry(X.v, i, j)));
        for (slong i = 0; i < X.rows(); ++i) {
            const acb_srcptr e = acb_mat_entry(X.v, i, j);
            if (!acb_is_finite(e)) return false;
            mag_t rr, ri;
            mag_init(rr);
            mag_init(ri);
            mag_set(rr, arb_radref(acb_realref(e)));
            mag_set(ri, arb_radref(acb_imagref(e)));
            mag_max(rr, rr, ri);
            double lr = mag_is_zero(rr) ? -1e300 : mag_get_d_log2_approx(rr);
            mag_clear(rr);
            mag_clear(ri);
            // midpoint magnitude
            Acb m;
            acb_get_mid(m.v, e);
            double lm = log2_abs(m.v);
            double ref = std::max(lm, colmax - 0.5 * want);
            if (lr > ref - want) return false;
        }
    }
    return true;
}

BallMatrix to_ballmatrix(const Mat& X, long digits, slong prec) {
    BallMatrix B;
    B.rows = X.rows();
    B.cols = X.cols();
    B.prec = prec;
    for (slong i = 0; i < X.rows(); ++i)
        for (slong j = 0; j < X.cols(); ++j) {
            B.dump.push_back(ball_dump(acb_mat_entry(X.v, i, j)));
            B.display.push_back(display(acb_mat_entry(X.v, i, j), digits));
        }
    return B;
}

}  // namespace

// ------------------------------------------------------------------ public functions

Source exact_source(long num, long den) {
    return [num, den](acb_t out, slong prec) {
        acb_set_si(out, num);
        if (den != 1) acb_div_si(out, out, den, prec);
    };
}

Source ball_source(const std::string& dump) {
    return [dump](acb_t out, slong) { ball_load(out, dump); };
}

static std::string part_dump(const arb_t x) {
    fmpz_t m, e;
    fmpz_init(m);
    fmpz_init(e);
    std::ostringstream os;
    if (!arb_is_finite(x)) throw NumericalPrecisionError("holonomic: a non-finite ball");
    arf_get_fmpz_2exp(m, e, arb_midref(x));
    char* s1 = fmpz_get_str(nullptr, 10, m);
    char* s2 = fmpz_get_str(nullptr, 10, e);
    os << s1 << " " << s2 << " ";
    flint_free(s1);
    flint_free(s2);
    arf_t r;
    arf_init(r);
    arf_set_mag(r, arb_radref(x));
    arf_get_fmpz_2exp(m, e, r);
    s1 = fmpz_get_str(nullptr, 10, m);
    s2 = fmpz_get_str(nullptr, 10, e);
    os << s1 << " " << s2;
    flint_free(s1);
    flint_free(s2);
    arf_clear(r);
    fmpz_clear(m);
    fmpz_clear(e);
    return os.str();
}

std::string ball_dump(const acb_t z) { return part_dump(acb_realref(z)) + " | " + part_dump(acb_imagref(z)); }

static void part_load(arb_t x, std::istringstream& is) {
    std::string a, b, c, d;
    if (!(is >> a >> b >> c >> d)) throw UnsupportedDomainError("holonomic: malformed ball dump");
    fmpz_t m, e;
    fmpz_init(m);
    fmpz_init(e);
    arf_t t;
    arf_init(t);
    if (fmpz_set_str(m, a.c_str(), 10) || fmpz_set_str(e, b.c_str(), 10))
        throw UnsupportedDomainError("holonomic: malformed ball dump");
    arf_set_fmpz_2exp(arb_midref(x), m, e);
    if (fmpz_set_str(m, c.c_str(), 10) || fmpz_set_str(e, d.c_str(), 10))
        throw UnsupportedDomainError("holonomic: malformed ball dump");
    if (fmpz_sgn(m) >= 0 && fmpz_bits(m) <= MAG_BITS && fmpz_fits_si(e)) {
        mag_set_ui_2exp_si(arb_radref(x), fmpz_get_ui(m), fmpz_get_si(e));  // exact (a dumped radius)
    } else {
        arf_set_fmpz_2exp(t, m, e);
        arf_get_mag(arb_radref(x), t);
    }
    arf_clear(t);
    fmpz_clear(m);
    fmpz_clear(e);
}

void ball_load(acb_t z, const std::string& s) {
    std::string t = s;
    auto bar = t.find('|');
    if (bar == std::string::npos) throw UnsupportedDomainError("holonomic: malformed ball dump");
    std::istringstream re(t.substr(0, bar)), im(t.substr(bar + 1));
    part_load(acb_realref(z), re);
    part_load(acb_imagref(z), im);
}

int LocalBasis::dimension() const {
    int d = 0;
    for (const auto& g : groups)
        for (int m : g.mult) d += m;
    return d;
}

BallMatrix connect(const Ode& ode, const std::vector<Source>& path, const LocalBasis* src, const LocalBasis* dst,
                   const std::vector<std::vector<Source>>* right, const ConnectOptions& opt) {
    const int r = ode.order();
    if (r < 1) throw UnsupportedDomainError("holonomic: the ODE must have order >= 1");
    if (path.empty()) throw UnsupportedDomainError("holonomic: empty path");
    if (src && src->dimension() != r) throw UnsupportedDomainError("holonomic: source basis has the wrong dimension");
    if (dst && dst->dimension() != r) throw UnsupportedDomainError("holonomic: target basis has the wrong dimension");
    if (right && (right->size() != (size_t)r || right->empty()))
        throw UnsupportedDomainError("holonomic: initial data must have r rows");
    const slong want = want_bits(opt.digits);
    slong prec = want + 40;
    for (int attempt = 0; attempt < 14 && prec <= opt.max_prec; ++attempt, prec = prec * 3 / 2 + 32) {
        try {
            std::vector<Poly> P(r + 1);
            for (int k = 0; k <= r; ++k) eval_poly(P[k].v, ode.p[k], prec);
            if (acb_poly_length(P[r].v) == 0) throw UnsupportedDomainError("holonomic: leading coefficient is zero");
            SingSet S = singular_set(P[r].v, prec);
            std::vector<Acb> pts(path.size());
            for (size_t i = 0; i < path.size(); ++i) eval_source(pts[i].v, path[i], prec);
            slong cols = right ? (slong)(*right)[0].size() : r;
            Mat X(r, cols);
            if (right) {
                for (int i = 0; i < r; ++i) {
                    if ((slong)(*right)[i].size() != cols) throw UnsupportedDomainError("holonomic: ragged initial data");
                    for (slong j = 0; j < cols; ++j) eval_source(acb_mat_entry(X.v, i, j), (*right)[i][j], prec);
                }
            } else {
                acb_mat_one(X.v);
            }
            long terms = 0, steps = 0;
            if (src) {
                FrobData F = eval_frob(*src, prec);
                if (F.r != r) throw UnsupportedDomainError("holonomic: source basis does not match the ODE order");
                Mat Phi = frobenius_matrix(F, pts[0].v, prec, terms);
                Mat Y(r, cols);
                acb_mat_mul(Y.v, Phi.v, X.v, prec);
                acb_mat_set(X.v, Y.v);
            }
            // walk the polygon
            Acb cur, next, dir;
            acb_set(cur.v, pts[0].v);
            Arb rho, rem, frac;
            for (size_t seg = 1; seg < pts.size(); ++seg) {
                const acb_srcptr tgt = pts[seg].v;
                double safety = opt.safety;
                // a segment that certainly meets a singular disk is refused (the steps would never get past it)
                for (size_t i = 0; i < S.centre.size(); ++i) {
                    Acb d, w, p;
                    Arb num, den, t, dist;
                    acb_sub(d.v, tgt, pts[seg - 1].v, prec);
                    acb_sub(w.v, S.centre[i].v, pts[seg - 1].v, prec);
                    acb_conj(p.v, d.v);
                    acb_mul(p.v, w.v, p.v, prec);
                    acb_abs(den.v, d.v, prec);
                    arb_sqr(den.v, den.v, prec);
                    if (!arb_is_positive(den.v)) continue;
                    arb_div(t.v, acb_realref(p.v), den.v, prec);
                    if (arb_is_negative(t.v)) arb_zero(t.v);
                    else if (arb_gt(t.v, Arb(1.0).v)) arb_one(t.v);
                    acb_mul_arb(p.v, d.v, t.v, prec);
                    acb_add(p.v, p.v, pts[seg - 1].v, prec);
                    acb_sub(p.v, S.centre[i].v, p.v, prec);
                    acb_abs(dist.v, p.v, prec);
                    arb_sub(dist.v, dist.v, S.radius[i].v, prec);
                    if (!arb_is_positive(dist.v))
                        throw UnsupportedDomainError("holonomic: the path passes through (or within the enclosure "
                                                     "of) a singular point");
                }
                for (;;) {
                    acb_sub(dir.v, tgt, cur.v, prec);
                    if (acb_is_zero(dir.v)) break;
                    sing_distance(rho.v, S, cur.v, prec);
                    if (arb_is_finite(rho.v) && !arb_is_positive(rho.v))
                        throw UnsupportedDomainError("holonomic: the path passes through (or too close to) a singular point");
                    acb_abs(rem.v, dir.v, prec);
                    double remd = to_d(rem.v);
                    double rhod = arb_is_finite(rho.v) ? to_d(rho.v) : std::numeric_limits<double>::infinity();
                    double stepd = std::min(remd, safety * rhod);
                    bool last = stepd >= remd;
                    if (last) {
                        acb_set(next.v, tgt);
                    } else {
                        arb_set_d(frac.v, stepd / remd);
                        acb_mul_arb(next.v, dir.v, frac.v, prec);
                        acb_add(next.v, next.v, cur.v, prec);
                        acb_get_mid(next.v, next.v);
                    }
                    check_deadline();
                    StepStatus st = ordinary_step(X, P, S, cur.v, next.v, prec, terms);
                    if (st == StepStatus::TooLong) {
                        safety *= 0.5;
                        if (safety < 1e-12) throw NumericalPrecisionError("holonomic: step size underflow");
                        continue;
                    }
                    ++steps;
                    if (steps > 1000000) throw NumericalPrecisionError("holonomic: too many Taylor steps");
                    acb_set(cur.v, next.v);
                    safety = std::min(opt.safety, safety * 2);
                    if (last) break;
                }
            }
            if (dst) {
                FrobData F = eval_frob(*dst, prec);
                if (F.r != r) throw UnsupportedDomainError("holonomic: target basis does not match the ODE order");
                Mat Phi = frobenius_matrix(F, pts.back().v, prec, terms);
                Mat Y(r, cols);
                if (!acb_mat_solve(Y.v, Phi.v, X.v, prec)) throw Retry();
                acb_mat_set(X.v, Y.v);
            }
            if (!mat_accurate(X, want)) continue;
            BallMatrix B = to_ballmatrix(X, opt.digits, prec);
            B.steps = steps;
            B.terms = terms;
            return B;
        } catch (const Retry&) {
            continue;
        }
    }
    throw NumericalPrecisionError("holonomic: could not reach " + std::to_string(opt.digits) +
                                  " digits along the path (raise max_prec or refine the path)");
}

std::vector<std::vector<std::vector<std::string>>> frobenius_coefficients(const LocalBasis& basis, long nterms,
                                                                          long digits) {
    const slong want = want_bits(digits);
    for (slong prec = want + 40; prec < (1 << 18); prec *= 2) {
        try {
            FrobData F = eval_frob(basis, prec);
            std::vector<std::vector<std::vector<std::string>>> out;
            bool ok = true;
            for (const auto& G : F.groups) {
                GroupSeries gs;
                extend_group(gs, F, G, nterms, prec);
                for (const auto& ue : gs.u) {
                    std::vector<std::vector<std::string>> el;
                    for (const auto& un : ue) {
                        std::vector<std::string> row;
                        for (const auto& c : un) {
                            if (!acb_is_zero(c.v) && acb_rel_accuracy_bits(c.v) < want) ok = false;
                            row.push_back(ball_dump(c.v));
                        }
                        el.push_back(row);
                    }
                    out.push_back(el);
                }
            }
            if (ok) return out;
        } catch (const Retry&) {
        }
    }
    throw NumericalPrecisionError("holonomic: Frobenius coefficients not accurate");
}

std::vector<double> frobenius_remainder(const LocalBasis& basis, long N, double tau, double logbound, long digits) {
    if (N < 0 || !(tau > 0) || !(logbound >= 0)) throw UnsupportedDomainError("holonomic: bad remainder request");
    const slong prec = want_bits(std::min<long>(digits, 60)) + 64;
    for (slong wp = prec; wp < (1 << 16); wp *= 2) {
        try {
            FrobData F = eval_frob(basis, wp);
            std::vector<double> out;
            Arb t, L, tmp, tmp2;
            arb_set_d(t.v, tau);
            ubound(t.v, t.v);
            arb_set_d(L.v, logbound);
            ubound(L.v, L.v);
            for (const auto& G : F.groups) {
                GroupSeries gs;
                TailBound tb;
                long N2 = std::max<long>(N, 8);
                for (long off : G.offsets) N2 = std::max(N2, off + 1);
                for (;;) {
                    extend_group(gs, F, G, N2, wp);
                    if (group_tail(tb, gs, F, G, wp)) {
                        arb_mul(tmp.v, tb.alpha.v, t.v, wp);
                        if (arb_is_zero(tb.alpha.v) || arb_lt(tmp.v, Arb(0.999).v)) break;
                    }
                    if (N2 > 100000) throw UnsupportedDomainError("holonomic: |t| is outside the certified disk");
                    N2 = N2 * 3 / 2 + 8;
                }
                // sum_l L^l / l!
                Arb Ls, term;
                arb_one(term.v);
                for (int l = 0; l < G.dim; ++l) {
                    arb_add(Ls.v, Ls.v, term.v, wp);
                    arb_mul(term.v, term.v, L.v, wp);
                    arb_div_ui(term.v, term.v, l + 1, wp);
                }
                Arb tail;
                if (!arb_is_zero(tb.alpha.v)) {
                    arb_mul(tmp.v, tb.alpha.v, t.v, wp);
                    ubound(tmp.v, tmp.v);
                    arb_pow_ui(tail.v, tmp.v, gs.N, wp);
                    arb_mul(tail.v, tail.v, tb.C.v, wp);
                    arb_sub_ui(tmp2.v, tmp.v, 1, wp);
                    arb_neg(tmp2.v, tmp2.v);
                    lbound(tmp2.v, tmp2.v);
                    arb_div(tail.v, tail.v, tmp2.v, wp);
                    arb_mul(tail.v, tail.v, Ls.v, wp);
                }
                for (const auto& ue : gs.u) {
                    Arb S;
                    arb_set(S.v, tail.v);
                    for (long n = N; n < gs.N; ++n) {
                        Arb tn, lf;
                        arb_pow_ui(tn.v, t.v, n, wp);
                        arb_one(lf.v);
                        for (int l = 0; l < G.dim; ++l) {
                            abs_ubound(tmp.v, ue[n][l].v);
                            arb_mul(tmp.v, tmp.v, tn.v, wp);
                            arb_mul(tmp.v, tmp.v, lf.v, wp);
                            arb_add(S.v, S.v, tmp.v, wp);
                            arb_mul(lf.v, lf.v, L.v, wp);
                            arb_div_ui(lf.v, lf.v, l + 1, wp);
                        }
                    }
                    ubound(S.v, S.v);
                    if (!arb_is_finite(S.v)) throw Retry();
                    out.push_back(arf_get_d(arb_midref(S.v), ARF_RND_UP));
                }
            }
            return out;
        } catch (const Retry&) {
        }
    }
    throw NumericalPrecisionError("holonomic: remainder bound not available");
}

double frobenius_radius(const LocalBasis& basis) {
    slong prec = 128;
    for (int attempt = 0; attempt < 4; ++attempt, prec *= 2) {
        try {
            FrobData F = eval_frob(basis, prec);
            Acb lc;
            acb_set(lc.v, acb_poly_get_coeff_ptr(F.Q[0].v, F.r));
            std::vector<double> b(F.Q.size(), 0.0);
            bool any = false;
            for (size_t j = 1; j < F.Q.size(); ++j) {
                Acb c, q;
                acb_poly_get_coeff_acb(c.v, F.Q[j].v, F.r);
                acb_div(q.v, c.v, lc.v, prec);
                Arb a;
                acb_abs(a.v, q.v, prec);
                b[j] = to_d(a.v);
                any = any || b[j] > 0;
            }
            if (!any) return std::numeric_limits<double>::infinity();
            auto f = [&](double x) {
                double s = 0;
                for (size_t j = 1; j < b.size(); ++j) s += b[j] * std::pow(x, (double)j);
                return s;
            };
            double lo = 0, hi = 1;
            while (f(hi) < 1) hi *= 2;
            for (int it = 0; it < 200; ++it) {
                double mid = 0.5 * (lo + hi);
                if (f(mid) < 1) lo = mid;
                else hi = mid;
            }
            return lo;
        } catch (const Retry&) {
        }
    }
    throw NumericalPrecisionError("holonomic: cannot evaluate the operator");
}

std::vector<std::pair<std::string, double>> singular_disks(const Ode& ode, long digits) {
    const slong want = want_bits(digits);
    for (slong prec = want + 40; prec < (1 << 18); prec *= 2) {
        try {
            Poly p;
            eval_poly(p.v, ode.p.back(), prec);
            SingSet S = singular_set(p.v, prec);
            std::vector<std::pair<std::string, double>> out;
            for (size_t i = 0; i < S.centre.size(); ++i)
                out.emplace_back(ball_dump(S.centre[i].v), arf_get_d(arb_midref(S.radius[i].v), ARF_RND_UP));
            return out;
        } catch (const Retry&) {
        }
    }
    throw NumericalPrecisionError("holonomic: cannot isolate the singular points");
}

std::vector<std::string> arb_hyp_jet(const std::string& kind, const std::vector<Source>& params, long p,
                                     const Source& z, long order, long digits, bool regularized, int flags) {
    const slong want = want_bits(digits);
    for (slong prec = want + 32; prec < 16 * want + 4096; prec *= 2) {
        try {
            std::vector<Acb> par(params.size());
            for (size_t i = 0; i < params.size(); ++i) eval_source(par[i].v, params[i], prec);
            Acb zz;
            eval_source(zz.v, z, prec);
            std::vector<Acb> out(order);
            bool ok = true;
            for (long k = 0; k < order; ++k) {
                Acb v, fac, t;
                acb_one(fac.v);
                std::vector<Acb> sh(par.size());
                for (size_t i = 0; i < par.size(); ++i) acb_add_si(sh[i].v, par[i].v, k, prec);
                if (kind == "2f1") {
                    if (par.size() != 3) throw UnsupportedDomainError("holonomic: 2f1 needs 3 parameters");
                    acb_hypgeom_2f1(v.v, sh[0].v, sh[1].v, sh[2].v, zz.v,
                                    (regularized ? ACB_HYPGEOM_2F1_REGULARIZED : 0) | (flags & ~1), prec);
                    acb_rising_ui(t.v, par[0].v, k, prec);
                    acb_mul(fac.v, fac.v, t.v, prec);
                    acb_rising_ui(t.v, par[1].v, k, prec);
                    acb_mul(fac.v, fac.v, t.v, prec);
                    if (!regularized) {
                        acb_rising_ui(t.v, par[2].v, k, prec);
                        acb_div(fac.v, fac.v, t.v, prec);
                    }
                } else if (kind == "pfq") {
                    long q = (long)par.size() - p;
                    acb_ptr a = _acb_vec_init(p), b = _acb_vec_init(q);
                    for (long i = 0; i < p; ++i) acb_set(a + i, sh[i].v);
                    for (long i = 0; i < q; ++i) acb_set(b + i, sh[p + i].v);
                    acb_hypgeom_pfq(v.v, a, p, b, q, zz.v, regularized, prec);
                    _acb_vec_clear(a, p);
                    _acb_vec_clear(b, q);
                    for (long i = 0; i < p; ++i) {
                        acb_rising_ui(t.v, par[i].v, k, prec);
                        acb_mul(fac.v, fac.v, t.v, prec);
                    }
                    if (!regularized)
                        for (long i = 0; i < q; ++i) {
                            acb_rising_ui(t.v, par[p + i].v, k, prec);
                            acb_div(fac.v, fac.v, t.v, prec);
                        }
                } else if (kind == "1f1") {
                    acb_hypgeom_m(v.v, sh[0].v, sh[1].v, zz.v, regularized, prec);
                    acb_rising_ui(t.v, par[0].v, k, prec);
                    acb_mul(fac.v, fac.v, t.v, prec);
                    if (!regularized) {
                        acb_rising_ui(t.v, par[1].v, k, prec);
                        acb_div(fac.v, fac.v, t.v, prec);
                    }
                } else if (kind == "u") {
                    acb_hypgeom_u(v.v, sh[0].v, sh[1].v, zz.v, prec);
                    acb_rising_ui(t.v, par[0].v, k, prec);
                    acb_mul(fac.v, fac.v, t.v, prec);
                    if (k % 2) acb_neg(fac.v, fac.v);
                } else if (kind == "0f1") {
                    acb_hypgeom_0f1(v.v, sh[0].v, zz.v, regularized, prec);
                    if (!regularized) {
                        acb_rising_ui(t.v, par[0].v, k, prec);
                        acb_inv(fac.v, t.v, prec);
                    }
                } else {
                    throw UnsupportedDomainError("holonomic: unknown function kind '" + kind + "'");
                }
                acb_mul(out[k].v, v.v, fac.v, prec);
                ok = ok && acb_is_finite(out[k].v) &&
                     (acb_rel_accuracy_bits(out[k].v) >= want ||
                      (acb_contains_zero(out[k].v) && log2_abs(out[k].v) < -(double)want));
            }
            if (!ok) continue;
            std::vector<std::string> res;
            for (auto& v : out) res.push_back(ball_dump(v.v));
            return res;
        } catch (const Retry&) {
        }
    }
    throw NumericalPrecisionError("holonomic: Arb could not evaluate " + kind + " to " + std::to_string(digits) +
                                  " digits");
}

std::vector<std::string> eval_2f1_terms(const std::vector<std::vector<Source>>& terms, long digits) {
    const slong want = want_bits(digits);
    for (slong prec = want + 32; prec < (1 << 18); prec *= 2) {
        try {
            Acb total;
            std::vector<Acb> vals(terms.size());
            for (size_t i = 0; i < terms.size(); ++i) {
                if (terms[i].size() != 5) throw UnsupportedDomainError("holonomic: a term is (coef, a, b, c, w)");
                Acb co, a, b, c, w, f;
                eval_source(co.v, terms[i][0], prec);
                eval_source(a.v, terms[i][1], prec);
                eval_source(b.v, terms[i][2], prec);
                eval_source(c.v, terms[i][3], prec);
                eval_source(w.v, terms[i][4], prec);
                Arb wa;
                acb_abs(wa.v, w.v, prec);
                if (!arb_lt(wa.v, Arb(1.0).v)) throw UnsupportedDomainError("holonomic: a transformed argument has |w| >= 1");
                acb_hypgeom_2f1_direct(f.v, a.v, b.v, c.v, w.v, 0, prec);
                acb_mul(vals[i].v, co.v, f.v, prec);
                acb_add(total.v, total.v, vals[i].v, prec);
            }
            if (!acb_is_finite(total.v) || acb_rel_accuracy_bits(total.v) < want) continue;
            std::vector<std::string> res{ball_dump(total.v)};
            for (auto& v : vals) res.push_back(ball_dump(v.v));
            return res;
        } catch (const Retry&) {
        }
    }
    throw NumericalPrecisionError("holonomic: transformed 2F1 terms not accurate (cancellation?)");
}

BallMatrix matrix_op(const std::string& op, long n1, long m1, const std::vector<std::string>& a, long n2, long m2,
                     const std::vector<std::string>& b, long digits) {
    const slong prec = want_bits(digits) + 64;
    if ((long)a.size() != n1 * m1) throw UnsupportedDomainError("holonomic: matrix size mismatch");
    Mat A(n1, m1);
    for (long i = 0; i < n1 * m1; ++i) ball_load(acb_mat_entry(A.v, i / m1, i % m1), a[i]);
    if (op == "inv") {
        if (n1 != m1) throw UnsupportedDomainError("holonomic: inverse of a non-square matrix");
        Mat R(n1, n1);
        if (!acb_mat_inv(R.v, A.v, prec)) throw NumericalPrecisionError("holonomic: matrix not certifiably invertible");
        return to_ballmatrix(R, digits, prec);
    }
    if ((long)b.size() != n2 * m2) throw UnsupportedDomainError("holonomic: matrix size mismatch");
    Mat B(n2, m2);
    for (long i = 0; i < n2 * m2; ++i) ball_load(acb_mat_entry(B.v, i / m2, i % m2), b[i]);
    if (op == "mul") {
        if (m1 != n2) throw UnsupportedDomainError("holonomic: matrix product size mismatch");
        Mat R(n1, m2);
        acb_mat_mul(R.v, A.v, B.v, prec);
        return to_ballmatrix(R, digits, prec);
    }
    if (op == "add" || op == "sub") {
        if (n1 != n2 || m1 != m2) throw UnsupportedDomainError("holonomic: matrix sum size mismatch");
        Mat R(n1, m1);
        if (op == "add") acb_mat_add(R.v, A.v, B.v, prec);
        else acb_mat_sub(R.v, A.v, B.v, prec);
        return to_ballmatrix(R, digits, prec);
    }
    if (op == "solve") {
        if (n1 != m1 || n2 != n1) throw UnsupportedDomainError("holonomic: solve size mismatch");
        Mat R(n2, m2);
        if (!acb_mat_solve(R.v, A.v, B.v, prec)) throw NumericalPrecisionError("holonomic: singular system");
        return to_ballmatrix(R, digits, prec);
    }
    throw UnsupportedDomainError("holonomic: unknown matrix operation '" + op + "'");
}

}  // namespace wolfsymb::holo
