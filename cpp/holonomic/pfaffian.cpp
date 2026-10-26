// Certified Pfaffian-system transport and Horn sums (HG5; see pfaffian.hpp for the design and the bounds).
// The small helpers (RAII wrappers, root enclosures, accuracy test) repeat those of holonomic.cpp, whose
// anonymous namespace keeps them private; the scalar API is untouched.
#include "holonomic/pfaffian.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <sstream>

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

// ------------------------------------------------------------------ Pfaffian systems restricted to a segment

// Step acceptance: the majorant bound may cost at most kAmplFrac * prec + kAmplConst bits; the working precision
// starts kPrecMargin bits above the target.
constexpr double kAmplFrac = 0.25, kAmplConst = 32;
constexpr slong kPrecMargin = 80;

// The segment is in the singular locus (D vanishes identically along it) at this precision.
struct OnLocus {};

struct EvalMPoly {
    std::vector<std::vector<int>> exps;
    std::vector<Acb> c;
};

EvalMPoly eval_mpoly(const MPoly& p, int d, slong prec) {
    if (p.exps.size() != p.coef.size()) throw UnsupportedDomainError("pfaffian: malformed polynomial");
    EvalMPoly e;
    e.exps = p.exps;
    e.c.resize(p.coef.size());
    for (size_t k = 0; k < p.coef.size(); ++k) {
        if ((int)p.exps[k].size() != d) throw UnsupportedDomainError("pfaffian: exponent vector of the wrong length");
        for (int x : p.exps[k])
            if (x < 0) throw UnsupportedDomainError("pfaffian: negative exponent");
        eval_source(e.c[k].v, p.coef[k], prec);
    }
    return e;
}

// pw[i][k] = (P_i + t H_i)^k
using LinePowers = std::vector<std::vector<Poly>>;

LinePowers line_powers(const std::vector<Acb>& P, const std::vector<Acb>& H, const std::vector<int>& maxdeg, slong prec) {
    LinePowers L(P.size());
    for (size_t i = 0; i < P.size(); ++i) {
        L[i].resize(maxdeg[i] + 1);
        acb_poly_one(L[i][0].v);
        Poly lin;
        acb_poly_fit_length(lin.v, 2);
        acb_set(lin.v->coeffs + 0, P[i].v);
        acb_set(lin.v->coeffs + 1, H[i].v);
        _acb_poly_set_length(lin.v, 2);
        _acb_poly_normalise(lin.v);
        for (int k = 1; k <= maxdeg[i]; ++k) acb_poly_mul(L[i][k].v, L[i][k - 1].v, lin.v, prec);
    }
    return L;
}

void restrict_poly(acb_poly_t out, const EvalMPoly& p, const LinePowers& L, slong prec) {
    acb_poly_zero(out);
    Poly term;
    for (size_t k = 0; k < p.c.size(); ++k) {
        acb_poly_one(term.v);
        for (size_t i = 0; i < L.size(); ++i)
            if (p.exps[k][i] > 0) acb_poly_mul(term.v, term.v, L[i][p.exps[k][i]].v, prec);
        acb_poly_scalar_mul(term.v, term.v, p.c[k].v, prec);
        acb_poly_add(out, out, term.v, prec);
    }
}

// D(z(t)) split as trunc + rest: trunc ends with the highest coefficient that is certainly nonzero; rest holds
// upper bounds of the higher coefficients (balls containing zero). Roots and lower bounds of |D| use trunc and
// subtract sum_k rest_k |t|^k, so they stay rigorous when a leading coefficient cancels only up to rounding.
struct LineDen {
    Poly full;
    Poly trunc;
    std::vector<std::pair<slong, Arb>> rest;
    SingSet S;
};

void make_line_den(LineDen& L, slong prec) {
    slong len = acb_poly_length(L.full.v);
    slong top = len - 1;
    while (top >= 0 && acb_contains_zero(acb_poly_get_coeff_ptr(L.full.v, top))) --top;
    if (top < 0) throw OnLocus();
    acb_poly_set(L.trunc.v, L.full.v);
    acb_poly_truncate(L.trunc.v, top + 1);
    L.rest.clear();
    for (slong k = top + 1; k < len; ++k) {
        Arb a;
        abs_ubound(a.v, acb_poly_get_coeff_ptr(L.full.v, k));
        if (!arb_is_zero(a.v)) L.rest.emplace_back(k, a);
    }
    L.S = singular_set(L.trunc.v, prec);
}

// sum_k rest_k R^k
void rest_bound(arb_t out, const LineDen& L, const arb_t R, slong prec) {
    arb_zero(out);
    Arb p;
    for (const auto& kr : L.rest) {
        arb_pow_ui(p.v, R, kr.first, prec);
        arb_addmul(out, p.v, kr.second.v, prec);
    }
    ubound(out, out);
}

// Lower bound of the distance from the segment [0, 1] (t-plane) to the root disk i (can be <= 0).
void disk_segment_distance(arb_t out, const SingSet& S, size_t i, slong prec) {
    const acb_srcptr c = S.centre[i].v;
    Arb x, d, t;
    arb_set(x.v, acb_realref(c));
    // nearest point of [0, 1] to the centre
    if (arb_is_negative(x.v)) arb_zero(t.v);
    else if (arb_gt(x.v, Arb(1.0).v)) arb_one(t.v);
    else arb_set(t.v, x.v);
    Acb w;
    acb_set(w.v, c);
    arb_sub(acb_realref(w.v), acb_realref(w.v), t.v, prec);
    acb_abs(d.v, w.v, prec);
    arb_sub(d.v, d.v, S.radius[i].v, prec);
    lbound(out, d.v);
}

enum class MStep { Ok, TooLong };

// ||M||_inf (max row sum of |entries|) upper bound of an r x r matrix given as r*r polynomial coefficients.
void row_norm(arb_t out, const std::vector<Poly>& Np, int r, slong k, slong prec) {
    arb_zero(out);
    Arb row, a;
    for (int i = 0; i < r; ++i) {
        arb_zero(row.v);
        for (int j = 0; j < r; ++j) {
            const acb_poly_struct* p = Np[i * r + j].v;
            if (k < acb_poly_length(p)) {
                abs_ubound(a.v, acb_poly_get_coeff_ptr(p, k));
                arb_add(row.v, row.v, a.v, prec);
            }
        }
        arb_max(out, out, row.v, prec);
    }
    ubound(out, out);
}

// X <- T(t1 <- t0) X for D(t) Y' = N(t) Y; t0, t1 on the segment, |t1 - t0| below the distance to the roots.
MStep matrix_step(Mat& X, const LineDen& LD, const std::vector<Poly>& Nf, int r, const acb_t t0, const acb_t t1,
                  slong prec, long& terms_out) {
    Acb h;
    acb_sub(h.v, t1, t0, prec);
    if (acb_is_zero(h.v)) return MStep::Ok;
    Arb hmag, rho, rhop, B, M, K, tmp, tmp2;
    abs_ubound(hmag.v, h.v);
    sing_distance(rho.v, LD.S, t0, prec);
    if (arb_is_finite(rho.v)) {
        if (!arb_lt(hmag.v, rho.v)) return MStep::TooLong;
        arb_add(rhop.v, hmag.v, rho.v, prec);
        arb_mul_2exp_si(rhop.v, rhop.v, -1);
    } else {
        arb_mul_2exp_si(rhop.v, hmag.v, 1);
    }
    lbound(rhop.v, rhop.v);
    if (!arb_gt(rhop.v, hmag.v)) throw Retry();

    // shifted coefficients
    Poly Ds;
    acb_poly_taylor_shift(Ds.v, LD.full.v, t0, prec);
    std::vector<Poly> Ns(r * r);
    for (int e = 0; e < r * r; ++e) acb_poly_taylor_shift(Ns[e].v, Nf[e].v, t0, prec);
    slong degD = acb_poly_length(Ds.v) - 1, degN = -1;
    for (int e = 0; e < r * r; ++e) degN = std::max(degN, acb_poly_length(Ns[e].v) - 1);
    if (degD < 0 || acb_contains_zero(acb_poly_get_coeff_ptr(Ds.v, 0))) throw Retry();

    // B >= 1 / min |D| on the closed disk |tau| <= rho'
    if (LD.S.deg == 0) {
        acb_abs(tmp.v, LD.S.lc.v, prec);
        lbound(tmp.v, tmp.v);
    } else {
        min_on_circle(tmp.v, LD.S, t0, rhop.v, prec);
    }
    {
        Arb R, rb;
        acb_abs(R.v, t0, prec);
        arb_add(R.v, R.v, rhop.v, prec);
        ubound(R.v, R.v);
        rest_bound(rb.v, LD, R.v, prec);
        arb_sub(tmp.v, tmp.v, rb.v, prec);
        lbound(tmp.v, tmp.v);
    }
    if (!arb_is_positive(tmp.v)) return MStep::TooLong;
    arb_inv(B.v, tmp.v, prec);
    ubound(B.v, B.v);
    // M = B sum_k ||N_k|| rho'^k, K = M rho'
    arb_zero(M.v);
    {
        Arb pw, nk;
        arb_one(pw.v);
        for (slong k = 0; k <= degN; ++k) {
            row_norm(nk.v, Ns, r, k, prec);
            arb_addmul(M.v, nk.v, pw.v, prec);
            arb_mul(pw.v, pw.v, rhop.v, prec);
        }
    }
    arb_mul(M.v, M.v, B.v, prec);
    std::vector<Arb> scale(r);  // diagonal balancing (powers of 2, max 1); all 1 when not used
    for (int i = 0; i < r; ++i) arb_one(scale[i].v);
    // Tighter Cauchy bounds from the circle |tau| = rho' itself: A = N/D and 1/D are analytic on the closed disk
    // (no roots of D there), so A << S/(1 - tau/rho') with S >= max ||A|| on the circle and 1/D << B'/(1 - tau/rho')
    // with B' >= max 1/|D| on the circle. The circle is covered by n balls of radius rho' pi/n (each contains
    // its arc) and N, D are evaluated on them in ball arithmetic.
    {
        const int narcs = 48;
        Arb S, Dmin, rad, th, a;
        arb_zero(S.v);
        arb_pos_inf(Dmin.v);
        arb_const_pi(rad.v, 64);
        arb_mul(rad.v, rad.v, rhop.v, 64);
        arb_div_ui(rad.v, rad.v, narcs, 64);
        ubound(rad.v, rad.v);
        Acb c;
        bool ok = true;
        slong ap = std::min<slong>(prec, 128);
        std::vector<Arb> emax(r * r);  // sup over the circle of |A_ij| (upper bounds)
        for (int k = 0; k < narcs && ok; ++k) {
            arb_const_pi(th.v, ap);
            arb_mul_ui(th.v, th.v, 2 * k, ap);
            arb_div_ui(th.v, th.v, narcs, ap);
            arb_sin_cos(acb_imagref(c.v), acb_realref(c.v), th.v, ap);
            acb_mul_arb(c.v, c.v, rhop.v, ap);
            acb_get_mid(c.v, c.v);
            // centred form on the disk |tau - c| <= rad (it contains the arc): with p(c + d) = sum_k p_k d^k,
            // |p| >= |p_0| - sum_{k>=1} |p_k| rad^k and |p| <= sum_k |p_k| rad^k
            auto centred = [&](const acb_poly_t P, arb_t lo, arb_t hi) {
                Poly sh;
                acb_poly_taylor_shift(sh.v, P, c.v, ap);
                Arb pw, t, tail;
                arb_one(pw.v);
                arb_zero(tail.v);
                slong len = acb_poly_length(sh.v);
                for (slong k = 1; k < len; ++k) {
                    arb_mul(pw.v, pw.v, rad.v, ap);
                    abs_ubound(t.v, acb_poly_get_coeff_ptr(sh.v, k));
                    arb_addmul(tail.v, t.v, pw.v, ap);
                }
                if (len > 0) acb_abs(t.v, acb_poly_get_coeff_ptr(sh.v, 0), ap);
                else arb_zero(t.v);
                if (lo) {
                    arb_sub(lo, t.v, tail.v, ap);
                    lbound(lo, lo);
                }
                if (hi) {
                    arb_add(hi, t.v, tail.v, ap);
                    ubound(hi, hi);
                }
            };
            centred(Ds.v, a.v, nullptr);
            if (!arb_is_positive(a.v)) {
                ok = false;
                break;
            }
            arb_min(Dmin.v, Dmin.v, a.v, ap);
            Arb row, best, e;
            for (int i = 0; i < r; ++i) {
                arb_zero(row.v);
                for (int j = 0; j < r; ++j) {
                    centred(Ns[i * r + j].v, nullptr, e.v);
                    arb_add(row.v, row.v, e.v, ap);
                    arb_div(e.v, e.v, a.v, ap);
                    ubound(e.v, e.v);
                    arb_max(emax[i * r + j].v, emax[i * r + j].v, e.v, ap);
                }
                arb_max(best.v, best.v, row.v, ap);
            }
            arb_div(best.v, best.v, a.v, ap);
            ubound(best.v, best.v);
            arb_max(S.v, S.v, best.v, ap);
        }
        if (ok && arb_is_finite(S.v)) {
            if (arb_lt(S.v, M.v)) arb_set(M.v, S.v);
            arb_inv(a.v, Dmin.v, ap);
            ubound(a.v, a.v);
            if (arb_lt(a.v, B.v)) arb_set(B.v, a.v);
            // diagonal balancing Z = diag(d)^(-1) Y: the max row sum of diag(d)^(-1) E diag(d) (E = emax) is
            // smallest for the Perron vector of E (it equals the spectral radius); d is rounded to powers of 2
            // and the scaled bound is used when it is smaller (the error of row i is then d_i times the bound)
            std::vector<double> E(r * r), v(r, 1.0), w(r);
            double emx = 0;
            for (int q = 0; q < r * r; ++q) {
                E[q] = to_d(emax[q].v);
                emx = std::max(emx, E[q]);
            }
            if (emx > 0 && std::isfinite(emx)) {
                for (int q = 0; q < r * r; ++q) E[q] += 1e-12 * emx;
                for (int it = 0; it < 60; ++it) {
                    double nm = 0;
                    for (int i = 0; i < r; ++i) {
                        w[i] = 0;
                        for (int j = 0; j < r; ++j) w[i] += E[i * r + j] * v[j];
                        nm = std::max(nm, w[i]);
                    }
                    for (int i = 0; i < r; ++i) v[i] = w[i] / nm;
                }
                Arb Sb, row, t2;
                std::vector<Arb> dd(r);
                for (int i = 0; i < r; ++i) {
                    int ex = (int)std::lround(std::log2(std::max(v[i], 1e-300)));
                    ex = std::max(ex, -40);  // a very small d_i would inflate the scaled rounding errors
                    arb_one(dd[i].v);
                    arb_mul_2exp_si(dd[i].v, dd[i].v, std::min(ex, 0));
                }
                for (int i = 0; i < r; ++i) {
                    arb_zero(row.v);
                    for (int j = 0; j < r; ++j) {
                        arb_mul(t2.v, emax[i * r + j].v, dd[j].v, ap);
                        arb_div(t2.v, t2.v, dd[i].v, ap);
                        arb_add(row.v, row.v, t2.v, ap);
                    }
                    arb_max(Sb.v, Sb.v, row.v, ap);
                }
                ubound(Sb.v, Sb.v);
                if (arb_lt(Sb.v, M.v)) {
                    arb_set(M.v, Sb.v);
                    for (int i = 0; i < r; ++i) arb_set(scale[i].v, dd[i].v);
                }
            }
        }
    }
    arb_mul(K.v, M.v, rhop.v, prec);
    arb_add_ui(K.v, K.v, 1, prec);  // exponent K + 1 (the 1/D majorant inside the integral)
    ubound(K.v, K.v);
    double ampl = to_d(K.v) * std::log2(to_d(rhop.v) / (to_d(rhop.v) - to_d(hmag.v)));
    // The bound costs about `ampl` bits (it multiplies the residual, rounding errors included): keep it small by
    // shorter steps rather than by a higher working precision (halving a step divides it by about four).
    if (!(ampl < kAmplFrac * (double)prec + kAmplConst)) return MStep::TooLong;

    // midpoint coefficients
    std::vector<Acb> dm(degD + 1);
    for (slong i = 0; i <= degD; ++i) acb_get_mid(dm[i].v, acb_poly_get_coeff_ptr(Ds.v, i));
    std::vector<std::unique_ptr<Mat>> Nm, Nb;  // N_k as matrices (midpoints / balls)
    for (slong k = 0; k <= degN; ++k) {
        Nm.emplace_back(new Mat(r, r));
        Nb.emplace_back(new Mat(r, r));
        for (int e = 0; e < r * r; ++e) {
            const acb_poly_struct* p = Ns[e].v;
            if (k < acb_poly_length(p)) {
                acb_set(acb_mat_entry(Nb.back()->v, e / r, e % r), acb_poly_get_coeff_ptr(p, k));
                acb_get_mid(acb_mat_entry(Nm.back()->v, e / r, e % r), acb_poly_get_coeff_ptr(p, k));
            }
        }
    }
    std::vector<std::unique_ptr<Mat>> y;
    y.emplace_back(new Mat(r, r));
    acb_mat_one(y[0]->v);
    Mat acc(r, r), prod(r, r);
    Acb sc, inv;
    double lh = std::log2(to_d(hmag.v));
    double top = 0;
    int small_run = 0;
    long checkpoint = 8;
    const long NMAX = 200000;
    Arb E, Eprev;
    arb_pos_inf(Eprev.v);
    bool checked = false;
    auto mat_log2 = [&](const Mat& A) {
        double m = -1e300;
        for (slong i = 0; i < r; ++i)
            for (slong j = 0; j < r; ++j) m = std::max(m, log2_abs(acb_mat_entry(A.v, i, j)));
        return m;
    };
    for (long n = 0;; ++n) {
        // y_{n+1}
        acb_mat_zero(acc.v);
        for (slong k = 0; k <= std::min<slong>(n, degN); ++k) {
            acb_mat_mul(prod.v, Nm[k]->v, y[n - k]->v, prec);
            acb_mat_add(acc.v, acc.v, prod.v, prec);
        }
        for (slong i = 1; i <= std::min<slong>(n, degD); ++i) {
            acb_mul_ui(sc.v, dm[i].v, (ulong)(n - i + 1), prec);
            acb_mat_scalar_mul_acb(prod.v, y[n - i + 1]->v, sc.v, prec);
            acb_mat_sub(acc.v, acc.v, prod.v, prec);
        }
        acb_mul_ui(sc.v, dm[0].v, (ulong)(n + 1), prec);
        acb_inv(inv.v, sc.v, prec);
        y.emplace_back(new Mat(r, r));
        acb_mat_scalar_mul_acb(y.back()->v, acc.v, inv.v, prec);
        acb_mat_get_mid(y.back()->v, y.back()->v);
        if ((n & 63) == 0) check_deadline();
        long N = n + 2;  // coefficients 0..N-1 known
        double mx = mat_log2(*y[N - 1]) + (N - 1) * lh;
        top = std::max(top, mx);
        small_run = (mx < top - prec - 8) ? small_run + 1 : 0;
        if (N >= NMAX) throw NumericalPrecisionError("pfaffian: Taylor step needs too many terms");
        if (!((small_run >= 2 && !checked) || (N >= checkpoint && small_run > 0))) continue;
        checked = true;
        // rigorous residual q = D Y_N' - N Y_N, m in [0, N - 1 + max(degD, degN)]
        Arb Sq;
        std::vector<Arb> colsum(r);
        long mmax = N - 1 + std::max(degD, degN);
        Mat q(r, r);
        Acb dco;
        Arb a, hp;
        for (long m = 0; m <= mmax; ++m) {
            acb_mat_zero(q.v);
            for (slong i = 0; i <= degD; ++i) {
                long idx = m - i + 1;
                if (idx < 1 || idx >= N) continue;
                acb_mul_ui(dco.v, acb_poly_get_coeff_ptr(Ds.v, i), (ulong)idx, prec);
                acb_mat_scalar_mul_acb(prod.v, y[idx]->v, dco.v, prec);
                acb_mat_add(q.v, q.v, prod.v, prec);
            }
            for (slong k = 0; k <= degN; ++k) {
                long idx = m - k;
                if (idx < 0 || idx >= N) continue;
                acb_mat_mul(prod.v, Nb[k]->v, y[idx]->v, prec);
                acb_mat_sub(q.v, q.v, prod.v, prec);
            }
            arb_pow_ui(hp.v, hmag.v, m + 1, prec);
            arb_div_ui(hp.v, hp.v, m + 1, prec);
            for (int j = 0; j < r; ++j) {
                Arb cm;
                for (int i = 0; i < r; ++i) {
                    abs_ubound(a.v, acb_mat_entry(q.v, i, j));
                    arb_div(a.v, a.v, scale[i].v, prec);
                    arb_max(cm.v, cm.v, a.v, prec);
                }
                arb_addmul(colsum[j].v, cm.v, hp.v, prec);
            }
        }
        for (int j = 0; j < r; ++j) arb_max(Sq.v, Sq.v, colsum[j].v, prec);
        // E = (1 - |h|/rho')^(-(K+1)) B Sq
        arb_div(tmp.v, hmag.v, rhop.v, prec);
        arb_sub_ui(tmp.v, tmp.v, 1, prec);
        arb_neg(tmp.v, tmp.v);
        lbound(tmp.v, tmp.v);
        if (!arb_is_positive(tmp.v)) throw Retry();
        arb_log(tmp.v, tmp.v, prec);
        arb_mul(tmp.v, tmp.v, K.v, prec);
        arb_neg(tmp.v, tmp.v);
        arb_exp(E.v, tmp.v, prec);
        arb_mul(E.v, E.v, B.v, prec);
        arb_mul(E.v, E.v, Sq.v, prec);
        ubound(E.v, E.v);
        Arb goal;
        arb_one(goal.v);
        arb_mul_2exp_si(goal.v, goal.v, (slong)std::floor(std::max(top, 0.0)) - prec + (slong)std::ceil(ampl) + 32);
        // accept when the bound reaches the goal, or when more terms no longer lower it (the residual is then
        // dominated by the radii of the coefficients: the bound is still rigorous, the driver raises the precision)
        Arb E2;
        arb_mul_2exp_si(E2.v, E.v, 1);
        bool stalled = arb_is_finite(Eprev.v) && arb_is_finite(E.v) && !arb_lt(E2.v, Eprev.v);
        if (arb_le(E.v, goal.v) || stalled || N > 4 * prec + 4000) {
            if (!arb_is_finite(E.v)) throw Retry();
            terms_out = std::max(terms_out, N);
            break;
        }
        arb_set(Eprev.v, E.v);
        checkpoint = N + std::max<long>(8, N / 4);
    }
    // T = Y_N(h) +- E
    const long N = (long)y.size();
    Mat T(r, r);
    Acb hp;
    acb_one(hp.v);
    for (long n = 0; n < N; ++n) {
        acb_mat_scalar_addmul_acb(T.v, y[n]->v, hp.v, prec);
        acb_mul(hp.v, hp.v, h.v, prec);
    }
    for (int i = 0; i < r; ++i) {
        Arb Ei;
        arb_mul(Ei.v, E.v, scale[i].v, prec);  // the error of row i: d_i times the bound of the scaled system
        ubound(Ei.v, Ei.v);
        for (int j = 0; j < r; ++j) {
            arb_add_error(acb_realref(acb_mat_entry(T.v, i, j)), Ei.v);
            arb_add_error(acb_imagref(acb_mat_entry(T.v, i, j)), Ei.v);
        }
    }
    Mat Yn(X.rows(), X.cols());
    acb_mat_mul(Yn.v, T.v, X.v, prec);
    acb_mat_set(X.v, Yn.v);
    return MStep::Ok;
}

struct EvalSystem {
    int d = 0, r = 0;
    EvalMPoly den;
    std::vector<std::vector<EvalMPoly>> num;
    std::vector<int> maxdeg;
};

EvalSystem eval_system(const PfaffianSystem& sys, slong prec) {
    EvalSystem E;
    E.d = sys.nvars;
    E.r = sys.rank;
    if (E.d < 1 || E.r < 1) throw UnsupportedDomainError("pfaffian: need nvars >= 1 and rank >= 1");
    if ((int)sys.num.size() != E.d) throw UnsupportedDomainError("pfaffian: one matrix per variable required");
    E.den = eval_mpoly(sys.den, E.d, prec);
    E.maxdeg.assign(E.d, 0);
    auto upd = [&](const EvalMPoly& p) {
        for (const auto& ex : p.exps)
            for (int i = 0; i < E.d; ++i) E.maxdeg[i] = std::max(E.maxdeg[i], ex[i]);
    };
    upd(E.den);
    for (int i = 0; i < E.d; ++i) {
        if ((int)sys.num[i].size() != E.r * E.r) throw UnsupportedDomainError("pfaffian: matrix of the wrong size");
        E.num.emplace_back();
        for (const auto& p : sys.num[i]) {
            E.num.back().push_back(eval_mpoly(p, E.d, prec));
            upd(E.num.back().back());
        }
    }
    return E;
}

// D(z(t)) and N(t) = sum_i H_i N_i(z(t)) on the segment P -> Q.
void restrict_segment(const EvalSystem& E, const std::vector<Acb>& P, const std::vector<Acb>& Q, LineDen& LD,
                      std::vector<Poly>& Nf, slong prec) {
    std::vector<Acb> H(E.d);
    for (int i = 0; i < E.d; ++i) acb_sub(H[i].v, Q[i].v, P[i].v, prec);
    LinePowers L = line_powers(P, H, E.maxdeg, prec);
    restrict_poly(LD.full.v, E.den, L, prec);
    make_line_den(LD, prec);
    Nf.assign(E.r * E.r, Poly());
    Poly t;
    for (int i = 0; i < E.d; ++i) {
        if (acb_is_zero(H[i].v)) continue;
        for (int e = 0; e < E.r * E.r; ++e) {
            restrict_poly(t.v, E.num[i][e], L, prec);
            acb_poly_scalar_mul(t.v, t.v, H[i].v, prec);
            acb_poly_add(Nf[e].v, Nf[e].v, t.v, prec);
        }
    }
}

std::vector<Acb> eval_point(const std::vector<Source>& p, int d, slong prec) {
    if ((int)p.size() != d) throw UnsupportedDomainError("pfaffian: a path point has the wrong dimension");
    std::vector<Acb> out(d);
    for (int i = 0; i < d; ++i) eval_source(out[i].v, p[i], prec);
    return out;
}

// ------------------------------------------------------------------ Horn sums

bool zero_one(const std::vector<int>& ell) {
    for (int x : ell)
        if (x != 0 && x != 1) return false;
    return true;
}

}  // namespace

// ------------------------------------------------------------------ public functions

TransportResult pfaffian_transport(const PfaffianSystem& sys, const std::vector<std::vector<Source>>& path,
                                   const std::vector<std::vector<Source>>* right, const ConnectOptions& opt) {
    const int r = sys.rank;
    if (path.empty()) throw UnsupportedDomainError("pfaffian: empty path");
    if (right && ((int)right->size() != r || right->empty()))
        throw UnsupportedDomainError("pfaffian: initial data must have rank rows");
    const slong want = want_bits(opt.digits);
    slong prec = want + kPrecMargin;
    int onlocus = 0;
    slong next_prec = 0;
    for (int attempt = 0; attempt < 14 && prec <= opt.max_prec;
         ++attempt, prec = std::max<slong>(prec * 3 / 2 + 32, next_prec), next_prec = 0) {
        try {
            EvalSystem E = eval_system(sys, prec);
            std::vector<std::vector<Acb>> pts;
            for (const auto& p : path) pts.push_back(eval_point(p, E.d, prec));
            slong cols = right ? (slong)(*right)[0].size() : r;
            Mat X(r, cols);
            if (right) {
                for (int i = 0; i < r; ++i) {
                    if ((slong)(*right)[i].size() != cols) throw UnsupportedDomainError("pfaffian: ragged initial data");
                    for (slong j = 0; j < cols; ++j) eval_source(acb_mat_entry(X.v, i, j), (*right)[i][j], prec);
                }
            } else {
                acb_mat_one(X.v);
            }
            long terms = 0, steps = 0;
            std::vector<double> mind;
            for (size_t seg = 1; seg < pts.size(); ++seg) {
                bool same = true;
                for (int i = 0; i < E.d; ++i) same = same && acb_equal(pts[seg][i].v, pts[seg - 1][i].v);
                if (same) continue;
                LineDen LD;
                std::vector<Poly> Nf;
                restrict_segment(E, pts[seg - 1], pts[seg], LD, Nf, prec);
                // a segment meeting a root disk of D(z(t)) is refused (when the disk is well resolved)
                double hn = 0;
                for (int i = 0; i < E.d; ++i) {
                    Acb hd;
                    Arb a;
                    acb_sub(hd.v, pts[seg][i].v, pts[seg - 1][i].v, prec);
                    acb_abs(a.v, hd.v, prec);
                    hn = std::max(hn, to_d(a.v));
                }
                double md = std::numeric_limits<double>::infinity();
                for (size_t i = 0; i < LD.S.centre.size(); ++i) {
                    Arb dist;
                    disk_segment_distance(dist.v, LD.S, i, prec);
                    if (!arb_is_positive(dist.v)) {
                        double rad = to_d(LD.S.radius[i].v);
                        if (rad < 1e-12 || prec > 4 * want + 200)
                            throw UnsupportedDomainError(
                                "pfaffian: the path crosses the singular locus (segment " + std::to_string(seg) +
                                "); route it around the singular hypersurface or ask for a limit");
                        throw Retry();
                    }
                    md = std::min(md, to_d(dist.v) * hn);
                }
                mind.push_back(md);
                // walk t from 0 to 1
                Acb cur, next, one;
                acb_zero(cur.v);
                acb_one(one.v);
                double safety = opt.safety;
                Arb rho;
                for (;;) {
                    double curd = arf_get_d(arb_midref(acb_realref(cur.v)), ARF_RND_NEAR);
                    double remd = 1.0 - curd;
                    if (remd <= 0) break;
                    sing_distance(rho.v, LD.S, cur.v, prec);
                    if (arb_is_finite(rho.v) && !arb_is_positive(rho.v))
                        throw UnsupportedDomainError("pfaffian: the path passes too close to the singular locus");
                    double rhod = arb_is_finite(rho.v) ? to_d(rho.v) : std::numeric_limits<double>::infinity();
                    double stepd = std::min(remd, safety * rhod);
                    bool last = stepd >= remd;
                    if (last) {
                        acb_one(next.v);
                    } else {
                        acb_set_d(next.v, curd + stepd);
                    }
                    check_deadline();
                    MStep st = matrix_step(X, LD, Nf, r, cur.v, next.v, prec, terms);
                    if (st == MStep::TooLong) {
                        safety *= 0.5;
                        if (safety < 1e-12) throw NumericalPrecisionError("pfaffian: step size underflow");
                        continue;
                    }
                    ++steps;
                    if (steps > 200000) throw NumericalPrecisionError("pfaffian: too many Taylor steps");
                    acb_set(cur.v, next.v);
                    safety = std::min(opt.safety, safety * 2);
                    if (last) break;
                }
            }
            // accuracy relative to the column maximum (the caller refines further when a product T Y0 cancels);
            // on failure jump by the measured loss of bits instead of trying every intermediate precision
            double worst = -1e300;
            for (slong j = 0; j < X.cols(); ++j) {
                double colmax = -1e300;
                for (slong i = 0; i < X.rows(); ++i) colmax = std::max(colmax, log2_abs(acb_mat_entry(X.v, i, j)));
                for (slong i = 0; i < X.rows(); ++i) {
                    const acb_srcptr e = acb_mat_entry(X.v, i, j);
                    if (!acb_is_finite(e)) {
                        worst = 1e300;
                        continue;
                    }
                    mag_t rr;
                    mag_init(rr);
                    mag_max(rr, arb_radref(acb_realref(e)), arb_radref(acb_imagref(e)));
                    double lr = mag_is_zero(rr) ? -1e300 : mag_get_d_log2_approx(rr);
                    mag_clear(rr);
                    worst = std::max(worst, lr - (colmax - want));
                }
            }
            if (worst > 0) {
                if (worst < 1e6) next_prec = prec + (slong)std::ceil(worst) + 32;
                continue;
            }
            TransportResult R;
            R.matrix = to_ballmatrix(X, opt.digits, prec);
            R.matrix.steps = steps;
            R.matrix.terms = terms;
            R.min_distance = mind;
            return R;
        } catch (const Retry&) {
            continue;
        } catch (const OnLocus&) {
            if (++onlocus >= 2)
                throw UnsupportedDomainError("pfaffian: a path segment lies inside the singular locus");
            continue;
        }
    }
    throw NumericalPrecisionError("pfaffian: could not reach " + std::to_string(opt.digits) +
                                  " digits along the path (raise max_prec or refine the path)");
}

std::vector<std::pair<std::string, double>> pfaffian_segment_singularities(const PfaffianSystem& sys,
                                                                          const std::vector<Source>& P,
                                                                          const std::vector<Source>& Q, long digits) {
    const slong want = want_bits(digits);
    int onlocus = 0;
    for (slong prec = want + 40; prec < (1 << 16); prec *= 2) {
        try {
            EvalSystem E = eval_system(sys, prec);
            LineDen LD;
            std::vector<Poly> Nf;
            restrict_segment(E, eval_point(P, E.d, prec), eval_point(Q, E.d, prec), LD, Nf, prec);
            std::vector<std::pair<std::string, double>> out;
            for (size_t i = 0; i < LD.S.centre.size(); ++i)
                out.emplace_back(ball_dump(LD.S.centre[i].v), arf_get_d(arb_midref(LD.S.radius[i].v), ARF_RND_UP));
            return out;
        } catch (const Retry&) {
        } catch (const OnLocus&) {
            if (++onlocus >= 2) throw UnsupportedDomainError("pfaffian: the segment lies inside the singular locus");
        }
    }
    throw NumericalPrecisionError("pfaffian: cannot isolate the singular points on the segment");
}

HornSumResult horn_sum(const HornSum& hs, const std::vector<Source>& z, const std::vector<std::vector<int>>& thetas,
                       long digits, long max_prec) {
    const int d = hs.nvars;
    if (d < 1 || (int)z.size() != d) throw UnsupportedDomainError("horn_sum: point of the wrong dimension");
    for (const auto& f : hs.num)
        if ((int)f.ell.size() != d) throw UnsupportedDomainError("horn_sum: index vector of the wrong length");
    for (const auto& f : hs.den)
        if ((int)f.ell.size() != d) throw UnsupportedDomainError("horn_sum: index vector of the wrong length");
    for (const auto& b : thetas)
        if ((int)b.size() != d) throw UnsupportedDomainError("horn_sum: theta multi-index of the wrong length");
    for (const auto& f : hs.num)
        if (!zero_one(f.ell)) throw NoCertifiedMethod("horn_sum: the tail bound needs index vectors in {0,1}^d");
    for (const auto& f : hs.den)
        if (!zero_one(f.ell)) throw NoCertifiedMethod("horn_sum: the tail bound needs index vectors in {0,1}^d");

    // factorial balance (independent of the precision): cancel equal index vectors, then multinomial bounds
    std::vector<std::vector<int>> nl, dl;
    for (const auto& f : hs.num) nl.push_back(f.ell);
    for (const auto& f : hs.den) dl.push_back(f.ell);
    for (size_t i = 0; i < nl.size();) {
        auto it = std::find(dl.begin(), dl.end(), nl[i]);
        if (it != dl.end()) {
            dl.erase(it);
            nl.erase(nl.begin() + i);
        } else {
            ++i;
        }
    }
    std::vector<long> G(d, 1), net(d, 0);
    for (const auto& l : nl) {
        long s = 0;
        for (int x : l) s += x;
        for (int i = 0; i < d; ++i)
            if (l[i]) {
                G[i] *= s;
                net[i] += 1;
            }
    }
    for (const auto& l : dl)
        for (int i = 0; i < d; ++i)
            if (l[i]) net[i] -= 1;
    for (int i = 0; i < d; ++i)
        if (net[i] > 0)
            throw NoCertifiedMethod("horn_sum: more numerator than denominator factorials in variable " +
                                    std::to_string(i + 1) + " (the series diverges or needs another bound)");
    long bmax = 0;
    for (const auto& b : thetas) {
        long s = 0;
        for (int x : b) {
            if (x < 0) throw UnsupportedDomainError("horn_sum: negative theta order");
            s += x;
        }
        bmax = std::max(bmax, s);
    }

    const slong want = want_bits(digits);
    for (slong prec = want + 40; prec <= max_prec; prec = prec * 3 / 2 + 32) {
        try {
            std::vector<Acb> zz(d), al(hs.num.size()), be(hs.den.size());
            for (int i = 0; i < d; ++i) eval_source(zz[i].v, z[i], prec);
            for (size_t j = 0; j < hs.num.size(); ++j) eval_source(al[j].v, hs.num[j].shift, prec);
            for (size_t j = 0; j < hs.den.size(); ++j) eval_source(be[j].v, hs.den[j].shift, prec);
            Acb scale;
            eval_source(scale.v, hs.scale, prec);
            // constants of the tail bound
            Arb C, E, tmp, tmp2;
            abs_ubound(C.v, scale.v);
            arb_set_si(E.v, bmax + d - 1);  // p = E + d - 1 accumulated here
            for (size_t j = 0; j < al.size(); ++j) {
                abs_ubound(tmp.v, al[j].v);
                arb_ceil(tmp.v, tmp.v, prec);
                if (arb_gt(tmp.v, Arb(1.0).v)) {
                    arb_sub_ui(tmp.v, tmp.v, 1, prec);
                    arb_add(E.v, E.v, tmp.v, prec);
                }
            }
            for (size_t j = 0; j < be.size(); ++j) {
                Arb babs, delta, J, Ls, invmax;
                abs_ubound(babs.v, be[j].v);
                double Jd = std::ceil(2 * to_d(babs.v)) + 2;
                if (Jd > 1e7) throw NoCertifiedMethod("horn_sum: a lower parameter is too large for the tail bound");
                long Jn = std::max(1L, (long)Jd);
                arb_set_si(J.v, Jn);
                // delta = 1 - Re beta (upper bound), clipped at 0
                arb_one(delta.v);
                arb_sub(delta.v, delta.v, acb_realref(be[j].v), prec);
                ubound(delta.v, delta.v);
                if (arb_is_negative(delta.v)) arb_zero(delta.v);
                // L(s) = prod_{i<s} |beta + i| / (i + 1), s <= J (lower bounds)
                arb_one(Ls.v);
                arb_one(invmax.v);
                for (long s = 0; s < Jn; ++s) {
                    Acb w;
                    acb_add_si(w.v, be[j].v, s, prec);
                    if (acb_contains_zero(w.v)) {
                        if (acb_is_exact(w.v) || prec * 2 > max_prec)
                            throw ParameterPole("horn_sum: a lower parameter is a non-positive integer");
                        throw Retry();
                    }
                    Arb aw;
                    acb_abs(aw.v, w.v, prec);
                    lbound(aw.v, aw.v);
                    arb_mul(Ls.v, Ls.v, aw.v, prec);
                    arb_div_si(Ls.v, Ls.v, s + 1, prec);
                    lbound(Ls.v, Ls.v);
                    if (!arb_is_positive(Ls.v)) throw Retry();
                    arb_inv(tmp.v, Ls.v, prec);
                    ubound(tmp.v, tmp.v);
                    arb_max(invmax.v, invmax.v, tmp.v, prec);
                }
                // e^(delta^2/J) J^(-delta) / L(J)
                arb_sqr(tmp.v, delta.v, prec);
                arb_div(tmp.v, tmp.v, J.v, prec);
                arb_exp(tmp.v, tmp.v, prec);
                arb_pow(tmp2.v, J.v, delta.v, prec);
                arb_div(tmp.v, tmp.v, tmp2.v, prec);
                arb_div(tmp.v, tmp.v, Ls.v, prec);
                ubound(tmp.v, tmp.v);
                arb_max(invmax.v, invmax.v, tmp.v, prec);
                arb_mul(C.v, C.v, invmax.v, prec);
                arb_add(E.v, E.v, delta.v, prec);
            }
            ubound(C.v, C.v);
            ubound(E.v, E.v);  // p
            Arb g;
            for (int i = 0; i < d; ++i) {
                abs_ubound(tmp.v, zz[i].v);
                arb_mul_si(tmp.v, tmp.v, G[i], prec);
                arb_max(g.v, g.v, tmp.v, prec);
            }
            ubound(g.v, g.v);
            if (!arb_lt(g.v, Arb(1.0).v))
                throw NoCertifiedMethod("horn_sum: the point is outside the region of the certified tail bound "
                                        "(max_i G_i |z_i| >= 1)");
            // smallest N with q < 1 and tail <= 2^(-want - 16) |scale| (absolute)
            Arb goal;
            abs_ubound(goal.v, scale.v);
            if (arb_is_zero(goal.v)) arb_one(goal.v);
            arb_mul_2exp_si(goal.v, goal.v, -(want + 16));
            long N = 4;
            Arb tail, q;
            for (;; N += std::max(4L, N / 8)) {
                if (N > 1000000) throw NoCertifiedMethod("horn_sum: too many terms for the tail bound");
                arb_set_si(tmp.v, N + 2);
                arb_div_si(tmp.v, tmp.v, N + 1, prec);
                arb_pow(q.v, tmp.v, E.v, prec);
                arb_mul(q.v, q.v, g.v, prec);
                ubound(q.v, q.v);
                if (!arb_lt(q.v, Arb(1.0).v)) continue;
                arb_set_si(tmp.v, N + 1);
                arb_pow(tail.v, tmp.v, E.v, prec);
                arb_pow_ui(tmp.v, g.v, N, prec);
                arb_mul(tail.v, tail.v, tmp.v, prec);
                arb_mul(tail.v, tail.v, C.v, prec);
                arb_sub_ui(tmp.v, q.v, 1, prec);
                arb_neg(tmp.v, tmp.v);
                arb_div(tail.v, tail.v, tmp.v, prec);
                ubound(tail.v, tail.v);
                if (arb_le(tail.v, goal.v)) break;
            }
            // the partial sums
            size_t nb = thetas.size();
            std::vector<Acb> sums(nb);
            std::vector<long> n(d, 0);
            std::function<void(int, Acb, Acb, long)> visit = [&](int axis, Acb c, Acb zp, long remaining) {
                for (;;) {
                    if (axis == d - 1) {
                        Acb t, w;
                        acb_mul(t.v, c.v, zp.v, prec);
                        for (size_t b = 0; b < nb; ++b) {
                            acb_set(w.v, t.v);
                            for (int i = 0; i < d; ++i)
                                for (int e = 0; e < thetas[b][i]; ++e) acb_mul_si(w.v, w.v, n[i], prec);
                            acb_add(sums[b].v, sums[b].v, w.v, prec);
                        }
                    } else {
                        visit(axis + 1, c, zp, remaining);
                    }
                    if (remaining == 0) break;
                    // c <- c * ratio along axis at n
                    Acb f, s;
                    for (size_t j = 0; j < hs.num.size(); ++j)
                        if (hs.num[j].ell[axis]) {
                            long dot = 0;
                            for (int i = 0; i < d; ++i) dot += hs.num[j].ell[i] * n[i];
                            acb_add_si(f.v, al[j].v, dot, prec);
                            acb_mul(c.v, c.v, f.v, prec);
                        }
                    for (size_t j = 0; j < hs.den.size(); ++j)
                        if (hs.den[j].ell[axis]) {
                            long dot = 0;
                            for (int i = 0; i < d; ++i) dot += hs.den[j].ell[i] * n[i];
                            acb_add_si(f.v, be[j].v, dot, prec);
                            if (acb_contains_zero(f.v)) throw Retry();
                            acb_div(c.v, c.v, f.v, prec);
                        }
                    acb_mul(zp.v, zp.v, zz[axis].v, prec);
                    ++n[axis];
                    --remaining;
                }
                n[axis] = 0;
                if ((remaining & 63) == 0) check_deadline();
            };
            Acb one;
            acb_one(one.v);
            visit(0, scale, one, N - 1);
            // tails: the theta multiplier n^b <= (k+1)^|b| is inside the bound (p uses max |b|)
            HornSumResult R;
            R.terms = N;
            R.prec = prec;
            R.tail = arf_get_d(arb_midref(tail.v), ARF_RND_UP);
            R.ratio = arf_get_d(arb_midref(g.v), ARF_RND_UP);
            bool ok = true;
            for (size_t b = 0; b < nb; ++b) {
                arb_add_error(acb_realref(sums[b].v), tail.v);
                arb_add_error(acb_imagref(sums[b].v), tail.v);
                if (!acb_is_finite(sums[b].v)) ok = false;
                R.dump.push_back(ball_dump(sums[b].v));
                R.display.push_back(display(sums[b].v, digits));
            }
            // accuracy: absolute 2^(-want) relative to |scale| (the theta-derivatives may be small)
            for (size_t b = 0; b < nb && ok; ++b) {
                mag_t rr;
                mag_init(rr);
                mag_max(rr, arb_radref(acb_realref(sums[b].v)), arb_radref(acb_imagref(sums[b].v)));
                double lr = mag_is_zero(rr) ? -1e300 : mag_get_d_log2_approx(rr);
                mag_clear(rr);
                if (lr > log2_abs(scale.v) - want) ok = false;
            }
            if (!ok) continue;
            return R;
        } catch (const Retry&) {
            continue;
        }
    }
    throw NumericalPrecisionError("horn_sum: could not reach " + std::to_string(digits) + " digits");
}

}  // namespace wolfsymb::holo
