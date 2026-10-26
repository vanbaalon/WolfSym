// HG6: the fast double-precision path for the hypergeometric heads (see fast.hpp).
//
// Error model. Every route returns a value with an absolute error estimate: series accumulate
// eps * sum (2 + w_k) |t_k| (rounding of the k-th term grows with the k multiplications that build it, and
// covers the rounding of a transformed argument) plus a geometric tail bound; connection formulas add the
// errors of their Gamma coefficients (Lanczos: a conditioning term ~ |x log x| eps; exact to double when the
// parameters are shared by the batch, then computed once by Arb) and of the powers (|e log base| eps), and the
// cancellation between the two terms shows up as sum of term errors / |value|; the Taylor transport of the
// Gauss ODE propagates the error vector of the jet through |T| and adds the rounding of each step. The estimate
// is not a proof: points whose estimate exceeds the tolerance are recomputed by Arb (a certified ball) or
// flagged. tests/unit/test_hypergeom_fast.py checks the estimate against Arb on the H-B01 corpus.
#include "hypergeom/fast.hpp"

#include <flint/acb.h>
#include <flint/acb_hypgeom.h>
#include <flint/arb.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <exception>
#include <limits>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <thread>
#include <vector>

#include "core/deadline.hpp"

namespace wolfsymb::hypergeom::fast {

namespace {

constexpr double kEps = 1.1102230246251565e-16;  // 2^-53
constexpr double kPi = 3.14159265358979323846;
constexpr double kInf = std::numeric_limits<double>::infinity();
const double kLnEps = std::log(kEps);

inline double cabs(cd z) { return std::hypot(z.real(), z.imag()); }

struct Val {
    cd v{0.0, 0.0};
    double err = kInf;  // absolute
    bool ok() const { return std::isfinite(err) && std::isfinite(v.real()) && std::isfinite(v.imag()); }
    double rel() const {
        double a = cabs(v);
        if (!ok()) return kInf;
        if (a == 0) return err == 0 ? 0 : kInf;
        return err / a;
    }
};

bool is_nonpos_int(cd x, long* m = nullptr) {
    if (x.imag() != 0) return false;
    double r = x.real();
    if (r > 0 || r != std::floor(r) || r < -1e15) return false;
    if (m) *m = (long)(-r);
    return true;
}

// distance of x to the nearest integer (complex)
double int_dist(cd x) { return cabs(x - std::round(x.real())); }

// x - y is exactly an integer (two-sum on both parts)
bool exact_int_diff(cd x, cd y) {
    auto diff = [](double a, double b, double* s) {
        double c = -b;
        double sum = a + c;
        double bb = sum - a;
        double err = (a - (sum - bb)) + (c - bb);
        *s = sum;
        return err == 0;
    };
    double sr, si;
    if (!diff(x.real(), y.real(), &sr) || !diff(x.imag(), y.imag(), &si)) return false;
    return si == 0 && sr == std::floor(sr) && std::fabs(sr) < 1e15;
}

// ---------------------------------------------------------------- Gamma in double (Lanczos, Godfrey g = 607/128)

void sincospi(double x, double& s, double& c) {
    // x reduced exactly to [-1, 1]
    x = x - 2.0 * std::round(x / 2.0);
    double sc = 1.0;
    if (x > 0.5) {
        x = 1.0 - x;
        sc = -1.0;
    } else if (x < -0.5) {
        x = -1.0 - x;
        sc = -1.0;
    }
    s = std::sin(kPi * x);
    c = sc * std::cos(kPi * x);
}

cd sinpi(cd z) {
    double s, c;
    sincospi(z.real(), s, c);
    double y = kPi * z.imag();
    return cd(s * std::cosh(y), c * std::sinh(y));
}

const double kLanczos[15] = {0.99999999999999709182,     57.156235665862923517,     -59.597960355475491248,
                             14.136097974741747174,      -0.49191381609762019978,   .33994649984811888699e-4,
                             .46523628927048575665e-4,   -.98374475304879564677e-4, .15808870322491248884e-3,
                             -.21026444172410488319e-3,  .21743961811521264320e-3,  -.16431810653676389022e-3,
                             .84418223983852743293e-4,   -.26190838401581408670e-4, .36899182659531622704e-5};

cd gamma_right(cd x) {  // Re x >= 0.5
    x -= 1.0;
    cd s = kLanczos[0];
    for (int i = 1; i < 15; ++i) s += kLanczos[i] / (x + double(i));
    cd t = x + (607.0 / 128.0 + 0.5);
    return std::sqrt(2 * kPi) * std::exp((x + 0.5) * std::log(t) - t) * s;
}

cd gamma_d(cd x) {
    if (is_nonpos_int(x)) return cd(kInf, 0);
    if (x.real() < 0.5) return kPi / (sinpi(x) * gamma_right(1.0 - x));
    return gamma_right(x);
}

cd rgamma_d(cd x) {
    if (is_nonpos_int(x)) return 0.0;
    if (x.real() < 0.5) return sinpi(x) * gamma_right(1.0 - x) / kPi;
    return 1.0 / gamma_right(x);
}

double gamma_relerr(cd x) {
    double a = cabs(x) + 1.0;
    return kEps * (16.0 + 4.0 * a * (1.0 + std::log(a)));
}

double pow_relerr(cd base, cd e) {
    double l = cabs(std::log(base));
    return kEps * (4.0 + 2.0 * cabs(e) * (1.0 + l));
}

// principal power base^e (base on the negative axis: the sign of the imaginary zero decides the side)
cd cpow(cd base, cd e) {
    if (e == 0.0) return 1.0;
    return std::exp(e * std::log(base));
}

// ---------------------------------------------------------------- Arb helpers

struct Acb {
    acb_t v;
    Acb() { acb_init(v); }
    ~Acb() { acb_clear(v); }
    Acb(const Acb&) = delete;
    Acb& operator=(const Acb&) = delete;
};

void acb_set_cd(acb_t r, cd z) { acb_set_d_d(r, z.real(), z.imag()); }

bool acb_to_cd(const acb_t x, cd& v, double& err) {
    if (!acb_is_finite(x)) return false;
    double re = arf_get_d(arb_midref(acb_realref(x)), ARF_RND_NEAR);
    double im = arf_get_d(arb_midref(acb_imagref(x)), ARF_RND_NEAR);
    double rr = mag_get_d(arb_radref(acb_realref(x)));
    double ri = mag_get_d(arb_radref(acb_imagref(x)));
    v = cd(re, im);
    err = std::hypot(rr, ri) + kEps * cabs(v);
    return std::isfinite(re) && std::isfinite(im);
}

// ---------------------------------------------------------------- constants (Gamma coefficients)

struct Consts {
    // 2F1: 1 - z family (A, B), 1/z family (Ap, Bp), Gamma(c), rGamma(c)
    bool have_cab = false, ok_cab = false, have_ab = false, ok_ab = false, have_c = false;
    cd A, B, Ap, Bp, gc, rgc;
    double eA = 0, eB = 0, eAp = 0, eBp = 0, egc = 0;
    // 1F1 / U / 0F1 / pFq
    bool have_m = false;
    cd ga_b, rga, rgba, rgb;      // Gamma(b), 1/Gamma(a), 1/Gamma(b - a), 1/Gamma(b)
    double e_m = 0;
    bool have_u = false, ok_u = false;
    cd u1, u2;                    // Gamma(1-b)/Gamma(a-b+1), Gamma(b-1)/Gamma(a)
    double e_u = 0;
    bool have_reg = false;
    cd rprod;                     // prod 1/Gamma(b_j)
    double e_reg = 0;
    // q+1Fq: the connection coefficients of the expansion at infinity (DLMF 16.8.8), one per upper parameter
    bool have_inf = false, ok_inf = false;
    std::vector<cd> cinf;
    std::vector<double> einf;
};

// Exact (to double) constants by Arb for parameters shared by a batch.
void arb_consts(Kind kind, int p, int q, const cd* par, Consts& K) {
    const slong prec = 128;
    Acb a, b, c, t, u, r;
    auto get = [](const acb_t x, cd& v, double& e) {
        double err;
        if (!acb_to_cd(x, v, err)) return false;
        e = (cabs(v) > 0 ? err / cabs(v) : 0) + 2 * kEps;
        return true;
    };
    if (kind == k2F1) {
        acb_set_cd(a.v, par[0]);
        acb_set_cd(b.v, par[1]);
        acb_set_cd(c.v, par[2]);
        // Gamma(c), 1/Gamma(c)
        K.have_c = true;
        acb_gamma(t.v, c.v, prec);
        double e;
        if (!get(t.v, K.gc, e)) K.gc = cd(kInf, 0);
        K.egc = 2 * kEps;
        acb_rgamma(t.v, c.v, prec);
        get(t.v, K.rgc, e);
        // A = G(c) G(c-a-b) rG(c-a) rG(c-b);  B = G(c) G(a+b-c) rG(a) rG(b)
        K.have_cab = true;
        K.ok_cab = false;
        if (!exact_int_diff(par[2] - par[0], par[1])) {
            Acb s;
            acb_sub(s.v, c.v, a.v, prec);
            acb_sub(s.v, s.v, b.v, prec);
            acb_gamma(t.v, c.v, prec);
            acb_gamma(u.v, s.v, prec);
            acb_mul(r.v, t.v, u.v, prec);
            acb_sub(u.v, c.v, a.v, prec);
            acb_rgamma(u.v, u.v, prec);
            acb_mul(r.v, r.v, u.v, prec);
            acb_sub(u.v, c.v, b.v, prec);
            acb_rgamma(u.v, u.v, prec);
            acb_mul(r.v, r.v, u.v, prec);
            bool ok1 = get(r.v, K.A, K.eA);
            acb_neg(s.v, s.v);
            acb_gamma(u.v, s.v, prec);
            acb_mul(r.v, t.v, u.v, prec);
            acb_rgamma(u.v, a.v, prec);
            acb_mul(r.v, r.v, u.v, prec);
            acb_rgamma(u.v, b.v, prec);
            acb_mul(r.v, r.v, u.v, prec);
            bool ok2 = get(r.v, K.B, K.eB);
            K.ok_cab = ok1 && ok2;
        }
        // Ap = G(c) G(b-a) rG(b) rG(c-a);  Bp = G(c) G(a-b) rG(a) rG(c-b)
        K.have_ab = true;
        K.ok_ab = false;
        if (!exact_int_diff(par[0], par[1])) {
            Acb s;
            acb_sub(s.v, b.v, a.v, prec);
            acb_gamma(t.v, c.v, prec);
            acb_gamma(u.v, s.v, prec);
            acb_mul(r.v, t.v, u.v, prec);
            acb_rgamma(u.v, b.v, prec);
            acb_mul(r.v, r.v, u.v, prec);
            acb_sub(u.v, c.v, a.v, prec);
            acb_rgamma(u.v, u.v, prec);
            acb_mul(r.v, r.v, u.v, prec);
            bool ok1 = get(r.v, K.Ap, K.eAp);
            acb_neg(s.v, s.v);
            acb_gamma(u.v, s.v, prec);
            acb_mul(r.v, t.v, u.v, prec);
            acb_rgamma(u.v, a.v, prec);
            acb_mul(r.v, r.v, u.v, prec);
            acb_sub(u.v, c.v, b.v, prec);
            acb_rgamma(u.v, u.v, prec);
            acb_mul(r.v, r.v, u.v, prec);
            bool ok2 = get(r.v, K.Bp, K.eBp);
            K.ok_ab = ok1 && ok2;
        }
    } else if (kind == k1F1 || kind == kU || kind == k0F1) {
        cd pa = kind == k0F1 ? cd(0) : par[0];
        cd pb = kind == k0F1 ? par[0] : par[1];
        acb_set_cd(a.v, pa);
        acb_set_cd(b.v, pb);
        K.have_m = true;
        double e;
        acb_gamma(t.v, b.v, prec);
        if (!get(t.v, K.ga_b, e)) K.ga_b = cd(kInf, 0);
        acb_rgamma(t.v, a.v, prec);
        get(t.v, K.rga, e);
        acb_sub(t.v, b.v, a.v, prec);
        acb_rgamma(t.v, t.v, prec);
        get(t.v, K.rgba, e);
        acb_rgamma(t.v, b.v, prec);
        get(t.v, K.rgb, e);
        K.e_m = 2 * kEps;
        if (kind == kU) {
            K.have_u = true;
            K.ok_u = !(pb.imag() == 0 && pb.real() == std::floor(pb.real()));
            if (K.ok_u) {
                acb_sub_ui(t.v, b.v, 1, prec);
                acb_neg(t.v, t.v);  // 1 - b
                acb_gamma(u.v, t.v, prec);
                acb_sub(r.v, a.v, b.v, prec);
                acb_add_ui(r.v, r.v, 1, prec);
                acb_rgamma(r.v, r.v, prec);
                acb_mul(u.v, u.v, r.v, prec);
                double e1, e2;
                bool ok1 = get(u.v, K.u1, e1);
                acb_sub_ui(t.v, b.v, 1, prec);
                acb_gamma(u.v, t.v, prec);
                acb_rgamma(r.v, a.v, prec);
                acb_mul(u.v, u.v, r.v, prec);
                bool ok2 = get(u.v, K.u2, e2);
                K.ok_u = ok1 && ok2;
                K.e_u = std::max(e1, e2);
            }
        }
    }
    if (kind == kPFQ || kind == k2F1 || kind == k1F1 || kind == k0F1) {
        K.have_reg = true;
        acb_one(r.v);
        for (int j = 0; j < q; ++j) {
            acb_set_cd(t.v, par[p + j]);
            acb_rgamma(t.v, t.v, prec);
            acb_mul(r.v, r.v, t.v, prec);
        }
        if (!get(r.v, K.rprod, K.e_reg)) K.rprod = cd(kInf, 0);
    }
    if (kind == kPFQ && p == q + 1) {
        // C_j = prod_(k != j) Gamma(a_k - a_j) / Gamma(a_k) * prod_l Gamma(b_l) / Gamma(b_l - a_j)
        K.have_inf = true;
        K.ok_inf = true;
        for (int j = 0; j < p && K.ok_inf; ++j)
            for (int k = 0; k < p; ++k)
                if (k != j && (exact_int_diff(par[k], par[j]) || int_dist(par[k] - par[j]) < 0.02)) K.ok_inf = false;
        if (K.ok_inf) {
            K.cinf.assign(p, cd(0.0));
            K.einf.assign(p, 0.0);
            for (int j = 0; j < p && K.ok_inf; ++j) {
                acb_one(r.v);
                acb_set_cd(a.v, par[j]);
                for (int k = 0; k < p; ++k) {
                    if (k == j) continue;
                    acb_set_cd(b.v, par[k]);
                    acb_sub(t.v, b.v, a.v, prec);
                    acb_gamma(t.v, t.v, prec);
                    acb_mul(r.v, r.v, t.v, prec);
                    acb_rgamma(t.v, b.v, prec);
                    acb_mul(r.v, r.v, t.v, prec);
                }
                for (int l = 0; l < q; ++l) {
                    acb_set_cd(b.v, par[p + l]);
                    acb_gamma(t.v, b.v, prec);
                    acb_mul(r.v, r.v, t.v, prec);
                    acb_sub(t.v, b.v, a.v, prec);
                    acb_rgamma(t.v, t.v, prec);
                    acb_mul(r.v, r.v, t.v, prec);
                }
                if (!get(r.v, K.cinf[j], K.einf[j])) K.ok_inf = false;
            }
        }
    }
}

void ensure_c(const cd* par, Consts& K) {
    if (K.have_c) return;
    K.have_c = true;
    K.gc = gamma_d(par[2]);
    K.rgc = rgamma_d(par[2]);
    K.egc = gamma_relerr(par[2]);
}

void ensure_cab(const cd* par, Consts& K) {
    if (K.have_cab) return;
    K.have_cab = true;
    cd a = par[0], b = par[1], c = par[2];
    ensure_c(par, K);
    cd s = c - a - b;
    if (is_nonpos_int(s) || is_nonpos_int(-s)) {
        K.ok_cab = false;
        return;
    }
    cd gs = gamma_d(s), gms = gamma_d(-s);
    K.A = K.gc * gs * rgamma_d(c - a) * rgamma_d(c - b);
    K.B = K.gc * gms * rgamma_d(a) * rgamma_d(b);
    K.eA = K.egc + gamma_relerr(s) + gamma_relerr(c - a) + gamma_relerr(c - b);
    K.eB = K.egc + gamma_relerr(s) + gamma_relerr(a) + gamma_relerr(b);
    K.ok_cab = std::isfinite(cabs(K.A)) && std::isfinite(cabs(K.B));
}

void ensure_ab(const cd* par, Consts& K) {
    if (K.have_ab) return;
    K.have_ab = true;
    cd a = par[0], b = par[1], c = par[2];
    ensure_c(par, K);
    cd d = b - a;
    if (is_nonpos_int(d) || is_nonpos_int(-d)) {
        K.ok_ab = false;
        return;
    }
    K.Ap = K.gc * gamma_d(d) * rgamma_d(b) * rgamma_d(c - a);
    K.Bp = K.gc * gamma_d(-d) * rgamma_d(a) * rgamma_d(c - b);
    K.eAp = K.egc + gamma_relerr(d) + gamma_relerr(b) + gamma_relerr(c - a);
    K.eBp = K.egc + gamma_relerr(d) + gamma_relerr(a) + gamma_relerr(c - b);
    K.ok_ab = std::isfinite(cabs(K.Ap)) && std::isfinite(cabs(K.Bp));
}

void ensure_m(cd a, cd b, Consts& K) {
    if (K.have_m) return;
    K.have_m = true;
    K.ga_b = gamma_d(b);
    K.rga = rgamma_d(a);
    K.rgba = rgamma_d(b - a);
    K.rgb = rgamma_d(b);
    K.e_m = gamma_relerr(a) + gamma_relerr(b) + gamma_relerr(b - a);
}

// |fl(x + y) - (x + y)|, exactly (TwoSum on each part)
double sum_rounding(cd x, cd y) {
    auto two = [](double p, double q) {
        double s = p + q, bp = s - p;
        return std::fabs((p - (s - bp)) + (q - bp));
    };
    return std::hypot(two(x.real(), y.real()), two(x.imag(), y.imag()));
}

// relative error of Gamma(x) or 1/Gamma(x) caused by an absolute error dx of the argument: dx |psi(x)|, with
// |psi(x)| <= log(|x| + 3) + 2 + pi + 1/dist(x, nonpositive integers) (the reflection formula near the poles)
double gamma_arg_relerr(cd x, double dx) {
    if (dx == 0) return 0;
    double pole = x.real() < 0.5 ? 1.0 / std::max(int_dist(x), 1e-300) : 0.0;
    return dx * (std::log(cabs(x) + 3.0) + 2.0 + kPi + pole);
}

void ensure_u(cd a, cd b, Consts& K) {
    if (K.have_u) return;
    K.have_u = true;
    K.ok_u = !(b.imag() == 0 && b.real() == std::floor(b.real()));
    if (!K.ok_u) return;
    K.u1 = gamma_d(1.0 - b) * rgamma_d(a - b + 1.0);
    K.u2 = gamma_d(b - 1.0) * rgamma_d(a);
    K.e_u = gamma_relerr(1.0 - b) + gamma_relerr(a - b + 1.0) + gamma_relerr(b - 1.0) + gamma_relerr(a);
    // the shifted arguments are rounded: near a pole of Gamma that dominates
    K.e_u += gamma_arg_relerr(1.0 - b, sum_rounding(1.0, -b)) + gamma_arg_relerr(b - 1.0, sum_rounding(b, -1.0)) +
             gamma_arg_relerr(a - b + 1.0, sum_rounding(a, -b) + sum_rounding(a - b, 1.0));
    K.ok_u = std::isfinite(cabs(K.u1)) && std::isfinite(cabs(K.u2));
}

void ensure_reg(int p, int q, const cd* par, Consts& K) {
    if (K.have_reg) return;
    K.have_reg = true;
    K.rprod = 1.0;
    K.e_reg = 0;
    for (int j = 0; j < q; ++j) {
        K.rprod *= rgamma_d(par[p + j]);
        K.e_reg += gamma_relerr(par[p + j]);
    }
}

// ---------------------------------------------------------------- series

// 2F1(a, b; c; w) by its power series, with the rounding/tail estimate.
Val series21(cd a, cd b, cd c, cd w, int maxterms = 4000) {
    Val r;
    cd t = 1.0, s = 1.0;
    double A = 6.0;
    double aw = cabs(w);
    if (w == 0.0) return Val{1.0, 0.0};
    for (int k = 0; k < maxterms; ++k) {
        double dk = k;
        cd num = (a + dk) * (b + dk);
        if (num == 0.0) return Val{s, kEps * A};  // terminating
        cd den = (c + dk) * (dk + 1.0);
        if (den == 0.0) return r;  // pole
        t *= num / den * w;
        s += t;
        double at = cabs(t);
        A += at * (6.0 + 2.0 * dk);
        if (k >= 2) {
            double rn = cabs((a + (dk + 1)) * (b + (dk + 1)) / ((c + (dk + 1)) * (dk + 2.0))) * aw;
            double rr = std::max(rn, aw);
            if (rr < 1.0) {
                double tail = at * rr / (1.0 - rr);
                double as = cabs(s);
                if (tail <= 0.25 * kEps * as || (as == 0 && at == 0)) return Val{s, kEps * A + tail};
            }
        }
    }
    return r;
}

// generic pFq series (p, q small); upper a[0..p), lower b[0..q)
Val series_pq(const cd* a, int p, const cd* b, int q, cd w, int maxterms = 6000) {
    Val r;
    if (w == 0.0) return Val{1.0, 0.0};
    cd t = 1.0, s = 1.0;
    double A = 2.0;
    double aw = cabs(w);
    double wk = 0.5 * (p + q + 1);
    for (int k = 0; k < maxterms; ++k) {
        double dk = k;
        cd num = 1.0, den = dk + 1.0;
        for (int i = 0; i < p; ++i) num *= (a[i] + dk);
        if (num == 0.0) return Val{s, kEps * A};
        for (int j = 0; j < q; ++j) den *= (b[j] + dk);
        if (den == 0.0) return r;
        t *= num / den * w;
        s += t;
        double at = cabs(t);
        A += at * (2.0 + wk * dk);
        if (k >= 2) {
            cd num1 = 1.0, den1 = dk + 2.0;
            for (int i = 0; i < p; ++i) num1 *= (a[i] + (dk + 1));
            for (int j = 0; j < q; ++j) den1 *= (b[j] + (dk + 1));
            double rn = cabs(num1 / den1) * aw;
            double rr = (p == q + 1) ? std::max(rn, aw) : rn;
            if (p > q + 1) rr = std::max(rr, 2.0);
            if (rr < 0.75) {
                double tail = at * rr / (1.0 - rr);
                double as = cabs(s);
                if (tail <= 0.25 * kEps * as || (as == 0 && at == 0)) return Val{s, kEps * A + tail};
            }
        }
    }
    return r;
}

Val series11(cd a, cd b, cd z) {
    cd up[1] = {a}, lo[1] = {b};
    return series_pq(up, 1, lo, 1, z);
}

// An asymptotic series sum_s c_s with c_{s+1}/c_s = ratio(s): summed while the terms decrease; the error is
// `factor` times the first omitted term (exact when the series terminates).
template <class Ratio>
Val asymptotic_sum(Ratio ratio, double factor, int maxterms = 400) {
    cd t = 1.0, s = 1.0;
    double A = 2.0;
    double prev = 1.0;
    for (int k = 0; k < maxterms; ++k) {
        cd rho = ratio(k);
        if (rho == 0.0) return Val{s, kEps * A};
        cd tn = t * rho;
        double atn = cabs(tn);
        if (atn >= prev && k > 0) return Val{s, kEps * A + factor * prev};  // terms start growing
        if (atn <= 0.1 * kEps * cabs(s)) return Val{s, kEps * A + factor * atn};
        t = tn;
        s += t;
        A += atn * (2.0 + 2.0 * k);
        prev = atn;
    }
    return Val{s, kEps * A + factor * prev};
}

// ---------------------------------------------------------------- 2F1

// One Taylor step of the Gauss ODE from x by h, acting on the jet (y0, y1) = (F, F') with error (e0, e1).
bool ode_step(cd a, cd b, cd c, cd x, cd h, cd& y0, cd& y1, double& e0, double& e1) {
    cd p0 = x * (1.0 - x), p1 = 1.0 - 2.0 * x, q0 = c - (a + b + 1.0) * x, q1 = -(a + b + 1.0), R = -a * b;
    cd h2 = h * h;
    double ah = cabs(h);
    cd T[2][2];
    double AT[2][2];
    for (int col = 0; col < 2; ++col) {
        cd g0 = col == 0 ? cd(1.0) : cd(0.0);
        cd g1 = col == 0 ? cd(0.0) : h;
        cd S = g0 + g1, D = g1;
        double aS = cabs(g0) * 2 + cabs(g1) * 3, aD = cabs(g1) * 3;
        bool conv = false;
        int n = 0;
        double tail = 0;
        for (; n < 800; ++n) {
            double dn = n;
            cd g2 = -((p1 * (dn * (dn + 1)) + q0 * (dn + 1)) * g1 * h + (-(dn * (dn - 1)) + q1 * dn + R) * g0 * h2) /
                    (p0 * ((dn + 1) * (dn + 2)));
            S += g2;
            D += (dn + 2) * g2;
            double ag2 = cabs(g2);
            aS += ag2 * (3.0 + 2.0 * dn);
            aD += ag2 * (dn + 2) * (3.0 + 2.0 * dn);
            double small = (cabs(g1) + ag2) * (dn + 3);
            if (n >= 4 && small <= 0.05 * kEps * std::max(cabs(S) + cabs(D), 1e-300)) {
                tail = 4 * small;
                conv = true;
                break;
            }
            g0 = g1;
            g1 = g2;
        }
        if (!conv) return false;
        T[0][col] = S;
        T[1][col] = D / h;
        AT[0][col] = aS + tail;
        AT[1][col] = (aD + tail) / ah;
    }
    cd n0 = T[0][0] * y0 + T[0][1] * y1;
    cd n1 = T[1][0] * y0 + T[1][1] * y1;
    double ay0 = cabs(y0), ay1 = cabs(y1);
    double ne0 = cabs(T[0][0]) * e0 + cabs(T[0][1]) * e1 + kEps * (AT[0][0] * ay0 + AT[0][1] * ay1 + 2 * cabs(n0));
    double ne1 = cabs(T[1][0]) * e0 + cabs(T[1][1]) * e1 + kEps * (AT[1][0] * ay0 + AT[1][1] * ay1 + 2 * cabs(n1));
    y0 = n0;
    y1 = n1;
    e0 = ne0;
    e1 = ne1;
    return std::isfinite(e0) && std::isfinite(e1);
}

double dist_point_segment(cd p, cd s0, cd s1) {
    cd d = s1 - s0;
    double L2 = std::norm(d);
    if (L2 == 0) return cabs(p - s0);
    double t = ((p - s0) * std::conj(d)).real() / L2;
    t = std::clamp(t, 0.0, 1.0);
    return cabs(p - (s0 + t * d));
}

// Taylor transport of the Gauss ODE from s0 = 0.45 z/|z| (direct series) to z; the path passes 1 on the side of
// Im z (below for z on the cut: continuous from below), so the value is the principal branch.
Val ode21(cd a, cd b, cd c, cd z) {
    Val r;
    double rz = cabs(z);
    cd s0 = rz > 0.45 ? z * (0.45 / rz) : z;
    if (s0.imag() == 0 && z.imag() == 0 && std::signbit(z.imag())) s0 = cd(s0.real(), -0.0);
    Val F0 = series21(a, b, c, s0);
    if (!F0.ok()) return r;
    cd y0 = F0.v, y1 = 0.0;
    double e0 = F0.err, e1 = 0.0;
    cd ab = a * b;
    if (ab != 0.0) {
        Val D0 = series21(a + 1.0, b + 1.0, c + 1.0, s0);
        if (!D0.ok()) return r;
        cd f = ab / c;
        y1 = f * D0.v;
        e1 = cabs(f) * D0.err + 4 * kEps * cabs(y1);
    }
    if (s0 == z) return Val{y0, e0};
    double sigma = std::signbit(z.imag()) ? -1.0 : 1.0;
    cd wps[2];
    int nw = 0;
    if (z.real() > 1.0 && dist_point_segment(1.0, s0, z) < 0.4) wps[nw++] = cd(1.0, 0.5 * sigma);
    wps[nw++] = z;
    cd cur = s0;
    int steps = 0;
    for (int w = 0; w < nw; ++w) {
        cd target = wps[w];
        while (true) {
            cd h = target - cur;
            double R = std::min(cabs(cur), cabs(cur - 1.0));
            double hmax = 0.5 * R;
            double ah = cabs(h);
            bool last = ah <= hmax;
            if (!last) h *= hmax / ah;
            if (!ode_step(a, b, c, cur, h, y0, y1, e0, e1)) return r;
            if (++steps > 600) return r;
            {
                // the jet sits at cur + h exactly, the next centre is fl(cur + h): position drift times the slope
                cd x1 = cur + h;
                double dpos = 2.0 * kEps * cabs(x1);
                cd y2 = (a * b * y0 - (c - (a + b + 1.0) * x1) * y1) / (x1 * (1.0 - x1));
                e0 += dpos * cabs(y1);
                e1 += dpos * cabs(y2);
            }
            if (last) {
                cur = target;
                break;
            }
            cur += h;
        }
    }
    return Val{y0, 2.0 * e0};  // safety factor: the propagation through |T| is an estimate
}

struct Point {
    cd v;
    double err;
    int8_t status;
    int8_t method;
};

Val tf_pair(cd C1, double eC1, cd P1, double eP1, const Val& S1, cd C2, double eC2, cd P2, double eP2,
            const Val& S2) {
    Val r;
    cd t1 = C1 == 0.0 ? cd(0.0) : C1 * P1 * S1.v;
    cd t2 = C2 == 0.0 ? cd(0.0) : C2 * P2 * S2.v;
    double e = 0;
    if (C1 != 0.0) {
        if (!S1.ok()) return r;
        e += cabs(C1 * P1) * S1.err + cabs(t1) * (eC1 + eP1 + 3 * kEps);
    }
    if (C2 != 0.0) {
        if (!S2.ok()) return r;
        e += cabs(C2 * P2) * S2.err + cabs(t2) * (eC2 + eP2 + 3 * kEps);
    }
    cd v = t1 + t2;
    return Val{v, e + kEps * cabs(v)};
}

Val f21_method(int m, cd a, cd b, cd c, cd z, const cd* par, Consts& K) {
    Val none;
    switch (m) {
        case mDirect:
            return series21(a, b, c, z);
        case mPfaff: {
            // (1-z)^(-a) F(a, c-b; c; w) or (1-z)^(-b) F(c-a, b; c; w): the form with the smaller numerator
            // parameters (bounded when a and c grow together, as in Appell sums)
            cd w = z / (z - 1.0);
            bool second = cabs(c - a) * cabs(b) < cabs(a) * cabs(c - b);
            cd e = second ? -b : -a;
            Val S = second ? series21(c - a, b, c, w) : series21(a, c - b, c, w);
            cd P = cpow(1.0 - z, e);
            if (!S.ok()) return none;
            return Val{P * S.v, cabs(P) * S.err + cabs(P * S.v) * (pow_relerr(1.0 - z, e) + 2 * kEps)};
        }
        case mOneMinusZ: {
            ensure_cab(par, K);
            if (!K.ok_cab) return none;
            cd w = 1.0 - z, s = c - a - b;
            Val S1 = K.A == 0.0 ? Val{0.0, 0.0} : series21(a, b, 1.0 - s, w);
            Val S2 = K.B == 0.0 ? Val{0.0, 0.0} : series21(c - a, c - b, s + 1.0, w);
            cd P2 = cpow(w, s);
            return tf_pair(K.A, K.eA, 1.0, 0.0, S1, K.B, K.eB, P2, pow_relerr(w, s), S2);
        }
        case mOneMinusInvZ: {
            ensure_cab(par, K);
            if (!K.ok_cab) return none;
            cd w = 1.0 - 1.0 / z, s = c - a - b;
            Val S1 = K.A == 0.0 ? Val{0.0, 0.0} : series21(a, a - c + 1.0, 1.0 - s, w);
            Val S2 = K.B == 0.0 ? Val{0.0, 0.0} : series21(c - a, 1.0 - a, s + 1.0, w);
            cd P1 = cpow(z, -a);
            cd P2 = cpow(1.0 - z, s) * cpow(z, a - c);
            return tf_pair(K.A, K.eA, P1, pow_relerr(z, -a), S1, K.B, K.eB, P2,
                           pow_relerr(1.0 - z, s) + pow_relerr(z, a - c), S2);
        }
        case mInvZ: {
            ensure_ab(par, K);
            if (!K.ok_ab) return none;
            cd w = 1.0 / z, mz = -z;
            Val S1 = K.Ap == 0.0 ? Val{0.0, 0.0} : series21(a, a - c + 1.0, a - b + 1.0, w);
            Val S2 = K.Bp == 0.0 ? Val{0.0, 0.0} : series21(b, b - c + 1.0, b - a + 1.0, w);
            return tf_pair(K.Ap, K.eAp, cpow(mz, -a), pow_relerr(mz, -a), S1, K.Bp, K.eBp, cpow(mz, -b),
                           pow_relerr(mz, -b), S2);
        }
        case mInvOneMinusZ: {
            ensure_ab(par, K);
            if (!K.ok_ab) return none;
            cd omz = 1.0 - z, w = 1.0 / omz;
            Val S1 = K.Ap == 0.0 ? Val{0.0, 0.0} : series21(a, c - b, a - b + 1.0, w);
            Val S2 = K.Bp == 0.0 ? Val{0.0, 0.0} : series21(b, c - a, b - a + 1.0, w);
            return tf_pair(K.Ap, K.eAp, cpow(omz, -a), pow_relerr(omz, -a), S1, K.Bp, K.eBp, cpow(omz, -b),
                           pow_relerr(omz, -b), S2);
        }
        case mODE:
            return ode21(a, b, c, z);
    }
    return none;
}

// candidate order for a point: cheapest convergent representation first, the ODE as the general fallback
int f21_candidates(cd a, cd b, cd c, cd z, int* out) {
    struct Cand {
        int m;
        double cost;
    };
    Cand cs[7];
    int n = 0;
    double rz = cabs(z);
    double dcab = int_dist(c - a - b), dab = int_dist(a - b);
    constexpr double kDeg = 0.02;  // closer: Gamma poles cancel catastrophically (the estimate sees it)
    auto add = [&](int m, double w, double mult) {
        if (w < 0.92) cs[n++] = Cand{m, mult * kLnEps / std::log(std::max(w, 1e-300))};
    };
    add(mDirect, rz, 1.0);
    add(mPfaff, cabs(z / (z - 1.0)), 1.05);
    if (dcab > kDeg) {
        add(mOneMinusZ, cabs(1.0 - z), 2.2);
        add(mOneMinusInvZ, cabs(1.0 - 1.0 / z), 2.4);
    }
    if (dab > kDeg) {
        add(mInvZ, 1.0 / rz, 2.2);
        add(mInvOneMinusZ, 1.0 / cabs(1.0 - z), 2.3);
    }
    cs[n++] = Cand{mODE, 420.0};
    std::sort(cs, cs + n, [](const Cand& x, const Cand& y) { return x.cost < y.cost; });
    for (int i = 0; i < n; ++i) out[i] = cs[i].m;
    return n;
}

Point f21_point(const cd* par, cd z, const Options& opt, Consts& K) {
    cd a = par[0], b = par[1], c = par[2];
    if (z.imag() == 0 && z.real() > 1.0) z = cd(z.real(), -0.0);  // the cut: continuous from below
    if (is_nonpos_int(c) || z == 1.0) return {0.0, kInf, kInexact, mNone};  // Arb decides (as the core does)
    if (z == 0.0) {
        if (!opt.regularized) return {1.0, 0.0, kFast, mExact};
        ensure_c(par, K);
        return {K.rgc, cabs(K.rgc) * K.egc, kFast, mExact};
    }
    Val best;
    int bm = mNone;
    long n;
    if ((is_nonpos_int(a, &n) || is_nonpos_int(b, &n)) && opt.force_method < 0) {
        best = series21(a, b, c, z, 1 << 20);
        bm = mTerminating;
    } else {
        int cand[8];
        int nc;
        if (opt.force_method >= 0) {
            cand[0] = opt.force_method;
            nc = 1;
        } else {
            nc = f21_candidates(a, b, c, z, cand);
        }
        for (int i = 0; i < nc && i < 3; ++i) {
            Val v = f21_method(cand[i], a, b, c, z, par, K);
            if (v.ok() && (!best.ok() || v.rel() < best.rel())) {
                best = v;
                bm = cand[i];
            }
            if (best.ok() && best.rel() <= opt.tol) break;
        }
    }
    if (!best.ok()) return {0.0, kInf, kInexact, (int8_t)bm};
    if (opt.regularized) {
        ensure_c(par, K);
        best.err = cabs(K.rgc) * best.err + cabs(best.v * K.rgc) * (K.egc + kEps);
        best.v *= K.rgc;
    }
    return {best.v, best.err, best.rel() <= opt.tol ? kFast : kInexact, (int8_t)bm};
}

// ---------------------------------------------------------------- 1F1, U, 0F1

// regularized M~(a, b, z) for large |z| (DLMF 13.7.2), times Gamma(b) unless regularized
Val m_asymptotic(cd a, cd b, cd z, bool reg, Consts& K) {
    ensure_m(a, b, K);
    // the first omitted term underestimates the remainder of these divergent series by up to ~4 on the H-B01-style
    // corpus, worst on the Stokes line ph z = pi: factor 100 -- accepted only with a wide margin
    Val S1 = asymptotic_sum([&](int s) { return (1.0 - a + double(s)) * (b - a + double(s)) / (double(s + 1) * z); },
                            100.0);
    cd mz = -z;
    Val S2 = asymptotic_sum([&](int s) { return (a + double(s)) * (a - b + 1.0 + double(s)) / (double(s + 1) * mz); },
                            100.0);
    double sg = std::signbit(z.imag()) ? -1.0 : 1.0;
    cd P1 = std::exp(z) * cpow(z, a - b) * K.rga;
    cd P2 = std::exp(cd(0, sg * kPi) * a) * cpow(z, -a) * K.rgba;
    double e1 = kEps * (4 + cabs(z)) + pow_relerr(z, a - b) + K.e_m;
    double e2 = kEps * (4 + kPi * cabs(a)) + pow_relerr(z, -a) + K.e_m;
    Val v = tf_pair(K.rga == 0.0 ? cd(0.0) : cd(1.0), e1, P1, 0.0, S1, K.rgba == 0.0 ? cd(0.0) : cd(1.0), e2, P2,
                    0.0, S2);
    if (!v.ok()) return v;
    if (!reg) {
        v.err = cabs(K.ga_b) * v.err + cabs(v.v * K.ga_b) * (K.e_m + kEps);
        v.v *= K.ga_b;
    }
    return v;
}

Point f11_point(const cd* par, cd z, const Options& opt, Consts& K) {
    cd a = par[0], b = par[1];
    auto finish = [&](Val v, int m) -> Point {
        if (!v.ok()) return {0.0, kInf, kInexact, (int8_t)m};
        return {v.v, v.err, v.rel() <= opt.tol ? kFast : kInexact, (int8_t)m};
    };
    auto reg = [&](Val v) {
        if (!opt.regularized || !v.ok()) return v;
        ensure_m(a, b, K);
        v.err = cabs(K.rgb) * v.err + cabs(v.v * K.rgb) * (K.e_m + kEps);
        v.v *= K.rgb;
        return v;
    };
    if (is_nonpos_int(b)) return {0.0, kInf, kInexact, mNone};
    if (z == 0.0) {
        if (!opt.regularized) return {1.0, 0.0, kFast, mExact};
        ensure_m(a, b, K);
        return {K.rgb, cabs(K.rgb) * K.e_m, kFast, mExact};
    }
    if (is_nonpos_int(a)) return finish(reg(series11(a, b, z)), mTerminating);
    double rz = cabs(z);
    double rasy = 24.0 + 2.0 * (cabs(a) + cabs(b));
    Val best;
    int bm = mNone;
    if (rz >= rasy) {
        best = m_asymptotic(a, b, z, opt.regularized, K);
        bm = mAsymptotic;
        if (best.ok() && best.rel() <= opt.tol) return finish(best, bm);
    }
    if (rz <= 2.5 * rasy) {
        Val v;
        int m;
        if (z.real() < 0) {
            Val s = series11(b - a, b, -z);
            cd e = std::exp(z);
            v = s.ok() ? Val{e * s.v, cabs(e) * s.err + cabs(e * s.v) * kEps * (3 + cabs(z))} : s;
            m = mKummer;
        } else {
            v = series11(a, b, z);
            m = mDirect;
        }
        v = reg(v);
        if (v.ok() && (!best.ok() || v.rel() < best.rel())) {
            best = v;
            bm = m;
        }
    }
    return finish(best, bm);
}

// U(a, b, z) for large |z| (DLMF 13.7.3): z^-a sum_s (a)_s (a1)_s / s! (-z)^-s with a1 = a - b + 1; `factor` times
// the first omitted term estimates the remainder.
Val u_asym(cd a, cd a1, cd z, double factor) {
    cd mz = -z;
    Val S = asymptotic_sum([&](int s) { return (a + double(s)) * (a1 + double(s)) / (double(s + 1) * mz); }, factor);
    if (!S.ok()) return S;
    cd P = cpow(z, -a);
    return Val{P * S.v, cabs(P) * S.err + cabs(P * S.v) * (pow_relerr(z, -a) + 2 * kEps)};
}

double u_asym_factor(cd z) { return std::fabs(std::arg(z)) <= kPi / 2 ? 16.0 : 100.0; }

// One Taylor step of Kummer's equation z w'' + (b - z) w' - a w = 0 from x by h: the transfer matrix T of the jet
// (w, w') and the rounding / truncation error (E0, E1) of applying it to the jet (y0, y1), with the term weights of
// ode_step (the series at x converges for |h| < |x|). The jet is advanced in place.
struct KummerStep {
    cd T[2][2];
    double E0, E1;
};

bool kummer_step(cd a, cd b, cd x, cd h, cd& y0, cd& y1, KummerStep& st) {
    cd q0 = b - x;
    cd h2 = h * h;
    double ah = cabs(h);
    double AT[2][2];
    for (int col = 0; col < 2; ++col) {
        cd g0 = col == 0 ? cd(1.0) : cd(0.0);
        cd g1 = col == 0 ? cd(0.0) : h;
        cd S = g0 + g1, D = g1;
        double aS = cabs(g0) * 2 + cabs(g1) * 3, aD = cabs(g1) * 3;
        bool conv = false;
        double tail = 0;
        for (int n = 0; n < 800; ++n) {
            double dn = n;
            // c_{n+2} = -[(n+1)(n+b-x) c_{n+1} - (n+a) c_n] / (x (n+1)(n+2)), scaled g_n = c_n h^n
            cd g2 = -((dn + 1) * (dn + q0) * g1 * h - (dn + a) * g0 * h2) / (x * ((dn + 1) * (dn + 2)));
            S += g2;
            D += (dn + 2) * g2;
            double ag2 = cabs(g2);
            aS += ag2 * (3.0 + 2.0 * dn);
            aD += ag2 * (dn + 2) * (3.0 + 2.0 * dn);
            double small = (cabs(g1) + ag2) * (dn + 3);
            if (n >= 4 && small <= 0.05 * kEps * std::max(cabs(S) + cabs(D), 1e-300)) {
                tail = 4 * small;
                conv = true;
                break;
            }
            g0 = g1;
            g1 = g2;
        }
        if (!conv) return false;
        st.T[0][col] = S;
        st.T[1][col] = D / h;
        AT[0][col] = aS + tail;
        AT[1][col] = (aD + tail) / ah;
    }
    cd n0 = st.T[0][0] * y0 + st.T[0][1] * y1;
    cd n1 = st.T[1][0] * y0 + st.T[1][1] * y1;
    double ay0 = cabs(y0), ay1 = cabs(y1);
    st.E0 = kEps * (AT[0][0] * ay0 + AT[0][1] * ay1 + 2 * cabs(n0));
    st.E1 = kEps * (AT[1][0] * ay0 + AT[1][1] * ay1 + 2 * cabs(n1));
    y0 = n0;
    y1 = n1;
    return std::isfinite(st.E0) && std::isfinite(st.E1) && std::isfinite(cabs(n0)) && std::isfinite(cabs(n1));
}

constexpr double kKummerStep = 2.0;  // step cap: the e^z solution makes the Taylor terms grow like |h|^n / n!

// Taylor transport of the jet of U along the segment z0 -> z (both on one ray from 0, so the path never meets the
// singular point or the cut). Error: every local error (E0, E1), and the anchor error (e0, e1), is carried to z by
// the product of the later transfer matrices -- computed backwards as the first row of T_N ... T_k --, not by the
// product of their absolute values: that would let the solution that shrinks along the path (U decreasing like
// |z|^-a inward, or the e^z solution) inflate the relative error of the other. Safety factor 2 as for the Gauss ODE.
Val kummer_transport(cd a, cd b, cd z0, cd z, cd y0, double e0, cd y1, double e1) {
    Val r;
    std::vector<KummerStep> steps;
    steps.reserve(32);
    cd cur = z0;
    while (true) {
        if (steps.size() > 400) return r;
        cd h = z - cur;
        double hmax = std::min(0.5 * cabs(cur), kKummerStep);
        double ah = cabs(h);
        bool last = ah <= hmax;
        if (!last) h *= hmax / ah;
        KummerStep st;
        if (!kummer_step(a, b, cur, h, y0, y1, st)) return r;
        if (!last) {
            cd x1 = cur + h;
            double dpos = 2.0 * kEps * cabs(x1);  // the jet sits at cur + h, the next centre is fl(cur + h)
            cd y2 = (a * y0 - (b - x1) * y1) / x1;
            st.E0 += dpos * cabs(y1);
            st.E1 += dpos * cabs(y2);
            cur = x1;
        }
        steps.push_back(st);
        if (last) break;
    }
    cd r0 = 1.0, r1 = 0.0;  // first row of the product of the transfer matrices after the current step
    double err = 0;
    for (size_t k = steps.size(); k-- > 0;) {
        const KummerStep& st = steps[k];
        err += cabs(r0) * st.E0 + cabs(r1) * st.E1;
        cd n0 = r0 * st.T[0][0] + r1 * st.T[1][0];
        cd n1 = r0 * st.T[0][1] + r1 * st.T[1][1];
        r0 = n0;
        r1 = n1;
    }
    err += cabs(r0) * e0 + cabs(r1) * e1;
    // the backward products are themselves rounded: a relative eps per step on the bound
    err *= 1.0 + 4.0 * kEps * (double)steps.size();
    if (!std::isfinite(err)) return r;
    return Val{y0, 2.0 * err};
}

// Inward route: the jet (U, U' = -a U(a+1, b+1, .)) from the asymptotic series at z0 = R z/|z| far enough out for
// the anchor to sit below tol / 5, transported in to z. Stable for Re z >= 0, where the other solution (~ e^z)
// decays inwards, so errors in its direction shrink relative to U.
Val u_inward(cd a, cd b, cd a1, cd z, double tol) {
    Val none;
    double rz = cabs(z);
    double R = std::max(36.0, 2.5 * (cabs(a) + cabs(a1)) + 14.0);
    for (int tries = 0; tries < 3; ++tries, R *= 1.5) {
        if (rz >= R) continue;
        cd z0 = z * (R / rz);
        double f = u_asym_factor(z0);
        Val U0 = u_asym(a, a1, z0, f);
        if (!U0.ok() || U0.rel() > 0.2 * tol) continue;
        Val V0 = u_asym(a + 1.0, a1, z0, f);
        if (!V0.ok()) continue;
        V0.err += cabs(V0.v) * kEps * cabs(a + 1.0) * (4.0 + cabs(std::log(z0)));  // rounding of a + 1
        if (V0.rel() > 0.2 * tol) continue;
        cd y1 = -a * V0.v;
        return kummer_transport(a, b, z0, z, U0.v, U0.err, y1, cabs(a) * V0.err + 2 * kEps * cabs(y1));
    }
    return none;
}

constexpr double kOutwardRadius = 4.0;

// Outward route: the jet from the connection formula (DLMF 13.2.42, and U' = -a U(a+1, b+1, .) through the same
// constants) at z0 = 4 z/|z|, transported out to z. Stable for Re z < 0, where U is the dominant solution and the
// other one (~ e^z) decays outwards. Needs b not an integer.
Val u_outward(cd a, cd b, cd a1, cd z, Consts& K) {
    Val none;
    double rz = cabs(z);
    if (rz <= kOutwardRadius || rz > kOutwardRadius + 150.0 * kKummerStep) return none;
    ensure_u(a, b, K);
    if (!K.ok_u) return none;
    cd z0 = z * (kOutwardRadius / rz);
    Val U0 = tf_pair(K.u1, K.e_u, 1.0, 0.0, series11(a, b, z0), K.u2, K.e_u, cpow(z0, 1.0 - b),
                     pow_relerr(z0, 1.0 - b), series11(a1, 2.0 - b, z0));
    if (!U0.ok()) return none;
    // U' = (a/b) Gamma(1-b)/Gamma(a1) M(a+1, b+1, z) - (b-1) Gamma(b-1)/Gamma(a) z^-b M(a1, 1-b, z)
    Val D0 = tf_pair(K.u1 * (a / b), K.e_u + 2 * kEps, 1.0, 0.0, series11(a + 1.0, b + 1.0, z0),
                     -(b - 1.0) * K.u2, K.e_u + 2 * kEps, cpow(z0, -b), pow_relerr(z0, -b),
                     series11(a1, 1.0 - b, z0));
    if (!D0.ok()) return none;
    return kummer_transport(a, b, z0, z, U0.v, U0.err, D0.v, D0.err);
}

Val u_value(cd a, cd b, cd z, const Options& opt, Consts& K, bool reflect, int& bm);

// Reflection route for Re z < 0: DLMF 13.2.41 solved for U, with sigma = +1 for Im z >= 0 and -1 below,
//   U(a, b, z) = Gamma(b - a) e^(-sigma pi i a) [M~(a, b, z) - e^(-sigma pi i (b - a)) e^z U(b - a, b, -z) / Gamma(a)].
// There M~ (Kummer's transformation or its asymptotics) is dominated by its U part and the subtracted e^z solution
// is the small one, so nothing cancels; U(b - a, b, -z) lies in the right half-plane (asymptotics, connection or the
// inward route). Any b; needs b - a not a nonpositive integer.
Val u_reflect(cd a, cd b, cd z, const Options& opt, Consts& K) {
    Val none;
    ensure_m(a, b, K);
    if (K.rgba == 0.0 || !std::isfinite(cabs(K.rgba)) || !std::isfinite(cabs(K.rga))) return none;
    Point m;
    long nb;
    if (is_nonpos_int(b, &nb)) {
        if (nb > 60) return none;
        // DLMF 13.2.5 and Kummer's transformation: M~(a, -n, z) = (a)_(n+1) z^(n+1) / (n+1)! e^z M(1 - a, n + 2, -z).
        // Not M(a + n + 1, n + 2, z): rounding a + n + 1 would perturb the difference of the parameters, to which M
        // is sensitive when it is small. The rounding of 1 - a (relative) costs eps |1 - a| d(log M)/d(param).
        Options mo = opt;
        mo.regularized = false;
        cd par[2] = {1.0 - a, double(nb + 2)};
        Consts K3;
        m = f11_point(par, -z, mo, K3);
        cd c = std::exp(z);
        for (long k = 0; k <= nb; ++k) c *= (a + double(k)) * z / double(k + 1);
        m.err = cabs(c) * m.err + cabs(c * m.v) * kEps *
                                      (4.0 + cabs(z) + 3.0 * double(nb + 1) + cabs(1.0 - a) * (4.0 + cabs(std::log(-z))));
        m.v *= c;
    } else {
        Options ro = opt;
        ro.regularized = true;
        cd par[2] = {a, b};
        m = f11_point(par, z, ro, K);
    }
    if (!std::isfinite(m.err) || !std::isfinite(cabs(m.v))) return none;
    Consts K2;
    int m2;
    Val W = u_value(b - a, b, -z, opt, K2, false, m2);
    if (!W.ok()) return none;
    // b - a is rounded: it perturbs 1/Gamma(b - a) (unless the batch constants came exactly from Arb), the phase
    // and U(b - a, b, -z) -- bounded by |d log U / d a| <= 4 + |log z| + 1/dist(b - a, nonpositive integers)
    cd d = b - a;
    double dd = sum_rounding(b, -a);
    double ed = gamma_arg_relerr(d, dd);
    W.err += cabs(W.v) * dd * (4.0 + cabs(std::log(-z)) + 1.0 / std::max(int_dist(d), 1e-300));
    double sg = std::signbit(z.imag()) ? -1.0 : 1.0;
    cd ph = std::exp(cd(0, -sg * kPi) * d) * std::exp(z) * K.rga;
    cd corr = ph * W.v;
    double ecorr = cabs(ph) * W.err + cabs(corr) * (K.e_m + kPi * dd + kEps * (6 + kPi * cabs(d) + cabs(z)));
    cd D = m.v - corr;
    double eD = m.err + ecorr + kEps * cabs(D);
    cd f = std::exp(cd(0, -sg * kPi) * a) / K.rgba;
    cd v = f * D;
    return Val{v, cabs(f) * eD + cabs(v) * (K.e_m + ed + kEps * (4 + kPi * cabs(a)))};
}

// U by the first route that reaches opt.tol (else the best estimate); bm receives the route.
Val u_value(cd a, cd b, cd z, const Options& opt, Consts& K, bool reflect, int& bm) {
    double rz = cabs(z);
    cd a1 = a - b + 1.0;
    bm = mNone;
    if (is_nonpos_int(a) || is_nonpos_int(a1)) {
        bm = mTerminating;
        return u_asym(a, a1, z, 0.0);
    }
    double rasy = std::max(22.0, 2.5 * (cabs(a) + cabs(a1)));
    Val best;
    auto consider = [&](const Val& v, int m) {
        if (v.ok() && (!best.ok() || v.rel() < best.rel())) {
            best = v;
            bm = m;
        }
        return best.ok() && best.rel() <= opt.tol;
    };
    if (rz >= rasy && consider(u_asym(a, a1, z, u_asym_factor(z)), mAsymptotic)) return best;
    if (rz <= kOutwardRadius) {
        ensure_u(a, b, K);
        if (K.ok_u) {
            Val M1 = series11(a, b, z);
            Val M2 = series11(a1, 2.0 - b, z);
            cd P2 = cpow(z, 1.0 - b);
            if (consider(tf_pair(K.u1, K.e_u, 1.0, 0.0, M1, K.u2, K.e_u, P2, pow_relerr(z, 1.0 - b), M2), mConnection))
                return best;
        }
    }
    // Routes that keep U clear of the e^z solution: for Re z >= 0 the inward transport; for Re z < 0 the reflection
    // to -z, then the outward transport. Near the imaginary axis (|cos ph z| < 1/2), where neither direction
    // amplifies much, the other side's route is tried as well.
    double cs = z.real() / rz;
    bool near_axis = std::fabs(cs) < 0.5;
    if (cs >= 0) {
        if (consider(u_inward(a, b, a1, z, opt.tol), mODE)) return best;
        if (reflect && near_axis && consider(u_reflect(a, b, z, opt, K), mConnection)) return best;
    } else {
        if (reflect && consider(u_reflect(a, b, z, opt, K), mConnection)) return best;
        if (consider(u_outward(a, b, a1, z, K), mODE)) return best;
        if (near_axis && consider(u_inward(a, b, a1, z, opt.tol), mODE)) return best;
    }
    return best;
}

Point u_point(const cd* par, cd z, const Options& opt, Consts& K) {
    if (z.imag() == 0 && z.real() < 0) z = cd(z.real(), 0.0);  // the cut: continuous from above
    if (z == 0.0) return {0.0, kInf, kInexact, mNone};
    int m;
    Val v = u_value(par[0], par[1], z, opt, K, true, m);
    if (!v.ok()) return {0.0, kInf, kInexact, (int8_t)m};
    return {v.v, v.err, v.rel() <= opt.tol ? kFast : kInexact, (int8_t)m};
}

Point f01_point(const cd* par, cd z, const Options& opt, Consts& K) {
    cd b = par[0];
    auto finish = [&](Val v, int m) -> Point {
        if (!v.ok()) return {0.0, kInf, kInexact, (int8_t)m};
        if (opt.regularized) {
            ensure_m(0.0, b, K);
            v.err = cabs(K.rgb) * v.err + cabs(v.v * K.rgb) * (K.e_m + kEps);
            v.v *= K.rgb;
        }
        return {v.v, v.err, v.rel() <= opt.tol ? kFast : kInexact, (int8_t)m};
    };
    if (is_nonpos_int(b)) return {0.0, kInf, kInexact, mNone};
    if (z == 0.0) {
        if (!opt.regularized) return {1.0, 0.0, kFast, mExact};
        ensure_m(0.0, b, K);
        return {K.rgb, cabs(K.rgb) * K.e_m, kFast, mExact};
    }
    double rz = cabs(z);
    double rasy = 70.0 + 4.0 * std::norm(b);
    Val best;
    int bm = mNone;
    auto asym = [&]() {
        ensure_m(0.0, b, K);
        cd x = 2.0 * std::sqrt(z);
        cd nu = b - 1.0, mu4 = 4.0 * nu * nu;
        Val S1 = asymptotic_sum(
            [&](int k) { return -(mu4 - double((2 * k + 1) * (2 * k + 1))) / (8.0 * double(k + 1) * x); }, 16.0);
        Val S2 = asymptotic_sum(
            [&](int k) { return (mu4 - double((2 * k + 1) * (2 * k + 1))) / (8.0 * double(k + 1) * x); }, 16.0);
        double sg = std::signbit(x.imag()) ? -1.0 : 1.0;
        cd pre = K.ga_b * cpow(0.5 * x, 1.0 - b) / std::sqrt(2.0 * kPi * x);
        cd P1 = pre * std::exp(x);
        cd P2 = pre * cd(0, sg) * std::exp(cd(0, sg * kPi) * nu) * std::exp(-x);
        double e = K.e_m + pow_relerr(0.5 * x, 1.0 - b) + kEps * (6 + cabs(x) + kPi * cabs(nu));
        return tf_pair(1.0, e, P1, 0.0, S1, 1.0, e, P2, 0.0, S2);
    };
    if (rz >= rasy) {
        best = asym();
        bm = mAsymptotic;
        if (best.ok() && best.rel() <= opt.tol) return finish(best, bm);
    }
    cd lo[1] = {b};
    Val v = series_pq(nullptr, 0, lo, 1, z);
    if (v.ok() && (!best.ok() || v.rel() < best.rel())) {
        best = v;
        bm = mDirect;
    }
    if ((!best.ok() || best.rel() > opt.tol) && rz >= 20 && bm != mAsymptotic) {
        Val w = asym();
        if (w.ok() && w.rel() < best.rel()) {
            best = w;
            bm = mAsymptotic;
        }
    }
    return finish(best, bm);
}

// ---------------------------------------------------------------- q+1Fq outside the disk: ODE transport

// The generalized hypergeometric operator theta prod_j (theta + b_j - 1) - x prod_i (theta + a_i) (order r = p = q + 1)
// in the D = d/dx form sum_k (al[k] x^k - be[k] x^(k+1)) D^k, from theta^n = sum_k S(n, k) x^k D^k (Stirling numbers
// of the second kind). Leading coefficient x^r (1 - x): singular points 0, 1 (and infinity).
struct PfqOde {
    int r = 0;
    std::vector<cd> al, be;
};

PfqOde make_pfq_ode(const cd* a, int p, const cd* b, int q) {
    std::vector<cd> P0{0.0, 1.0}, P1{1.0};
    auto mul = [](std::vector<cd>& P, cd c) {  // P(theta) *= (theta + c)
        std::vector<cd> R(P.size() + 1, cd(0.0));
        for (size_t i = 0; i < P.size(); ++i) {
            R[i] += c * P[i];
            R[i + 1] += P[i];
        }
        P.swap(R);
    };
    for (int j = 0; j < q; ++j) mul(P0, b[j] - 1.0);
    for (int i = 0; i < p; ++i) mul(P1, a[i]);
    const int r = p;
    std::vector<std::vector<double>> S(r + 1, std::vector<double>(r + 1, 0.0));
    S[0][0] = 1;
    for (int n = 1; n <= r; ++n)
        for (int k = 1; k <= n; ++k) S[n][k] = k * S[n - 1][k] + S[n - 1][k - 1];
    PfqOde L;
    L.r = r;
    L.al.assign(r + 1, cd(0.0));
    L.be.assign(r + 1, cd(0.0));
    for (int n = 0; n <= r; ++n)
        for (int k = 0; k <= n; ++k) {
            L.al[k] += P0[n] * S[n][k];
            L.be[k] += P1[n] * S[n][k];
        }
    return L;
}

// One Taylor step from x by h: the transfer matrix Tu of the jet u (u[i] = y^(i)(x) / i!, i < r; u' = Tu u at x + h)
// and the local rounding / truncation error E (absolute, per component) of applying it to u. The recurrence runs on
// scaled coefficients G_n = g_n h^n of the local expansion y(x + t) = sum g_n t^n: for every N,
//   sum_k sum_j chat[k][j] ff(N + k - j, k) G_(N+k-j) = 0,  chat[k][j] = [t^j] c_k(x + t) h^(r - k + j),
// solved for G_(N+r) (chat[r][0] = x^r (1 - x) != 0 inside the disk of convergence |h| < min(|x|, |x - 1|)).
struct PfqStep {
    std::vector<cd> T;  // r x r, row-major, unscaled: u'_m = sum_c T[m r + c] u_c
    std::vector<double> E;
};

bool pfq_ode_step(const PfqOde& L, cd x, cd h, std::vector<cd>& u, PfqStep& st) {
    const int r = L.r;
    // shifted, scaled coefficients
    std::vector<std::vector<cd>> C(r + 1);
    std::vector<cd> xp(r + 2, cd(1.0)), hp(2 * r + 3, cd(1.0));
    for (int i = 1; i < (int)xp.size(); ++i) xp[i] = xp[i - 1] * x;
    for (int i = 1; i < (int)hp.size(); ++i) hp[i] = hp[i - 1] * h;
    for (int k = 0; k <= r; ++k) {
        C[k].assign(k + 2, cd(0.0));
        double bin = 1;  // C(k, j)
        double bin1 = 1;  // C(k + 1, j)
        for (int j = 0; j <= k + 1; ++j) {
            cd c = 0.0;
            if (j <= k) c += L.al[k] * bin * xp[k - j];
            c -= L.be[k] * bin1 * xp[k + 1 - j];
            C[k][j] = c * hp[r - k + j];
            bin = bin * (k - j) / (j + 1);
            bin1 = bin1 * (k + 1 - j) / (j + 1);
        }
    }
    const cd lead = C[r][0];
    if (lead == 0.0) return false;
    auto ff = [](long m, int k) {  // m (m - 1) ... (m - k + 1)
        double v = 1;
        for (int i = 0; i < k; ++i) v *= double(m - i);
        return v;
    };
    st.T.assign((size_t)r * r, cd(0.0));
    std::vector<double> AT((size_t)r * r, 0.0);
    // all r columns at once: column c starts from G_i = delta_(i c), i < r; the recurrence coefficients of G_(N+d)
    // (d = -1 .. r - 1) are shared: K_d(N) = sum_k chat[k][k - d] ff(N + d, k)
    std::vector<std::vector<cd>> G(r);
    std::vector<std::vector<cd>> out(r, std::vector<cd>(r, cd(0.0)));     // out[col][m]
    std::vector<std::vector<double>> aout(r, std::vector<double>(r, 0.0));
    std::vector<char> done(r, 0);
    for (int col = 0; col < r; ++col) {
        G[col].assign(r, cd(0.0));
        G[col].reserve(160);
        G[col][col] = 1.0;
        double bin = 1;  // C(col, m): the initial term G_col = 1 contributes to every derivative m <= col
        for (int m = 0; m <= col; ++m) {
            out[col][m] = bin;
            aout[col][m] = 2.0 * bin;
            bin = bin * double(col - m) / double(m + 1);
        }
    }
    std::vector<cd> Kd(r + 1);
    int ndone = 0;
    for (long N = 0; N < 900 && ndone < r; ++N) {
        for (int d = -1; d < r; ++d) {
            cd kd = 0.0;
            long m = N + d;
            if (m >= 0)
                for (int k = std::max(0, d); k <= r; ++k) {
                    int j = k - d;
                    if (j > k + 1 || (k == r && j == 0)) continue;
                    double f = ff(m, k);
                    if (f != 0) kd += C[k][j] * f;
                }
            Kd[d + 1] = kd;
        }
        long n = N + r;
        cd ld = lead * ff(n, r);
        for (int col = 0; col < r; ++col) {
            if (done[col]) continue;
            std::vector<cd>& Gc = G[col];
            cd sum = 0.0;
            for (int d = -1; d < r; ++d)
                if (N + d >= 0) sum += Kd[d + 1] * Gc[N + d];
            cd g = -sum / ld;
            Gc.push_back(g);
            double ag = cabs(g);
            double bin = 1;  // C(n, m)
            for (int m = 0; m < r; ++m) {
                out[col][m] += bin * g;
                aout[col][m] += bin * ag * (3.0 + 2.0 * double(n) + 2.0 * r);
                bin = bin * double(n - m) / double(m + 1);
            }
            // converged: the last r + 1 terms, weighted by the binomials of the derivatives, are negligible
            if (N >= 4) {
                double big = 0;
                for (int i = 0; i <= r; ++i) big = std::max(big, cabs(Gc[n - i]));
                double small = big * std::pow(double(n + 1), r - 1) * (r + 1);
                double tot = 0;
                for (int m = 0; m < r; ++m) tot += cabs(out[col][m]);
                if (small <= 0.05 * kEps * std::max(tot, 1e-300)) {
                    // tail of U'_m (absolute, scaled coordinates): ~ the last terms times C(n + 1, m), geometric
                    double bin2 = 1;
                    for (int m = 0; m < r; ++m) {
                        aout[col][m] += 4 * big * bin2 * (r + 1) / kEps;
                        bin2 = bin2 * double(n + 1 - m) / double(m + 1);
                    }
                    done[col] = 1;
                    ++ndone;
                }
            }
        }
    }
    if (ndone < r) return false;
    // unscale: input u_col = U_col / h^col, output u'_m = U'_m / h^m
    for (int col = 0; col < r; ++col)
        for (int m = 0; m < r; ++m) {
            cd f = hp[col] / hp[m];
            st.T[(size_t)m * r + col] = out[col][m] * f;
            AT[(size_t)m * r + col] = aout[col][m] * cabs(f);
        }
    std::vector<cd> nu(r, cd(0.0));
    st.E.assign(r, 0.0);
    for (int m = 0; m < r; ++m) {
        double e = 0;
        for (int c = 0; c < r; ++c) {
            nu[m] += st.T[(size_t)m * r + c] * u[c];
            e += AT[(size_t)m * r + c] * cabs(u[c]);
        }
        st.E[m] = kEps * (e + 2 * cabs(nu[m]));
    }
    for (int m = 0; m < r; ++m)
        if (!std::isfinite(nu[m].real()) || !std::isfinite(nu[m].imag()) || !std::isfinite(st.E[m])) return false;
    u.swap(nu);
    return true;
}

// The connection coefficients of the expansion at infinity by Lanczos (parameters per point), when not from Arb.
void ensure_inf(int p, int q, const cd* par, Consts& K) {
    if (K.have_inf) return;
    K.have_inf = true;
    K.ok_inf = false;
    if (p != q + 1) return;
    for (int j = 0; j < p; ++j)
        for (int k = 0; k < p; ++k)
            if (k != j && (exact_int_diff(par[k], par[j]) || int_dist(par[k] - par[j]) < 0.02)) return;
    K.cinf.assign(p, cd(0.0));
    K.einf.assign(p, 0.0);
    for (int j = 0; j < p; ++j) {
        cd C = 1.0;
        double e = 2 * kEps;
        for (int k = 0; k < p; ++k) {
            if (k == j) continue;
            C *= gamma_d(par[k] - par[j]) * rgamma_d(par[k]);
            e += gamma_relerr(par[k] - par[j]) + gamma_relerr(par[k]) + 2 * kEps;
        }
        for (int l = 0; l < q; ++l) {
            C *= gamma_d(par[p + l]) * rgamma_d(par[p + l] - par[j]);
            e += gamma_relerr(par[p + l]) + gamma_relerr(par[p + l] - par[j]) + 2 * kEps;
        }
        if (!std::isfinite(cabs(C))) return;
        K.cinf[j] = C;
        K.einf[j] = e;
    }
    K.ok_inf = true;
}

// q+1Fq for large |z| by the convergent expansion at infinity (DLMF 16.8.8; a_j - a_k not integers):
//   sum_j C_j (-z)^(-a_j) q+1Fq(a_j, 1 + a_j - b_1, ..; 1 + a_j - a_k (k != j); 1/z),
// (-z)^(-a_j) principal (z on the cut from below: ph(-z) = +pi). Cancellation between the terms shows in the estimate.
Val pfq_infinity(const cd* par, int p, int q, cd z, Consts& K) {
    Val none;
    ensure_inf(p, q, par, K);
    if (!K.ok_inf) return none;
    cd w = 1.0 / z, mz = -z;
    std::vector<cd> up(p), lo(q);
    cd v = 0.0;
    double e = 0;
    for (int j = 0; j < p; ++j) {
        if (K.cinf[j] == 0.0) continue;
        cd aj = par[j];
        up[0] = aj;
        for (int l = 0; l < q; ++l) up[l + 1] = 1.0 + aj - par[p + l];
        int m = 0;
        for (int k = 0; k < p; ++k)
            if (k != j) lo[m++] = 1.0 + aj - par[k];
        Val S = series_pq(up.data(), p, lo.data(), q, w);
        if (!S.ok()) return none;
        cd P = cpow(mz, -aj);
        cd t = K.cinf[j] * P * S.v;
        double ep = pow_relerr(mz, -aj);
        // the shifted parameters are rounded: the series' sensitivity is covered by the term weights of series_pq
        e += cabs(K.cinf[j] * P) * S.err + cabs(t) * (K.einf[j] + ep + 3 * kEps);
        v += t;
    }
    return Val{v, e + kEps * cabs(v)};
}

// q+1Fq(a; b; z) for |z| > 0.9 by Taylor transport of its ODE from s0 = 0.45 z/|z| (the series), with steps of half
// the distance to the singular points 0 and 1, passing z = 1 on the side of Im z (below for z on the cut: the principal
// branch, continuous from below). Error: every local error and the error of the initial jet carried to z by the first
// row of the product of the later transfer matrices (computed backwards, as for Kummer's equation), not by products of
// absolute values (which would let the solutions that are small at z inflate the error of F); safety factor 2.
Val pfq_ode_transport(const cd* a, int p, const cd* b, int q, cd z) {
    Val none;
    const int r = p;
    double rz = cabs(z);
    cd s0 = rz > 0.45 ? z * (0.45 / rz) : z;
    if (s0.imag() == 0 && z.imag() == 0 && std::signbit(z.imag())) s0 = cd(s0.real(), -0.0);
    // initial jet: u_i = F^(i)(s0)/i! = prod (a)_i / (prod (b)_i i!) pFq(a + i; b + i; s0)
    std::vector<cd> u(r), ai(p), bi(q);
    std::vector<double> e(r);
    cd coef = 1.0;
    for (int i = 0; i < r; ++i) {
        if (i > 0) {
            cd num = 1.0, den = double(i);
            for (int k = 0; k < p; ++k) num *= a[k] + double(i - 1);
            for (int k = 0; k < q; ++k) den *= b[k] + double(i - 1);
            if (den == 0.0) return none;
            coef *= num / den;
        }
        if (coef == 0.0) {
            u[i] = 0.0;
            e[i] = 0.0;
            continue;
        }
        for (int k = 0; k < p; ++k) ai[k] = a[k] + double(i);
        for (int k = 0; k < q; ++k) bi[k] = b[k] + double(i);
        Val S = series_pq(ai.data(), p, bi.data(), q, s0);
        if (!S.ok()) return none;
        u[i] = coef * S.v;
        e[i] = cabs(coef) * S.err + 2.0 * double(i + 1) * kEps * cabs(u[i]);
    }
    if (s0 == z) return Val{u[0], e[0]};
    PfqOde L = make_pfq_ode(a, p, b, q);
    double sigma = std::signbit(z.imag()) ? -1.0 : 1.0;
    cd wps[2];
    int nw = 0;
    if (z.real() > 1.0 && dist_point_segment(1.0, s0, z) < 0.4) wps[nw++] = cd(1.0, 0.5 * sigma);
    wps[nw++] = z;
    std::vector<PfqStep> steps;
    steps.reserve(64);
    cd cur = s0;
    for (int w = 0; w < nw; ++w) {
        cd target = wps[w];
        while (true) {
            cd h = target - cur;
            double R = std::min(cabs(cur), cabs(cur - 1.0));
            double hmax = 0.5 * R;
            double ah = cabs(h);
            bool last = ah <= 1.25 * hmax;  // no tiny last steps (the series still converges with ratio 0.625)
            if (!last) h *= hmax / ah;
            PfqStep st;
            if (!pfq_ode_step(L, cur, h, u, st)) return none;
            if (steps.size() > 3000) return none;
            bool final_step = last && w == nw - 1;
            if (!final_step) {
                // the jet sits at cur + h exactly, the next centre is fl(cur + h): position drift times the slope
                cd x1 = cur + h;
                double dpos = 2.0 * kEps * cabs(x1);
                // u_r from the ODE at x1: c_r(x1) r! u_r = -sum_k c_k(x1) k! u_k
                cd s = 0.0, xk = 1.0;
                double fk = 1;
                for (int k = 0; k < r; ++k) {
                    if (k > 0) fk *= k;
                    s += (L.al[k] - L.be[k] * x1) * xk * fk * u[k];
                    xk *= x1;
                }
                cd ur = -s / ((L.al[r] - L.be[r] * x1) * xk * (fk * r));
                for (int m = 0; m < r; ++m) st.E[m] += dpos * double(m + 1) * cabs(m + 1 < r ? u[m + 1] : ur);
            }
            steps.push_back(std::move(st));
            if (last) {
                cur = target;
                break;
            }
            cur += h;
        }
    }
    std::vector<cd> row(r, cd(0.0)), nrow(r);
    row[0] = 1.0;
    double err = 0;
    for (size_t k = steps.size(); k-- > 0;) {
        const PfqStep& st = steps[k];
        for (int m = 0; m < r; ++m) err += cabs(row[m]) * st.E[m];
        for (int c = 0; c < r; ++c) {
            cd s = 0.0;
            for (int m = 0; m < r; ++m) s += row[m] * st.T[(size_t)m * r + c];
            nrow[c] = s;
        }
        row.swap(nrow);
    }
    for (int m = 0; m < r; ++m) err += cabs(row[m]) * e[m];
    err *= 1.0 + 4.0 * kEps * (double)steps.size() * r;
    if (!std::isfinite(err)) return none;
    return Val{u[0], 2.0 * err};
}

Point pfq_point(int p, int q, const cd* par, cd z, const Options& opt, Consts& K) {
    if (z.imag() == 0 && z.real() > 1.0) z = cd(z.real(), -0.0);
    for (int j = 0; j < q; ++j)
        if (is_nonpos_int(par[p + j])) return {0.0, kInf, kInexact, mNone};
    if (z == 0.0 && !opt.regularized) return {1.0, 0.0, kFast, mExact};
    bool term = false;
    for (int i = 0; i < p; ++i) term = term || is_nonpos_int(par[i]);
    if (!term && p > q + 1) return {0.0, kInf, kUnsupported, mNone};
    bool ode = !term && p == q + 1 && cabs(z) > 0.75;  // the series stops converging fast beyond 0.75
    if (ode && z == 1.0) return {0.0, kInf, kInexact, mNone};  // the singular point: the certified planner decides
    int pm = term ? mTerminating : mDirect;
    Val v;
    if (ode) {
        pm = mODE;
        if (cabs(z) >= 1.8) {
            v = pfq_infinity(par, p, q, z, K);
            pm = mInvZ;
        }
        if (!v.ok() || v.rel() > opt.tol) {
            Val w = pfq_ode_transport(par, p, par + p, q, z);
            if (w.ok() && (!v.ok() || w.rel() < v.rel())) {
                v = w;
                pm = mODE;
            }
        }
    } else {
        v = series_pq(par, p, par + p, q, z, term ? (1 << 20) : 6000);
    }
    if (!v.ok()) return {0.0, kInf, kInexact, (int8_t)(ode ? mODE : mNone)};
    if (opt.regularized) {
        ensure_reg(p, q, par, K);
        v.err = cabs(K.rprod) * v.err + cabs(v.v * K.rprod) * (K.e_reg + kEps);
        v.v *= K.rprod;
    }
    return {v.v, v.err, v.rel() <= opt.tol ? kFast : kInexact, (int8_t)pm};
}

// ---------------------------------------------------------------- Arb fallback / reference

Point arb_point(Kind kind, int p, int q, const cd* par, cd z, const Options& opt, double tol) {
    if (kind == k2F1 && z.imag() == 0 && z.real() > 1.0) z = cd(z.real(), -0.0);
    if (kind == kU && z.imag() == 0 && z.real() < 0) z = cd(z.real(), 0.0);
    int m = p + q;
    std::vector<Acb> P(m);
    for (int i = 0; i < m; ++i) acb_set_cd(P[i].v, par[i]);
    Acb Z, R;
    acb_set_cd(Z.v, z);
    int flags = 0;
    if (kind == k2F1) {
        if (exact_int_diff(par[0], par[1])) flags |= 2;
        if (exact_int_diff(par[0], par[2])) flags |= 4;
        if (exact_int_diff(par[1], par[2])) flags |= 8;
        if (exact_int_diff(par[0] + par[1], par[2]) && exact_int_diff(par[0], par[2] - par[1])) flags |= 16;
        if (opt.regularized) flags |= ACB_HYPGEOM_2F1_REGULARIZED;
    }
    double target_bits = std::max(20.0, std::ceil(-std::log2(std::max(tol, 1e-300))) + 4.0);
    bool divergent = (kind == kPFQ) && (p > q + 1 || (p == q + 1 && cabs(z) >= 1.0));
    Point last{0.0, kInf, kInexact, mArb};
    bool any_finite = false;
    for (slong prec = 64; prec <= opt.max_prec; prec *= 2) {
        switch (kind) {
            case k2F1:
                acb_hypgeom_2f1(R.v, P[0].v, P[1].v, P[2].v, Z.v, flags, prec);
                break;
            case k1F1:
                acb_hypgeom_m(R.v, P[0].v, P[1].v, Z.v, opt.regularized, prec);
                break;
            case kU:
                acb_hypgeom_u(R.v, P[0].v, P[1].v, Z.v, prec);
                break;
            case k0F1:
                acb_hypgeom_0f1(R.v, P[0].v, Z.v, opt.regularized, prec);
                break;
            case kPFQ: {
                acb_ptr av = _acb_vec_init(p > 0 ? p : 1), bv = _acb_vec_init(q > 0 ? q : 1);
                for (int i = 0; i < p; ++i) acb_set(av + i, P[i].v);
                for (int j = 0; j < q; ++j) acb_set(bv + j, P[p + j].v);
                acb_hypgeom_pfq(R.v, av, p, bv, q, Z.v, opt.regularized, prec);
                _acb_vec_clear(av, p > 0 ? p : 1);
                _acb_vec_clear(bv, q > 0 ? q : 1);
                break;
            }
        }
        cd v;
        double err;
        if (acb_to_cd(R.v, v, err)) {
            any_finite = true;
            last = {v, err, kInexact, mArb};
            if (acb_is_exact(R.v) || acb_rel_accuracy_bits(R.v) >= target_bits) {
                last.status = kArb;
                return last;
            }
        } else if (acb_is_finite(R.v)) {  // finite ball, double overflow
            any_finite = true;
            last = {cd(kInf, 0), kInf, kInexact, mArb};
            return last;
        }
    }
    if (!any_finite) last.status = divergent ? kUnsupported : kNonfinite;
    return last;
}

// Lower-parameter poles as the core decides them (hypergeom/numeric.cpp): 0 none, 1 a genuine pole of the ordinary
// function (the series reaches a zero denominator before it terminates), 2 a terminating series that stops first.
int lower_pole(Kind kind, int p, int q, const cd* par) {
    if (kind == kU) return 0;
    long nterm = -1, m;
    for (int i = 0; i < p; ++i)
        if (is_nonpos_int(par[i], &m) && (nterm < 0 || m < nterm)) nterm = m;
    int res = 0;
    for (int j = 0; j < q; ++j) {
        if (!is_nonpos_int(par[p + j], &m)) continue;
        if (nterm >= 0 && nterm <= m) res = std::max(res, 2);
        else return 1;
    }
    return res;
}

Point eval_point(Kind kind, int p, int q, const cd* par, cd z, const Options& opt, Consts& K) {
    if (!std::isfinite(z.real()) || !std::isfinite(z.imag())) return {cd(NAN, NAN), kInf, kUnsupported, mNone};
    if (!opt.regularized) {
        int lp = lower_pole(kind, p, q, par);
        if (lp == 1) return {cd(NAN, NAN), kInf, kNonfinite, mNone};  // ParameterPole in the core
        if (lp == 2) {                                                  // a polynomial that stops before the pole
            if (kind == k2F1 && z.imag() == 0 && z.real() > 1.0) z = cd(z.real(), -0.0);
            const cd* up = par;
            const cd* lo = par + p;
            Val v = series_pq(up, p, lo, q, z, 1 << 20);
            if (v.ok() && v.rel() <= opt.tol) return {v.v, v.err, kFast, mTerminating};
            if (opt.fallback == 0) return {v.v, v.err, kInexact, mTerminating};
        }
    }
    if (opt.fallback == 2) return arb_point(kind, p, q, par, z, opt, opt.tol);
    Point r;
    switch (kind) {
        case k2F1:
            r = f21_point(par, z, opt, K);
            break;
        case k1F1:
            r = f11_point(par, z, opt, K);
            break;
        case kU:
            r = u_point(par, z, opt, K);
            break;
        case k0F1:
            r = f01_point(par, z, opt, K);
            break;
        default:
            r = pfq_point(p, q, par, z, opt, K);
    }
    if (r.status == kFast || opt.fallback == 0 || r.status == kUnsupported) return r;
    // q+1Fq with |z| >= 1 is outside Arb's domain: keep the ODE estimate (flagged inexact)
    if (kind == kPFQ && p == q + 1 && cabs(z) >= 1.0 && (r.method == mODE || r.method == mInvZ)) return r;
    Point a = arb_point(kind, p, q, par, z, opt, opt.tol);
    if (a.status == kInexact && std::isfinite(r.err) && r.err < a.err) return r;  // keep the better estimate
    return a;
}

}  // namespace

Kind kind_from_name(const std::string& name) {
    if (name == "0f1") return k0F1;
    if (name == "1f1") return k1F1;
    if (name == "u") return kU;
    if (name == "2f1") return k2F1;
    if (name == "pfq") return kPFQ;
    throw std::invalid_argument("hypergeometric fast path: unknown kind " + name);
}

void eval_batch(Kind kind, int p, int q, const cd* params, size_t param_rows, const cd* z, size_t n,
                const Options& opt, cd* values, double* err, int8_t* status, int8_t* method) {
    // the fixed kinds have fixed parameter counts
    if (kind == k2F1 && (p != 2 || q != 1)) throw std::invalid_argument("2F1 takes a, b, c");
    if ((kind == k1F1 || kind == kU) && (p != 1 || q != 1)) throw std::invalid_argument("1F1/U take a, b");
    if (kind == k0F1 && (p != 0 || q != 1)) throw std::invalid_argument("0F1 takes b");
    if (param_rows != 1 && param_rows != n) throw std::invalid_argument("parameter rows must be 1 or n");
    const int m = p + q;
    Consts shared;
    const bool broadcast = param_rows == 1;
    if (broadcast && opt.fallback != 2) arb_consts(kind, p, q, params, shared);
    size_t nthreads = opt.threads > 0 ? (size_t)opt.threads
                                      : std::min<size_t>(std::max(1u, std::thread::hardware_concurrency()),
                                                         std::max<size_t>(1, n / 1024));
    nthreads = std::max<size_t>(1, std::min(nthreads, n));
    CancelToken token = cancel_token();
    std::exception_ptr failure;
    std::mutex fail_mutex;
    std::atomic<bool> stop{false};
    auto work = [&](size_t lo, size_t hi, bool worker) {
        try {
            std::optional<WorkerScope> scope;
            if (worker) scope.emplace(token);
            Consts mine = shared;  // per thread: the lazy constants are filled in place
            for (size_t i = lo; i < hi; ++i) {
                if (((i - lo) & 255) == 0) {
                    if (stop.load(std::memory_order_relaxed)) return;
                    check_deadline();
                }
                const cd* par = broadcast ? params : params + i * (size_t)m;
                Consts local;
                Point r = eval_point(kind, p, q, par, z[i], opt, broadcast ? mine : local);
                values[i] = r.v;
                err[i] = r.err;
                status[i] = r.status;
                method[i] = r.method;
            }
        } catch (...) {
            std::lock_guard<std::mutex> g(fail_mutex);
            if (!failure) failure = std::current_exception();
            stop = true;
        }
        if (worker) flint_cleanup();
    };
    if (nthreads == 1) {
        work(0, n, false);
    } else {
        std::vector<std::thread> pool;
        size_t chunk = (n + nthreads - 1) / nthreads;
        for (size_t t = 0; t < nthreads; ++t) {
            size_t lo = t * chunk, hi = std::min(n, lo + chunk);
            if (lo >= hi) break;
            pool.emplace_back(work, lo, hi, true);
        }
        for (auto& th : pool) th.join();
    }
    if (failure) std::rethrow_exception(failure);
}

}  // namespace wolfsymb::hypergeom::fast
