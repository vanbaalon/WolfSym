#include "numeric/roots.hpp"

#include <flint/acb_poly.h>

#include <cmath>
#include <flint/arb_fmpz_poly.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz_poly.h>
#include <flint/arb_poly.h>

#include <algorithm>
#include <memory>

#include "core/deadline.hpp"
#include "core/error.hpp"

namespace wolfsymb {

namespace {

void to_fmpq_poly(fmpq_poly_t out, const std::vector<Expr>& c) {
    fmpq_poly_zero(out);
    for (size_t k = 0; k < c.size(); ++k) {
        if (!is_number(c[k]) || !num_of(c[k]).is_real())
            throw UnsupportedDomainError("roots: coefficients must be rational numbers");
        fmpq_poly_set_coeff_fmpq(out, (slong)k, num_of(c[k]).re());
    }
}

// Sign variations of the coefficients.
long variations(const fmpz_poly_t p) {
    long v = 0;
    int last = 0;
    for (slong i = 0; i <= fmpz_poly_degree(p); ++i) {
        int s = fmpz_sgn(fmpz_poly_get_coeff_ptr(p, i));
        if (s == 0) continue;
        if (last && s != last) ++v;
        last = s;
    }
    return v;
}

// Descartes bound for the number of roots of p in (0, 1): variations of (x+1)^d p(1/(x+1)).
long roots_in_unit_interval(const fmpz_poly_t p, fmpz_poly_t tmp) {
    fmpz_poly_reverse(tmp, p, fmpz_poly_length(p));
    fmpz_t one;
    fmpz_init_set_ui(one, 1);
    fmpz_poly_taylor_shift(tmp, tmp, one);
    fmpz_clear(one);
    return variations(tmp);
}

// A root of f in the dyadic interval (num 2^-k, (num+1) 2^-k), or exactly at num 2^-k.
struct Isolated {
    fmpz_t num;
    slong k = 0;
    bool exact = false;
    Isolated() { fmpz_init(num); }
    Isolated(const Isolated& o) : k(o.k), exact(o.exact) { fmpz_init_set(num, o.num); }
    Isolated& operator=(const Isolated& o) { fmpz_set(num, o.num); k = o.k; exact = o.exact; return *this; }
    ~Isolated() { fmpz_clear(num); }
};

// Positive roots of the squarefree f with f(0) != 0, by Vincent-Collins-Akritas bisection.
std::vector<Isolated> positive_roots(const fmpz_poly_t f) {
    std::vector<Isolated> out;
    const slong d = fmpz_poly_degree(f);
    if (d < 1) return out;
    // Every root has |x| < 2 max_i |a_i / a_d|^(1/(d-i)) (Fujiwara), so |x| < 2^s with
    // s = 2 + max ceil((bits a_i - bits a_d + 1) / (d - i)): far tighter than a Cauchy bound
    // for large coefficients, and each needless bisection level costs d bits of growth.
    slong s = 1;
    const slong bd = (slong)fmpz_bits(fmpz_poly_get_coeff_ptr(f, d));
    for (slong i = 0; i < d; ++i)
        if (!fmpz_is_zero(fmpz_poly_get_coeff_ptr(f, i))) {
            slong gap = (slong)fmpz_bits(fmpz_poly_get_coeff_ptr(f, i)) - bd + 1;
            s = std::max(s, gap > 0 ? (gap + (d - i) - 1) / (d - i) + 2 : 2);
        }
    // p(x) = f(2^s x) has its positive roots in (0, 1); a job (p, c, k) stands for the
    // interval (c 2^-k, (c+1) 2^-k) of the scaled variable.
    struct Job {
        fmpz_poly_t p;
        fmpz_t c;
        slong k;
    };
    std::vector<std::unique_ptr<Job>> stack;
    auto job = std::make_unique<Job>();
    fmpz_poly_init(job->p);
    fmpz_init(job->c);
    job->k = 0;
    fmpz_poly_set(job->p, f);
    for (slong i = 0; i <= d; ++i) fmpz_mul_2exp(fmpz_poly_get_coeff_ptr(job->p, i), fmpz_poly_get_coeff_ptr(job->p, i), (ulong)(s * i));
    stack.push_back(std::move(job));
    fmpz_poly_t tmp;
    fmpz_poly_init(tmp);
    fmpz_t one, g;
    fmpz_init_set_ui(one, 1);
    fmpz_init(g);
    while (!stack.empty()) {
        check_deadline();
        std::unique_ptr<Job> j = std::move(stack.back());
        stack.pop_back();
        fmpz_poly_content(g, j->p);
        if (!fmpz_is_one(g) && !fmpz_is_zero(g)) fmpz_poly_scalar_divexact_fmpz(j->p, j->p, g);
        long v = roots_in_unit_interval(j->p, tmp);
        if (v == 1) {
            Isolated r;
            fmpz_set(r.num, j->c);
            r.k = j->k;
            out.push_back(r);
        } else if (v > 1) {
            // left(x) = 2^d p(x/2): the roots of p in (0, 1/2); right(x) = left(x + 1): in (1/2, 1).
            const slong dj = fmpz_poly_degree(j->p);
            auto L = std::make_unique<Job>(), R = std::make_unique<Job>();
            fmpz_poly_init(L->p);
            fmpz_poly_init(R->p);
            fmpz_init(L->c);
            fmpz_init(R->c);
            fmpz_poly_set(L->p, j->p);
            for (slong i = 0; i <= dj; ++i)
                fmpz_mul_2exp(fmpz_poly_get_coeff_ptr(L->p, i), fmpz_poly_get_coeff_ptr(L->p, i), (ulong)(dj - i));
            fmpz_poly_taylor_shift(R->p, L->p, one);
            fmpz_mul_2exp(L->c, j->c, 1);
            fmpz_add_ui(R->c, L->c, 1);
            L->k = R->k = j->k + 1;
            if (fmpz_is_zero(fmpz_poly_get_coeff_ptr(R->p, 0))) {  // p(1/2) = 0: an exact root
                Isolated r;
                fmpz_set(r.num, R->c);
                r.k = R->k;
                r.exact = true;
                out.push_back(r);
                fmpz_poly_shift_right(R->p, R->p, 1);
            }
            stack.push_back(std::move(L));
            stack.push_back(std::move(R));
        }
        fmpz_poly_clear(j->p);
        fmpz_clear(j->c);
    }
    fmpz_poly_clear(tmp);
    fmpz_clear(one);
    fmpz_clear(g);
    for (auto& r : out) r.k -= s;  // back to f's variable: x = 2^s y
    return out;
}

// The certified sign of f at the dyadic number x.
int sign_at(const fmpz_poly_t f, const arf_t x, slong prec) {
    arb_t xb, v;
    arb_init(xb);
    arb_init(v);
    int sg = 2;
    for (slong p = prec; p <= 16 * prec && sg == 2; p *= 2) {
        arb_set_arf(xb, x);
        arb_fmpz_poly_evaluate_arb(v, f, xb, p);
        if (arb_is_positive(v)) sg = 1;
        else if (arb_is_negative(v)) sg = -1;
    }
    arb_clear(xb);
    arb_clear(v);
    if (sg != 2) return sg;
    fmpq_t q, val;
    fmpq_init(q);
    fmpq_init(val);
    arf_get_fmpq(q, x);
    fmpz_poly_evaluate_fmpq(val, f, q);
    sg = fmpq_sgn(val);
    fmpq_clear(q);
    fmpq_clear(val);
    return sg;
}

// A ball of radius below 2^-bits around the isolated root: bisection with sign tests until
// interval Newton provably converges on the interval (FLINT's convergence factor C with
// C * width < 1/2), then Newton refinement (doubling the precision at each step).
void refine(arb_t out, const fmpz_poly_t f, const Isolated& r, slong bits, slong prec) {
    arf_t a, b, mid, w;
    arf_init(a);
    arf_init(b);
    arf_init(mid);
    arf_init(w);
    arf_set_fmpz(a, r.num);
    arf_mul_2exp_si(a, a, -r.k);
    if (r.exact) {
        arb_set_arf(out, a);
    } else {
        fmpz_t n1;
        fmpz_init(n1);
        fmpz_add_ui(n1, r.num, 1);
        arf_set_fmpz(b, n1);
        arf_mul_2exp_si(b, b, -r.k);
        fmpz_clear(n1);
        int sa = sign_at(f, a, 64);
        if (sa == 0) {
            // a is a neighbouring root (an exact dyadic root on the boundary of this interval).
            // f is squarefree, so just right of a the sign of f is the sign of f'(a); without
            // this the bisection would converge onto a instead of the interior root.
            fmpz_poly_t df;
            fmpz_poly_init(df);
            fmpz_poly_derivative(df, f);
            sa = sign_at(df, a, 64);
            fmpz_poly_clear(df);
        }
        arb_poly_t fp;
        arb_poly_init(fp);
        arb_poly_set_fmpz_poly(fp, f, prec);
        arb_t I, start;
        arb_init(I);
        arb_init(start);
        arf_t C;
        arf_init(C);
        bool done = false;
        for (int iter = 0; !done; ++iter) {
            arf_sub(w, b, a, ARF_PREC_EXACT, ARF_RND_DOWN);
            if (arf_cmpabs_2exp_si(w, -bits) <= 0) break;
            // Try Newton every few halvings once the interval is small.
            if (iter % 4 == 0 && arf_cmpabs_2exp_si(w, -8) <= 0) {
                arb_set_interval_arf(I, a, b, prec);
                _arb_poly_newton_convergence_factor(C, fp->coeffs, fp->length, I, 64);
                arf_mul(C, C, w, 64, ARF_RND_UP);
                if (arf_is_finite(C) && arf_cmpabs_2exp_si(C, -1) < 0) {
                    arf_add(mid, a, b, ARF_PREC_EXACT, ARF_RND_DOWN);
                    arf_mul_2exp_si(mid, mid, -1);
                    arb_set_arf(start, mid);
                    arf_get_mag(arb_radref(start), w);
                    _arb_poly_newton_convergence_factor(C, fp->coeffs, fp->length, I, 64);
                    // Newton steps (the radius roughly squares each time); FLINT's
                    // newton_refine_root aborts on a bad start, so iterate by hand.
                    bool ok = true;
                    arb_set(out, start);
                    for (int st = 0; st < 64 && ok && mag_cmp_2exp_si(arb_radref(out), -bits) > 0; ++st) {
                        slong rbits = -mag_get_d_log2_approx(arb_radref(out));
                        slong sp = std::min(prec, std::max<slong>(64, 2 * rbits + 64));
                        ok = _arb_poly_newton_step(start, fp->coeffs, fp->length, out, I, C, sp) != 0;
                        if (ok) {
                            if (mag_cmp(arb_radref(start), arb_radref(out)) >= 0 && sp == prec) ok = false;  // no progress
                            arb_set(out, start);
                        }
                    }
                    if (ok && mag_cmp_2exp_si(arb_radref(out), -bits) <= 0) {
                        arb_poly_clear(fp);
                        arb_clear(I);
                        arb_clear(start);
                        arf_clear(C);
                        arf_clear(a);
                        arf_clear(b);
                        arf_clear(mid);
                        arf_clear(w);
                        return;
                    }
                }
            }
            arf_add(mid, a, b, ARF_PREC_EXACT, ARF_RND_DOWN);
            arf_mul_2exp_si(mid, mid, -1);
            int sm = sign_at(f, mid, prec);
            if (sm == 0) { arf_set(a, mid); arf_set(b, mid); done = true; break; }
            if (sm == sa) arf_set(a, mid);
            else arf_set(b, mid);
        }
        arb_poly_clear(fp);
        arb_clear(I);
        arb_clear(start);
        arf_clear(C);
        arb_set_interval_arf(out, a, b, prec);
    }
    arf_clear(a);
    arf_clear(b);
    arf_clear(mid);
    arf_clear(w);
}

}  // namespace

namespace {

bool all_real(const std::vector<Expr>& c) {
    for (auto& e : c)
        if (!is_number(e) || !num_of(e).is_real()) return false;
    return true;
}

void to_acb_poly(acb_poly_t out, const std::vector<Expr>& c, slong prec) {
    acb_poly_zero(out);
    acb_t z;
    acb_init(z);
    for (size_t k = 0; k < c.size(); ++k) {
        if (!is_number(c[k])) throw UnsupportedDomainError("roots: coefficients must be numbers");
        arb_set_fmpq(acb_realref(z), num_of(c[k]).re(), prec);
        arb_set_fmpq(acb_imagref(z), num_of(c[k]).im(), prec);
        acb_poly_set_coeff_acb(out, (slong)k, z);
    }
    acb_clear(z);
}

// Gaussian rational coefficients: roots by acb_poly_find_roots, certified when every root is
// isolated (f squarefree), sorted by real then imaginary part.
std::vector<std::vector<BallResult>> evaluate_at_roots_gaussian(const std::vector<Expr>& f, const std::vector<std::vector<Expr>>& nums,
                                                                const std::vector<Expr>& den, long digits) {
    slong deg = (slong)f.size() - 1;
    while (deg > 0 && num_of(f[deg]).is_zero()) --deg;
    std::vector<std::vector<BallResult>> out;
    if (deg < 1) return out;
    const slong goal = (slong)(digits * 3.33) + 16;
    acb_poly_t F, Dp, Np;
    acb_poly_init(F);
    acb_poly_init(Dp);
    acb_poly_init(Np);
    acb_ptr roots = _acb_vec_init(deg);
    acb_t dv, v;
    acb_init(dv);
    acb_init(v);
    for (slong prec = 2 * goal + 64;; prec *= 2) {
        check_deadline();
        if (prec > 1000000) throw UnsupportedDomainError("roots: precision limit reached");
        to_acb_poly(F, f, prec);
        slong isolated = acb_poly_find_roots(roots, F, nullptr, 0, prec);
        if (isolated < deg) continue;
        std::vector<slong> order(deg);
        for (slong i = 0; i < deg; ++i) order[i] = i;
        std::sort(order.begin(), order.end(), [&](slong x, slong y) {
            int c = arf_cmp(arb_midref(acb_realref(roots + x)), arb_midref(acb_realref(roots + y)));
            return c != 0 ? c < 0 : arf_cmp(arb_midref(acb_imagref(roots + x)), arb_midref(acb_imagref(roots + y))) < 0;
        });
        to_acb_poly(Dp, den, prec);
        bool ok = true;
        out.assign(deg, {});
        for (slong r = 0; r < deg && ok; ++r) {
            acb_srcptr z = roots + order[r];
            out[r].push_back(ball_result(z, digits));
            acb_poly_evaluate(dv, Dp, z, prec);
            if (acb_contains_zero(dv)) { ok = false; break; }
            for (size_t k = 0; k < nums.size(); ++k) {
                to_acb_poly(Np, nums[k], prec);
                acb_poly_evaluate(v, Np, z, prec);
                acb_div(v, v, dv, prec);
                bool small = mag_cmp_2exp_si(arb_radref(acb_realref(v)), -goal) <= 0 &&
                             mag_cmp_2exp_si(arb_radref(acb_imagref(v)), -goal) <= 0;
                if (acb_rel_accuracy_bits(v) < goal && !small) { ok = false; break; }
                out[r].push_back(ball_result(v, digits));
            }
        }
        if (ok) break;
    }
    acb_clear(dv);
    acb_clear(v);
    _acb_vec_clear(roots, deg);
    acb_poly_clear(F);
    acb_poly_clear(Dp);
    acb_poly_clear(Np);
    return out;
}

}  // namespace

std::vector<std::vector<BallResult>> evaluate_at_roots(const std::vector<Expr>& f, const std::vector<std::vector<Expr>>& nums,
                                                       const std::vector<Expr>& den, long digits) {
    bool real = all_real(f) && all_real(den);
    for (auto& n : nums) real = real && all_real(n);
    if (!real) return evaluate_at_roots_gaussian(f, nums, den, digits);
    fmpq_poly_t fq, dq;
    fmpq_poly_init(fq);
    fmpq_poly_init(dq);
    to_fmpq_poly(fq, f);
    to_fmpq_poly(dq, den);
    std::vector<fmpq_poly_struct> nq(nums.size());
    for (size_t k = 0; k < nums.size(); ++k) {
        fmpq_poly_init(&nq[k]);
        to_fmpq_poly(&nq[k], nums[k]);
    }
    const slong deg = fmpq_poly_degree(fq);
    std::vector<std::vector<BallResult>> out;
    if (deg >= 1) {
        fmpz_poly_t fz;
        fmpz_poly_init(fz);
        fmpq_poly_get_numerator(fz, fq);
        acb_ptr roots = _acb_vec_init(deg);
        const slong goal = (slong)(digits * 3.33) + 16;
        acb_poly_t dp, np;
        acb_poly_init(dp);
        acb_poly_init(np);
        acb_t dv, v;
        acb_init(dv);
        acb_init(v);
        for (slong prec = goal + 32;; prec *= 2) {
            check_deadline();
            arb_fmpz_poly_complex_roots(roots, fz, 0, prec);
            acb_poly_set_fmpq_poly(dp, dq, prec);
            std::vector<acb_poly_struct> nps(nums.size());  // converted once per precision
            for (size_t k = 0; k < nums.size(); ++k) {
                acb_poly_init(&nps[k]);
                acb_poly_set_fmpq_poly(&nps[k], &nq[k], prec);
            }
            bool ok = true;
            out.assign(deg, {});
            for (slong r = 0; r < deg && ok; ++r) {
                out[r].push_back(ball_result(roots + r, digits));
                acb_poly_evaluate(dv, dp, roots + r, prec);
                if (acb_contains_zero(dv)) { ok = false; break; }
                for (size_t k = 0; k < nums.size(); ++k) {
                    acb_poly_evaluate(v, &nps[k], roots + r, prec);
                    acb_div(v, v, dv, prec);
                    // Relative accuracy, or absolute when the value is (close to) zero.
                    bool small = mag_cmp_2exp_si(arb_radref(acb_realref(v)), -goal) <= 0 &&
                                 mag_cmp_2exp_si(arb_radref(acb_imagref(v)), -goal) <= 0;
                    if (acb_rel_accuracy_bits(v) < goal && !small) { ok = false; break; }
                    out[r].push_back(ball_result(v, digits));
                }
            }
            for (auto& q : nps) acb_poly_clear(&q);
            if (ok) break;
            if (prec > 1000000) throw UnsupportedDomainError("roots: precision limit reached");
        }
        acb_clear(dv);
        acb_clear(v);
        acb_poly_clear(dp);
        acb_poly_clear(np);
        _acb_vec_clear(roots, deg);
        fmpz_poly_clear(fz);
    }
    for (auto& p : nq) fmpq_poly_clear(&p);
    fmpq_poly_clear(fq);
    fmpq_poly_clear(dq);
    return out;
}

std::vector<std::vector<BallResult>> evaluate_at_real_roots(const std::vector<Expr>& f,
                                                            const std::vector<std::vector<Expr>>& nums,
                                                            const std::vector<Expr>& den, long digits) {
    bool real = all_real(f) && all_real(den);
    for (auto& n : nums) real = real && all_real(n);
    if (!real) {
        // Gaussian coefficients: the solutions whose coordinates are all real (ball imaginary
        // parts exactly zero cannot be certified here; a coordinate is real when its imaginary
        // part is below the requested accuracy and the root is the only one in its ball).
        std::vector<std::vector<BallResult>> out;
        for (auto& row : evaluate_at_roots_gaussian(f, nums, den, digits)) {
            bool all = true;
            for (size_t k = 1; k < row.size(); ++k) all = all && std::abs(row[k].imag_d) <= std::max(1e-300, row[k].radius * 4);
            if (!all) continue;
            for (auto& b : row) b.certified = false;  // real only to the requested accuracy
            out.push_back(row);
        }
        return out;
    }
    fmpq_poly_t fq, dq;
    fmpq_poly_init(fq);
    fmpq_poly_init(dq);
    to_fmpq_poly(fq, f);
    to_fmpq_poly(dq, den);
    std::vector<fmpq_poly_struct> nq(nums.size());
    for (size_t k = 0; k < nums.size(); ++k) {
        fmpq_poly_init(&nq[k]);
        to_fmpq_poly(&nq[k], nums[k]);
    }
    fmpz_poly_t fz, fneg;
    fmpz_poly_init(fz);
    fmpz_poly_init(fneg);
    fmpq_poly_get_numerator(fz, fq);
    bool zero_root = fmpz_poly_degree(fz) >= 1 && fmpz_is_zero(fmpz_poly_get_coeff_ptr(fz, 0));
    if (zero_root) fmpz_poly_shift_right(fz, fz, 1);
    fmpz_poly_set(fneg, fz);
    for (slong i = 1; i <= fmpz_poly_degree(fneg); i += 2)
        fmpz_neg(fmpz_poly_get_coeff_ptr(fneg, i), fmpz_poly_get_coeff_ptr(fneg, i));
    std::vector<Isolated> pos = positive_roots(fz), neg = positive_roots(fneg);
    const slong goal = (slong)(digits * 3.33) + 16;
    std::vector<std::vector<BallResult>> out;
    arb_poly_t dp, np;
    arb_poly_init(dp);
    arb_poly_init(np);
    arb_t root, dv, v;
    arb_init(root);
    arb_init(dv);
    arb_init(v);
    acb_t z;
    acb_init(z);
    for (slong bits = goal + 32;; bits *= 2) {
        check_deadline();
        const slong prec = bits + 64;
        // Balls for the roots in increasing order: negatives (reversed), 0, positives.
        std::vector<arb_struct> balls;
        auto add_ball = [&](const fmpz_poly_t g, const Isolated& r, bool negate) {
            arb_struct b;
            arb_init(&b);
            refine(&b, g, r, bits, prec);
            if (negate) arb_neg(&b, &b);
            balls.push_back(b);
        };
        for (const auto& r : neg) add_ball(fneg, r, true);
        if (zero_root) {
            arb_struct b;
            arb_init(&b);
            balls.push_back(b);
        }
        for (const auto& r : pos) add_ball(fz, r, false);
        std::sort(balls.begin(), balls.end(), [](const arb_struct& x, const arb_struct& y) {
            return arf_cmp(arb_midref(&x), arb_midref(&y)) < 0;
        });
        arb_poly_set_fmpq_poly(dp, dq, prec);
        std::vector<arb_poly_struct> nps(nums.size());  // converted once per precision
        for (size_t k = 0; k < nums.size(); ++k) {
            arb_poly_init(&nps[k]);
            arb_poly_set_fmpq_poly(&nps[k], &nq[k], prec);
        }
        bool ok = true;
        out.assign(balls.size(), {});
        for (size_t r = 0; r < balls.size() && ok; ++r) {
            acb_set_arb(z, &balls[r]);
            out[r].push_back(ball_result(z, digits));
            arb_poly_evaluate(dv, dp, &balls[r], prec);
            if (arb_contains_zero(dv)) { ok = false; break; }
            for (size_t k = 0; k < nums.size(); ++k) {
                arb_poly_evaluate(v, &nps[k], &balls[r], prec);
                arb_div(v, v, dv, prec);
                bool small = mag_cmp_2exp_si(arb_radref(v), -goal) <= 0;
                if (arb_rel_accuracy_bits(v) < goal && !small) { ok = false; break; }
                acb_set_arb(z, v);
                out[r].push_back(ball_result(z, digits));
            }
        }
        for (auto& b : balls) arb_clear(&b);
        for (auto& q : nps) arb_poly_clear(&q);
        if (ok) break;
        if (bits > 1000000) throw UnsupportedDomainError("roots: precision limit reached");
    }
    acb_clear(z);
    arb_clear(root);
    arb_clear(dv);
    arb_clear(v);
    arb_poly_clear(dp);
    arb_poly_clear(np);
    fmpz_poly_clear(fz);
    fmpz_poly_clear(fneg);
    for (auto& p : nq) fmpq_poly_clear(&p);
    fmpq_poly_clear(fq);
    fmpq_poly_clear(dq);
    return out;
}

// Isolating intervals [lo, hi] of the real roots of the squarefree integer polynomial (decimal coefficient strings,
// low to high), increasing, as exact "p/q" strings. An exactly found root gives lo == hi. Otherwise the interval holds
// one root and neither endpoint is a root (f(lo) f(hi) < 0). Descartes/VCA bisection: cheap when few roots are real.
std::vector<std::pair<std::string, std::string>> isolate_real_roots(const std::vector<std::string>& coeffs) {
    fmpz_poly_t fz, fneg;
    fmpz_poly_init(fz);
    fmpz_poly_init(fneg);
    fmpz_t z;
    fmpz_init(z);
    for (size_t i = 0; i < coeffs.size(); ++i) {
        if (fmpz_set_str(z, coeffs[i].c_str(), 10) != 0) {
            fmpz_clear(z);
            fmpz_poly_clear(fz);
            fmpz_poly_clear(fneg);
            throw UnsupportedDomainError("real_root_intervals: bad coefficient");
        }
        fmpz_poly_set_coeff_fmpz(fz, (slong)i, z);
    }
    fmpz_clear(z);
    struct Iv { fmpq_t lo, hi; Iv() { fmpq_init(lo); fmpq_init(hi); } Iv(const Iv& o) { fmpq_init(lo); fmpq_init(hi); fmpq_set(lo, o.lo); fmpq_set(hi, o.hi); }
                Iv& operator=(const Iv& o) { fmpq_set(lo, o.lo); fmpq_set(hi, o.hi); return *this; } ~Iv() { fmpq_clear(lo); fmpq_clear(hi); } };
    std::vector<Iv> res;
    if (fmpz_poly_degree(fz) >= 1) {
        bool zero_root = fmpz_is_zero(fmpz_poly_get_coeff_ptr(fz, 0));
        fmpz_poly_t full_pos, full_neg;  // with the zero root: the endpoint 0 is a root of these
        fmpz_poly_init(full_pos);
        fmpz_poly_init(full_neg);
        fmpz_poly_set(full_pos, fz);
        fmpz_poly_set(full_neg, fz);
        for (slong i = 1; i <= fmpz_poly_degree(full_neg); i += 2)
            fmpz_neg(fmpz_poly_get_coeff_ptr(full_neg, i), fmpz_poly_get_coeff_ptr(full_neg, i));
        if (zero_root) fmpz_poly_shift_right(fz, fz, 1);
        fmpz_poly_set(fneg, fz);
        for (slong i = 1; i <= fmpz_poly_degree(fneg); i += 2)
            fmpz_neg(fmpz_poly_get_coeff_ptr(fneg, i), fmpz_poly_get_coeff_ptr(fneg, i));
        fmpz_poly_t df;
        fmpz_poly_init(df);
        fmpq_t m, t, v;
        fmpq_init(m);
        fmpq_init(t);
        fmpq_init(v);
        auto sgn = [&](const fmpz_poly_t g, const fmpq_t x) {
            fmpq_t r;
            fmpq_init(r);
            fmpz_poly_evaluate_fmpq(r, g, x);
            int sg = fmpq_sgn(r);
            fmpq_clear(r);
            return sg;
        };
        auto dyadic = [&](fmpq_t out, const fmpz_t num, slong k) {
            fmpz_set(fmpq_numref(out), num);
            fmpz_one(fmpq_denref(out));
            if (k >= 0) fmpq_div_2exp(out, out, (ulong)k);
            else fmpq_mul_2exp(out, out, (ulong)(-k));
        };
        auto run = [&](const fmpz_poly_t g0, bool negate) {
            const fmpz_poly_struct* g = negate ? full_neg : full_pos;  // sign tests use the full polynomial
            fmpz_poly_derivative(df, g);
            std::vector<Iv> part;
            for (const Isolated& r : positive_roots(g0)) {
                Iv iv;
                dyadic(iv.lo, r.num, r.k);
                if (r.exact) {
                    fmpq_set(iv.hi, iv.lo);
                } else {
                    fmpz_t n1;
                    fmpz_init(n1);
                    fmpz_add_ui(n1, r.num, 1);
                    dyadic(iv.hi, n1, r.k);
                    fmpz_clear(n1);
                    // Make both endpoints non-roots, keeping the one root inside (see refine()): for x in
                    // the open interval, the root lies right of x iff f(x) has the sign just right of lo.
                    int sa = sgn(g, iv.lo);
                    if (sa == 0) sa = sgn(df, iv.lo);
                    bool exact_found = false;
                    if (sgn(g, iv.lo) == 0) {
                        fmpq_sub(t, iv.hi, iv.lo);
                        for (int j = 1; j < 100000 && !exact_found; ++j) {
                            fmpq_div_2exp(t, t, 1);
                            fmpq_add(m, iv.lo, t);
                            int sm = sgn(g, m);
                            if (sm == 0) { fmpq_set(iv.lo, m); fmpq_set(iv.hi, m); exact_found = true; }
                            else if (sm == sa) { fmpq_set(iv.lo, m); break; }
                        }
                    }
                    if (!exact_found && sgn(g, iv.hi) == 0) {
                        fmpq_sub(t, iv.hi, iv.lo);
                        for (int j = 1; j < 100000 && !exact_found; ++j) {
                            fmpq_div_2exp(t, t, 1);
                            fmpq_sub(m, iv.hi, t);
                            int sm = sgn(g, m);
                            if (sm == 0) { fmpq_set(iv.lo, m); fmpq_set(iv.hi, m); exact_found = true; }
                            else if (sm != sa) { fmpq_set(iv.hi, m); break; }
                        }
                    }
                }
                if (negate) {
                    fmpq_neg(iv.lo, iv.lo);
                    fmpq_neg(iv.hi, iv.hi);
                    fmpq_swap(iv.lo, iv.hi);
                }
                part.push_back(iv);
            }
            for (auto& iv : part) res.push_back(iv);
        };
        run(fneg, true);
        if (zero_root) res.emplace_back();  // [0, 0]
        run(fz, false);
        std::sort(res.begin(), res.end(), [](const Iv& a, const Iv& b) { return fmpq_cmp(a.lo, b.lo) < 0; });
        fmpq_clear(m);
        fmpq_clear(t);
        fmpq_clear(v);
        fmpz_poly_clear(df);
        fmpz_poly_clear(full_pos);
        fmpz_poly_clear(full_neg);
    }
    std::vector<std::pair<std::string, std::string>> out;
    auto str = [](const fmpq_t q) {
        char* c = fmpq_get_str(nullptr, 10, q);
        std::string r(c);
        flint_free(c);
        return r;
    };
    for (auto& iv : res) out.emplace_back(str(iv.lo), str(iv.hi));
    fmpz_poly_clear(fz);
    fmpz_poly_clear(fneg);
    return out;
}

}  // namespace wolfsymb
