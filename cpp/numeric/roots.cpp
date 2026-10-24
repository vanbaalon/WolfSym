#include "numeric/roots.hpp"

#include <flint/acb_poly.h>
#include <flint/arb_fmpz_poly.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz_poly.h>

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

}  // namespace

std::vector<std::vector<BallResult>> evaluate_at_roots(const std::vector<Expr>& f, const std::vector<std::vector<Expr>>& nums,
                                                       const std::vector<Expr>& den, long digits) {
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
            bool ok = true;
            out.assign(deg, {});
            for (slong r = 0; r < deg && ok; ++r) {
                out[r].push_back(ball_result(roots + r, digits));
                acb_poly_evaluate(dv, dp, roots + r, prec);
                if (acb_contains_zero(dv)) { ok = false; break; }
                for (size_t k = 0; k < nums.size(); ++k) {
                    acb_poly_set_fmpq_poly(np, &nq[k], prec);
                    acb_poly_evaluate(v, np, roots + r, prec);
                    acb_div(v, v, dv, prec);
                    // Relative accuracy, or absolute when the value is (close to) zero.
                    bool small = mag_cmp_2exp_si(arb_radref(acb_realref(v)), -goal) <= 0 &&
                                 mag_cmp_2exp_si(arb_radref(acb_imagref(v)), -goal) <= 0;
                    if (acb_rel_accuracy_bits(v) < goal && !small) { ok = false; break; }
                    out[r].push_back(ball_result(v, digits));
                }
            }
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

}  // namespace wolfsymb
