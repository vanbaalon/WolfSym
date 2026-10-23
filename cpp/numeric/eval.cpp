#include "numeric/eval.hpp"

#include <flint/acb.h>
#include <flint/acb_dirichlet.h>
#include <flint/arb.h>

#include <cmath>
#include <deque>

#include "eta/eta.hpp"
#include "expr/ops.hpp"

namespace wolfsymb {

namespace {

struct Ball {
    acb_t v;
    Ball() { acb_init(v); }
    Ball(const Ball&) = delete;
    ~Ball() { acb_clear(v); }
};

void set_num(acb_t z, const Num& n, slong prec) {
    arb_set_fmpq(acb_realref(z), n.re(), prec);
    arb_set_fmpq(acb_imagref(z), n.im(), prec);
}

class Evaluator {
public:
    explicit Evaluator(slong prec) : prec_(prec) {}

    void run(const Expr& root, acb_t out) {
        for (const Expr& n : postorder(root)) {
            balls_.emplace_back();
            index_.emplace(n, balls_.size() - 1);
            step(n, balls_.back().v);
        }
        acb_set(out, balls_[index_.at(root)].v);
    }

private:
    const acb_struct* at(const Expr& e) { return balls_[index_.at(e)].v; }

    void step(const Expr& n, acb_t r) {
        switch (n.kind()) {
            case Kind::Number: set_num(r, num_of(n), prec_); return;
            case Kind::Constant:
                acb_zero(r);
                switch (as<ConstantNode>(n).id) {
                    case ConstantId::Pi: arb_const_pi(acb_realref(r), prec_); return;
                    case ConstantId::E: arb_const_e(acb_realref(r), prec_); return;
                    case ConstantId::EulerGamma: arb_const_euler(acb_realref(r), prec_); return;
                }
                return;
            case Kind::Symbol:
                throw UnsupportedDomainError("evaluate: free symbol '" + as<SymbolNode>(n).name +
                                             "'; substitute values first");
            case Kind::Add: {
                auto& a = as<AddNode>(n);
                Ball t, c;
                set_num(r, a.constant, prec_);
                for (size_t i = 0; i < a.terms.size(); ++i) {
                    set_num(c.v, a.coeffs[i], prec_);
                    acb_mul(t.v, c.v, at(a.terms[i]), prec_);
                    acb_add(r, r, t.v, prec_);
                }
                return;
            }
            case Kind::Mul: {
                auto& m = as<MulNode>(n);
                set_num(r, m.coeff, prec_);
                for (auto& f : m.factors) acb_mul(r, r, at(f), prec_);
                return;
            }
            case Kind::Pow: {
                auto& p = as<PowNode>(n);
                if (is_integer_number(p.exp)) acb_pow_fmpz(r, at(p.base), fmpq_numref(num_of(p.exp).re()), prec_);
                else acb_pow(r, at(p.base), at(p.exp), prec_);
                return;
            }
            case Kind::Call: {
                auto& c = as<CallNode>(n);
                if (!c.head->is_derivative() && c.head->arity < 0 && (c.head->name == "eta" || c.head->name == "mzv")) {
                    if (c.head->name == "eta") {
                        eta_acb(r, eta_indices(n, 1), at(c.args[0]), prec_);
                    } else {  // ζ_w = i^|w| η_w(i)
                        EtaWord w = eta_indices(n, 0);
                        acb_t i;
                        acb_init(i);
                        acb_onei(i);
                        eta_acb(r, w, i, prec_);
                        for (long k = 0; k < eta_weight(w) % 4; ++k) acb_mul_onei(r, r);
                        if (eta_twist(w) < 0) acb_neg(r, r);  // ζ_w = Z_w i^|w| η_w(i)
                        acb_clear(i);
                    }
                    return;
                }
                if (c.head->is_derivative() || c.head->builtin == Builtin::None)
                    throw UnsupportedDomainError("evaluate: no numerical value for '" + c.head->name + "'");
                const acb_struct* x = at(c.args[0]);
                switch (c.head->builtin) {
                    case Builtin::Exp: acb_exp(r, x, prec_); return;
                    case Builtin::Log: acb_log(r, x, prec_); return;
                    case Builtin::Sin: acb_sin(r, x, prec_); return;
                    case Builtin::Cos: acb_cos(r, x, prec_); return;
                    case Builtin::Tan: acb_tan(r, x, prec_); return;
                    case Builtin::Sinh: acb_sinh(r, x, prec_); return;
                    case Builtin::Cosh: acb_cosh(r, x, prec_); return;
                    case Builtin::Tanh: acb_tanh(r, x, prec_); return;
                    case Builtin::ASin: acb_asin(r, x, prec_); return;
                    case Builtin::ACos: acb_acos(r, x, prec_); return;
                    case Builtin::ATan: acb_atan(r, x, prec_); return;
                    case Builtin::ASinh: acb_asinh(r, x, prec_); return;
                    case Builtin::ACosh: acb_acosh(r, x, prec_); return;
                    case Builtin::ATanh: acb_atanh(r, x, prec_); return;
                    case Builtin::Gamma: acb_gamma(r, x, prec_); return;
                    case Builtin::Zeta: acb_zeta(r, x, prec_); return;
                    case Builtin::PolyGamma: acb_polygamma(r, x, at(c.args[1]), prec_); return;
                    case Builtin::StieltjesGamma: {
                        const Expr& n = c.args[0];
                        if (!is_integer_number(n) || num_of(n).is_negative_real())
                            throw UnsupportedDomainError("evaluate: stieltjesGamma needs a non-negative integer");
                        acb_t one;
                        acb_init(one);
                        acb_one(one);
                        acb_dirichlet_stieltjes(r, fmpq_numref(num_of(n).re()), one, prec_);
                        acb_clear(one);
                        return;
                    }
                    default: break;
                }
                throw UnsupportedDomainError("evaluate: no numerical value for '" + c.head->name + "'");
            }
            default:
                throw UnsupportedDomainError("evaluate: unsupported node");
        }
    }

    slong prec_;
    std::deque<Ball> balls_;
    ExprMap<size_t> index_;
};

std::string mid_str(const arb_t x, long digits) {
    char* s = arb_get_str(x, digits, ARB_STR_NO_RADIUS);
    std::string r(s);
    flint_free(s);
    return r;
}

}  // namespace

void evaluate_acb(acb_t out, const Expr& e, long digits) {
    if (digits < 1 || digits > 100000) throw UnsupportedDomainError("evaluate: digits must be between 1 and 100000");
    slong want = (slong)std::ceil(digits * 3.3219280948873623) + 4;
    slong prec = want + 32;
    for (int attempt = 0; attempt < 8; ++attempt, prec *= 2) {
        Evaluator(prec).run(e, out);
        if (acb_is_zero(out) || acb_rel_accuracy_bits(out) >= want) return;
        if (acb_contains_zero(out)) {
            mag_t m;
            mag_init(m);
            acb_get_mag(m, out);
            bool small = mag_cmp_2exp_si(m, -want) < 0;
            mag_clear(m);
            if (small) return;
        }
    }
    throw NumericalPrecisionError("evaluate: could not reach " + std::to_string(digits) + " digits");
}

BallResult evaluate_arb(const Expr& e, long digits) {
    if (digits < 1 || digits > 100000) throw UnsupportedDomainError("evaluate: digits must be between 1 and 100000");
    slong want = (slong)std::ceil(digits * 3.3219280948873623) + 4;
    slong prec = want + 32;
    Ball z;
    for (int attempt = 0; attempt < 8; ++attempt, prec *= 2) {
        Evaluator(prec).run(e, z.v);
        bool exact_zero = acb_is_zero(z.v);
        bool accurate = exact_zero || acb_rel_accuracy_bits(z.v) >= want;
        // A ball around zero whose radius is below 10^-digits counts as zero.
        if (!accurate && acb_contains_zero(z.v)) {
            mag_t m;
            mag_init(m);
            acb_get_mag(m, z.v);
            accurate = mag_cmp_2exp_si(m, -want) < 0;
            mag_clear(m);
        }
        if (!accurate) continue;
        BallResult r;
        r.digits = digits;
        r.real = mid_str(acb_realref(z.v), digits);
        r.imag = mid_str(acb_imagref(z.v), digits);
        r.real_d = arf_get_d(arb_midref(acb_realref(z.v)), ARF_RND_NEAR);
        r.imag_d = arf_get_d(arb_midref(acb_imagref(z.v)), ARF_RND_NEAR);
        r.radius = std::max(mag_get_d(arb_radref(acb_realref(z.v))), mag_get_d(arb_radref(acb_imagref(z.v))));
        return r;
    }
    throw NumericalPrecisionError("evaluate: could not reach " + std::to_string(digits) +
                                  " digits (the value may be exactly zero, singular or ill-conditioned)");
}

}  // namespace wolfsymb
