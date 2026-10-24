#include "numeric/eval.hpp"

#include <flint/acb.h>
#include <flint/acb_dirichlet.h>
#include <flint/arb.h>

#include <cmath>
#include <deque>

#include "eta/eta.hpp"
#include "expr/ops.hpp"
#include "polylog/polylog.hpp"
#include "polylog/rules.hpp"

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

bool is_variadic(const CallNode& c, const char* name) {
    return !c.head->is_derivative() && c.head->arity < 0 && c.head->name == name;
}

class Evaluator {
public:
    explicit Evaluator(slong prec) : prec_(prec) {}
    bool certified() const { return certified_; }
    ~Evaluator() {
        if (mzv_vals_) _arb_vec_clear(mzv_vals_, (slong)mzv_index_.size());
    }

    void run(const Expr& root, acb_t out) {
        std::vector<Expr> order = postorder(root);
        batch_mzv(order);
        for (const Expr& n : order) {
            balls_.emplace_back();
            index_.emplace(n, balls_.size() - 1);
            step(n, balls_.back().v);
        }
        acb_set(out, balls_[index_.at(root)].v);
    }

private:
    const acb_struct* at(const Expr& e) { return balls_[index_.at(e)].v; }

    // All multiple zeta values of the expression in one batch (shared suffix sums).
    void batch_mzv(const std::vector<Expr>& order) {
        std::vector<polylog::SignedWord> words;
        for (const Expr& n : order) {
            if (n.kind() != Kind::Call || !is_variadic(as<CallNode>(n), "mzv")) continue;
            std::vector<int> s;
            if (!polylog_indices(as<CallNode>(n).args, 0, s))
                throw UnsupportedDomainError("evaluate: zeta(s1, ..., sk) needs integer indices");
            mzv_index_.emplace(n, words.size());
            words.push_back(s);
        }
        if (words.empty()) return;
        mzv_vals_ = _arb_vec_init((slong)words.size());
        polylog::mzv_batch(mzv_vals_, words, prec_);
    }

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
                if (is_variadic(c, "eta")) {
                    if (c.args.size() > 2) certified_ = false;  // estimated tail (eta.hpp)
                    eta_acb(r, eta_indices(n, 1), at(c.args[0]), prec_);
                    return;
                }
                if (is_variadic(c, "mzv")) {  // Hölder convolution (polylog/mzv.cpp), batched in run()
                    acb_set_arb(r, mzv_vals_ + mzv_index_.at(n));
                    return;
                }
                if (is_variadic(c, "hpl")) {
                    std::vector<int> a;
                    if (!polylog_indices(c.args, 1, a)) throw UnsupportedDomainError("evaluate: hpl needs integer indices");
                    polylog::hpl(r, a, at(c.args[0]), prec_);
                    return;
                }
                if (is_variadic(c, "mpl")) {
                    // Letters are identified as expressions; y is singular when it is one of them.
                    ExprMap<int> ids;
                    std::vector<Expr> distinct;
                    std::vector<std::vector<int>> word(1);
                    for (size_t i = 1; i < c.args.size(); ++i) {
                        auto it = ids.find(c.args[i]);
                        if (it == ids.end()) {
                            it = ids.emplace(c.args[i], (int)distinct.size()).first;
                            distinct.push_back(c.args[i]);
                        }
                        word[0].push_back(it->second);
                    }
                    acb_ptr lt = _acb_vec_init((slong)distinct.size());
                    for (size_t i = 0; i < distinct.size(); ++i) acb_set(lt + i, at(distinct[i]));
                    auto yl = ids.find(c.args[0]);
                    try {
                        polylog::mpl_batch(r, word, lt, (slong)distinct.size(), at(c.args[0]),
                                           yl == ids.end() ? -1 : yl->second, prec_);
                    } catch (...) {
                        _acb_vec_clear(lt, (slong)distinct.size());
                        throw;
                    }
                    _acb_vec_clear(lt, (slong)distinct.size());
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
                    case Builtin::Re: acb_set_arb(r, acb_realref(x)); return;
                    case Builtin::Im: acb_set_arb(r, acb_imagref(x)); return;
                    case Builtin::Conjugate: acb_conj(r, x); return;
                    case Builtin::Abs: acb_abs(acb_realref(r), x, prec_); arb_zero(acb_imagref(r)); return;
                    case Builtin::Arg:
                        // principal value in (-pi, pi]; undefined at 0, and not decided on a ball
                        // around a point of the negative real axis (the cut).
                        if (acb_is_zero(x)) throw UndefinedValueError("evaluate: arg(0) is undefined");
                        if (acb_contains_zero(x))
                            throw NumericalPrecisionError("evaluate: arg: the argument cannot be separated from 0");
                        if (arb_is_negative(acb_realref(x)) && arb_contains_zero(acb_imagref(x)) &&
                            !arb_is_zero(acb_imagref(x)))
                            throw NumericalPrecisionError("evaluate: arg: the argument lies on the cut (-inf, 0] within its error");
                        acb_arg(acb_realref(r), x, prec_);
                        arb_zero(acb_imagref(r));
                        return;
                    case Builtin::ATan2: {
                        const acb_struct* xx = at(c.args[1]);
                        if (!arb_is_zero(acb_imagref(x)) || !arb_is_zero(acb_imagref(xx)))
                            throw UnsupportedDomainError("evaluate: atan2 takes real arguments");
                        if (arb_is_zero(acb_realref(x)) && arb_is_zero(acb_realref(xx)))
                            throw UndefinedValueError("evaluate: atan2(0, 0) is undefined");
                        if (arb_contains_zero(acb_realref(xx)) && arb_contains_zero(acb_realref(x)))
                            throw NumericalPrecisionError("evaluate: atan2: the point cannot be separated from (0, 0)");
                        if (arb_is_negative(acb_realref(xx)) && arb_contains_zero(acb_realref(x)) &&
                            !arb_is_zero(acb_realref(x)))
                            throw NumericalPrecisionError("evaluate: atan2: the point lies on the cut y = 0, x < 0 within its error");
                        arb_atan2(acb_realref(r), acb_realref(x), acb_realref(xx), prec_);
                        arb_zero(acb_imagref(r));
                        return;
                    }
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
    ExprMap<size_t> mzv_index_;
    arb_ptr mzv_vals_ = nullptr;
    bool certified_ = true;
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
        if (ball_accurate(out, want)) return;
    }
    throw NumericalPrecisionError("evaluate: could not reach " + std::to_string(digits) + " digits");
}

void evaluate_acb_at(const Expr& e, acb_t out, slong prec) { Evaluator(prec).run(e, out); }

BallResult ball_result(const acb_t z, long digits) {
    BallResult r;
    r.digits = digits;
    r.real = mid_str(acb_realref(z), digits);
    r.imag = mid_str(acb_imagref(z), digits);
    r.real_d = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    r.imag_d = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    r.radius = std::max(mag_get_d(arb_radref(acb_realref(z))), mag_get_d(arb_radref(acb_imagref(z))));
    return r;
}

bool ball_accurate(const acb_t z, slong want) {
    if (acb_is_zero(z) || acb_rel_accuracy_bits(z) >= want) return true;
    // A ball around zero whose radius is below 2^-want counts as zero.
    if (!acb_contains_zero(z)) return false;
    mag_t m;
    mag_init(m);
    acb_get_mag(m, z);
    bool ok = mag_cmp_2exp_si(m, -want) < 0;
    mag_clear(m);
    return ok;
}

BallResult evaluate_arb(const Expr& e, long digits) {
    if (digits < 1 || digits > 100000) throw UnsupportedDomainError("evaluate: digits must be between 1 and 100000");
    slong want = (slong)std::ceil(digits * 3.3219280948873623) + 4;
    slong prec = want + 32;
    Ball z;
    for (int attempt = 0; attempt < 8; ++attempt, prec *= 2) {
        Evaluator ev(prec);
        ev.run(e, z.v);
        if (ball_accurate(z.v, want)) {
            BallResult r = ball_result(z.v, digits);
            r.certified = ev.certified();
            return r;
        }
    }
    throw NumericalPrecisionError("evaluate: could not reach " + std::to_string(digits) +
                                  " digits (the value may be exactly zero, singular or ill-conditioned)");
}

}  // namespace wolfsymb
