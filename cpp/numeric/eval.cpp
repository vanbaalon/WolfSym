#include "core/deadline.hpp"
#include "numeric/eval.hpp"

#include <flint/acb.h>
#include <flint/acb_dirichlet.h>
#include <flint/acb_elliptic.h>
#include <flint/acb_hypgeom.h>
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

// A condition the balls at this precision cannot decide (retried at higher precision).
struct Undecided {};

bool is_logic(const Expr& n) {  // children are evaluated on demand, never eagerly
    if (n.kind() != Kind::Call) return false;
    const Head* h = as<CallNode>(n).head;
    return h->special == Special::Piecewise || h->special == Special::And || h->special == Special::Or ||
           (!h->is_derivative() && h->builtin == Builtin::Not);
}

bool is_predicate(const Expr& n) {
    if (n.kind() != Kind::Call) return false;
    const Head* h = as<CallNode>(n).head;
    if (h->is_derivative()) return false;
    if (h->special == Special::And || h->special == Special::Or) return true;
    switch (h->builtin) {
        case Builtin::Lt: case Builtin::Le: case Builtin::Eq: case Builtin::Ne: case Builtin::Not:
        case Builtin::True: case Builtin::False: return true;
        default: return false;
    }
}

// Post-order that does not enter piecewise/and/or/not nodes: their parts are evaluated lazily.
std::vector<Expr> lazy_postorder(const Expr& root) {
    std::vector<Expr> out;
    ExprSet seen;
    std::vector<std::pair<Expr, bool>> stack{{root, false}};
    while (!stack.empty()) {
        auto [n, expanded] = stack.back();
        stack.pop_back();
        if (expanded) { out.push_back(n); continue; }
        if (!seen.insert(n).second) continue;
        stack.push_back({n, true});
        if (is_logic(n)) continue;
        std::vector<Expr> kids = children(n);
        for (auto it = kids.rbegin(); it != kids.rend(); ++it) stack.push_back({*it, false});
    }
    return out;
}

class Evaluator {
public:
    explicit Evaluator(slong prec) : prec_(prec) {}

    // Truth of a predicate: 1 true, 0 false, -1 not decided at this precision (Kleene logic for
    // and/or/not; ordering needs real values; non-finite values are undecided).
    int truth(const Expr& c) {
        auto it = truth_.find(c);
        if (it != truth_.end()) return it->second;
        int t = truth_step(c);
        truth_.emplace(c, t);
        return t;
    }

    void prepare(const Expr& root) { batch_mzv(postorder(root)); }
    void prepare_all(const std::vector<Expr>& roots) {
        ExprSet seen;
        std::vector<Expr> order;
        for (const Expr& r : roots)
            for (const Expr& n : postorder(r))
                if (seen.insert(n).second) order.push_back(n);
        batch_mzv(order);
    }
    // The symbol takes the value of a closed expression (evaluated here, shared with the outputs).
    void bind(const Expr& symbol, const Expr& value) {
        ensure(value);
        index_[symbol] = index_.at(value);
    }
    const acb_struct* value(const Expr& e) {
        ensure(e);
        return at(e);
    }
    bool certified() const { return certified_; }
    ~Evaluator() {
        if (mzv_vals_) _arb_vec_clear(mzv_vals_, (slong)mzv_index_.size());
    }

    void run(const Expr& root, acb_t out) {
        prepare(root);
        ensure(root);
        acb_set(out, balls_[index_.at(root)].v);
    }

private:
    const acb_struct* at(const Expr& e) { return balls_[index_.at(e)].v; }

    // Values of e and of everything it needs (piecewise branches only when chosen).
    void ensure(const Expr& e) {
        if (index_.count(e)) return;
        for (const Expr& n : lazy_postorder(e)) {
            if (index_.count(n)) continue;
            check_deadline();
            Ball tmp;
            step(n, tmp.v);
            balls_.emplace_back();
            acb_swap(balls_.back().v, tmp.v);
            index_.emplace(n, balls_.size() - 1);
        }
    }

    int truth_step(const Expr& c) {
        if (c.kind() != Kind::Call) throw UnsupportedDomainError("evaluate: a condition must be a predicate");
        auto& call = as<CallNode>(c);
        const Head* h = call.head;
        if (h->special == Special::And || h->special == Special::Or) {
            bool is_and = h->special == Special::And;
            bool unknown = false;
            for (const Expr& a : call.args) {
                int t = truth(a);
                if (t == (is_and ? 0 : 1)) return t;   // decided by one part, the rest is not evaluated
                if (t < 0) unknown = true;
            }
            return unknown ? -1 : (is_and ? 1 : 0);
        }
        switch (h->is_derivative() ? Builtin::None : h->builtin) {
            case Builtin::True: return 1;
            case Builtin::False: return 0;
            case Builtin::Not: { int t = truth(call.args[0]); return t < 0 ? -1 : 1 - t; }
            case Builtin::Lt: case Builtin::Le: {
                ensure(call.args[0]);
                ensure(call.args[1]);
                const acb_struct* a = at(call.args[0]);
                const acb_struct* b = at(call.args[1]);
                if (!acb_is_finite(a) || !acb_is_finite(b)) return -1;
                bool ra = arb_is_zero(acb_imagref(a)), rb = arb_is_zero(acb_imagref(b));
                if (!ra || !rb) {
                    if ((!ra && !arb_contains_zero(acb_imagref(a))) || (!rb && !arb_contains_zero(acb_imagref(b))))
                        throw UnsupportedDomainError("evaluate: '" + h->name + "' orders real values; a value is not real");
                    return -1;
                }
                const arb_struct* x = acb_realref(a);
                const arb_struct* y = acb_realref(b);
                if (h->builtin == Builtin::Lt) return arb_lt(x, y) ? 1 : arb_ge(x, y) ? 0 : -1;
                return arb_le(x, y) ? 1 : arb_gt(x, y) ? 0 : -1;
            }
            case Builtin::Eq: case Builtin::Ne: {
                ensure(call.args[0]);
                ensure(call.args[1]);
                const acb_struct* a = at(call.args[0]);
                const acb_struct* b = at(call.args[1]);
                if (!acb_is_finite(a) || !acb_is_finite(b)) return -1;
                int eq = acb_eq(a, b) ? 1 : acb_ne(a, b) ? 0 : -1;
                if (eq < 0) return -1;
                return h->builtin == Builtin::Eq ? eq : 1 - eq;
            }
            default:
                throw UnsupportedDomainError("evaluate: '" + h->name + "' is not a predicate");
        }
    }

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

    // The real scalar helpers take real values: an imaginary part that is not decided to be 0 is
    // undecided while the ball contains 0, an error otherwise.
    const acb_struct* real_arg(const acb_struct* x, const std::string& name) {
        if (arb_is_zero(acb_imagref(x))) return x;
        if (arb_contains_zero(acb_imagref(x))) throw Undecided{};
        throw UnsupportedDomainError("evaluate: '" + name + "' takes real values");
    }

    void step(const Expr& n, acb_t r) {
        if (is_predicate(n)) {  // a predicate as a value: 1 or 0
            int t = truth(n);
            if (t < 0) throw Undecided{};
            acb_set_si(r, t);
            return;
        }
        if (n.kind() == Kind::Call && as<CallNode>(n).head->special == Special::Piecewise) {
            auto& a = as<CallNode>(n).args;
            for (size_t i = 0; i + 1 < a.size(); i += 2) {
                int t = truth(a[i + 1]);
                if (t < 0) throw Undecided{};
                if (t == 1) { ensure(a[i]); acb_set(r, at(a[i])); return; }
            }
            ensure(a.back());
            acb_set(r, at(a.back()));
            return;
        }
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
                if (!c.head->is_derivative() && (c.head->special == Special::Min || c.head->special == Special::Max)) {
                    bool is_min = c.head->special == Special::Min;
                    acb_set(r, real_arg(at(c.args[0]), c.head->name));
                    for (size_t i = 1; i < c.args.size(); ++i) {
                        const acb_struct* a = real_arg(at(c.args[i]), c.head->name);
                        if (is_min) arb_min(acb_realref(r), acb_realref(r), acb_realref(a), prec_);
                        else arb_max(acb_realref(r), acb_realref(r), acb_realref(a), prec_);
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
                    case Builtin::Floor: case Builtin::Ceil: case Builtin::Truncate: case Builtin::Round:
                    case Builtin::FractionalPart: {
                        // An integer value is only taken when the ball decides it; a ball across a jump
                        // is undecided (retried at higher precision).
                        const arb_struct* v = acb_realref(real_arg(x, c.head->name));
                        acb_zero(r);
                        switch (c.head->builtin) {
                            case Builtin::Floor: arb_floor(acb_realref(r), v, prec_); break;
                            case Builtin::Ceil: arb_ceil(acb_realref(r), v, prec_); break;
                            case Builtin::Round: arb_nint(acb_realref(r), v, prec_); break;
                            default: arb_trunc(acb_realref(r), v, prec_);
                        }
                        if (!arb_is_exact(acb_realref(r))) throw Undecided{};
                        if (c.head->builtin == Builtin::FractionalPart) arb_sub(acb_realref(r), v, acb_realref(r), prec_);
                        return;
                    }
                    case Builtin::Sign: case Builtin::UnitStep: {
                        const arb_struct* v = acb_realref(real_arg(x, c.head->name));
                        bool step = c.head->builtin == Builtin::UnitStep;
                        int s;
                        if (arb_is_zero(v)) s = step ? 1 : 0;
                        else if (arb_is_positive(v)) s = 1;
                        else if (arb_is_negative(v)) s = step ? 0 : -1;
                        else if (step && arb_is_nonnegative(v)) s = 1;
                        else throw Undecided{};
                        acb_set_si(r, s);
                        return;
                    }
                    case Builtin::Erf: acb_hypgeom_erf(r, x, prec_); return;
                    case Builtin::Erfc: acb_hypgeom_erfc(r, x, prec_); return;
                    case Builtin::BesselJ: acb_hypgeom_bessel_j(r, x, at(c.args[1]), prec_); return;
                    case Builtin::BesselY: acb_hypgeom_bessel_y(r, x, at(c.args[1]), prec_); return;
                    case Builtin::BesselI: acb_hypgeom_bessel_i(r, x, at(c.args[1]), prec_); return;
                    case Builtin::BesselK: acb_hypgeom_bessel_k(r, x, at(c.args[1]), prec_); return;
                    case Builtin::AiryAi: acb_hypgeom_airy(r, nullptr, nullptr, nullptr, x, prec_); return;
                    case Builtin::AiryAiPrime: acb_hypgeom_airy(nullptr, r, nullptr, nullptr, x, prec_); return;
                    case Builtin::AiryBi: acb_hypgeom_airy(nullptr, nullptr, r, nullptr, x, prec_); return;
                    case Builtin::AiryBiPrime: acb_hypgeom_airy(nullptr, nullptr, nullptr, r, x, prec_); return;
                    case Builtin::EllipticK: acb_elliptic_k(r, x, prec_); return;
                    case Builtin::EllipticE: acb_elliptic_e(r, x, prec_); return;
                    case Builtin::ExpIntegralEi: acb_hypgeom_ei(r, x, prec_); return;
                    case Builtin::ExpIntegralE: acb_hypgeom_expint(r, x, at(c.args[1]), prec_); return;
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
    ExprMap<int> truth_;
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
        try {
            Evaluator(prec).run(e, out);
        } catch (const Undecided&) {
            continue;
        }
        if (ball_accurate(out, want)) return;
    }
    throw NumericalPrecisionError("evaluate: could not reach " + std::to_string(digits) +
                                  " digits (or a condition could not be decided)");
}

void evaluate_acb_at(const Expr& e, acb_t out, slong prec) {
    try {
        Evaluator(prec).run(e, out);
    } catch (const Undecided&) {
        throw NumericalPrecisionError("evaluate: a condition cannot be decided at this precision");
    }
}

int truth_arb(const Expr& e, long digits) {
    slong prec = (slong)std::ceil(digits * 3.3219280948873623) + 36;
    for (int attempt = 0; attempt < 6; ++attempt, prec *= 2) {
        Evaluator ev(prec);
        ev.prepare(e);
        int t = ev.truth(e);
        if (t >= 0) return t;
    }
    return -1;
}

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

namespace {

// Why an output has no numerical value at any point: a symbol that is not an input, a declared
// function, a derivative head or a noncommutative product (empty if it has one).
std::string unsupported_reason(const Expr& out, const ExprSet& inputs) {
    for (const Expr& n : postorder(out)) {
        if (n.kind() == Kind::Symbol && !inputs.count(n))
            return "free symbol '" + as<SymbolNode>(n).name + "' is not an input";
        if (n.kind() != Kind::Call) continue;
        const Head* h = as<CallNode>(n).head;
        if (h->is_derivative()) return "no numerical value for the derivative of '" + h->name + "'";
        if (h->special == Special::NCMul) return "no numerical value for a noncommutative product";
        if (h->builtin == Builtin::None && h->special == Special::None)
            return "no numerical value for the declared function '" + h->name + "'";
    }
    return "";
}

bool has_estimated_tail(const Expr& out) {  // eta words of depth >= 2 (certified = false)
    for (const Expr& n : postorder(out))
        if (n.kind() == Kind::Call && is_variadic(as<CallNode>(n), "eta") && as<CallNode>(n).args.size() > 2)
            return true;
    return false;
}

}  // namespace

std::vector<std::vector<BatchValue>> evaluate_batch(const std::vector<Expr>& outputs, const std::vector<Expr>& inputs,
                                                    const std::vector<std::vector<Expr>>& points, long digits) {
    if (digits < 1 || digits > 100000) throw UnsupportedDomainError("evaluate_batch: digits must be between 1 and 100000");
    ExprSet inset;
    for (const Expr& v : inputs) {
        if (v.kind() != Kind::Symbol) throw UnsupportedDomainError("evaluate_batch: inputs must be symbols");
        inset.insert(v);
    }
    for (const auto& row : points)
        if (row.size() != inputs.size())
            throw ArityError("evaluate_batch: each point needs " + std::to_string(inputs.size()) + " values");
    const size_t nout = outputs.size();
    std::vector<std::string> reason(nout);
    std::vector<bool> certified(nout);
    for (size_t j = 0; j < nout; ++j) {
        reason[j] = unsupported_reason(outputs[j], inset);
        certified[j] = !has_estimated_tail(outputs[j]);
    }
    const slong want = (slong)std::ceil(digits * 3.3219280948873623) + 4;
    const int attempts = 8, nonfinite_after = 3;   // a value still non-finite after 3 precisions: a singular point
    std::vector<std::vector<BatchValue>> result(points.size(), std::vector<BatchValue>(nout));
    auto give_up = [&](BatchValue& b, const acb_struct* v, BatchStatus s, const std::string& why) {
        b.status = s;
        b.message = why;
        if (v && acb_is_finite(v)) b.ball = ball_result(v, digits);
        else b.ball.real_d = b.ball.imag_d = NAN, b.ball.radius = INFINITY;
    };
    try {
        for (size_t p = 0; p < points.size(); ++p) {
            check_deadline();
            auto& row = result[p];
            std::vector<size_t> pending;
            for (size_t j = 0; j < nout; ++j) {
                if (reason[j].empty()) pending.push_back(j);
                else row[j].status = BatchStatus::Unsupported, row[j].message = reason[j];
            }
            std::vector<int> nonfinite(nout, 0);
            slong prec = want + 32;
            for (int attempt = 0; attempt < attempts && !pending.empty(); ++attempt, prec *= 2) {
                bool last = attempt == attempts - 1;
                Evaluator ev(prec);
                try {
                    std::vector<Expr> roots = points[p];
                    for (size_t j : pending) roots.push_back(outputs[j]);
                    ev.prepare_all(roots);
                    for (size_t i = 0; i < inputs.size(); ++i) ev.bind(inputs[i], points[p][i]);
                } catch (const TimeBudgetExceeded&) {
                    throw;
                } catch (const Undecided&) {
                    if (last) for (size_t j : pending) give_up(row[j], nullptr, BatchStatus::PrecisionExhausted, "an input value cannot be decided");
                    continue;
                } catch (const Error& e) {
                    for (size_t j : pending) give_up(row[j], nullptr, BatchStatus::DomainInvalid, e.what());
                    break;
                }
                std::vector<size_t> still;
                for (size_t j : pending) {
                    try {
                        const acb_struct* v = ev.value(outputs[j]);
                        if (acb_is_finite(v) && ball_accurate(v, want)) {
                            row[j].status = BatchStatus::Finite;
                            row[j].ball = ball_result(v, digits);
                            row[j].ball.certified = certified[j];
                        } else if (!acb_is_finite(v) && (++nonfinite[j] >= nonfinite_after || last)) {
                            give_up(row[j], v, BatchStatus::Nonfinite, "the value is not finite (a pole or singular point)");
                        } else if (last) {
                            give_up(row[j], v, BatchStatus::PrecisionExhausted,
                                    "could not reach " + std::to_string(digits) + " digits");
                        } else {
                            still.push_back(j);
                        }
                    } catch (const TimeBudgetExceeded&) {
                        throw;
                    } catch (const Undecided&) {
                        if (last) give_up(row[j], nullptr, BatchStatus::PrecisionExhausted, "a condition cannot be decided");
                        else still.push_back(j);
                    } catch (const NumericalPrecisionError& e) {
                        if (last) give_up(row[j], nullptr, BatchStatus::PrecisionExhausted, e.what());
                        else still.push_back(j);
                    } catch (const Error& e) {   // undefined value (arg(0)), a real-only function at a non-real value, ...
                        give_up(row[j], nullptr, BatchStatus::DomainInvalid, e.what());
                    }
                }
                pending = std::move(still);
            }
        }
    } catch (const TimeBudgetExceeded&) {
        // the entries not reached keep the status Cancelled
    }
    return result;
}

BallResult evaluate_arb(const Expr& e, long digits) {
    if (digits < 1 || digits > 100000) throw UnsupportedDomainError("evaluate: digits must be between 1 and 100000");
    slong want = (slong)std::ceil(digits * 3.3219280948873623) + 4;
    slong prec = want + 32;
    Ball z;
    for (int attempt = 0; attempt < 8; ++attempt, prec *= 2) {
        Evaluator ev(prec);
        try {
            ev.run(e, z.v);
        } catch (const Undecided&) {
            continue;
        }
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
