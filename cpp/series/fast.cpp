// Fast path for high-order numeric series.
//
// For expressions in x with rational coefficients, built from +, *, integer
// and rational powers, exp, log and the (inverse) trigonometric and
// hyperbolic functions, the series is computed with FLINT's truncated
// polynomial arithmetic and Newton-iteration series functions, which is
// quasi-linear in the order instead of the quadratic online recurrences of
// the lazy engine. Precision is fixed per run; when cancellations or
// negative valuations leave too few known terms, the run is repeated with
// more guard terms. Anything outside this vocabulary (symbolic or irrational
// coefficients, Puiseux exponents, logarithmic terms, prefactors) falls back
// to the lazy engine.
#include "series/fast.hpp"

#include <algorithm>

#include <flint/fmpq_poly.h>

#include "expr/ops.hpp"

namespace wolfsymb {

namespace {

struct NoFast {};

constexpr long kExact = 1L << 40;

class QP {
public:
    QP() { fmpq_poly_init(p_); }
    QP(const QP& o) { fmpq_poly_init(p_); fmpq_poly_set(p_, o.p_); }
    QP(QP&& o) noexcept { fmpq_poly_init(p_); fmpq_poly_swap(p_, o.p_); }
    QP& operator=(const QP& o) { if (this != &o) fmpq_poly_set(p_, o.p_); return *this; }
    QP& operator=(QP&& o) noexcept { fmpq_poly_swap(p_, o.p_); return *this; }
    ~QP() { fmpq_poly_clear(p_); }
    fmpq_poly_struct* get() { return p_; }
    const fmpq_poly_struct* get() const { return p_; }
    long length() const { return fmpq_poly_length(p_); }
    bool is_zero() const { return fmpq_poly_is_zero(p_); }

private:
    fmpq_poly_t p_;
};

// t^val * (p + O(t^(abs - val))); p(0) != 0 unless p == 0 (then val == abs).
struct FS {
    QP p;
    long val = 0;
    long abs = kExact;
};

class Fast {
public:
    Fast(const Expr& var, const Expr& point, long cap) : var_(var), point_(point), cap_(cap) {}

    FS eval(const Expr& e) {
        auto it = memo_.find(e);
        if (it != memo_.end()) return it->second;
        FS r = step(e);
        memo_.emplace(e, r);
        return r;
    }

private:
    // Drop leading zero coefficients into the valuation and cut at abs.
    void normalize(FS& a) {
        a.abs = std::min(a.abs, cap_);
        long keep = a.abs - a.val;
        if (keep <= 0) {
            fmpq_poly_zero(a.p.get());
            a.val = a.abs;
            return;
        }
        fmpq_poly_truncate(a.p.get(), keep);
        long z = 0, len = a.p.length();
        while (z < len && fmpz_is_zero(a.p.get()->coeffs + z)) ++z;
        if (z == len) {
            fmpq_poly_zero(a.p.get());
            a.val = a.abs;
            return;
        }
        if (z) {
            fmpq_poly_shift_right(a.p.get(), a.p.get(), z);
            a.val += z;
        }
    }

    long rel(const FS& a) const { return std::min(a.abs, cap_) - a.val; }

    FS number_(const Num& c) {
        if (!c.is_real()) throw NoFast{};
        FS r;
        fmpq_poly_set_fmpq(r.p.get(), c.re());
        r.val = 0;
        if (c.is_zero()) r.val = kExact;
        normalize(r);
        return r;
    }

    FS add_(const std::vector<std::pair<Num, FS>>& parts, const Num& constant) {
        FS r;
        r.abs = kExact;
        long vmin = kExact;
        std::vector<std::pair<Num, FS>> all = parts;
        if (!constant.is_zero()) all.push_back({Num(1), number_(constant)});
        for (auto& [c, f] : all) {
            r.abs = std::min(r.abs, f.abs);
            if (!f.p.is_zero()) vmin = std::min(vmin, f.val);
        }
        r.abs = std::min(r.abs, cap_);
        if (vmin >= r.abs) {
            r.val = r.abs;
            return r;
        }
        r.val = vmin;
        QP t;
        fmpq_t q;
        fmpq_init(q);
        for (auto& [c, f] : all) {
            if (f.p.is_zero()) continue;
            if (!c.is_real()) throw NoFast{};
            fmpq_poly_shift_left(t.get(), f.p.get(), f.val - vmin);
            fmpq_poly_scalar_mul_fmpq(t.get(), t.get(), c.re());
            fmpq_poly_add(r.p.get(), r.p.get(), t.get());
        }
        fmpq_clear(q);
        normalize(r);
        return r;
    }

    FS mul_(const FS& a, const FS& b) {
        FS r;
        if (a.p.is_zero() || b.p.is_zero()) {
            // zero known to absolute precision: a.abs + b.val (or b.abs + a.val)
            r.val = r.abs = std::min(a.p.is_zero() ? a.abs + b.val : kExact, b.p.is_zero() ? b.abs + a.val : kExact);
            normalize(r);
            return r;
        }
        long n = std::min(rel(a), rel(b));
        r.val = a.val + b.val;
        r.abs = r.val + n;
        fmpq_poly_mullow(r.p.get(), a.p.get(), b.p.get(), n);
        normalize(r);
        return r;
    }

    FS inv_(const FS& a) {
        if (a.p.is_zero()) throw NoFast{};  // division by a series with no known term
        FS r;
        long n = rel(a);
        r.val = -a.val;
        r.abs = r.val + n;
        fmpq_poly_inv_series(r.p.get(), a.p.get(), n);
        normalize(r);
        return r;
    }

    FS pow_int(const FS& a, long k) {
        if (k == 0) return number_(Num(1));
        if (k < 0) return inv_(pow_int(a, -k));
        if (a.p.is_zero()) {
            FS r;
            r.val = r.abs = std::min(cap_, a.abs * k);
            return r;
        }
        FS r;
        long n = rel(a);
        r.val = a.val * k;
        r.abs = r.val + n;
        fmpq_poly_pow_trunc(r.p.get(), a.p.get(), (ulong)k, n);
        normalize(r);
        return r;
    }

    // a^alpha for rational alpha: a0^alpha * t^(val alpha) * exp(alpha log(p/a0)).
    FS pow_rational(const FS& a, const Num& alpha) {
        if (a.p.is_zero()) throw NoFast{};
        Num idx = Num(a.val) * alpha;
        if (!idx.is_integer()) throw NoFast{};  // Puiseux: lazy engine
        fmpq_t a0;
        fmpq_init(a0);
        fmpq_poly_get_coeff_fmpq(a0, a.p.get(), 0);
        Num lead(a0, Num(0).im());
        fmpq_clear(a0);
        Expr l = pow(number(var_.ctx(), lead), number(var_.ctx(), alpha));
        if (!is_number(l) || !num_of(l).is_real()) throw NoFast{};
        long n = rel(a);
        QP q, lg;
        Num inv = Num(1) / lead;
        fmpq_poly_scalar_mul_fmpq(q.get(), a.p.get(), inv.re());
        fmpq_poly_log_series(lg.get(), q.get(), n);
        fmpq_poly_scalar_mul_fmpq(lg.get(), lg.get(), alpha.re());
        FS r;
        fmpq_poly_exp_series(r.p.get(), lg.get(), n);
        fmpq_poly_scalar_mul_fmpq(r.p.get(), r.p.get(), num_of(l).re());
        r.val = idx.get_si();
        r.abs = r.val + n;
        normalize(r);
        return r;
    }

    // The power series t^val p as a polynomial (val >= 0), known to abs.
    QP full(const FS& a) {
        if (a.val < 0) throw NoFast{};
        QP q;
        if (!a.p.is_zero()) fmpq_poly_shift_left(q.get(), a.p.get(), a.val);
        return q;
    }

    FS unary(Builtin f, const FS& a) {
        long n = std::min(a.abs, cap_);
        if (n <= 0) throw NoFast{};
        FS r;
        r.val = 0;
        r.abs = n;
        if (f == Builtin::Log) {
            // log needs constant term 1
            if (a.val != 0 || a.p.is_zero()) throw NoFast{};
            fmpq_t c;
            fmpq_init(c);
            fmpq_poly_get_coeff_fmpq(c, a.p.get(), 0);
            bool one = fmpq_is_one(c);
            fmpq_clear(c);
            if (!one) throw NoFast{};
            fmpq_poly_log_series(r.p.get(), a.p.get(), n);
            normalize(r);
            return r;
        }
        // The other functions need a vanishing constant term.
        if (!a.p.is_zero() && a.val < 1) throw NoFast{};
        QP q = full(a);
        switch (f) {
            case Builtin::Exp: fmpq_poly_exp_series(r.p.get(), q.get(), n); break;
            case Builtin::Sin: fmpq_poly_sin_series(r.p.get(), q.get(), n); break;
            case Builtin::Cos: fmpq_poly_cos_series(r.p.get(), q.get(), n); break;
            case Builtin::Tan: fmpq_poly_tan_series(r.p.get(), q.get(), n); break;
            case Builtin::Sinh: fmpq_poly_sinh_series(r.p.get(), q.get(), n); break;
            case Builtin::Cosh: fmpq_poly_cosh_series(r.p.get(), q.get(), n); break;
            case Builtin::Tanh: fmpq_poly_tanh_series(r.p.get(), q.get(), n); break;
            case Builtin::ATan: fmpq_poly_atan_series(r.p.get(), q.get(), n); break;
            case Builtin::ASin: fmpq_poly_asin_series(r.p.get(), q.get(), n); break;
            case Builtin::ASinh: fmpq_poly_asinh_series(r.p.get(), q.get(), n); break;
            case Builtin::ATanh: fmpq_poly_atanh_series(r.p.get(), q.get(), n); break;
            default: throw NoFast{};
        }
        normalize(r);
        return r;
    }

    FS step(const Expr& e) {
        switch (e.kind()) {
            case Kind::Number: return number_(num_of(e));
            case Kind::Symbol: {
                if (e != var_) throw NoFast{};
                FS r;
                if (is_zero(point_)) {
                    fmpq_poly_set_si(r.p.get(), 1);
                    r.val = 1;
                } else {
                    fmpq_poly_set_fmpq(r.p.get(), num_of(point_).re());
                    fmpq_t one;
                    fmpq_init(one);
                    fmpq_one(one);
                    fmpq_poly_set_coeff_fmpq(r.p.get(), 1, one);
                    fmpq_clear(one);
                }
                normalize(r);
                return r;
            }
            case Kind::Add: {
                auto& a = as<AddNode>(e);
                std::vector<std::pair<Num, FS>> parts;
                for (size_t i = 0; i < a.terms.size(); ++i) parts.push_back({a.coeffs[i], eval(a.terms[i])});
                return add_(parts, a.constant);
            }
            case Kind::Mul: {
                auto& m = as<MulNode>(e);
                FS r = number_(m.coeff);
                for (auto& f : m.factors) r = mul_(r, eval(f));
                return r;
            }
            case Kind::Pow: {
                auto& p = as<PowNode>(e);
                if (!is_number(p.exp) || !num_of(p.exp).is_real()) throw NoFast{};
                const Num& k = num_of(p.exp);
                FS b = eval(p.base);
                if (k.is_integer() && k.fits_si()) return pow_int(b, k.get_si());
                return pow_rational(b, k);
            }
            case Kind::Call: {
                auto& c = as<CallNode>(e);
                if (c.head->is_derivative() || c.head->builtin == Builtin::None || c.args.size() != 1) throw NoFast{};
                return unary(c.head->builtin, eval(c.args[0]));
            }
            default:
                throw NoFast{};
        }
    }

    Expr var_, point_;
    long cap_;
    ExprMap<FS> memo_;
};

bool fast_eligible(const Expr& e, const Expr& var, const Expr& point) {
    if (!is_number(point) || !num_of(point).is_real()) return false;
    for (const Expr& n : postorder(e)) {
        switch (n.kind()) {
            case Kind::Number: if (!num_of(n).is_real()) return false; break;
            case Kind::Symbol: if (n != var) return false; break;
            case Kind::Add: case Kind::Mul: break;
            case Kind::Pow: if (!is_number(as<PowNode>(n).exp)) return false; break;
            case Kind::Call: break;
            default: return false;
        }
    }
    return true;
}

}  // namespace

std::optional<SeriesResult> fast_numeric_series(const Expr& e, const Expr& var, const Expr& point, long end) {
    if (!fast_eligible(e, var, point)) return std::nullopt;
    long guard = 8;
    for (int attempt = 0; attempt < 5; ++attempt) {
        try {
            Fast f(var, point, end + guard);
            FS r = f.eval(e);
            if (r.abs < end) {  // cancellations used up the guard terms
                guard += (end - r.abs) + guard;
                continue;
            }
            SeriesResult s;
            Context* ctx = var.ctx();
            s.var = var;
            s.point = point;
            s.at_infinity = false;
            s.den = 1;
            s.prefactor = ctx->one();
            s.end = end;
            s.start = r.p.is_zero() ? end : std::min(r.val, end);
            fmpq_t c;
            fmpq_init(c);
            for (long k = s.start; k < end; ++k) {
                fmpq_poly_get_coeff_fmpq(c, r.p.get(), k - r.val);
                s.coeffs.push_back(number(ctx, Num(c, Num(0).im())));
            }
            fmpq_clear(c);
            return s;
        } catch (NoFast&) {
            return std::nullopt;
        }
    }
    return std::nullopt;
}

}  // namespace wolfsymb
