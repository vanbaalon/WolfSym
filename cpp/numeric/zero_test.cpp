#include "numeric/zero_test.hpp"

#include <flint/acb.h>
#include <flint/arith.h>
#include <flint/fmpz_factor.h>

#include "core/error.hpp"
#include "expr/ops.hpp"
#include "mzv/reduce.hpp"
#include "numeric/eval.hpp"
#include "poly/poly.hpp"

namespace wolfsymb {

namespace {

bool special_node(const Expr& n) {
    if (n.kind() == Kind::Constant) return true;
    if (n.kind() != Kind::Call) return false;
    auto& c = as<CallNode>(n);
    if (c.head->is_derivative()) return false;
    if (c.head->builtin == Builtin::Log || c.head->builtin == Builtin::Zeta || c.head->builtin == Builtin::PolyGamma ||
        c.head->builtin == Builtin::StieltjesGamma)
        return is_number(c.args.back());
    if (c.head->special == Special::MZV || c.head->special == Special::HPL || c.head->special == Special::MPL ||
        c.head->special == Special::SVHPL || c.head->special == Special::SVMPL)
        return true;
    return false;
}

// log of a positive rational: sum over primes of k_p log p.
Expr split_log(Context* ctx, const Num& q) {
    std::vector<Expr> parts;
    auto add_factors = [&](const fmpz* z, long sign) {
        if (fmpz_is_one(z)) return;
        if (fmpz_bits(z) > 64) {  // keep huge numbers as they are
            parts.push_back(mul(integer(ctx, sign), call(ctx->builtin(Builtin::Log), {number(ctx, Num(z))}, ctx)));
            return;
        }
        fmpz_factor_t f;
        fmpz_factor_init(f);
        fmpz_factor(f, z);
        for (slong i = 0; i < f->num; ++i)
            parts.push_back(mul(integer(ctx, sign * (long)f->exp[i]),
                                call(ctx->builtin(Builtin::Log), {number(ctx, Num(f->p + i))}, ctx)));
        fmpz_factor_clear(f);
    };
    add_factors(fmpq_numref(q.re()), 1);
    add_factors(fmpq_denref(q.re()), -1);
    return add(ctx, parts);
}

// zeta(2k) = (-1)^(k+1) B_2k (2 pi)^2k / (2 (2k)!)
Expr even_zeta(Context* ctx, long n) {
    fmpq_t b;
    fmpq_init(b);
    arith_bernoulli_number(b, (ulong)n);
    Num c = Num::take_real(b);
    fmpq_clear(b);
    fmpz_t f;
    fmpz_init(f);
    fmpz_fac_ui(f, (ulong)n);
    c = c * Num(2).pow_si(n) / (Num(2) * Num(f));
    fmpz_clear(f);
    if ((n / 2) % 2 == 0) c = -c;
    return mul(number(ctx, c), pow_si(constant(ctx, ConstantId::Pi), n));
}

}  // namespace

bool has_special_constants(const Expr& e) {
    for (const Expr& n : postorder(e))
        if (special_node(n)) return true;
    return false;
}

Expr normalize_constants(const Expr& e) {
    Context* ctx = e.ctx();
    ExprMap<Expr> done;
    bool has_mzv = false;
    for (const Expr& n : postorder(e)) {
        std::vector<Expr> kids = children(n);
        Expr r = n;
        if (!kids.empty()) {
            bool changed = false;
            for (auto& k : kids) {
                const Expr& m = done.at(k);
                if (m != k) changed = true;
                k = m;
            }
            if (changed) r = rebuild(n, kids);
        }
        if (r.kind() == Kind::Call && !as<CallNode>(r).head->is_derivative()) {
            auto& c = as<CallNode>(r);
            if (c.head->builtin == Builtin::Log && is_number(c.args[0]) && num_of(c.args[0]).is_positive_real())
                r = split_log(ctx, num_of(c.args[0]));
            else if (c.head->builtin == Builtin::Zeta && is_integer_number(c.args[0]) && num_of(c.args[0]).fits_si()) {
                long s = num_of(c.args[0]).get_si();
                if (s >= 2 && s % 2 == 0 && s <= 200) r = even_zeta(ctx, s);
            } else if (c.head->special == Special::MZV) {
                has_mzv = true;
            }
        }
        done.emplace(n, r);
    }
    Expr out = done.at(e);
    if (has_mzv) {
        try {
            out = zeta_reduce(out, "pi");
        } catch (const Error&) {  // weight beyond the tables: leave the MZVs as they are
        }
    }
    return out;
}

namespace {

// A ball for e (closed) at increasing precision: false if it excludes zero, nullopt otherwise.
std::optional<bool> ball_nonzero(const Expr& e) {
    for (long digits : {20L, 60L}) {
        acb_t z;
        acb_init(z);
        bool decided = false;
        try {
            evaluate_acb(z, e, digits);
            decided = !acb_contains_zero(z);
        } catch (const Error&) {
            decided = false;
        }
        acb_clear(z);
        if (decided) return false;
    }
    return std::nullopt;
}

}  // namespace

std::optional<bool> constant_is_zero(const Expr& e) {
    if (is_number(e)) return num_of(e).is_zero();
    Expr t = together(e);
    if (is_zero(t)) return true;
    Expr nt = t;
    if (has_special_constants(t)) {
        nt = together(expand(normalize_constants(t)));
        if (is_zero(nt)) return true;
    }
    // A nonzero canonical form is a proof only when every atom is a symbol: atoms such as
    // sqrt(17) and cos(atan(1/4)), or cosh(1) and exp(1), can be related.
    if (is_rational_in_symbols(nt)) return false;
    std::vector<Expr> syms = free_symbols(nt);
    if (syms.empty()) return ball_nonzero(nt);
    // With free symbols: a point where the ball excludes zero proves nonzero as a function.
    Context* ctx = e.ctx();
    static const long pts[][3] = {{3, 7, 11}, {-5, 13, 2}, {17, -3, 19}};
    for (const auto& row : pts) {
        ExprMap<Expr> sub;
        for (size_t i = 0; i < syms.size(); ++i)
            sub.emplace(syms[i], number(ctx, Num(row[i % 3] + (long)(i / 3), (unsigned long)(2 + i))));
        Expr v;
        try {
            v = substitute(nt, sub);
        } catch (const Error&) {
            continue;
        }
        if (is_number(v)) {
            if (!num_of(v).is_zero()) return false;
            continue;
        }
        if (ball_nonzero(v) == std::optional<bool>(false)) return false;
    }
    return std::nullopt;
}

}  // namespace wolfsymb
