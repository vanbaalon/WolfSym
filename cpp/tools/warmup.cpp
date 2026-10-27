// One-time warm-up of kernel code paths, run at import (see warmup.hpp).
//
// The first order-20 series in a process cost 40-90 us against 10 us for the next one with new coefficients
// (code pages of the module and of libflint are paged in on first use). Everything here runs in a context of
// its own, so it creates no node that a user expression could reuse: it only warms code and allocator state.
#include "tools/warmup.hpp"

#include "expr/ops.hpp"
#include "poly/poly.hpp"
#include "series/series.hpp"
#include "tools/tools.hpp"

namespace wolfsymb {

void warm_up_kernel_paths() {
    try {
        ContextSettings cs;
        cs.conventions["warmup"] = "kernel";
        Context* ctx = Context::get(cs);
        Expr t = symbol(ctx, "t"), u = symbol(ctx, "u");
        auto B = [&](Builtin b, const Expr& a) { return call(ctx->builtin(b), {a}, ctx); };
        Expr one = ctx->one(), two = integer(ctx, 2), inv = integer(ctx, -1);
        // differentiation: sums, products, powers and the built-in partials
        Expr g = mul(B(Builtin::Exp, pow_si(t, 3)), B(Builtin::Log, add(one, pow_si(t, 2))));
        Expr f = mul(pow_si(B(Builtin::Sin, g), 2), pow(add(one, pow_si(B(Builtin::ATan, t), 3)), inv));
        (void)diff(add(f, mul(B(Builtin::Tan, t), pow(add(t, two), number(ctx, Num(1, 2))))), t, 1);
        // FLINT series: elementary series of a series, inverse and products
        for (Builtin b : {Builtin::Exp, Builtin::Sin, Builtin::Cos, Builtin::Tan, Builtin::ATan, Builtin::Log})
            (void)series(B(Builtin::Exp, B(b, b == Builtin::Log ? add(one, t) : t)), t, ctx->zero(), false, Num(12));
        (void)series(mul(B(Builtin::ATan, t), pow(add(one, t), inv)), t, ctx->zero(), false, Num(12));
        // apart over Q (factoring, xgcd and division of fmpq_poly); factor of a given product
        Expr den = mul(ctx, {add(t, one), pow_si(add(t, two), 2), add(pow_si(t, 2), one)});
        (void)apart(mul(add(pow_si(t, 3), one), pow(den, inv)), t);
        (void)factor(mul(add(mul(t, u), one), sub(pow_si(t, 2), pow_si(u, 2))));
    } catch (...) {
    }
}

}  // namespace wolfsymb
