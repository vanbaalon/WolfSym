// Python binding for Calcium (FLINT's ca_t): exact zero tests of constants built from rationals, i, pi, exp, log,
// trigonometric functions, radicals and algebraic numbers (python/wolfsymb/zerotest.py).
//
// The expression arrives as nested tuples ("q", "p/q"), ("i",), ("pi",), ("add", ...), ("mul", ...),
// ("pow", base, exponent), ("exp", x), ("log", x), ... ; the result is "zero", "nonzero" or "unknown".
#include <flint/ca.h>
#include <flint/acb.h>
#include <flint/qqbar.h>
#include <flint/arb.h>
#include <flint/fmpq.h>

#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>

#include "core/error.hpp"

namespace nb = nanobind;
using namespace wolfsymb;

namespace {

void build(ca_t r, nb::handle h, ca_ctx_t ctx) {
    nb::tuple t = nb::cast<nb::tuple>(h);
    std::string op = nb::cast<std::string>(t[0]);
    size_t n = nb::len(t);
    if (op == "q") {
        fmpq_t q;
        fmpq_init(q);
        std::string s = nb::cast<std::string>(t[1]);
        if (fmpq_set_str(q, s.c_str(), 10) != 0) {
            fmpq_clear(q);
            throw UnsupportedDomainError("calcium: invalid rational");
        }
        ca_set_fmpq(r, q, ctx);
        fmpq_clear(q);
        return;
    }
    if (op == "i") { ca_i(r, ctx); return; }
    if (op == "pi") { ca_pi(r, ctx); return; }
    if (op == "add" || op == "mul") {
        if (op == "add") ca_zero(r, ctx); else ca_one(r, ctx);
        ca_t a;
        ca_init(a, ctx);
        for (size_t k = 1; k < n; ++k) {
            build(a, t[k], ctx);
            if (op == "add") ca_add(r, r, a, ctx); else ca_mul(r, r, a, ctx);
        }
        ca_clear(a, ctx);
        return;
    }
    ca_t a, b;
    ca_init(a, ctx);
    ca_init(b, ctx);
    build(a, t[1], ctx);
    if (op == "pow") {
        build(b, t[2], ctx);
        ca_pow(r, a, b, ctx);
    } else if (op == "exp") ca_exp(r, a, ctx);
    else if (op == "log") ca_log(r, a, ctx);
    else if (op == "sin") ca_sin(r, a, ctx);
    else if (op == "cos") ca_cos(r, a, ctx);
    else if (op == "tan") ca_tan(r, a, ctx);
    else if (op == "atan") ca_atan(r, a, ctx);
    else if (op == "asin") ca_asin(r, a, ctx);
    else if (op == "acos") ca_acos(r, a, ctx);
    else if (op == "gamma") ca_gamma(r, a, ctx);
    else if (op == "erf") ca_erf(r, a, ctx);
    else if (op == "sqrt") ca_sqrt(r, a, ctx);
    else if (op == "abs") ca_abs(r, a, ctx);
    else if (op == "re") ca_re(r, a, ctx);
    else if (op == "im") ca_im(r, a, ctx);
    else if (op == "conj") ca_conj(r, a, ctx);
    else {
        ca_clear(a, ctx);
        ca_clear(b, ctx);
        throw UnsupportedDomainError("calcium: unsupported operation " + op);
    }
    ca_clear(a, ctx);
    ca_clear(b, ctx);
}

}  // namespace

void bind_calcium(nb::module_& m) {
    // "zero", "nonzero" or "unknown" for the value of the tree; "undefined" when it is not a finite number.
    m.def(
        "calcium_zero_test",
        [](nb::object tree, long prec_limit, long deg_limit) {
            ca_ctx_t ctx;
            ca_ctx_init(ctx);
            ca_ctx_set_option(ctx, CA_OPT_PREC_LIMIT, prec_limit);
            ca_ctx_set_option(ctx, CA_OPT_QQBAR_DEG_LIMIT, deg_limit);
            ca_t x;
            ca_init(x, ctx);
            std::string out;
            try {
                build(x, tree, ctx);
                if (ca_check_is_number(x, ctx) != T_TRUE) {
                    out = "undefined";
                } else {
                    truth_t z = ca_check_is_zero(x, ctx);
                    out = z == T_TRUE ? "zero" : (z == T_FALSE ? "nonzero" : "unknown");
                }
            } catch (...) {
                ca_clear(x, ctx);
                ca_ctx_clear(ctx);
                throw;
            }
            ca_clear(x, ctx);
            ca_ctx_clear(ctx);
            return out;
        },
        nb::arg("tree"), nb::arg("prec_limit") = 4096, nb::arg("deg_limit") = 120);
    // An enclosure of the exact value to `digits` digits (the maintenance queue: N on nested radicals whose
    // intermediate values sit on a branch cut, where plain ball arithmetic cannot decide the side): Calcium decides
    // the branches exactly, then evaluates to the accuracy asked. (re, im, radius of re, radius of im, im is 0).
    m.def(
        "calcium_numeric",
        [](nb::object tree, long digits) {
            ca_ctx_t ctx;
            ca_ctx_init(ctx);
            ca_ctx_set_option(ctx, CA_OPT_PREC_LIMIT, 4096);
            ca_ctx_set_option(ctx, CA_OPT_QQBAR_DEG_LIMIT, 120);
            ca_t x;
            ca_init(x, ctx);
            acb_t v;
            acb_init(v);
            std::string re, im;
            double rr = 0, ri = 0;
            bool real = false;
            auto done = [&]() { acb_clear(v); ca_clear(x, ctx); ca_ctx_clear(ctx); };
            try {
                build(x, tree, ctx);
                if (ca_check_is_number(x, ctx) != T_TRUE) throw UnsupportedDomainError("calcium: not a finite number");
                real = ca_check_is_real(x, ctx) == T_TRUE;
                slong prec = (slong)(digits * 3.33) + 30;
                qqbar_t q;
                qqbar_init(q);
                if (ca_get_qqbar(q, x, ctx)) {
                    qqbar_get_acb(v, q, prec);      // an algebraic number: its enclosure to any accuracy
                    real = qqbar_is_real(q);
                } else {
                    ca_get_acb_accurate_parts(v, x, prec, ctx);
                }
                qqbar_clear(q);
                // refuse rather than return a ball wider than the digits asked for
                slong want = (slong)(digits * 3.33) + 2;
                bool ok_re = arb_is_exact(acb_realref(v)) || arb_rel_accuracy_bits(acb_realref(v)) >= want ||
                             (arb_is_zero(acb_realref(v)));
                bool ok_im = real || arb_is_exact(acb_imagref(v)) || arb_rel_accuracy_bits(acb_imagref(v)) >= want ||
                             arb_is_zero(acb_imagref(v));
                if (!ok_re || !ok_im) throw NumericalPrecisionError("calcium: the enclosure is not accurate enough");
                char* a = arb_get_str(acb_realref(v), digits, ARB_STR_NO_RADIUS);
                char* b = arb_get_str(acb_imagref(v), digits, ARB_STR_NO_RADIUS);
                re = a;
                im = real ? "0" : b;
                flint_free(a);
                flint_free(b);
                rr = mag_get_d(arb_radref(acb_realref(v)));
                ri = real ? 0.0 : mag_get_d(arb_radref(acb_imagref(v)));
            } catch (...) {
                done();
                throw;
            }
            done();
            return nb::make_tuple(re, im, rr, ri, real);
        },
        nb::arg("tree"), nb::arg("digits"));
}
