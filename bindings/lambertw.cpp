// Python binding for the Lambert W function (python/wolfsymb/transsolve.py: product_log_numeric):
// Arb's acb_lambertw on exact rational input, with the working precision raised until the enclosure
// has the requested number of digits.
#include <flint/acb.h>
#include <flint/arb.h>
#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <flint/mag.h>

#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>

#include "core/error.hpp"

namespace nb = nanobind;
using namespace wolfsymb;

namespace {

void set_q(arb_t r, const std::string& s, slong prec) {
    fmpq_t q;
    fmpq_init(q);
    if (fmpq_set_str(q, s.c_str(), 10) != 0) {
        fmpq_clear(q);
        throw UnsupportedDomainError("lambertw: invalid rational input");
    }
    arb_set_fmpq(r, q, prec);
    fmpq_clear(q);
}

std::string text(const arb_t x, long digits) {
    char* c = arb_get_str(x, digits, ARB_STR_NO_RADIUS);
    std::string s(c);
    flint_free(c);
    return s;
}

}  // namespace

void bind_lambertw(nb::module_& m) {
    // (re, im, radius, re_double, im_double) of W_k(re + im i) to `digits` significant digits (rational input
    // "p/q" strings, branch k as a decimal integer string). radius is -1 when the accuracy was not reached.
    m.def(
        "lambertw_arb",
        [](const std::string& k, const std::string& re, const std::string& im, long digits) {
            fmpz_t kk;
            fmpz_init(kk);
            if (fmpz_set_str(kk, k.c_str(), 10) != 0) {
                fmpz_clear(kk);
                throw UnsupportedDomainError("lambertw: invalid branch");
            }
            acb_t z, w;
            acb_init(z);
            acb_init(w);
            slong prec = (slong)(digits * 3.33) + 30;
            bool ok = false;
            for (int round = 0; round < 6 && !ok; ++round, prec *= 2) {
                set_q(acb_realref(z), re, prec);
                set_q(acb_imagref(z), im, prec);
                acb_lambertw(w, z, kk, 0, prec);
                ok = acb_rel_accuracy_bits(w) > digits * 3.33 + 5;
            }
            mag_t rr;
            mag_init(rr);
            mag_max(rr, arb_radref(acb_realref(w)), arb_radref(acb_imagref(w)));
            std::tuple<std::string, std::string, double, double, double> out{
                text(acb_realref(w), digits), text(acb_imagref(w), digits), ok ? mag_get_d(rr) : -1.0,
                arf_get_d(arb_midref(acb_realref(w)), ARF_RND_NEAR),
                arf_get_d(arb_midref(acb_imagref(w)), ARF_RND_NEAR)};
            mag_clear(rr);
            acb_clear(z);
            acb_clear(w);
            fmpz_clear(kk);
            return out;
        },
        nb::arg("k"), nb::arg("re"), nb::arg("im"), nb::arg("digits") = 30);
}
