// Python bindings for the polylogarithm kernels (cpp/polylog): MZVs and Euler
// sums, HPLs and Goncharov polylogarithms, single and batched.
#include <cmath>
#include <tuple>

#include <nanobind/nanobind.h>

#include "core/deadline.hpp"
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

#include "expr/expr.hpp"
#include "numeric/eval.hpp"
#include "polylog/polylog.hpp"

namespace nb = nanobind;
using namespace wolfsymb;

namespace {

using Release = nb::call_guard<InterruptScope, nb::gil_scoped_release>;
using BallTuple = std::tuple<std::string, std::string, double, double, double, bool>;

slong bits_for(long digits) {
    if (digits < 1 || digits > 100000) throw UnsupportedDomainError("polylog: digits must be between 1 and 100000");
    return (slong)std::ceil(digits * 3.3219280948873623) + 4;
}

BallTuple tuple_of(const acb_t z, long digits) {
    BallResult r = ball_result(z, digits);  // the polylog kernels bound every tail: certified
    return {r.real, r.imag, r.real_d, r.imag_d, r.radius, true};
}

// Evaluates the inputs at increasing precision until every output is accurate:
// fill(wp, out) evaluates the inputs at wp bits and calls a kernel.
template <class Fill>
std::vector<BallTuple> adaptive(size_t n, long digits, Fill fill) {
    slong want = bits_for(digits);
    acb_ptr out = _acb_vec_init((slong)n);
    try {
        for (slong wp = want + 32, attempt = 0; attempt < 8; ++attempt, wp *= 2) {
            fill(wp, want + 8, out);
            bool ok = true;
            for (size_t i = 0; i < n && ok; ++i) ok = ball_accurate(out + i, want);
            if (!ok) continue;
            std::vector<BallTuple> r;
            for (size_t i = 0; i < n; ++i) r.push_back(tuple_of(out + i, digits));
            _acb_vec_clear(out, (slong)n);
            return r;
        }
    } catch (...) {
        _acb_vec_clear(out, (slong)n);
        throw;
    }
    _acb_vec_clear(out, (slong)n);
    throw NumericalPrecisionError("polylog: could not reach " + std::to_string(digits) + " digits");
}

}  // namespace

void bind_polylog(nb::module_& m) {
    m.def(
        "polylog_mzv",
        [](const std::vector<std::vector<int>>& words, long digits, int method) {
            if (method < 0 || method > 2) throw UnsupportedDomainError("zeta: unknown method");
            return adaptive(words.size(), digits, [&](slong, slong prec, acb_ptr out) {
                arb_ptr v = _arb_vec_init((slong)words.size());
                try {
                    polylog::mzv_batch(v, words, prec, (polylog::MzvMethod)method);
                } catch (...) {
                    _arb_vec_clear(v, (slong)words.size());
                    throw;
                }
                for (size_t i = 0; i < words.size(); ++i) acb_set_arb(out + i, v + i);
                _arb_vec_clear(v, (slong)words.size());
            });
        },
        nb::arg("words"), nb::arg("digits"), nb::arg("method") = 0, Release());
    m.def(
        "polylog_mzv_choose",
        [](const std::vector<std::vector<int>>& words, long digits) {
            slong prec = bits_for(digits);
            polylog::MzvMethod m = polylog::mzv_choose(words, prec);
            return std::make_tuple((int)m, polylog::mzv_cost(words, prec, polylog::MzvMethod::Holder),
                                   polylog::mzv_cost(words, prec, polylog::MzvMethod::Akhilesh));
        },
        nb::arg("words"), nb::arg("digits"));
    m.def(
        "polylog_hpl",
        [](const std::vector<std::vector<int>>& words, const Expr& x, long digits, int side) {
            return adaptive(words.size(), digits, [&](slong wp, slong prec, acb_ptr out) {
                acb_t xv;
                acb_init(xv);
                try {
                    evaluate_acb_at(x, xv, wp);
                    polylog::hpl_batch(out, words, xv, prec, side);
                } catch (...) {
                    acb_clear(xv);
                    throw;
                }
                acb_clear(xv);
            });
        },
        nb::arg("words"), nb::arg("x"), nb::arg("digits"), nb::arg("side") = 1, Release());
    m.def(
        "polylog_G",
        [](const std::vector<std::vector<Expr>>& words, const Expr& y, long digits, int side) {
            // Letters are identified as expressions (exact numbers are interned).
            ExprMap<int> ids;
            std::vector<Expr> letters;
            std::vector<std::vector<int>> W(words.size());
            for (size_t w = 0; w < words.size(); ++w)
                for (const Expr& a : words[w]) {
                    auto it = ids.find(a);
                    if (it == ids.end()) {
                        it = ids.emplace(a, (int)letters.size()).first;
                        letters.push_back(a);
                    }
                    W[w].push_back(it->second);
                }
            auto yl = ids.find(y);
            long y_letter = yl == ids.end() ? -1 : yl->second;
            return adaptive(words.size(), digits, [&](slong wp, slong prec, acb_ptr out) {
                acb_ptr lt = _acb_vec_init((slong)letters.size() + 1);
                try {
                    for (size_t i = 0; i < letters.size(); ++i) evaluate_acb_at(letters[i], lt + i, wp);
                    acb_ptr yv = lt + letters.size();
                    evaluate_acb_at(y, yv, wp);
                    polylog::mpl_batch(out, W, lt, (slong)letters.size(), yv, y_letter, prec, side);
                } catch (...) {
                    _acb_vec_clear(lt, (slong)letters.size() + 1);
                    throw;
                }
                _acb_vec_clear(lt, (slong)letters.size() + 1);
            });
        },
        nb::arg("words"), nb::arg("y"), nb::arg("digits"), nb::arg("side") = 1, Release());
    m.def("polylog_clear_cache", &polylog::clear_cache);
}
