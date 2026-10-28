// Gruntz's algorithm for limits at +infinity in the exp-log scale, on the series engine (core plan C6, wave 10,
// W10-4: port of python/wolfsymb/gruntz.py and limitprep.py, which stay the reference implementation).
//
// D. Gruntz, "On computing limits in a symbolic manipulation system", PhD thesis, ETH Zurich 1996 (MRV sets,
// comparability classes, rewriting in w = exp(-A), recursion on the leading coefficient); B. Salvy and J. Shackell,
// "Symbolic asymptotics: multiseries of inverse functions", J. Symbolic Comput. 27 (1999) (the w-expansion is the
// kernel's series engine, cpp/series, with coefficients that are free expressions of x); J. van der Hoeven,
// "Transseries and real differential algebra", LNM 1888 (2006) (termination). Stirling's series for Gamma
// (Abramowitz and Stegun 6.1.37; Nemes, J. Integer Seq. 13, 2010) in the sequence rewrites of limitprep.
//
// Every step follows the Python reference exactly (same operations in the same order, same fresh symbol names), so
// both give the same values; the decisions that are not ported (the simplify-based zero test, `equivalent`, limits
// of complex-valued functions with branch tracking) are callbacks into the Python reference (set_hooks).
#pragma once

#include <functional>
#include <optional>
#include <vector>

#include "expr/expr.hpp"
#include "series/series.hpp"

namespace wolfsymb::gruntz {

// Callbacks into the Python layer. Each may throw: wolfsymb::Error with the Python class name (WolfSymbError
// subclasses, and "ArithmeticError", "ValueError", "TypeError", "RecursionError" for plain Python exceptions) or
// GruntzFail for the reference's _Fail.
struct Hooks {
    // calculus.zero_test(e, True)[0]: true / false / undecided.
    std::function<std::optional<bool>(const Expr&)> zero_test;
    // calculus.is_zero(e, True).
    std::function<bool(const Expr&)> is_zero;
    // api.equivalent(a, b): true / false / undecided.
    std::function<std::optional<bool>(const Expr&, const Expr&)> equivalent;
    // gruntz_complex.complex_limit(e, x) at x -> +oo (throws GruntzFail when undecided).
    std::function<LimitResult(const Expr&, const Expr&)> complex_limit;
    // api.limit(e, x, oo) (used for inputs with rootSum, whose limit goes through Python's rootsum_limit).
    std::function<LimitResult(const Expr&, const Expr&)> full_limit;
};
void set_hooks(Hooks h);
bool hooks_ready();

// The reference's _Fail: the algorithm cannot justify an answer.
class GruntzFail : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
    // The reference's ex.unbounded_value: at the outermost level, |f| ~ |V(s)| w^e with e < 0 and V of unknown sign.
    Expr unbounded;
};

// gruntz._one: the limit of e as the real x -> +oo (Gruntz, then the rewrites of limitprep); Unknown when not
// decided.
LimitResult limit_at_infinity(const Expr& e, const Expr& x);

// gruntz.gruntz_asymptotic: the first n terms of the expansion at x -> +oo in the exp-log scale; nullopt when none.
std::optional<std::vector<Expr>> asymptotic_terms(const Expr& e, const Expr& x, long n);

// The full limit at +oo as api.limit computes it (kernel engine, then rootsum/Gruntz/limitprep).
LimitResult limit_plus_infinity(const Expr& e, const Expr& x);

// Statistics for tests and profiling (hook calls made by this thread).
struct Stats {
    long zero_test_calls = 0, is_zero_calls = 0, equivalent_calls = 0, complex_calls = 0, full_limit_calls = 0;
};
Stats& stats();

}  // namespace wolfsymb::gruntz
