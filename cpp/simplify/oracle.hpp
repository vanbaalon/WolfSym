// The assumption oracle and the hooks of the simplify pipeline (core plan §9j, wave 10, W10-1).
//
// The pipeline (cpp/simplify/pipeline.hpp) is a port of the Python stages around the kernel search; what it asks
// about the assumptions of a call goes through an Oracle, and the stages that are not ported yet (or belong to other
// tracks) through Hooks. Today both are implemented by the bindings over the Python reference
// (bindings/simplify_pipeline.cpp: simprules.holds / simprules.ask over an assumptions.Assumptions object, and the
// Python functions of trig, contiguous, gammasimp, denest, simpsearch.cancel_sums ...). A C++ implementation (W10-2:
// zero tests, sign/interval oracle, trig identities) replaces them without changing the pipeline: subclass Oracle, or
// set the corresponding hook.
//
// Contract (it is what makes the port byte-identical to the Python reference):
//  * ask(p) is assumptions.Assumptions.ask(p): True, False or unknown; holds(p) is simprules.holds(facts, p): the
//    predicate is proved (ask, then interval and pi bounds, im() elimination). Both are pure functions of the facts
//    and the predicate (the implementations memoise them per top-level call).
//  * A hook is called exactly where the Python reference calls the corresponding function, with the same arguments;
//    an exception it throws propagates as in the reference (std::exception; Hooks::fatal tells the stages that catch
//    "any Exception" which exceptions they must not swallow, e.g. a Python KeyboardInterrupt).
#pragma once

#include <exception>
#include <functional>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb::simp {

enum class Tri : int8_t { False = 0, True = 1, Unknown = 2 };

class Oracle {
public:
    virtual ~Oracle() = default;
    virtual Tri ask(const Expr& pred) = 0;     // facts.ask(pred)
    virtual bool holds(const Expr& pred) = 0;  // simprules.holds(facts, pred)
};

// The innermost bound oracle (simprules.bind/unbind): the shared rules decide their side conditions against it.
Oracle& active_oracle();  // throws std::logic_error when none is bound
struct OracleScope {
    explicit OracleScope(Oracle& o);
    ~OracleScope();
    OracleScope(const OracleScope&) = delete;
    OracleScope& operator=(const OracleScope&) = delete;
};

// A cooperative clock (simpsearch._Clock): expired() when the seconds are used up.
class Clock {
public:
    virtual ~Clock() = default;
    virtual double left() = 0;
    bool expired() { return left() <= 0; }
};

struct ExtendLimits {   // simpsearch.SearchLimits
    long max_states = 24, max_moves = 40, subset = 3, max_tests = 60;
    double seconds = 2.0;
};

struct Hooks {
    // trig.shift_reduce(e, facts): multiples of pi/2 in the arguments of sin, cos, tan, ...
    std::function<Expr(const Expr&, Oracle&)> shift_reduce;
    // contiguous.contiguous_simplify(e): contiguous relations of Bessel, Hurwitz zeta and polygamma.
    std::function<Expr(const Expr&)> contiguous;
    // gammasimp.gamma_simplify(e, facts=facts)
    std::function<Expr(const Expr&, Oracle&)> gamma_simplify;
    // denest.simplify_pass(e, denest_on, rationalize) -> (e, conditions); rationalize is "numeric", "always" or ""
    // (False). The conditions are opaque to the pipeline (kept by the caller of pre_simplify).
    std::function<Expr(const Expr&, bool, const std::string&, std::vector<Expr>&)> denest_pass;
    // The equivalence moves of simpsearch's tidy: cancel_sums(x, facts, clock, lim, search, signs),
    // radical_pairs(x, facts, search, signs) and polylogsimp.polylog_normal_form(x, facts) (an empty Expr for None).
    // `search` is the memoised kernel search of the current extend; the signs memo is owned by the hook side.
    std::function<Expr(const Expr&, Oracle&, Clock&, const ExtendLimits&, const std::function<Expr(const Expr&)>&)>
        cancel_sums;
    std::function<Expr(const Expr&, Oracle&, const std::function<Expr(const Expr&)>&)> radical_pairs;
    std::function<Expr(const Expr&, Oracle&)> polylog_normal_form;
    // True when the exception must not be swallowed by a stage that catches "any Exception" (Python: not an
    // Exception subclass, e.g. KeyboardInterrupt).
    std::function<bool(const std::exception&)> fatal;
};
Hooks& hooks();

// Rethrows the current exception when hooks().fatal says so (call inside a catch block).
void rethrow_if_fatal(const std::exception& ex);

}  // namespace wolfsymb::simp
