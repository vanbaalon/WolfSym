// Equivalence cancellation in sums (port of simpsearch.cancel_sums, core plan wave 10, W10-2): in every sum of 2..10
// terms, subsets of 2..`subset` terms whose sum is proved zero (zero_test, with the Arb point test of the subset as a
// cheap necessary condition) are dropped; a pair a + b with opposite proved signs is also tested through a^2 - b^2.
// Normalising rewrites (Gamma forms, erf, abs) stay in Python and are reached through a hook.
#pragma once

#include <functional>

#include "zerotest/facts.hpp"

namespace wolfsymb::zt {

constexpr int kSignNone = 99;  // a memo entry holding Python's None

struct CancelHooks {
    // simpsearch's per-call memo of term signs (a Python dict shared with radical_pairs): get -> false when absent;
    // values 1, -1, 0 or kSignNone.
    std::function<bool(const Expr&, int&)> sign_get;
    std::function<void(const Expr&, int)> sign_set;
    // simpsearch._forms_value(d): the normalising-rewrite step of _sum_value for d, or a null Expr (None).
    std::function<Expr(const Expr&)> forms;
};

struct CancelLimits {
    int subset = 3;
    int max_tests = 60;
    double seconds_left = 2.0;   // the search clock's remaining seconds at the call
};

Expr cancel_sums(const Expr& e, const Facts& facts, const CancelLimits& lim, CancelHooks& hooks);

// Empties the term-ball memo shared by the calls of one top-level simplify (zt::clear_caches calls it).
void clear_cancel_caches();

// simpsearch._sign (the assumption-based sign of a real expression): 1, -1 or kSignNone.
int search_sign(const Expr& e, const Facts& facts);

}  // namespace wolfsymb::zt
