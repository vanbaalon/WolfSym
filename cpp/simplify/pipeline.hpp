// The stages of simplify around the kernel search, in C++ (core plan §9j, wave 10, W10-1).
//
// Ports of the Python reference (which stays and is selected by WOLFSYMB_PY_REFERENCE=1):
//   simprules.apply_rules, simpsearch.rule_moves  -> rules_db.hpp
//   powsimp.powsimp                                -> powsimp.hpp
//   simpsearch._extend (the rule-move search, its search/tidy memos and the tidy sequence)    -> extend_core
//   simplifyext.scan / refine_needed / _shape / _is_polynomial / the rational tier of fast_path
// The pieces owned by other tracks are called through Oracle and hooks with the reference's arguments: zero tests and
// cancel_sums, radical pairs, the polylog normal form, the trigonometric constant tests, gamma_simplify, denesting.
// Every port keeps the reference's order of operations, its exception handling and its rebuild/compare semantics, so
// the outputs are byte-identical (tests/differential/simplify*/ A/B, tools/fuzz_simplify_pipeline.py).
#pragma once

#include <functional>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "expr/expr.hpp"
#include "simplify/oracle.hpp"
#include "simplify/profile.hpp"

namespace wolfsymb::simp {

// The tidy moves of one extend (simpsearch._extend's tidy), with their per-extend state on the hook side.
struct TidyHooks {
    // cancel_sums(x, facts, clock, lim, search, signs)
    std::function<Expr(const Expr&, const std::function<Expr(const Expr&)>& search)> cancel_sums;
    // radical_pairs(x, facts, search, signs)
    std::function<Expr(const Expr&, const std::function<Expr(const Expr&)>& search)> radical_pairs;
    // polylogsimp.polylog_normal_form(x, facts): an empty Expr for None
    std::function<Expr(const Expr&)> polylog_normal_form;
};

// simpsearch._extend: the simplest form found from e by rule moves and equivalence cancellations; `search` is the
// kernel search (run after every move, memoised here). `trace` (optional) receives (rule name, result) at every
// improvement.
Expr extend_core(const Expr& e, Oracle& oracle, const std::function<Expr(const Expr&)>& search, const ExtendLimits& lim,
                 Clock& clock, bool rules_on, bool equivalence, const TidyHooks& tidy_hooks,
                 std::vector<std::pair<std::string, Expr>>* trace);

// simpsearch._two_roots: some sum of e has two square-root terms (the gate of radical_pairs).
bool two_roots(const Expr& e);

// simplifyext.scan: (has a fractional power, has a Gamma-family head) in one traversal.
std::pair<bool, bool> scan(const Expr& e, const HeadSet* gamma_heads);

// denest.simplify_pass can change e: a power (closed numeric base) of the shapes listed in pipeline.cpp. A superset test:
// false lets pre_simplify skip the pass.
bool radical_pass_possible(const Expr& e);

// A number leaf with a nonzero imaginary part occurs in e.
bool has_complex_number(const Expr& e);

// simplifyext.refine_needed: assumptions._refine can change e (a head it rewrites, or sqrt of a power).
bool refine_needed(const Expr& e);

// refine_needed for an empty assumption set (no predicates; symbols without flags): a sharper superset test. False
// when assumptions._refine provably returns e: the heads it asks the facts about occur only over rational functions
// of plain symbols, which no facts prove real, positive or nonnegative (log(exp(z)), log(a), abs(a), sqrt(u^2)).
bool refine_needed_plain(const Expr& e);

// simplifyext._shape: 0 None, 1 "rational" (numbers, symbols, +, *, integer powers), 2 "trig" (also circular and
// hyperbolic calls), 3: the reference raises TypeError ("not a real number": a complex numeric exponent met by the
// traversal it uses when the profile has the complex-exponent flag).
int shape(const Expr& e);

// simplifyext._is_polynomial (the reference compares Fraction(exponent) < 0: a non-number exponent raises TypeError,
// reported here as std::invalid_argument).
bool is_polynomial(const Expr& e);

// The rational tier of simplifyext.fast_path (shape "rational"): the smallest of cancel(e), its expansion and its
// factorisation when it is a polynomial of at most min(5, leaf_count(e)) leaves, else nullopt.
std::optional<Expr> fast_path_rational(const Expr& e);

}  // namespace wolfsymb::simp
