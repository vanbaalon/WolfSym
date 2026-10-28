// Merging of powers and logarithms (port of python/wolfsymb/powsimp.py, core plan §9j, W10-1; the module docstring
// there states the identities and their domains). Positivity of a closed quantity is decided by a certified Arb ball,
// of anything else by the oracle (facts.ask(x > 0)).
#pragma once

#include "expr/expr.hpp"
#include "simplify/oracle.hpp"

namespace wolfsymb::simp {

// powsimp.has_powsimp_candidates
bool has_powsimp_candidates(const Expr& e);

// powsimp.powsimp(e, facts, powers=, logs=, strict=)
Expr powsimp(const Expr& e, Oracle& oracle, bool powers = true, bool logs = true, bool strict = false);

}  // namespace wolfsymb::simp
