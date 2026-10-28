// Value-preserving rewrites for simplify (audit A4): identities that are exact for all
// values allowed by the symbols' declared assumptions.
#pragma once

#include <optional>
#include <string>

#include "expr/expr.hpp"

namespace wolfsymb {

// +1 / -1 when e is known to be positive / negative from the assumptions, 0 otherwise.
int known_sign(const Expr& e);
// True when e is known to be real.
bool known_real(const Expr& e);

// Assumption-guarded rules, bottom-up: (b^n)^q = b^(n q) for b > 0 (and (-b)^(n q) for
// b < 0, n even); (a b)^q = a^q b^q for a, b > 0; log(b^n) = n log b for b > 0 and real n;
// log(a b) = log a + log b for positive factors; exp(log z) = z; log(exp z) = z for real z.
Expr apply_assumptions(const Expr& e);

// sin^2 + cos^2 = 1 (and cosh^2 - sinh^2 = 1): replace the powers of one function by the
// other's, then expand. to = "sin" rewrites cos^n, "cos" rewrites sin^n, "sinh" rewrites
// cosh^n, "cosh" rewrites sinh^n.
Expr pythagoras(const Expr& e, const std::string& to);
// pythagoras without the exception for "nothing to rewrite" (no power of the function to replace): nullopt then
// (the simplify search probes this move on many subexpressions). An unknown target still throws.
std::optional<Expr> pythagoras_try(const Expr& e, const std::string& to);

}  // namespace wolfsymb
