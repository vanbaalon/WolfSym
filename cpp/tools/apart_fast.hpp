// Internal: FLINT fast path of apart (rational functions of one variable over Q).
#pragma once

#include <optional>

#include "expr/expr.hpp"

namespace wolfsymb {

// apart(num/den, v) when num and den are polynomials in the symbol v with rational coefficients (den given as
// returned by fraction, depending on v); nullopt otherwise, and the general path takes over. The result is the
// same expression as the general path's.
std::optional<Expr> apart_rational_fast(const Expr& num, const Expr& den, const Expr& v);
// apart with or without the fast path (apart_general: always the Expr-coefficient path; for cross-checks).
Expr apart_impl(const Expr& e, const Expr& v, bool fast_path);
Expr apart_general(const Expr& e, const Expr& v);

}  // namespace wolfsymb
