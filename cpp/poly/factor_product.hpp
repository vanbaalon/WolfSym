// Internal: factorisation of a product of polynomials one factor at a time (W6-7).
#pragma once

#include <optional>

#include "expr/expr.hpp"

namespace wolfsymb {

// factor(e) over Q when e is a product of positive integer powers of polynomials (or one such power) with
// rational coefficients: each given factor is factored on its own in the space of the whole expression and the
// irreducible factors are merged, which is the same unique factorisation as that of the expanded product, written
// the same way. nullopt when e has another shape (sums, denominators, I): the general path takes over.
std::optional<Expr> factor_product_fast(const Expr& e);

}  // namespace wolfsymb
