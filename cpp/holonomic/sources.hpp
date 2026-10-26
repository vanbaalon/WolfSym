// Sources (numbers evaluated at a working precision) from WolfSymb expressions, for the holonomic kernel.
#pragma once

#include "expr/expr.hpp"
#include "holonomic/holonomic.hpp"

namespace wolfsymb::holo {

// A closed numeric expression, evaluated by the Arb evaluator at each working precision.
Source expr_source(const Expr& e);

}  // namespace wolfsymb::holo
