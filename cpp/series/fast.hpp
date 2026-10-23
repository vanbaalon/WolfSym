// Fast path for high-order numeric series (FLINT truncated arithmetic).
#pragma once

#include <optional>

#include "series/series.hpp"

namespace wolfsymb {

// The series of e at a rational point with coefficients for all indices
// below `end` (den = 1, no prefactor), or nullopt when the expression is
// outside the fast path's vocabulary.
std::optional<SeriesResult> fast_numeric_series(const Expr& e, const Expr& var, const Expr& point, long end);

}  // namespace wolfsymb
