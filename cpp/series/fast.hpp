// Fast path for high-order numeric series (FLINT truncated arithmetic).
#pragma once

#include <optional>

#include "series/series.hpp"

namespace wolfsymb {

// The series of e at a rational point with coefficients for all indices
// below `end` (den = 1, no prefactor), or nullopt when the expression is
// outside the fast path's vocabulary.
std::optional<SeriesResult> fast_numeric_series(const Expr& e, const Expr& var, const Expr& point, long end);

// series() with or without the fast path (series_lazy: always the lazy engine; for cross-checks).
SeriesResult series_impl(const Expr& e, const Expr& var, const Expr& point, bool at_infinity, const Num& order,
                         bool fast_path);
SeriesResult series_lazy(const Expr& e, const Expr& var, const Expr& point, bool at_infinity, const Num& order);

}  // namespace wolfsymb
