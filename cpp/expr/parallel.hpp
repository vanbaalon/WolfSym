// The parallel term engine: operations that distribute over sums run on
// chunks of a large sum's terms in the worker threads, and the canonical
// parts are added. The result does not depend on the thread count.
#pragma once

#include <functional>

#include "expr/expr.hpp"

namespace wolfsymb {

// f(sum of a chunk of terms) for each chunk, in parallel, then added.
// Returns an empty Expr when e is not a sum with at least min_terms terms
// or only one worker thread is configured (the caller then runs serially).
Expr map_sum_parallel(const Expr& e, const std::function<Expr(const Expr&)>& f, size_t min_terms = 64);

}  // namespace wolfsymb
