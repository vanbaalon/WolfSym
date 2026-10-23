// Expression-level rules for the polylogarithm heads:
//   hpl(x, m1, ..., mk)  harmonic polylogarithm H(m; x) (argument first, like eta),
//   mpl(y, a1, ..., an)  Goncharov polylogarithm G(a; y),
// L0 values and partial derivatives; see docs_external/semantics.md.
#pragma once

#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb {

// The L0 value of hpl/mpl(args), or an empty Expr when no rule applies.
Expr polylog_l0(Context* ctx, const Head* head, const std::vector<Expr>& args);
// Partial derivative of hpl/mpl in argument k (hpl: only the argument x).
Expr polylog_partial(const CallNode& c, size_t k, Context* ctx);
// Integer indices args[first..] (false if one is not a small integer).
bool polylog_indices(const std::vector<Expr>& args, size_t first, std::vector<int>& out);

}  // namespace wolfsymb
