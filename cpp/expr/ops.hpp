// Structural operations on the DAG (PLAN-V4 catalogue 009-012, 029).
// Each traversal is memoised per node, so shared subexpressions are visited once.
#pragma once

#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb {

// Free scalar symbols, sorted canonically.
std::vector<Expr> free_symbols(const Expr& e);
bool depends_on(const Expr& e, const Expr& sym);
bool has_kind(const Expr& e, Kind k);

// Simultaneous, symbols-only substitution (catalogue 010).
Expr substitute(const Expr& e, const ExprMap<Expr>& mapping);
// Structural subtree replacement, no pattern semantics (catalogue 011).
Expr replace(const Expr& e, const Expr& old_sub, const Expr& new_sub);
// Re-apply L0 bottom-up (catalogue 012); the identity on constructor output.
Expr canonical(const Expr& e);

// Exact derivative d^n e / d var^n (catalogue 029, V1 §5.4). `var` must be a symbol.
Expr diff(const Expr& e, const Expr& var, int n = 1);

// Node statistics for describe(): unique nodes and tree size (saturating).
struct NodeStats {
    size_t unique_nodes = 0;
    double tree_size = 0;
    size_t depth = 0;
};
NodeStats node_stats(const Expr& e);

// Post-order list of unique nodes (children before parents), deterministic.
std::vector<Expr> postorder(const Expr& e);

}  // namespace wolfsymb
