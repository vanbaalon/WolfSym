// Structural operations on the DAG (PLAN-V4 catalogue 009-012, 029).
// Each traversal is memoised per node, so shared subexpressions are visited once.
#pragma once

#include <functional>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb {

// Free scalar symbols, sorted canonically.
std::vector<Expr> free_symbols(const Expr& e);
bool depends_on(const Expr& e, const Expr& sym);
bool has_kind(const Expr& e, Kind k);

// Bottom-up memoised map over the DAG: f(original node, its mapped children) -> new node.
Expr map_bottom_up(const Expr& root, const std::function<Expr(const Expr&, std::vector<Expr>&)>& f);
// Simultaneous, symbols-only substitution (catalogue 010).
Expr substitute(const Expr& e, const ExprMap<Expr>& mapping);
// Structural subtree replacement, no pattern semantics (catalogue 011).
Expr replace(const Expr& e, const Expr& old_sub, const Expr& new_sub);
// Re-apply L0 bottom-up (catalogue 012); the identity on constructor output.
Expr canonical(const Expr& e);

// Exact derivative d^n e / d var^n (catalogue 029, V1 §5.4). `var` must be a symbol.
Expr diff(const Expr& e, const Expr& var, int n = 1);

// Gradient by reverse mode: adjoints are propagated from the root over the
// DAG once, so the cost does not grow with the number of variables.
std::vector<Expr> gradient(const Expr& f, const std::vector<Expr>& vars);
// Symmetric matrix of second derivatives (reverse mode over the gradient).
std::vector<std::vector<Expr>> hessian(const Expr& f, const std::vector<Expr>& vars);

// Matrix of first derivatives d f_i / d v_j (rows for expressions). Entries
// for variables an expression does not contain are 0 without a traversal.
std::vector<std::vector<Expr>> jacobian(const std::vector<Expr>& fs, const std::vector<Expr>& vars);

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
