// simplify (catalogue 014): best-first search over exact macro-actions, with
// a pluggable strategy (propose candidate actions, estimate remaining gain).
//
// Execution, checking and tracing stay in the kernel: a strategy only ranks
// and proposes. Every step is an exact kernel operation, so the result is
// equal to the input by construction ("exact" trust).
#pragma once

#include <functional>
#include <string>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb {

// One macro-action: apply `op` at the node reached by `path` (indices into
// args_view). For op == "merge_terms", `indices` selects the summed terms
// and `inner_op` is the operation applied to them. `var` is needed by
// "apart", "collect" and merges that use them.
struct Action {
    std::vector<int> path;
    std::string op;
    std::vector<int> indices;
    std::string inner_op;
    Expr var;
    double prior = 0;  // strategy's preference (higher first among equal costs)
};

struct Step {
    Action action;
    Expr result;
    double cost = 0;
};

struct SimplifyOptions {
    std::string measure = "leaf_count";  // leaf_count | tree_size | dag_size | term_count | depth
    double seconds = 0;                  // hard wall-clock abort (<= 0: none); reported as status "time"
    long max_states = 200;               // expanded search states: the deterministic budget
    long max_candidates = 64;            // default proposals per state
    long patience = 200;                 // stop after this many expansions without improvement (<= 0: never)
};

struct SimplifyResult {
    Expr value;
    double cost_before = 0, cost_after = 0;
    std::vector<Step> trace;   // from the input to `value`
    long states = 0;           // expanded states
    std::string status;        // "complete" (search exhausted), "stalled" (patience ran out) or "budget"
    std::string trust = "exact";
};

struct SimplifyStrategy {
    // Candidate actions for a state; empty means "use the default proposals".
    std::function<std::vector<Action>(const Expr&)> propose;
    // Optional heuristic added to the cost when ordering the frontier
    // (lower is better; 0 when absent).
    std::function<double(const Expr&)> estimate;
};

double measure(const Expr& e, const std::string& name);
std::vector<Action> default_actions(const Expr& e, long max_candidates);
Expr apply_action(const Expr& e, const Action& a);
SimplifyResult simplify(const Expr& e, const SimplifyStrategy& strategy, const SimplifyOptions& options);

}  // namespace wolfsymb
