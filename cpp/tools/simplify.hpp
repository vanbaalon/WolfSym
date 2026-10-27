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
    // Optional typed structural identity for module-owned checked executors.
    // The default parent executor continues to use occurrence paths.
    Expr source, target;
    bool replace_all_equal = false;
    std::string coefficient_op, operation_version, domain_digest;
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
    long max_actions = -1, max_depth = -1; // negative: legacy unlimited
    double growth_factor = 0;             // <=0: legacy unlimited
    bool zero_seconds_is_limit = false;
    long patience = 200;                 // stop after this many expansions without improvement (0: never);
                                         // < 0: "auto" = -(10000 m + 1000 f + 10 k): stop after max(m or 8,
                                         // f * cost of the input, k * best_at) expansions without improvement,
                                         // best_at the expansion that found the best form (status "plateau")
    // Equality-saturation stage (cpp/rewrite/egraph.hpp), used only with the default strategy and the leaf-count
    // measure: 0 off; 1 run it first and return its extraction when the e-graph saturated within the limits
    // (status "saturated"), else run the search as well and keep the better of the two; 2 always run both.
    long egraph = 0;
    long egraph_nodes = 600;             // e-node limit
    long egraph_iterations = 8;          // saturation rounds
    bool egraph_all_nodes = false;       // every e-node's expression is an operand (default: the cheapest member
                                         // of each class and every member of the root class)
};

struct SimplifyResult {
    Expr value;
    double cost_before = 0, cost_after = 0;
    std::vector<Step> trace;   // from the input to `value`
    long states = 0;           // expanded states
    std::string status;        // "complete" (search exhausted), "stalled" (patience ran out) or "budget"
    std::string trust = "exact";
    long actions_attempted = 0, max_depth_reached = 0, max_depth_expanded = 0;
    bool search_complete = false, goal_satisfied = true;
    Expr best_checked;
    long egraph_nodes = 0, egraph_classes = 0, egraph_rounds = 0;   // e-graph stage size (0 when not run)

};

struct SimplifyStrategy {
    // Candidate actions for a state; empty means "use the default proposals".
    std::function<std::vector<Action>(const Expr&)> propose;
    // Optional heuristic added to the cost when ordering the frontier
    // (lower is better; 0 when absent).
    std::function<double(const Expr&)> estimate;
    // Explicit optional hooks preserve old defaults for existing callers.
    // A custom executor supplies its own checking contract; the generic result
    // reports executor_asserted trust. The neural bridge checks local equality.
    std::function<Expr(const Expr&, const Action&)> apply;
    std::function<bool(const Expr&)> accept;
    std::function<bool()> enumeration_complete;
    std::function<std::string(const Expr&)> tie_key;
    bool default_on_empty = true;

};

double measure(const Expr& e, const std::string& name);
std::vector<Action> default_actions(const Expr& e, long max_candidates);
Expr apply_action(const Expr& e, const Action& a);
SimplifyResult simplify(const Expr& e, const SimplifyStrategy& strategy, const SimplifyOptions& options);

}  // namespace wolfsymb
