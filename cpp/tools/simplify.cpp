#include "tools/simplify.hpp"

#include <algorithm>
#include <iterator>
#include <queue>

#include "core/deadline.hpp"
#include "expr/ops.hpp"
#include "tools/tools.hpp"

namespace wolfsymb {

double measure(const Expr& e, const std::string& name) {
    if (name == "leaf_count") return (double)leaf_count(e);
    Stats s = stats(e);
    if (name == "term_count") return (double)s.term_count;
    if (name == "tree_size") return s.tree_size;
    if (name == "dag_size") return (double)s.unique_nodes;
    if (name == "depth") return (double)s.depth;
    throw UnsupportedDomainError("simplify: unknown measure '" + name + "'");
}

Expr apply_action(const Expr& e, const Action& a) {
    // Only value-preserving operations: numerator/denominator are not moves.
    static const char* kMoves[] = {"expand", "together", "cancel", "factor", "factor_terms",
                                   "apart", "collect", "merge_terms", "assumptions",
                                   "trig_sin", "trig_cos", "trig_sinh", "trig_cosh"};
    auto is_move = [&](const std::string& op) {
        return std::find(std::begin(kMoves), std::end(kMoves), op) != std::end(kMoves);
    };
    if (!is_move(a.op) || (a.op == "merge_terms" && (a.inner_op == "merge_terms" || !(a.inner_op.empty() || is_move(a.inner_op)))))
        throw UnsupportedDomainError("simplify: '" + a.op + "' is not a simplification move");
    Expr target = subexpr_at(e, a.path);
    Expr value;
    if (a.op == "merge_terms") value = merge_terms(target, a.indices, a.inner_op.empty() ? "together" : a.inner_op, a.var);
    else value = apply_op(target, a.op, a.var);
    return replace_at(e, a.path, value);
}

std::vector<Action> default_actions(const Expr& e, long max_candidates) {
    static const char* kOps[] = {"expand", "together", "cancel", "factor", "factor_terms"};
    std::vector<Action> out;
    // Whole-expression rewrites first: assumption-guarded rules when a symbol has
    // declarations, Pythagorean rewrites when squares of trig/hyperbolic functions occur.
    {
        bool assumptions = false, trig = false, hyper = false;
        for (const Expr& n : postorder(e)) {
            if (n.kind() == Kind::Symbol && as<SymbolNode>(n).assumptions) assumptions = true;
            if (n.kind() == Kind::Pow && as<PowNode>(n).base.kind() == Kind::Call && is_integer_number(as<PowNode>(n).exp)) {
                Builtin b = as<CallNode>(as<PowNode>(n).base).head->builtin;
                if (b == Builtin::Sin || b == Builtin::Cos) trig = true;
                if (b == Builtin::Sinh || b == Builtin::Cosh) hyper = true;
            }
            if (n.kind() == Kind::Call && (as<CallNode>(n).head->builtin == Builtin::Exp || as<CallNode>(n).head->builtin == Builtin::Log))
                assumptions = true;  // exp(log z), log(exp z) need no declarations
        }
        if (assumptions) out.push_back(Action{{}, "assumptions", {}, "", Expr(), 0});
        if (trig) {
            out.push_back(Action{{}, "trig_sin", {}, "", Expr(), 0});
            out.push_back(Action{{}, "trig_cos", {}, "", Expr(), 0});
        }
        if (hyper) {
            out.push_back(Action{{}, "trig_sinh", {}, "", Expr(), 0});
            out.push_back(Action{{}, "trig_cosh", {}, "", Expr(), 0});
        }
    }
    // Breadth-first over occurrences, so the root's actions come first.
    std::vector<std::pair<Expr, std::vector<int>>> frontier{{e, {}}};
    for (size_t head = 0; head < frontier.size() && (long)out.size() < max_candidates; ++head) {
        auto [node, path] = frontier[head];
        Kind k = node.kind();
        if (k == Kind::Add || k == Kind::Mul || k == Kind::Pow) {
            for (const char* op : kOps) out.push_back(Action{path, op, {}, "", Expr(), 0});
            std::vector<Expr> syms = free_symbols(node);
            if (k == Kind::Add) {
                for (size_t s = 0; s < syms.size() && s < 3; ++s) {
                    out.push_back(Action{path, "apart", {}, "", syms[s], 0});
                    out.push_back(Action{path, "collect", {}, "", syms[s], 0});
                }
                // Pairwise merges of terms with denominators, or sharing a symbol.
                std::vector<Expr> a = args_view(node);
                int pairs = 0;
                for (size_t i = 0; i < a.size() && pairs < 10; ++i)
                    for (size_t j = i + 1; j < a.size() && pairs < 10; ++j) {
                        bool fractions = !is_one(denominator(a[i])) || !is_one(denominator(a[j]));
                        bool shared = false;
                        for (auto& s : free_symbols(a[i]))
                            if (depends_on(a[j], s)) { shared = true; break; }
                        if (!fractions && !shared) continue;
                        out.push_back(Action{path, "merge_terms", {(int)i, (int)j}, "together", Expr(), 0});
                        if (!fractions) out.push_back(Action{path, "merge_terms", {(int)i, (int)j}, "factor", Expr(), 0});
                        ++pairs;
                    }
            }
        }
        std::vector<Expr> a = args_view(node);
        for (size_t i = 0; i < a.size(); ++i) {
            std::vector<int> p = path;
            p.push_back((int)i);
            frontier.push_back({a[i], p});
        }
    }
    if ((long)out.size() > max_candidates) out.resize(max_candidates);
    return out;
}

namespace {

struct State {
    Expr expr;
    double cost;
    long parent;     // index into the state table, -1 for the root
    Action action;   // the action that produced this state
    long depth=0;
};

struct QueueItem {
    double key;      // cost + estimate
    double prior;
    long order;      // insertion order: deterministic tie-break
    long state;
    std::string tie;
    bool operator<(const QueueItem& o) const {  // priority_queue is a max-heap
        if (key != o.key) return key > o.key;
        if (tie != o.tie) return tie > o.tie;
        if (prior != o.prior) return prior < o.prior;
        return order > o.order;
    }
};

}  // namespace

SimplifyResult simplify(const Expr& e, const SimplifyStrategy& strategy, const SimplifyOptions& options) {
    ScopedDeadline scope(options.seconds);
    std::vector<State> states;
    ExprMap<long> seen;
    bool pruned=false, exhausted=false;
    std::priority_queue<QueueItem> frontier;
    long order = 0;
    auto key_of = [&](const Expr& x, double cost) {
        return cost + (strategy.estimate ? strategy.estimate(x) : 0.0);
    };
    double c0 = measure(e, options.measure);
    states.push_back(State{e, c0, -1, Action{}});
    seen[e]=0;
    auto tie_of=[&](const Expr& value){return strategy.tie_key?strategy.tie_key(value):std::string();};
    frontier.push(QueueItem{key_of(e, c0), 0, order++, 0,tie_of(e)});
    long best = 0, goal_best=(!strategy.accept || strategy.accept(e))?0:-1, best_at = 0;  // best state and the expansion count when it was found
    SimplifyResult res;
    if(strategy.apply)res.trust="executor_asserted";
    res.cost_before = c0;
    res.status = "complete";
    try {
        if(options.zero_seconds_is_limit && options.seconds<=0)res.status="time";
        while (!frontier.empty() && !(options.zero_seconds_is_limit && options.seconds<=0)) {
            if(seen.at(states[frontier.top().state].expr)<states[frontier.top().state].depth){frontier.pop();continue;}
            if(options.max_depth>=0 && states[frontier.top().state].depth>=options.max_depth){pruned=true;frontier.pop();continue;}
            if (res.states >= options.max_states) {
                res.status = "budget";
                break;
            }
            if (options.patience > 0 && res.states - best_at >= options.patience) {
                res.status = "stalled";
                break;
            }
            check_deadline();
            QueueItem item = frontier.top();
            frontier.pop();
            ++res.states;res.max_depth_expanded=std::max(res.max_depth_expanded,states[item.state].depth);
            Expr cur = states[item.state].expr;
            std::vector<Action> actions;
            if (strategy.propose) actions = strategy.propose(cur);
            if (actions.empty() && strategy.default_on_empty) actions = default_actions(cur, options.max_candidates);
            for (const Action& a : actions) {
                check_deadline();
                if(options.max_actions>=0 && res.actions_attempted>=options.max_actions){res.status="budget";break;}
                ++res.actions_attempted;
                Expr next;
                try {
                    next = strategy.apply?strategy.apply(cur,a):apply_action(cur,a);
                } catch (const TimeBudgetExceeded&) {
                    throw;
                } catch (const std::length_error&) {
                    pruned=true;continue;
                } catch (const Error&) {
                    pruned=true;continue;  // the action does not apply here
                }
                long depth=states[item.state].depth+1;
                auto previous=seen.find(next);if(previous!=seen.end() && (options.max_depth<0 || previous->second<=depth))continue;
                if(options.growth_factor>0 && stats(next).unique_nodes>stats(e).unique_nodes*options.growth_factor){pruned=true;continue;}
                seen[next]=depth;
                double cost = measure(next, options.measure);
                long idx = (long)states.size();
                states.push_back(State{next, cost, item.state, a,depth});
                res.max_depth_reached=std::max(res.max_depth_reached,depth);
                frontier.push(QueueItem{key_of(next, cost), a.prior, order++, idx,tie_of(next)});
                if((!strategy.accept || strategy.accept(next)) && (goal_best<0 || cost<states[goal_best].cost))goal_best=idx;
                if (cost < states[best].cost) {  // first found wins ties: deterministic
                    best = idx;
                    best_at = res.states;
                }
            }
            if(res.status=="budget")break;
        }
        exhausted=frontier.empty();
    } catch (const TimeBudgetExceeded&) {
        res.status = "time";  // a wall-clock abort: unlike "budget", the result may depend on the machine
    }
    res.best_checked=states[best].expr;
    res.goal_satisfied=goal_best>=0;
    if(goal_best>=0)best=goal_best;
    res.search_complete=exhausted && res.status=="complete" && !pruned && (!strategy.enumeration_complete || strategy.enumeration_complete());
    res.value = states[best].expr;
    res.cost_after = states[best].cost;
    std::vector<Step> rev;
    for (long s = best; states[s].parent >= 0; s = states[s].parent)
        rev.push_back(Step{states[s].action, states[s].expr, states[s].cost});
    res.trace.assign(rev.rbegin(), rev.rend());
    return res;
}

}  // namespace wolfsymb
