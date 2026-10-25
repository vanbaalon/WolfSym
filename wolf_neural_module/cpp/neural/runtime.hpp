#pragma once
#include <map>
#include <functional>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <vector>
#include "neural/kernel_bridge.hpp"

namespace wolfsymb::neural {
struct Controller;
struct Scheduler;
struct ControllerFeatureCache;
struct Limits {
    double seconds = 1, growth_factor = 4;
    long max_states = 64, max_actions = 256, max_depth = 6, max_candidates = 64;
    long max_nodes = 10000, max_terms = 10000, max_coefficient_bits = 16384, max_power = 256;
    long max_subsets = 64;
    std::string catalogue = "v1";
};
struct NativeAction {
    Expression source, target;
    std::string operation;
    std::vector<int> subset;
    Expression variable;
    std::string inner_op, coeff_op;
};
struct NativeStep { NativeAction action; Expression result; };
struct Snapshot {
    Expression expression;
    std::vector<Expression> nodes;
    Stats stats;
    std::string digest;
    long maximum_power = 0;
};
struct NativeStats {
    long states_expanded=0, actions_attempted=0, states_checked=0, duplicate_states=0, operation_failures=0;
    long max_depth_expanded=0, max_depth_reached=0;
    long cached_noops_skipped=0, identity_results=0, distinct_children=0;
    long pending_queued=0, pending_peak=0, controller_calls=0, controller_skips=0, controller_abstentions=0;
    long pending_discarded=0, oracle_hits=0, baseline_reserved_actions=0;
    long handoff_actions=0, handoff_scored=0, handoff_repriced=0;
    long attempt_timeouts=0;
    long prepare_timeouts=0, check_timeouts=0;
    long retry_deferred=0, retry_discarded=0, retry_pending_peak=0;
    long attempt_retries=0, retry_successes=0, retry_improvements=0;
    long denominator_calls=0, denominator_cache_hits=0;
    double attempt_overrun_seconds=0;
    double handoff_seconds=0;
    std::string handoff_status="disabled";
    std::string handoff_reason;
    bool enumeration_complete=true, pruning=false;
    double network_seconds=0;
    std::string controller_fallback;
    double elapsed_seconds=0, kernel_seconds=0, apply_call_seconds=0, checker_seconds=0, native_call_overrun_seconds=0;
    std::string budget_limit;
};
struct Improvement { double seconds=0; long cost=0; std::string digest; };
// Structural records only. Search states retain owning expression handles;
// persisted observations never contain addresses or a resumable budget reset.
struct CandidateContext {
    std::vector<std::string> recent;
    std::string parent, stage, identity_root, profile, catalogue;
    long actions_remaining=0, states_remaining=0, depth_remaining=0;
    long max_candidates=0, max_subsets=0;
    bool complete=false, root_only=false;
};
struct DecisionEvent {
    size_t sequence=0;
    std::string kind, source, action, operation, outcome, child, state_cbor;
    std::string target, variable, inner_op, coeff_op;
    std::vector<int> subset;
    long depth=0, priority=0, queue_size=0, cost=0;
    double elapsed=0, remaining=0, duration=0;
    CandidateContext context;
    bool has_context=false;
};
struct NativeResult {
    Expression value;
    std::vector<NativeStep> trace;
    NativeStats stats;
    long cost_before=0, cost_after=0;
    std::string stop_reason;
    bool complete=false;
    bool goal_satisfied=true;
    bool initial_goal_satisfied=true;
    Expression best_checked;
    std::vector<Improvement> improvements;
    std::vector<DecisionEvent> decision_events;
    size_t decision_bytes=0, decision_omitted=0;
    bool decision_tracing=false;
};
struct GraphEdge { size_t source=0,target=0; NativeAction action; double seconds=0; long output_nodes=0; };
struct GraphAttempt { size_t source=0; NativeAction action; double seconds=0; std::string status; long output_nodes=-1; };
struct NativeGraph {
    std::vector<Expression> nodes;
    std::vector<GraphEdge> edges;
    std::vector<GraphAttempt> attempts;
    bool complete=false;
    bool timing_dependent=false;
    std::string stop_reason="catalogue_exhausted";
};

class Session {
public:
    explicit Session(size_t max_bytes=256u<<20) : max_bytes_(max_bytes) {}
    std::shared_ptr<Snapshot> snapshot(const Expression&, const Limits&);
    NativeResult search(const Expression&, const Limits&, const std::string& measure="leaf_count", const std::string& strategy="b2", const std::string& form="");
    NativeResult parent_search(const Expression&,const Limits&,const std::string& measure="leaf_count",const std::string& form="");
    NativeResult mcts(const Expression&,const Limits&,const std::string&,const std::string&);
    // primitives/remainder and cheap/deferred each partition the catalogue.
    // Prefix success does not assert that deferred proposals are complete.
    std::pair<std::vector<NativeAction>,bool> enumerate(const Expression&,const Limits&,bool root_only=false,const std::vector<Expression>& recent={},const std::string& stage="all");
    // Checked public observation boundary; internal search already owns valid recent nodes.
    std::pair<std::vector<NativeAction>,bool> enumerate_context(const Expression&,const Limits&,const std::string& stage="all",const std::vector<Expression>& recent={},bool root_only=false);
    Expression apply(const Expression&,const NativeAction&,const Limits&,const Expression& initial=Expression());
    NativeGraph graph(const Expression&,const Limits&,size_t max_nodes=64,const std::string& policy="bfs");
    void controller_schedule(bool amortized) { std::lock_guard lock(mutex_);controller_amortized_=amortized; }
    void baseline_reserve(size_t every=0) {
        std::lock_guard lock(mutex_);
        if(every>1024)throw std::invalid_argument("baseline reserve period bound");
        baseline_reserve_every_=every;
    }
    void search_profile(const std::string&,size_t max_children=64,size_t max_pending=16384);
    void neural_handoff(size_t stall_actions=16,double stall_seconds=.02,double min_remaining=.01,size_t reprice=256,bool on_timeout=false);
    void attempt_limits(double seconds=0,double fraction=0);
    void attempt_retries(double seconds=0,double fraction=0,size_t every=4,size_t max_pending=64);
    void proposal_memoization(bool enabled=false) { std::lock_guard lock(mutex_);if(enabled!=memo_denominators_)clear();memo_denominators_=enabled; }
    void clear_handoff() { std::lock_guard lock(mutex_);handoff_enabled_=false;handoff_waiting_=false; }
    void proposal_schedule(const std::string& mode="legacy") {
        std::lock_guard lock(mutex_);
        if(mode!="legacy" && mode!="staged" && mode!="typed")throw std::invalid_argument("unknown proposal schedule");
        proposal_schedule_=mode;
    }
    void decision_trace(size_t events=0,size_t bytes=0,bool capture_states=false) {
        std::lock_guard lock(mutex_);
        if(events>100000 || bytes>(16u<<20) || (events==0)!=(bytes==0))
            throw std::invalid_argument("decision trace bounds");
        trace_events_=events;trace_bytes_=bytes;trace_states_=capture_states;
    }
    void pending_oracle(const std::vector<NativeAction>&);
    void set_incumbent_sink(std::function<void(const NativeResult&)>);
    void install_controller(std::shared_ptr<Controller>);
    void clear_controller();
    void install_scheduler(std::shared_ptr<Scheduler>,const std::string& mode="legacy");
    void clear_scheduler();
    void clear();
    std::map<std::string, size_t> cache_info() const;
private:
    struct Operation { Expression value; bool checked=false; };
    struct PendingOperation { Expression value; std::string key; bool checked=false; };
    PendingOperation prepare_operation(const Expression&,const NativeAction&,const Limits&);
    std::string operation_key(const NativeAction&,const Limits&);
    bool cached_noop(const NativeAction&,const Limits&);
    void certify(const NativeAction&,const PendingOperation&);
    Expression proposal_denominator(const Expression&,const Limits&);
    ExpressionMap<Expression> denominators_;
    bool memo_denominators_=false;
    size_t denominator_bytes_=0;
    long denominator_calls_=0, denominator_hits_=0;
    ExpressionMap<std::shared_ptr<Snapshot>> snapshots_;
    ExpressionMap<bool> validated_;
    std::map<std::string,Operation> operations_;
    struct Proposals { std::vector<NativeAction> actions; bool complete; };
    std::map<std::string,Proposals> proposals_;
    bool controller_amortized_=true;
    size_t baseline_reserve_every_=0;
    size_t trace_events_=0, trace_bytes_=0;
    bool trace_states_=false;
    std::string search_profile_="legacy";
    std::string proposal_schedule_="legacy";
    bool handoff_enabled_=false, handoff_waiting_=false;
    size_t handoff_stall_actions_=16, handoff_reprice_=256;
    double handoff_stall_seconds_=.02, handoff_min_remaining_=.01;
    bool handoff_on_timeout_=false;
    double attempt_seconds_=0, attempt_fraction_=0;
    double retry_seconds_=0, retry_fraction_=0;
    size_t retry_every_=4, retry_pending_=64;
    size_t max_children_=64, max_pending_=16384;
    std::vector<NativeAction> pending_oracle_;
    std::function<void(const NativeResult&)> incumbent_sink_;
    std::shared_ptr<Controller> controller_;
    std::shared_ptr<Scheduler> scheduler_;
    std::string scheduler_mode_="legacy";
    std::shared_ptr<ControllerFeatureCache> controller_features_;
    size_t max_bytes_, bytes_=0, traversals_=0, digest_calls_=0, hits_=0;
    mutable std::recursive_mutex mutex_;
};
}
