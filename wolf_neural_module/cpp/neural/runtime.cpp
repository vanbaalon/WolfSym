#include "neural/runtime.hpp"
#include "neural/controller.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <deque>
#include <queue>
#include <set>
#include <stdexcept>

namespace wolfsymb::neural {
namespace {
using Time = std::chrono::steady_clock;
double since(Time::time_point start) { return std::chrono::duration<double>(Time::now()-start).count(); }
struct AccumulateTime {
    double& seconds;
    Time::time_point started=Time::now();
    ~AccumulateTime() { seconds+=since(started); }
};
struct CheckProfile {
    inline static thread_local CheckProfile* active=nullptr;
    CheckProfile* previous=active;
    double seconds=0;
    CheckProfile() { active=this; }
    ~CheckProfile() { active=previous; }
};
long cost(const Stats& s, const std::string& measure) {
    if (measure=="leaf_count") return s.leaf_count;
    if (measure=="dag_size") return s.unique_nodes;
    if (measure=="depth") return s.depth;
    if (measure=="term_count") return s.term_count;
    throw std::invalid_argument("unknown complexity measure");
}
void validate_budget(const Limits& b) {
    if (!std::isfinite(b.seconds) || b.seconds<0 || b.max_states<0 || b.max_actions<0 || b.max_depth<0 || b.max_candidates<0
        || b.max_nodes<1 || b.max_terms<1 || b.max_coefficient_bits<1 || b.max_power<1 || b.max_subsets<0 || b.max_subsets>64
        || !std::isfinite(b.growth_factor) || b.growth_factor<1 || (b.catalogue!="v1" && b.catalogue!="v2" && b.catalogue!="v3"))
        throw std::invalid_argument("invalid runtime budget");
}
void check_limits(const Snapshot& s, const Limits& b) {
    if (s.nodes.size() > (size_t)b.max_nodes || s.stats.depth > 256) throw std::length_error("max_nodes or depth");
    if (s.stats.max_coefficient_bits > b.max_coefficient_bits) throw std::length_error("max_coefficient_bits");
    if (s.maximum_power > b.max_power) throw std::length_error("max_power");
}
}

void Session::set_incumbent_sink(std::function<void(const NativeResult&)> sink) {std::lock_guard lock(mutex_);incumbent_sink_=std::move(sink);}
void Session::install_controller(std::shared_ptr<Controller> controller) {
    std::lock_guard lock(mutex_);if(!controller)throw std::invalid_argument("missing controller");controller->validate();controller_=std::move(controller);controller_features_=std::make_shared<ControllerFeatureCache>(std::min(size_t(4096),max_bytes_/32768));clear_scheduler();
}
void Session::clear_controller() { std::lock_guard lock(mutex_);controller_.reset();controller_features_.reset();clear_scheduler(); }
void Session::clear_scheduler() { std::lock_guard lock(mutex_);scheduler_.reset();scheduler_mode_="legacy"; }
void Session::install_scheduler(std::shared_ptr<Scheduler> scheduler,const std::string& mode) {
    std::lock_guard lock(mutex_);
    if(!scheduler || !controller_ || controller_->dimension!=413 || (mode!="legacy" && mode!="decomposed"))
        throw std::invalid_argument("scheduler requires a v3 controller and an explicit supported score mode");
    scheduler->validate();scheduler_=std::move(scheduler);scheduler_mode_=mode;
}
void Session::search_profile(const std::string& profile,size_t children,size_t pending) {
    std::lock_guard lock(mutex_);
    if (profile!="legacy" && profile!="audit-eager" && profile!="audit-lazy") throw std::invalid_argument("unknown search profile");
    if (pending<1 || pending>16384 || children>1000000) throw std::invalid_argument("pending/children bound");
    clear(); search_profile_=profile;max_children_=children;max_pending_=pending;
}
void Session::neural_handoff(size_t actions,double seconds,double remaining,size_t reprice,bool on_timeout) {
    std::lock_guard lock(mutex_);
    if(actions<1 || actions>1000000 || !std::isfinite(seconds) || seconds<0 || seconds>3600
        || !std::isfinite(remaining) || remaining<0 || remaining>3600 || reprice<1 || reprice>1024)
        throw std::invalid_argument("invalid neural handoff bounds");
    handoff_enabled_=true;handoff_waiting_=true;handoff_stall_actions_=actions;handoff_stall_seconds_=seconds;
    handoff_min_remaining_=remaining;handoff_reprice_=reprice;
    handoff_on_timeout_=on_timeout;
}
void Session::attempt_limits(double seconds,double fraction) {
    std::lock_guard lock(mutex_);
    if(!std::isfinite(seconds) || seconds<0 || seconds>3600 || !std::isfinite(fraction) || fraction<0 || fraction>1)
        throw std::invalid_argument("invalid attempt limits");
    attempt_seconds_=seconds;attempt_fraction_=fraction;
}
void Session::attempt_retries(double seconds,double fraction,size_t every,size_t pending) {
    std::lock_guard lock(mutex_);
    if(!std::isfinite(seconds) || seconds<0 || seconds>3600 || !std::isfinite(fraction) || fraction<0 || fraction>1
        || every<1 || every>1024 || pending<1 || pending>1024)
        throw std::invalid_argument("invalid attempt retry limits");
    retry_seconds_=seconds;retry_fraction_=fraction;retry_every_=every;retry_pending_=pending;
}
void Session::pending_oracle(const std::vector<NativeAction>& path) {
    std::lock_guard lock(mutex_);
    if(path.size()>256)throw std::invalid_argument("oracle path bound");
    for(const auto& a:path)if(!a.source || !a.target)throw std::invalid_argument("empty oracle action");
    pending_oracle_=path; // owning research hints; not proofs or learned scores
}
void Session::clear() { std::lock_guard lock(mutex_); snapshots_.clear(); validated_.clear(); operations_.clear(); proposals_.clear();denominators_.clear();denominator_bytes_=0;if(controller_features_)controller_features_->clear(); bytes_=0; }
std::map<std::string,size_t> Session::cache_info() const {
    std::lock_guard lock(mutex_);
    return {{"controller_feature_entries",controller_features_?controller_features_->size():0},{"snapshots",snapshots_.size()},{"owned_nodes",validated_.size()},{"proposal_entries",proposals_.size()},{"denominator_entries",denominators_.size()},{"denominator_bytes",denominator_bytes_},{"denominator_hits",size_t(denominator_hits_)},{"bytes_estimate",bytes_},
            {"max_bytes",max_bytes_},{"traversals",traversals_},{"digest_calls",digest_calls_},{"hits",hits_}};
}

Expression Session::proposal_denominator(const Expression& e,const Limits& b) {
    ++denominator_calls_;
    if(memo_denominators_) {
        auto found=denominators_.find(e);
        if(found!=denominators_.end()){++denominator_hits_;return found->second;}
    }
    auto value=KernelBridge::denominator_of(e); // Only successful exact outputs are retained.
    if(!memo_denominators_)return value;
    auto source=snapshot(e,b);auto result=KernelBridge::statistics(value);
    const size_t budget=max_bytes_/8;
    const size_t scale=192+(std::max(source->stats.max_coefficient_bits,result.max_coefficient_bits)+7)/8;
    const size_t nodes=source->nodes.size()+result.unique_nodes;
    if(budget<128 || nodes>(budget-128)/scale)return value;
    const size_t retained=128+nodes*scale; // Count both owning input and output graphs.
    if(denominator_bytes_+retained>budget){bytes_-=denominator_bytes_;denominators_.clear();denominator_bytes_=0;}
    if(bytes_+retained>max_bytes_)clear();
    denominators_[e]=value;denominator_bytes_+=retained;bytes_+=retained;
    return value;
}

std::shared_ptr<Snapshot> Session::snapshot(const Expression& e, const Limits& limits) {
    std::lock_guard lock(mutex_);
    validate_budget(limits);
    if (!e) throw std::invalid_argument("empty expression");
    auto found=snapshots_.find(e);
    if (found!=snapshots_.end()) { ++hits_; check_limits(*found->second,limits); return found->second; }
    auto result=std::make_shared<Snapshot>(); result->expression=e;
    ExpressionSet seen;
    std::vector<std::pair<Expression,bool>> stack{{e,false}};
    while (!stack.empty()) {
        auto [node,done]=stack.back(); stack.pop_back();
        if (seen.count(node)) continue;
        if (done) { seen.insert(node); result->nodes.push_back(node); continue; }
        if (seen.size()+stack.size()>2*(size_t)limits.max_nodes+512) throw std::length_error("max_nodes");
        if (!validated_.count(node)) { KernelBridge::validate_atom(node); validated_[node]=true; bytes_+=96; }
        auto power=KernelBridge::power(node);
        if (power==std::numeric_limits<long>::min()) throw std::length_error("max_power");
        result->maximum_power=std::max(result->maximum_power,std::abs(power));
        stack.push_back({node,true});
        auto children=KernelBridge::args(node);
        for (auto i=children.rbegin();i!=children.rend();++i) stack.push_back({*i,false});
    }
    ++traversals_;
    result->stats=KernelBridge::statistics(e);
    result->digest=KernelBridge::digest(e); ++digest_calls_;
    check_limits(*result,limits);
    size_t estimate=sizeof(Snapshot)+result->nodes.size()*sizeof(Expression)+result->digest.size();
    auto snapshot_budget=controller_ && !handoff_waiting_?max_bytes_/2:max_bytes_;
    if (bytes_+estimate>snapshot_budget) clear();
    if (estimate>snapshot_budget) return result;
    bytes_+=estimate;
    snapshots_[e]=result;
    return result;
}

std::pair<std::vector<NativeAction>,bool> Session::enumerate_context(const Expression& expression,const Limits& b,const std::string& stage,const std::vector<Expression>& recent,bool root_only) {
    std::lock_guard lock(mutex_);
    if(!recent.empty()) {
        auto state=snapshot(expression,b);
        if(recent.size()>state->nodes.size())throw std::invalid_argument("recent target bound");
        ExpressionSet members(state->nodes.begin(),state->nodes.end()),seen;
        for(const auto& node:recent)
            if(!members.count(node) || !seen.insert(node).second)
                throw std::invalid_argument("recent targets must be distinct nodes of the source context");
    }
    return enumerate(expression,b,root_only,recent,stage);
}

std::pair<std::vector<NativeAction>,bool> Session::enumerate(const Expression& expression,const Limits& b,bool root_only,const std::vector<Expression>& recent,const std::string& stage) {
    std::lock_guard lock(mutex_);
    if(stage!="all" && stage!="primitives" && stage!="remainder" && stage!="cheap" && stage!="deferred")throw std::invalid_argument("unknown proposal stage");
    if (b.catalogue!="v1" && b.catalogue!="v2" && b.catalogue!="v3") throw std::invalid_argument("unsupported action catalogue");
    auto state=snapshot(expression,b);
    std::vector<NativeAction> actions;
    std::vector<Expression> targets;
    for (auto i=state->nodes.rbegin();i!=state->nodes.rend();++i)
        if (KernelBridge::actionable(*i)) targets.push_back(*i);
    if (search_profile_!="legacy") {
        ExpressionMap<long> sizes;
        for (const auto& node:state->nodes) {
            long size=1;
            for (const auto& child:KernelBridge::args(node))
                size=std::min(1000000000L,size+sizes.at(child));
            sizes[node]=size;
        }
        ExpressionSet changed(recent.begin(),recent.end());
        // Sorting used to serialize/hash the same tied subtrees repeatedly.
        // These ephemeral maps own handles and are bounded by max_nodes.
        ExpressionMap<std::string> digests;
        auto digest=[&](const Expression& e)->const std::string& {
            auto found=digests.find(e);
            if (found==digests.end()) {
                found=digests.emplace(e,KernelBridge::digest(e)).first;
                ++digest_calls_;
            }
            return found->second;
        };
        auto less=[&](const Expression& a,const Expression& c) {
            int ra=a==expression?0:changed.count(a)?1:2;
            int rc=c==expression?0:changed.count(c)?1:2;
            if (ra!=rc) return ra<rc;
            if (sizes.at(a)!=sizes.at(c)) return sizes.at(a)>sizes.at(c);
            return digest(a)<digest(c);
        };
        auto kept=std::min(targets.size(),root_only?size_t(1):size_t(b.max_candidates));
        // The unique DAG nodes have structural digest tie-breaking. Selecting
        // only the requested prefix preserves full-sort action order exactly.
        std::partial_sort(targets.begin(),targets.begin()+kept,targets.end(),less);
    }
    if (root_only && targets.size()>1) targets.resize(1);
    bool complete=targets.size()<=(size_t)b.max_candidates;
    if (!complete) targets.resize(b.max_candidates);
    ExpressionMap<ExpressionSet> proven_collect;
    if(stage=="cheap" || stage=="deferred") {
        // A structural polynomial proof is sufficient for collect eligibility:
        // its reduced denominator cannot contain the polynomial variable.
        // Failed proofs defer a candidate; they never assert impossibility.
        for(const auto& target:targets) {
            auto emit=[&](const std::string& op,Expression variable=Expression(),std::string inner="",std::string coeff="") {
                if(stage=="cheap")actions.push_back({expression,target,op,{},variable,inner,coeff});
            };
            for(const char* op:{"factor","cancel","together","expand"})emit(op);
            if(b.catalogue=="v1")continue;
            emit("factor_content");
            for(const char* part:{"num","den"})for(const char* inner:{"factor","expand","factor_content","together"})emit(part,{},inner);
            auto target_state=snapshot(target,b);
            for(const auto& variable:KernelBridge::symbols(target)) {
                long degree;
                try { degree=KernelBridge::polynomial_degree(target,variable,std::numeric_limits<long>::max()/2,target_state->nodes); }
                catch(const UnsupportedDomainError&) { continue; }
                catch(const std::length_error&) { if(b.catalogue=="v3")complete=false;continue; }
                proven_collect[target].insert(variable);
                for(const char* coefficient:{"","factor","together"})emit("collect",variable,"",coefficient);
                if(b.catalogue=="v3") {
                    if(degree<=b.max_power)emit("horner",variable);
                    else complete=false;
                }
            }
        }
        if(stage=="cheap")return {actions,complete};
    }
    for (const auto& target:targets) {
        if(stage=="primitives") {
            for(const char* op:{"factor","cancel","together","expand"})actions.push_back({expression,target,op,{},{},"",""});
            if(b.catalogue!="v1")actions.push_back({expression,target,"factor_content",{},{},"",""});
            continue; // No eligibility algebra, subset generation or proposal cache writes.
        }
        auto target_snapshot=snapshot(target,b);
        std::string proposal_key=target_snapshot->digest+":"+b.catalogue+":"+std::to_string(b.max_subsets);
        if (b.catalogue=="v3") proposal_key+=":degree="+std::to_string(b.max_power);
        auto cached=proposals_.find(proposal_key);
        if (cached!=proposals_.end()) {
            complete &= cached->second.complete;
            for (auto action:cached->second.actions) { action.source=expression; actions.push_back(std::move(action)); }
            continue;
        }
        size_t first=actions.size();
        bool target_complete=true;
        auto emit=[&](const std::string& op,std::vector<int> subset={},Expression variable=Expression(),
                      std::string inner="",std::string coefficient="") {
            actions.push_back({expression,target,op,std::move(subset),variable,inner,coefficient});
        };
        for (const char* op:{"factor","cancel","together","expand"}) emit(op);
        if (b.catalogue=="v1") continue;
        emit("factor_content");
        if (b.catalogue=="v3") {
            for (const auto& symbol:KernelBridge::symbols(target)) {
                try { KernelBridge::polynomial_degree(target,symbol,b.max_power,target_snapshot->nodes); }
                catch (const UnsupportedDomainError&) { continue; }
                catch (const std::length_error&) { complete=false;target_complete=false;continue; }
                emit("horner",{},symbol);
            }
        }
        if (KernelBridge::sum(target)) {
            auto terms=KernelBridge::args(target);
            ExpressionMap<std::vector<int>> denominators,variables;
            for (size_t i=0;i<terms.size();++i) {
                auto den=proposal_denominator(terms[i],b);
                auto factors=search_profile_=="legacy" ? KernelBridge::factors(KernelBridge::factor_of(den)) : KernelBridge::denominator_bases(den);
                for (const auto& factor:factors)
                    if (!KernelBridge::one(factor)) denominators[factor].push_back(i);
                for (const auto& symbol:KernelBridge::symbols(terms[i])) variables[symbol].push_back(i);
            }
            std::set<std::vector<int>> seen;
            long count=0; bool more=true;
            auto propose=[&](std::vector<int> indices) {
                std::sort(indices.begin(),indices.end()); indices.erase(std::unique(indices.begin(),indices.end()),indices.end());
                if (indices.size()<2 || !seen.insert(indices).second) return true;
                if (count>=b.max_subsets) { complete=false; target_complete=false; return false; }
                ++count; emit("merge_terms",indices,Expression(),"together"); return true;
            };
            for (const auto* groups:{&denominators,&variables}) {
                if (!more) break;
                std::set<std::vector<int>> ordered;
                for (const auto& item:*groups) ordered.insert(item.second);
                for (const auto& indices:ordered) if (!propose(indices)) { more=false; break; }
            }
            for (size_t i=0;i<terms.size() && more;++i)
                for (size_t j=i+1;j<terms.size() && more;++j) more=propose({(int)i,(int)j});
        }
        for (const char* part:{"num","den"})
            for (const char* inner:{"factor","expand","factor_content","together"}) emit(part,{},Expression(),inner);
        auto denominator_symbols=KernelBridge::symbols(proposal_denominator(target,b));
        for (const auto& symbol:KernelBridge::symbols(target)) {
            if (std::find(denominator_symbols.begin(),denominator_symbols.end(),symbol)!=denominator_symbols.end()) emit("apart",{},symbol);
            else for (const char* coefficient:{"","factor","together"}) emit("collect",{},symbol,"",coefficient);
        }
        Proposals proposal{{actions.begin()+first,actions.end()},target_complete};
        size_t retained=128+proposal_key.size()+target_snapshot->nodes.size()*(192+(target_snapshot->stats.max_coefficient_bits+7)/8);
        for (auto& action:proposal.actions) {
            action.source=target; // retain the subtree, never an unrelated source
            retained+=sizeof(NativeAction)+action.operation.size()+action.inner_op.size()+action.coeff_op.size()+action.subset.size()*sizeof(int);
        }
        if (bytes_+retained>max_bytes_) clear();
        if (retained<=max_bytes_) { proposals_[proposal_key]=std::move(proposal); bytes_+=retained; }
    }
    if(stage=="remainder")actions.erase(std::remove_if(actions.begin(),actions.end(),[](const auto& action){
        return action.operation=="factor" || action.operation=="cancel" || action.operation=="together"
            || action.operation=="expand" || action.operation=="factor_content";
    }),actions.end());
    if(stage=="deferred")actions.erase(std::remove_if(actions.begin(),actions.end(),[&](const auto& action){
        if(action.operation=="merge_terms" || action.operation=="apart")return false;
        if(action.operation!="collect")return true;
        auto found=proven_collect.find(action.target);
        return found!=proven_collect.end() && found->second.count(action.variable);
    }),actions.end());
    return {actions,complete};
}

std::string Session::operation_key(const NativeAction& a,const Limits& b) {
    auto target=snapshot(a.target,b);
    std::string key=target->digest+":"+a.operation+":"+a.inner_op+":"+a.coeff_op;
    if (a.variable) key+=":"+snapshot(a.variable,b)->digest;
    for (int index:a.subset) key+=":"+std::to_string(index);
    if (a.operation=="horner") key+=":degree="+std::to_string(b.max_power)+":terms="+std::to_string(b.max_terms);
    return key;
}
bool Session::cached_noop(const NativeAction& a,const Limits& b) {
    auto found=operations_.find(operation_key(a,b));
    return found!=operations_.end() && found->second.value==a.target;
}
Session::PendingOperation Session::prepare_operation(const Expression& e,const NativeAction& a,const Limits& b) {
    if (a.source!=e) throw std::invalid_argument("stale native source");
    if (a.operation=="horner" && b.catalogue!="v3") throw std::invalid_argument("Horner requires catalogue v3");
    auto source=snapshot(e,b);
    if (std::find(source->nodes.begin(),source->nodes.end(),a.target)==source->nodes.end() || !KernelBridge::actionable(a.target))
        throw std::invalid_argument("native target absent or not actionable");
    std::string key=operation_key(a,b);
    auto found=operations_.find(key);
    Expression value; bool checked=false;
    if (found!=operations_.end()) { value=found->second.value; checked=found->second.checked; }
    else {
        auto target=snapshot(a.target,b);
        value=KernelBridge::transform(a.target,a.operation,a.subset,a.variable,a.inner_op,a.coeff_op,
                                      b.max_terms,b.max_power,&target->nodes);
        auto output=snapshot(value,b);
        if (output->stats.term_count>(size_t)b.max_terms && (a.operation=="expand" || a.inner_op=="expand"))
            throw std::length_error("max_terms");
        // Count the retained result graph as well as its owning handle. This
        // deliberately over-counts sharing rather than under-counting outputs.
        size_t retained=128+key.size()+output->nodes.size()*(192+(output->stats.max_coefficient_bits+7)/8);
        if (bytes_+retained>max_bytes_) clear();
        if (max_bytes_>=retained) { operations_[key]={value,false}; bytes_+=retained; }
    }
    auto output=snapshot(value,b);
    if (output->stats.term_count>(size_t)b.max_terms && (a.operation=="expand" || a.inner_op=="expand"))
        throw std::length_error("max_terms");
    return {value,key,checked};
}

void Session::certify(const NativeAction& a,const PendingOperation& operation) {
    if (operation.checked) return;
    double ignored=0;
    AccumulateTime timing{CheckProfile::active?CheckProfile::active->seconds:ignored};
    auto verdict=KernelBridge::equality_verdict(a.target,operation.value);
    if(!verdict)throw std::length_error("undecided_exact_equality");
    if (!*verdict) {
        clear();
        throw std::logic_error("native local transformation failed exact equality");
    }
    auto found=operations_.find(operation.key);
    if (found!=operations_.end() && found->second.value==operation.value) found->second.checked=true;
}

Expression Session::apply(const Expression& e,const NativeAction& a,const Limits& b,const Expression& initial) {
    std::lock_guard lock(mutex_);
    auto operation=prepare_operation(e,a,b);
    certify(a,operation);
    auto result=KernelBridge::replace_all(e,a.target,operation.value);
    if(b.catalogue=="v3" && !KernelBridge::domain_implied(a.target,operation.value,initial?initial:e))throw std::length_error("unproved_denominator_condition");
    return result;
}

NativeResult Session::parent_search(const Expression& initial,const Limits& b,const std::string& measure,const std::string& form) {
    std::lock_guard lock(mutex_);validate_budget(b);auto started=Time::now();AlgebraProfile algebra;CheckProfile checking;
    snapshot(initial,b);NativeStats stats;
    auto raw=KernelBridge::parent_search(initial,b.seconds,b.max_states,b.max_actions,b.max_depth,b.growth_factor,measure,
        [&](const Expression& e){auto result=enumerate(e,b);stats.enumeration_complete &= result.second;return result;},
        [&](const Expression& e,const Expression& source,const Expression& target,const std::string& op,const std::vector<int>& subset,const Expression& variable,const std::string& inner,const std::string& coeff){
            auto value=apply(e,NativeAction{source,target,op,subset,variable,inner,coeff},b,initial);++stats.states_checked;snapshot(value,b);return value;},
        [&](const Expression& e){return KernelBridge::form_satisfied(e,form);});
    NativeResult out;out.value=raw.value;out.best_checked=raw.best_checked;out.cost_before=raw.cost_before;out.cost_after=raw.cost_after;
    out.goal_satisfied=raw.goal_satisfied;out.initial_goal_satisfied=KernelBridge::form_satisfied(initial,form);out.complete=raw.search_complete;
    out.stop_reason=raw.status=="complete"?"frontier_exhausted":raw.status=="time"?"wall_time":"budget_exhausted";
    stats.states_expanded=raw.states;stats.actions_attempted=raw.actions_attempted;stats.max_depth_reached=raw.max_depth_reached;stats.max_depth_expanded=raw.max_depth_expanded;
    stats.elapsed_seconds=since(started);stats.kernel_seconds=algebra.seconds;stats.checker_seconds=checking.seconds;
    stats.native_call_overrun_seconds=std::max(0.,stats.elapsed_seconds-b.seconds);
    if(raw.status!="complete")stats.budget_limit=raw.status=="time"?"wall_time":raw.actions_attempted>=b.max_actions?"max_actions":"max_states";
    stats.pruning=!raw.search_complete;out.stats=stats;
    for(const auto& step:raw.trace){const auto& a=step.action;out.trace.push_back({NativeAction{a.source,a.target,a.op,a.indices,a.var,a.inner_op,a.coefficient_op},step.result});}
    out.improvements.push_back({0,out.cost_before,KernelBridge::digest(initial)});
    if(out.cost_after<out.cost_before)out.improvements.push_back({since(started),out.cost_after,KernelBridge::digest(out.value)});
    return out;
}

NativeResult Session::search(const Expression& initial, const Limits& b, const std::string& measure, const std::string& strategy, const std::string& form) {
    std::lock_guard lock(mutex_);
    validate_budget(b);
    const bool attempt_capped=attempt_seconds_>0 || attempt_fraction_>0;
    const bool retry_enabled=retry_seconds_>0 || retry_fraction_>0;
    if(attempt_capped && strategy!="b2" && strategy!="neural")throw std::invalid_argument("attempt limits require B2 or neural search");
    if(retry_enabled && (!attempt_capped || search_profile_!="audit-lazy" || (strategy!="b2" && strategy!="neural")))
        throw std::invalid_argument("attempt retries require capped audit-lazy B2 or neural search");
    if(handoff_enabled_ && handoff_on_timeout_ && !attempt_capped)throw std::invalid_argument("on-timeout handoff requires attempt limits");
    if(handoff_enabled_ && (strategy!="neural" || search_profile_!="audit-lazy" || b.catalogue!="v3" || !form.empty()
        || measure!="leaf_count" || scheduler_ || !pending_oracle_.empty()))
        throw std::invalid_argument("handoff requires audit-lazy v3 neural LeafCount search without a hard form, scheduler or oracle");
    if(proposal_schedule_!="legacy" && (search_profile_!="audit-lazy" || (strategy!="b2" && strategy!="neural")))
        throw std::invalid_argument("staged proposals require audit-lazy B2 or neural search");
    if (strategy=="neural" && controller_ && (b.catalogue=="v3")!=(controller_->dimension==413)) throw std::invalid_argument("controller catalogue mismatch");
    if (strategy=="b3") return mcts(initial,b,measure,form);
    if (strategy!="b0" && strategy!="b1" && strategy!="b2" && strategy!="b4" && strategy!="neural") throw std::invalid_argument("unsupported native strategy");
    if(strategy=="neural" && !controller_)throw std::invalid_argument("neural search requires installed controller");
    if(strategy=="neural" && scheduler_ && (search_profile_!="audit-lazy" || measure!="leaf_count" || !form.empty()))
        throw std::invalid_argument("scheduler requires audit-lazy leaf_count without a hard form");
    auto started=Time::now();
    // Model installation must not halve B2's snapshot allowance before takeover.
    handoff_waiting_=handoff_enabled_;
    struct RestoreHandoffWaiting { bool& waiting; bool enabled; ~RestoreHandoffWaiting(){waiting=enabled;} } restore_waiting{handoff_waiting_,handoff_enabled_};
    AlgebraProfile algebra;
    CheckProfile checks;
    NativeResult out; out.value=initial;out.decision_tracing=trace_events_>0;
    const auto denominator_calls_before=denominator_calls_,denominator_hits_before=denominator_hits_;
    if(handoff_enabled_)out.stats.handoff_status="waiting";
    bool neural_active=!handoff_enabled_;
    bool handoff_attempted=false;
    bool attempt_stalled=false;
    auto last_progress=started;
    long last_progress_actions=0;
    size_t event_sequence=0;
    auto event=[&](const std::string& kind,const std::string& source,const std::string& action,
                   const std::string& operation,const std::string& outcome,long depth,long priority,
                   long queue_size,double duration=0.,long value_cost=0,const std::string& child="",
                   const Expression& expression=Expression(),const NativeAction* arguments=nullptr,
                   const CandidateContext* context=nullptr) {
        if(!trace_events_)return;
        const size_t sequence=event_sequence++;
        if(out.decision_events.size()>=trace_events_){++out.decision_omitted;return;}
        DecisionEvent e;e.sequence=sequence;e.kind=kind;e.source=source;e.action=action;
        e.operation=operation;e.outcome=outcome;e.depth=depth;e.priority=priority;e.queue_size=queue_size;
        e.elapsed=since(started);e.remaining=std::max(0.,b.seconds-e.elapsed);e.duration=duration;e.cost=value_cost;e.child=child;
        if(trace_states_ && expression)e.state_cbor=KernelBridge::cbor(expression);
        if(arguments){e.target=KernelBridge::digest(arguments->target);e.subset=arguments->subset;
            e.variable=arguments->variable?KernelBridge::digest(arguments->variable):"";
            e.inner_op=arguments->inner_op;e.coeff_op=arguments->coeff_op;}
        if(context){e.context=*context;e.has_context=true;}
        size_t bytes=sizeof(DecisionEvent)+e.kind.size()+e.source.size()+e.action.size()+e.operation.size()
            +e.outcome.size()+e.child.size()+e.state_cbor.size()+e.target.size()+e.variable.size()
            +e.inner_op.size()+e.coeff_op.size()+e.subset.size()*sizeof(int);
        if(context){bytes+=e.context.parent.size()+e.context.stage.size()+e.context.identity_root.size()+e.context.profile.size()+e.context.catalogue.size();
            for(const auto& digest:e.context.recent)bytes+=sizeof(std::string)+digest.size();}
        if(bytes>trace_bytes_-out.decision_bytes){++out.decision_omitted;return;}
        out.decision_bytes+=bytes;out.decision_events.push_back(std::move(e));
    };
    auto origin=snapshot(initial,b);
    out.cost_before=out.cost_after=cost(origin->stats,measure);
    out.improvements.push_back({0,out.cost_before,origin->digest});
    out.stop_reason=strategy=="b0" ? "baseline_complete" : "frontier_exhausted";
    const bool audited=search_profile_!="legacy" && (strategy=="b2" || strategy=="neural");
    const bool lazy=audited && search_profile_=="audit-lazy";
    const bool staged=lazy && proposal_schedule_!="legacy";
    const bool typed=staged && proposal_schedule_=="typed";
    const bool protected_queue=lazy && strategy=="neural" && baseline_reserve_every_;
    if(strategy=="neural" && baseline_reserve_every_ && !lazy)
        throw std::invalid_argument("baseline reserve requires audit-lazy search");
    struct State { Expression expr; long depth,parent; NativeAction action; std::vector<Expression> recent; };
    std::vector<State> states{{initial,0,-1,{},{}}};
    std::map<std::string,size_t> ids{{origin->digest,0}};
    using Item=std::tuple<long,std::string,size_t,long>;
    std::priority_queue<Item,std::vector<Item>,std::greater<Item>> frontier;
    std::set<Item> lazy_frontier, baseline_frontier;
    struct Pending {NativeAction action;Item item, baseline_item;};
    std::map<long,Pending> pending;
    struct Retry {NativeAction action;long ready_after;};
    std::map<Item,Retry> retries;
    std::set<std::string> retry_seen; // at most max_actions identities, local to this request
    long last_retry_action=0;
    // Continuations become eligible after one actual operation, not after
    // scoring/proposing a prefix. Empty/identity-cached prefixes cannot stall.
    std::deque<std::pair<long,Item>> deferred;
    long unfinished_catalogues=0;
    long serial=0;
    auto enqueue=[&](Item item){if(lazy){lazy_frontier.insert(item);if(protected_queue)baseline_frontier.insert(item);}else frontier.push(std::move(item));};
    auto nonempty=[&](){return lazy?(!lazy_frontier.empty() || !deferred.empty() || !retries.empty()):!frontier.empty();};
    enqueue({out.cost_before,origin->digest,0,-1});
    ExpressionMap<long> visited; visited[initial]=0;
    size_t best=0;
    long goal_best=-1;
    out.initial_goal_satisfied=form.empty();
    long goal_cost=out.cost_before;
    auto deadline=[&] { if (since(started)>=b.seconds) throw std::runtime_error("wall_time"); };
    ExpressionMap<bool> goal_checks;
    auto form_check=[&](const Expression& e) {
        if (form.empty()) return true;
        auto found=goal_checks.find(e);
        if (found!=goal_checks.end()) return found->second;
        ScopedDeadline scope(std::max(1e-9,b.seconds-since(started)));
        bool satisfied=KernelBridge::form_satisfied(e,form);
        goal_checks[e]=satisfied; // exceptions never become negative cache entries
        return satisfied;
    };
    auto account=[&](Time::time_point t) {
        out.stats.apply_call_seconds+=since(t);
        out.stats.native_call_overrun_seconds=std::max(out.stats.native_call_overrun_seconds,std::max(0.,since(started)-b.seconds));
    };
    auto emit_incumbent=[&](size_t index,long value_cost){
        if(!incumbent_sink_ || !form.empty())return;
        NativeResult event=out;event.value=event.best_checked=states[index].expr;event.cost_after=value_cost;
        event.stats.elapsed_seconds=since(started);event.stats.kernel_seconds=algebra.seconds;event.stats.checker_seconds=checks.seconds;
        event.goal_satisfied=true;event.complete=false;event.trace.clear();event.stop_reason="checked_incumbent";
        for(size_t i=index;states[i].parent>=0;i=states[i].parent)event.trace.push_back({states[i].action,states[i].expr});
        std::reverse(event.trace.begin(),event.trace.end());incumbent_sink_(event);
    };
    double next_controller_seconds=.00025;
    auto oracle_index=[&](const NativeAction& a)->long {
        for(size_t i=0;i<pending_oracle_.size();++i){const auto& o=pending_oracle_[i];
            if(a.source==o.source && a.target==o.target && a.operation==o.operation && a.subset==o.subset
                && a.variable==o.variable && a.inner_op==o.inner_op && a.coeff_op==o.coeff_op)return long(i);}
        return -1;
    };
    auto priority_value=[&](double ratio){return long(std::nearbyint(std::clamp(ratio,-1000.,1e12)*1000000.));};
    auto deterministic_pending=[&] {
        for(auto& [token,p]:pending){lazy_frontier.erase(p.item);p.item=p.baseline_item;lazy_frontier.insert(p.item);}
        neural_active=false;handoff_waiting_=true;out.stats.handoff_status="fallback";
    };
    auto activate_handoff=[&] {
        handoff_attempted=true;neural_active=true;handoff_waiting_=false;out.stats.handoff_status="active";
        out.stats.handoff_actions=out.stats.actions_attempted;out.stats.handoff_seconds=since(started);
        out.stats.handoff_reason=handoff_on_timeout_ && attempt_stalled?"attempt_timeout":"plateau";
        event("handoff",origin->digest,"","",out.stats.handoff_reason,0,0,long(pending.size()),0.,out.cost_after);
        auto tick=Time::now();AccumulateTime timing{out.stats.network_seconds};
        try {
            ScopedDeadline scope(std::max(1e-9,b.seconds-since(started)));
            std::map<size_t,std::vector<long>> groups;
            size_t count=0;
            for(const auto& item:lazy_frontier){auto token=std::get<3>(item);if(token<0)continue;
                if(count++>=handoff_reprice_)break;groups[std::get<2>(item)].push_back(token);}
            std::vector<std::pair<long,Item>> updates;
            for(const auto& [index,tokens]:groups) {
                deadline();const auto& current=states[index];auto state=snapshot(current.expr,b);
                std::vector<NativeAction> actions;for(long token:tokens)actions.push_back(pending.at(token).action);
                ++out.stats.controller_calls;
                auto features=controller_features(current.expr,actions,b,measure,form,controller_features_.get(),&state->nodes);
                std::vector<std::array<float,3>> predictions;float maximum=0;
                for(const auto& f:features){deadline();auto p=controller_->predict(f);
                    for(float v:p)if(!std::isfinite(v))throw std::runtime_error("non-finite handoff prediction");
                    maximum=std::max(maximum,p[0]);predictions.push_back(p);++out.stats.handoff_scored;}
                if(maximum<=0){++out.stats.controller_abstentions;continue;}
                const double ratio=double(cost(state->stats,measure))/std::max(1L,out.cost_before);
                const double remaining=std::max(1e-6,b.seconds-since(started));
                for(size_t i=0;i<tokens.size();++i){auto queued=pending.at(tokens[i]).item;
                    const auto& p=predictions[i];std::get<0>(queued)=priority_value(ratio*(1-std::clamp(double(p[0]),0.,1.))
                        +.01*(current.depth+1)+.1*std::exp2(std::clamp(double(p[1]),-30.,30.))/remaining);
                    updates.push_back({tokens[i],std::move(queued)});}
            }
            deadline();
            for(const auto& [token,item]:updates){auto& p=pending.at(token);lazy_frontier.erase(p.item);
                if(p.item!=item)++out.stats.handoff_repriced;p.item=item;lazy_frontier.insert(p.item);}
            event("guidance",origin->digest,"","","handoff_scored",0,0,long(pending.size()),since(tick),out.stats.handoff_scored);
        } catch(const TimeBudgetExceeded&){throw;}
          catch(const std::length_error& error){out.stats.controller_fallback=error.what();deterministic_pending();
              event("handoff_fallback",origin->digest,"","",error.what(),0,0,long(pending.size()),since(tick));}
          catch(const std::runtime_error& error){out.stats.controller_fallback=error.what();deterministic_pending();
              event("handoff_fallback",origin->digest,"","",error.what(),0,0,long(pending.size()),since(tick));}
    };
    try {
        goal_best=form_check(initial)?0:-1;
        out.initial_goal_satisfied=goal_best>=0;
        while (strategy!="b0" && nonempty()) {
            deadline();
            if(handoff_enabled_ && neural_active && !out.stats.controller_fallback.empty())deterministic_pending();
            if(handoff_enabled_ && !handoff_attempted && out.stats.actions_attempted<b.max_actions
                && ((handoff_on_timeout_ && attempt_stalled) ||
                    (out.stats.actions_attempted-last_progress_actions>=long(handoff_stall_actions_) && since(last_progress)>=handoff_stall_seconds_))
                && b.seconds-since(started)>=handoff_min_remaining_)
                activate_handoff();
            if(staged && out.stats.actions_attempted>=b.max_actions)throw std::runtime_error("max_actions");
            if(staged)while(!deferred.empty() && (deferred.front().first<=out.stats.actions_attempted || lazy_frontier.empty())) {
                enqueue(deferred.front().second);deferred.pop_front();
            }
            Item item;
            bool reserved_action=false;
            bool retry_action=false;
            NativeAction retry_selected;
            if(retry_enabled && !retries.empty()) {
                const bool empty=lazy_frontier.empty();
                for(auto i=retries.begin();i!=retries.end();++i) {
                    if(!empty && (out.stats.actions_attempted<i->second.ready_after || out.stats.actions_attempted-last_retry_action<long(retry_every_)))continue;
                    item=i->first;retry_selected=i->second.action;retries.erase(i);retry_action=true;break;
                }
            }
            if(retry_action) { /* Deferred tickets use their own bounded queue. */ }
            else if(lazy){
                const bool reserve_due=protected_queue && neural_active && (out.stats.actions_attempted+1)%baseline_reserve_every_==0;
                if(reserve_due){
                    auto first=baseline_frontier.begin();auto base=*first;baseline_frontier.erase(first);
                    auto token=std::get<3>(base);
                    item=token>=0?pending.at(token).item:base;
                    lazy_frontier.erase(item);reserved_action=token>=0;
                } else {
                    auto first=lazy_frontier.begin();item=*first;lazy_frontier.erase(first);
                    if(protected_queue){auto token=std::get<3>(item);baseline_frontier.erase(token>=0?pending.at(token).baseline_item:item);}
                }
            }
            else {item=frontier.top();frontier.pop();}
            auto [priority,id,index,token]=item;
            std::vector<NativeAction> actions;
            if(retry_action)actions.push_back(retry_selected);
            else if(token>=0){auto found=pending.find(token);if(found==pending.end())continue;actions.push_back(found->second.action);pending.erase(found);}
            if (ids.at(snapshot(states[index].expr,b)->digest)!=index) continue;
            auto current=states[index];
            if (current.depth>=b.max_depth) { if (strategy!="b4") out.stats.pruning=true; continue; }
            auto state=snapshot(current.expr,b);
            event(token==-2?"proposal_resume":token<0?"expand":"select",state->digest,token>=0?id:"","",retry_action?"retry":reserved_action?"baseline_reserve":"queue",
                  current.depth,priority,long(pending.size()),0.,cost(state->stats,measure),"",token<0?current.expr:Expression());
            std::map<std::string,long> learned_priorities;
            if(token<0){
            if (token!=-2 && out.stats.states_expanded>=b.max_states) throw std::runtime_error("max_states");
            if(staged && token==-1 && b.catalogue!="v1")++unfinished_catalogues;
            auto proposal_started=Time::now();
            const std::string proposal_stage=typed?(token==-2?"deferred":"cheap"):staged?(token==-2?"remainder":"primitives"):"all";
            auto [proposed,complete]=[&] {
                ScopedDeadline scope(std::max(1e-9,b.seconds-since(started)));
                return enumerate(current.expr,b,strategy=="b1",current.recent,
                    proposal_stage);
            }();
            actions=std::move(proposed);
            out.stats.enumeration_complete &= complete;
            if(staged && token==-2)--unfinished_catalogues;
            CandidateContext context;
            if(trace_events_){
                for(const auto& node:current.recent)context.recent.push_back(KernelBridge::digest(node));
                context.parent=current.parent<0?"":snapshot(states[current.parent].expr,b)->digest;
                context.identity_root=origin->digest;context.stage=proposal_stage;
                context.profile=search_profile_;context.catalogue=b.catalogue;
                context.max_candidates=b.max_candidates;context.max_subsets=b.max_subsets;
                context.actions_remaining=std::max(0L,b.max_actions-out.stats.actions_attempted);
                context.states_remaining=std::max(0L,b.max_states-out.stats.states_expanded);
                context.depth_remaining=std::max(0L,b.max_depth-current.depth);
                context.complete=complete;context.root_only=strategy=="b1";
            }
            event("enumerate",state->digest,"","",staged && token==-1?(typed?"typed_prefix":"primitive_prefix"):complete?"complete":"truncated",current.depth,priority,long(pending.size()),since(proposal_started),long(actions.size()),"",{},nullptr,trace_events_?&context:nullptr);
            std::vector<std::string> action_keys;
            if(lazy){
                actions.erase(std::remove_if(actions.begin(),actions.end(),[&](const auto& action){if(!cached_noop(action,b))return false;++out.stats.cached_noops_skipped;return true;}),actions.end());
                ActionIdentityContext context(initial,current.expr,b);action_keys.reserve(actions.size());
                for(const auto& action:actions){deadline();action_keys.push_back(context.id(action));}
            }
            const double predicted_features=.000004*state->nodes.size()+.000002*actions.size();
            const double predicted_call=b.catalogue=="v3" && out.stats.controller_calls?next_controller_seconds:std::max(next_controller_seconds,predicted_features);
            const double remaining_for_guide=b.seconds-since(started);
            const bool guide_allowed=b.catalogue=="v3"
                ? remaining_for_guide>5*predicted_call && ((out.stats.controller_calls==0 && current.depth==0 && predicted_call<=.2*remaining_for_guide)
                    || out.stats.network_seconds+predicted_call<=.2*since(started))
                : algebra.seconds>=.002 && out.stats.network_seconds+predicted_call<=.05*algebra.seconds && remaining_for_guide>20*predicted_call;
            const bool handoff_first_guide=handoff_enabled_ && neural_active && out.stats.controller_calls==0 && remaining_for_guide>5*predicted_call;
            if(strategy=="neural" && neural_active && out.stats.controller_fallback.empty() && actions.size()>1 && (!controller_amortized_ || guide_allowed || handoff_first_guide)) {
                auto controller_started=Time::now();
                ++out.stats.controller_calls;
                AccumulateTime timing{out.stats.network_seconds};
                try {
                    auto features=controller_features(current.expr,actions,b,measure,form,controller_features_.get(),&state->nodes);
                    std::vector<double> scores;std::vector<std::array<float,3>> predictions;std::vector<std::array<float,2>> joint_predictions;
                    const long horizon=std::min(8L,b.max_depth-current.depth);
                    double maximum=0;double remaining=std::max(1e-6,b.seconds-since(started));
                    for(const auto& feature:features){auto p=controller_->predict(feature);predictions.push_back(p);maximum=std::max(maximum,double(p[0]));
                        // The legacy sidecar control performs the same inference,
                        // then ignores the pair. Both arms retain policy abstention.
                        if(scheduler_)joint_predictions.push_back(scheduler_->predict(feature,horizon));
                        double seconds=std::exp2(std::clamp(double(p[1]),-30.,30.));
                        scores.push_back(std::nearbyint((p[0]-(b.catalogue=="v3"?.1:.01)*seconds/remaining)/.001));}
                    // Abstain when no predicted improvement. B2 frontier/primitive catalogue stay identical.
                    if(maximum>0){std::vector<size_t> order(actions.size());for(size_t i=0;i<order.size();++i)order[i]=i;
                        std::unique_ptr<ActionIdentityContext> identity_context;std::map<size_t,std::string> identities;auto id=[&](size_t i)->const std::string& {if(lazy)return action_keys[i];auto found=identities.find(i);if(found==identities.end()){if(!identity_context)identity_context=std::make_unique<ActionIdentityContext>(initial,current.expr,b);found=identities.emplace(i,identity_context->id(actions[i])).first;}return found->second;};
                        std::stable_sort(order.begin(),order.end(),[&](size_t i,size_t j){return scores[i]!=scores[j]?scores[i]>scores[j]:id(i)<id(j);});
                        auto old=actions;auto old_keys=action_keys;for(size_t i=0;i<order.size();++i){actions[i]=old[order[i]];if(lazy)action_keys[i]=old_keys[order[i]];}
                        if(lazy){
                            for(size_t i=0;i<actions.size();++i){const auto& p=predictions[order[i]];
                                double time_penalty=(b.catalogue=="v3"?.1:0.)*std::exp2(std::clamp(double(p[1]),-30.,30.))/remaining;
                                double ratio=double(cost(state->stats,measure))/std::max(1L,out.cost_before);
                                double score=ratio*(1-std::clamp(double(p[0]),0.,1.))+.01*(current.depth+1)+time_penalty;
                                if(scheduler_ && scheduler_mode_=="decomposed")score=scheduler_score(ratio,current.depth,joint_predictions[order[i]],horizon,p[1],remaining);
                                learned_priorities[action_keys[i]]=priority_value(score);}}

                    }
                    else ++out.stats.controller_abstentions;
                } catch(const std::length_error& error){out.stats.controller_fallback=error.what();}
                  catch(const std::runtime_error& error){out.stats.controller_fallback=error.what();}
                next_controller_seconds=std::max(.00005,since(controller_started));
                event("guidance",state->digest,"","",out.stats.controller_fallback.empty()?"scored":"fallback",
                      current.depth,priority,long(pending.size()),since(controller_started),long(actions.size()));
            }
            else if(strategy=="neural")++out.stats.controller_skips;
            if(token!=-2)++out.stats.states_expanded;
            out.stats.max_depth_expanded=std::max(out.stats.max_depth_expanded,current.depth);
            if(lazy){
                if(staged && token==-1 && b.catalogue!="v1") {
                    deferred.push_back({out.stats.actions_attempted+1,Item{-2000000000L,state->digest,index,-2}});
                }
                for(size_t position=0;position<actions.size();++position){
                    const auto& action=actions[position];deadline();
                    const std::string& key=action_keys[position];
                    long base_value=priority_value(double(cost(state->stats,measure))/std::max(1L,out.cost_before)+.01*(current.depth+1));
                    long value=base_value;
                    auto learned=learned_priorities.find(key);if(learned!=learned_priorities.end())value=learned->second;
                    long hint=oracle_index(action);if(hint>=0){value=-1000000000L+hint;++out.stats.oracle_hits;}
                    Item queued{value,key,index,serial++};
                    event("proposal",state->digest,key,action.operation,"candidate",current.depth,value,long(pending.size()),0.,0,"",{},&action);
                    if(pending.size()>=max_pending_){
                        auto worst=lazy_frontier.end();
                        while(worst!=lazy_frontier.begin()){--worst;if(std::get<3>(*worst)>=0)break;}
                        if(worst==lazy_frontier.end() || std::get<3>(*worst)<0 || ! (queued<*worst)){
                            ++out.stats.pending_discarded;out.stats.pruning=true;
                            event("discard",state->digest,key,action.operation,"queue_bound",current.depth,value,long(pending.size()));continue;}
                        if(trace_events_){auto discarded=pending.at(std::get<3>(*worst));
                            event("evict",snapshot(discarded.action.source,b)->digest,std::get<1>(*worst),discarded.action.operation,
                                  "queue_bound",states[std::get<2>(*worst)].depth,std::get<0>(*worst),long(pending.size()));}
                        if(protected_queue)baseline_frontier.erase(pending.at(std::get<3>(*worst)).baseline_item);
                        pending.erase(std::get<3>(*worst));lazy_frontier.erase(worst);
                        ++out.stats.pending_discarded;out.stats.pruning=true;
                    }
                    Item base_queued=(protected_queue || handoff_enabled_)?Item{base_value,key,index,std::get<3>(queued)}:Item{};
                    pending.emplace(std::get<3>(queued),Pending{action,queued,base_queued});lazy_frontier.insert(queued);
                    if(protected_queue)baseline_frontier.insert(base_queued);
                    ++out.stats.pending_queued;out.stats.pending_peak=std::max(out.stats.pending_peak,long(pending.size()));
                }
                continue;
            }
            }
            for (const auto& action:actions) {
                deadline();
                if(audited && cached_noop(action,b)){++out.stats.cached_noops_skipped;
                    if(trace_events_)event("cached_skip",state->digest,controller_action_id(action,initial,b),action.operation,"identity",current.depth,priority,long(pending.size()));continue;}
                if(audited && out.stats.distinct_children>=long(max_children_))throw std::runtime_error("max_children");
                if (out.stats.actions_attempted>=b.max_actions) throw std::runtime_error("max_actions");
                ++out.stats.actions_attempted;
                if(retry_action){++out.stats.attempt_retries;last_retry_action=out.stats.actions_attempted;}
                if(reserved_action)++out.stats.baseline_reserved_actions;
                const std::string action_key=trace_events_?(lazy?id:controller_action_id(action,initial,b)):"";
                event("attempt",state->digest,action_key,action.operation,retry_action?"retry_started":"started",current.depth,priority,long(pending.size()),0.,0,"",Expression(),&action);
                Expression child; PendingOperation operation; auto op_start=Time::now();
                double allowance=b.seconds-since(started);
                if(attempt_seconds_>0)allowance=std::min(allowance,attempt_seconds_);
                if(attempt_fraction_>0)allowance=std::min(allowance,attempt_fraction_*(b.seconds-since(started)));
                if(retry_action) {
                    double retry_allowance=b.seconds-since(started);
                    if(retry_seconds_>0)retry_allowance=std::min(retry_allowance,retry_seconds_);
                    if(retry_fraction_>0)retry_allowance=std::min(retry_allowance,retry_fraction_*(b.seconds-since(started)));
                    allowance=std::min(b.seconds-since(started),std::max(allowance,retry_allowance));
                }
                auto attempt_remaining=[&]{return std::max(1e-9,std::min(b.seconds-since(started),allowance-since(op_start)));};
                auto observe_attempt=[&]{if(attempt_capped)out.stats.attempt_overrun_seconds=std::max(out.stats.attempt_overrun_seconds,std::max(0.,since(op_start)-allowance));};
                auto timed_out=[&](const std::string& stage){observe_attempt();++out.stats.attempt_timeouts;out.stats.pruning=true;attempt_stalled=true;
                    if(stage=="exact_check")++out.stats.check_timeouts;else ++out.stats.prepare_timeouts;
                    event(stage,state->digest,action_key,action.operation,"attempt_time",current.depth,priority,long(pending.size()),since(op_start));
                    if(!retry_enabled || retry_action || !retry_seen.insert(id).second)return;
                    Item ticket{priority,id,index,serial++};
                    if(retries.size()>=retry_pending_) {
                        auto worst=std::prev(retries.end());
                        ++out.stats.retry_discarded;
                        if(!(ticket<worst->first)){event("retry_discard",state->digest,id,action.operation,"queue_bound",current.depth,priority,long(retries.size()));return;}
                        retries.erase(worst);
                    }
                    // Deferred actions never enter either ordinary frontier. Handles
                    // and immutable source index survive cache eviction; preparation
                    // reuses the bounded successful-operation cache when available.
                    retries.emplace(ticket,Retry{action,out.stats.actions_attempted+long(retry_every_)});
                    ++out.stats.retry_deferred;out.stats.retry_pending_peak=std::max(out.stats.retry_pending_peak,long(retries.size()));
                    event("retry_defer",state->digest,id,action.operation,"attempt_time",current.depth,priority,long(retries.size()));};
                try { ScopedDeadline scope(attempt_remaining());
                      operation=prepare_operation(current.expr,action,b);
                      child=KernelBridge::replace_all(current.expr,action.target,operation.value);
                      if(b.catalogue=="v3" && !KernelBridge::domain_implied(action.target,operation.value,initial))throw std::length_error("unproved_denominator_condition"); }
                catch (const Error& error) { ++out.stats.operation_failures; out.stats.pruning=true; account(op_start);
                    if(attempt_capped && error.code()=="E_BUDGET_TIME" && since(op_start)>=allowance && since(started)<b.seconds){timed_out("result");continue;}
                    observe_attempt();
                    event("result",state->digest,action_key,action.operation,error.code(),current.depth,priority,long(pending.size()),since(op_start));continue; }
                catch (const std::length_error& error) { out.stats.pruning=true; account(op_start);
                    observe_attempt();
                    event("result",state->digest,action_key,action.operation,error.what(),current.depth,priority,long(pending.size()),since(op_start));continue; }
                account(op_start);
                observe_attempt();
                deadline();
                if(attempt_capped && since(op_start)>=allowance){timed_out("result");continue;}
                if(child==current.expr)++out.stats.identity_results;
                auto previous=visited.find(child);
                const bool new_child=previous==visited.end();
                if (previous!=visited.end() && previous->second<=current.depth+1) { ++out.stats.duplicate_states;
                    event("result",state->digest,action_key,action.operation,child==current.expr?"identity":"duplicate",current.depth,priority,long(pending.size()),since(op_start));continue; }
                std::shared_ptr<Snapshot> next;
                try { next=snapshot(child,b); }
                catch (const std::length_error& error) { out.stats.pruning=true;
                    observe_attempt();
                    event("result",state->digest,action_key,action.operation,error.what(),current.depth,priority,long(pending.size()),since(op_start));continue; }
                if (next->stats.unique_nodes>origin->stats.unique_nodes*b.growth_factor) { out.stats.pruning=true;
                    observe_attempt();
                    event("result",state->digest,action_key,action.operation,"growth_limit",current.depth,priority,long(pending.size()),since(op_start));continue; }
                auto check_started=Time::now();
                if(attempt_capped && since(op_start)>=allowance){timed_out("exact_check");continue;}
                try {
                    AccumulateTime call_timing{out.stats.apply_call_seconds};
                    ScopedDeadline scope(attempt_remaining());
                    certify(action,operation);
                }
                catch(const TimeBudgetExceeded&){observe_attempt();if(attempt_capped && since(started)<b.seconds){timed_out("exact_check");continue;}throw;}
                catch(const std::length_error& error){out.stats.pruning=true;
                    observe_attempt();
                    event("exact_check",state->digest,action_key,action.operation,error.what(),current.depth,priority,long(pending.size()),since(check_started));continue;}
                observe_attempt();event("exact_check",state->digest,action_key,action.operation,"passed",current.depth,priority,long(pending.size()),since(check_started));
                ++out.stats.states_checked;
                deadline();
                visited[child]=current.depth+1;
                if(new_child)++out.stats.distinct_children;
                out.stats.max_depth_reached=std::max(out.stats.max_depth_reached,current.depth+1);
                size_t new_index=states.size();
                std::vector<Expression> recent;
                if(audited){ExpressionSet old(state->nodes.begin(),state->nodes.end());for(const auto& node:next->nodes)if(!old.count(node))recent.push_back(node);}
                states.push_back({child,current.depth+1,(long)index,action,std::move(recent)});
                if(retry_action)++out.stats.retry_successes;
                ids[next->digest]=new_index;
                long c=cost(next->stats,measure);
                event("result",state->digest,action_key,action.operation,"checked_child",current.depth,priority,long(pending.size()),since(op_start),c,next->digest);
                if (c<out.cost_after) { out.value=child; out.cost_after=c; best=new_index; out.improvements.push_back({since(started),c,next->digest});
                    if(retry_action)++out.stats.retry_improvements;
                    event("incumbent",state->digest,action_key,action.operation,"exact_only",current.depth+1,priority,long(pending.size()),0.,c,next->digest);emit_incumbent(new_index,c);
                    last_progress=Time::now();last_progress_actions=out.stats.actions_attempted;attempt_stalled=false; }
                if (form_check(child) && (goal_best<0 || c<goal_cost)) { goal_best=new_index; goal_cost=c; }
                if (strategy=="b2" || strategy=="b4" || strategy=="neural") enqueue({lazy?-2000000000L:strategy=="b4"?current.depth+1:c,next->digest,new_index,-1});
            }
            if (strategy=="b1") { out.stop_reason="baseline_complete"; break; }
        }
    } catch (const std::logic_error&) { throw; }
      catch (const TimeBudgetExceeded&) { out.stop_reason="budget_exhausted"; out.stats.budget_limit="wall_time"; }
      catch (const std::runtime_error& error) { out.stop_reason="budget_exhausted"; out.stats.budget_limit=error.what(); }
    event("stop",origin->digest,"","",out.stats.budget_limit.empty()?out.stop_reason:out.stats.budget_limit,0,0,long(pending.size()));
    if(unfinished_catalogues)out.stats.enumeration_complete=false;
    out.best_checked=out.value;
    out.goal_satisfied=goal_best>=0;
    if (goal_best>=0) { best=goal_best; out.value=states[best].expr; out.cost_after=goal_cost; }
    for (size_t i=best;states[i].parent>=0;i=states[i].parent)
        out.trace.push_back({states[i].action,states[i].expr});
    std::reverse(out.trace.begin(),out.trace.end());
    out.stats.elapsed_seconds=since(started);
    out.stats.denominator_calls=denominator_calls_-denominator_calls_before;
    out.stats.denominator_cache_hits=denominator_hits_-denominator_hits_before;
    out.stats.kernel_seconds=algebra.seconds;
    out.stats.checker_seconds=checks.seconds;
    out.stats.native_call_overrun_seconds=std::max(out.stats.native_call_overrun_seconds,std::max(0.,out.stats.elapsed_seconds-b.seconds));
    out.complete=(strategy=="b2" || strategy=="b4") && out.stop_reason=="frontier_exhausted" && out.stats.enumeration_complete && !out.stats.pruning;
    return out;
}

NativeResult Session::mcts(const Expression& initial,const Limits& b,const std::string& measure,const std::string& form) {
    std::lock_guard lock(mutex_);
    validate_budget(b);
    auto started=Time::now();
    AlgebraProfile algebra;
    CheckProfile checks;
    auto origin=snapshot(initial,b);
    NativeResult out; out.value=initial; out.cost_before=out.cost_after=cost(origin->stats,measure); out.stop_reason="frontier_exhausted";
    out.improvements.push_back({0,out.cost_before,origin->digest});
    struct Tree {
        Expression value; long depth=0,parent=-1,cost=0,visits=0; double total=0;
        NativeAction action; std::vector<NativeAction> actions; std::vector<size_t> children;
        size_t cursor=0; bool expanded=false,closed=false;
    };
    Tree root; root.value=initial; root.cost=out.cost_before;
    std::vector<Tree> tree{root};
    ExpressionSet seen{initial};
    size_t best=0; long best_goal=-1;
    out.initial_goal_satisfied=form.empty();
    auto deadline=[&] { if (since(started)>=b.seconds) throw std::runtime_error("wall_time"); };
    ExpressionMap<bool> goal_checks;
    auto form_check=[&](const Expression& e) {
        if (form.empty()) return true;
        auto found=goal_checks.find(e);
        if (found!=goal_checks.end()) return found->second;
        ScopedDeadline scope(std::max(1e-9,b.seconds-since(started)));
        bool satisfied=KernelBridge::form_satisfied(e,form);
        goal_checks[e]=satisfied;
        return satisfied;
    };
    auto account=[&](Time::time_point t) {
        out.stats.apply_call_seconds+=since(t);
        out.stats.native_call_overrun_seconds=std::max(out.stats.native_call_overrun_seconds,std::max(0.,since(started)-b.seconds));
    };
    try {
        best_goal=form_check(initial)?0:-1;
        out.initial_goal_satisfied=best_goal>=0;
        while (!tree[0].closed) {
            deadline(); size_t index=0; std::vector<size_t> path;
            while (true) {
                path.push_back(index);
                if (tree[index].depth>=b.max_depth) { tree[index].closed=true; out.stats.pruning=true; break; }
                if (!tree[index].expanded) {
                    if (out.stats.states_expanded>=b.max_states) throw std::runtime_error("max_states");
                    auto [actions,complete]=[&] {
                        ScopedDeadline scope(std::max(1e-9,b.seconds-since(started)));
                        return enumerate(tree[index].value,b);
                    }();
                    tree[index].actions=std::move(actions); tree[index].expanded=true;
                    out.stats.enumeration_complete &= complete; ++out.stats.states_expanded;
                    out.stats.max_depth_expanded=std::max(out.stats.max_depth_expanded,tree[index].depth);
                }
                std::vector<size_t> children;
                for (size_t i:tree[index].children) if (!tree[i].closed) children.push_back(i);
                size_t widen=std::max(1L,(long)std::sqrt(tree[index].visits+1));
                if (tree[index].cursor<tree[index].actions.size() && (children.empty() || tree[index].children.size()<widen)) {
                    if (out.stats.actions_attempted>=b.max_actions) throw std::runtime_error("max_actions");
                    auto action=tree[index].actions[tree[index].cursor++]; ++out.stats.actions_attempted;
                    Expression child; PendingOperation operation; auto t=Time::now();
                    try { ScopedDeadline scope(std::max(1e-9,b.seconds-since(started)));
                          operation=prepare_operation(tree[index].value,action,b);
                          child=KernelBridge::replace_all(tree[index].value,action.target,operation.value);
                          if(b.catalogue=="v3" && !KernelBridge::domain_implied(action.target,operation.value,initial))throw std::length_error("unproved_denominator_condition"); }
                    catch (const Error&) { account(t); ++out.stats.operation_failures; out.stats.pruning=true; break; }
                    catch (const std::length_error&) { account(t); out.stats.pruning=true; break; }
                    account(t);
                    deadline();
                    if (seen.count(child)) { ++out.stats.duplicate_states; break; }
                    std::shared_ptr<Snapshot> s;
                    try { s=snapshot(child,b); }
                    catch (const std::length_error&) { out.stats.pruning=true; break; }
                    if (s->stats.unique_nodes>origin->stats.unique_nodes*b.growth_factor) { out.stats.pruning=true; break; }
                    {
                        AccumulateTime call_timing{out.stats.apply_call_seconds};
                        ScopedDeadline scope(std::max(1e-9,b.seconds-since(started)));
                        certify(action,operation);
                    }
                    ++out.stats.states_checked;
                    Tree node; node.value=child; node.cost=cost(s->stats,measure); node.depth=tree[index].depth+1;
                    out.stats.max_depth_reached=std::max(out.stats.max_depth_reached,node.depth);
                    node.parent=index; node.action=action;
                    size_t next=tree.size(); tree[index].children.push_back(next); tree.push_back(std::move(node)); seen.insert(child);
                    if (tree[next].cost<tree[best].cost) { best=next; out.improvements.push_back({since(started),tree[next].cost,s->digest}); }
                    if (form_check(child) && (best_goal<0 || tree[next].cost<tree[best_goal].cost)) best_goal=next;
                    path.push_back(next); break;
                }
                if (children.empty()) { tree[index].closed=true; break; }
                double prior=1./std::max(size_t(1),tree[index].actions.size());
                size_t selected=children.front(); double highest=-1e300;
                for (size_t child:children) {
                    double value=tree[child].total/std::max(1L,tree[child].visits)
                        +1.5*prior*std::sqrt(tree[index].visits+1)/(1+tree[child].visits);
                    if (value>highest) { highest=value; selected=child; }
                }
                index=selected;
            }
            auto& leaf=tree[path.back()];
            double reward=std::clamp(1.-(double)leaf.cost/std::max(1L,out.cost_before),-1.,1.);
            if (!form_check(leaf.value)) reward=-1;
            for (size_t i:path) { ++tree[i].visits; tree[i].total+=reward; }
        }
    } catch (const std::logic_error&) { throw; }
      catch (const TimeBudgetExceeded&) { out.stop_reason="budget_exhausted"; out.stats.budget_limit="wall_time"; }
      catch (const std::runtime_error& e) { out.stop_reason="budget_exhausted"; out.stats.budget_limit=e.what(); }
    out.best_checked=tree[best].value; out.goal_satisfied=best_goal>=0;
    size_t selected=best_goal>=0?(size_t)best_goal:best;
    out.value=tree[selected].value; out.cost_after=tree[selected].cost;
    for (long i=selected;tree[i].parent>=0;i=tree[i].parent) out.trace.push_back({tree[i].action,tree[i].value});
    std::reverse(out.trace.begin(),out.trace.end());
    out.stats.elapsed_seconds=since(started); out.stats.kernel_seconds=algebra.seconds;
    out.stats.checker_seconds=checks.seconds;
    out.stats.native_call_overrun_seconds=std::max(out.stats.native_call_overrun_seconds,std::max(0.,out.stats.elapsed_seconds-b.seconds));
    return out;
}

NativeGraph Session::graph(const Expression& initial,const Limits& b,size_t max_nodes,const std::string& policy) {
    std::lock_guard lock(mutex_);
    validate_budget(b);
    if (max_nodes<1 || max_nodes>200 || b.max_actions<0 || b.max_states<0) throw std::invalid_argument("invalid graph budget");
    if (policy!="bfs" && policy!="best_first") throw std::invalid_argument("invalid graph policy");
    if (policy=="best_first") {
        // Expand one action at a time. A promising child can run before the
        // parent's remaining catalogue fills the entire node allowance.
        NativeGraph out; out.nodes.push_back(initial);
        auto origin=snapshot(initial,b); auto started=Time::now();
        struct Node { long depth=0; size_t cursor=0; bool expanded=false; std::vector<NativeAction> actions; };
        std::vector<Node> nodes(1);
        ExpressionMap<size_t> ids; ids[initial]=0;
        using Item=std::tuple<long,std::string,size_t,long>;
        std::priority_queue<Item,std::vector<Item>,std::greater<Item>> queue;
        queue.push({origin->stats.leaf_count,origin->digest,0,0});
        long attempts=0,expanded=0; bool all=true;
        try {
            while (!queue.empty()) {
                if (since(started)>=b.seconds) throw TimeBudgetExceeded("garden wall time");
                auto [priority,digest,index,depth]=queue.top(); queue.pop();
                if (depth!=nodes[index].depth || depth>=b.max_depth) continue;
                if (!nodes[index].expanded) {
                    if (expanded>=b.max_states) { all=false; out.stop_reason="max_states"; break; }
                    ScopedDeadline scope(std::max(1e-9,b.seconds-since(started)));
                    auto [actions,complete]=enumerate(out.nodes[index],b); all &= complete;
                    nodes[index].actions=std::move(actions); nodes[index].expanded=true; ++expanded;
                }
                if (nodes[index].cursor>=nodes[index].actions.size()) continue;
                if (attempts>=b.max_actions) { all=false; out.stop_reason="max_actions"; break; }
                auto action=nodes[index].actions[nodes[index].cursor++]; ++attempts;
                queue.push({priority,digest,index,depth});
                auto t=Time::now(); Expression next;
                try {
                    ScopedDeadline scope(std::max(1e-9,b.seconds-since(started)));
                    next=apply(out.nodes[index],action,b);
                } catch (const Error& e) { out.attempts.push_back({index,action,since(t),e.code()}); all=false; continue; }
                  catch (const std::length_error&) { out.attempts.push_back({index,action,since(t),"resource_limit"}); all=false; continue; }
                auto elapsed=since(t);
                if (since(started)>=b.seconds) {
                    out.attempts.push_back({index,action,elapsed,"wall_time_overrun"});
                    throw TimeBudgetExceeded("garden wall time");
                }
                auto state=snapshot(next,b);
                if (state->stats.unique_nodes>origin->stats.unique_nodes*b.growth_factor) {
                    out.attempts.push_back({index,action,elapsed,"growth_limit"}); all=false; continue;
                }
                auto found=ids.find(next); size_t target;
                if (found==ids.end()) {
                    if (out.nodes.size()>=max_nodes) {
                        out.attempts.push_back({index,action,elapsed,"state_limit"}); all=false; continue;
                    }
                    target=out.nodes.size(); ids[next]=target; out.nodes.push_back(next);
                    Node node; node.depth=depth+1; nodes.push_back(std::move(node));
                    queue.push({state->stats.leaf_count,state->digest,target,depth+1});
                } else {
                    target=found->second;
                    if (depth+1<nodes[target].depth) {
                        nodes[target].depth=depth+1; nodes[target].expanded=false; nodes[target].cursor=0;
                        queue.push({state->stats.leaf_count,state->digest,target,depth+1});
                    }
                }
                out.edges.push_back({index,target,action,elapsed,(long)state->stats.unique_nodes});
                out.attempts.push_back({index,action,elapsed,"exact",(long)state->stats.unique_nodes});
            }
        } catch (const TimeBudgetExceeded&) { out.timing_dependent=true; out.stop_reason="wall_time"; return out; }
        out.complete=all; return out;
    }
    NativeGraph out; out.nodes.push_back(initial); snapshot(initial,b);
    auto started=Time::now();
    ExpressionMap<size_t> ids; ids[initial]=0;
    std::vector<long> depths{0};
    long attempts=0; bool all=true;
    for (size_t index=0;index<out.nodes.size();++index) {
        if (since(started)>=b.seconds) { out.timing_dependent=true; out.stop_reason="wall_time"; return out; }
        if ((long)index>=b.max_states) { all=false; break; }
        if (depths[index]>=b.max_depth) continue;
        auto [actions,complete]=enumerate(out.nodes[index],b); all &= complete;
        for (const auto& action:actions) {
            if (since(started)>=b.seconds) { out.timing_dependent=true; out.stop_reason="wall_time"; return out; }
            if (attempts++>=b.max_actions) { out.complete=false; return out; }
            auto t=Time::now(); Expression next;
            try { ScopedDeadline scope(std::max(1e-9,b.seconds-since(started))); next=apply(out.nodes[index],action,b); }
            catch (const Error& e) { out.attempts.push_back({index,action,since(t),e.code()}); all=false; continue; }
            catch (const std::length_error&) { out.attempts.push_back({index,action,since(t),"resource_limit"}); all=false; continue; }
            auto seconds=since(t);
            if (since(started)>=b.seconds) {
                out.attempts.push_back({index,action,seconds,"wall_time_overrun"});
                out.timing_dependent=true; out.stop_reason="wall_time"; return out;
            }
            // apply checked the changed subtree exactly before rebuilding.
            auto s=snapshot(next,b);
            if (s->stats.unique_nodes>snapshot(initial,b)->stats.unique_nodes*b.growth_factor) {
                out.attempts.push_back({index,action,seconds,"growth_limit"}); all=false; continue;
            }
            auto found=ids.find(next);
            size_t target;
            if (found==ids.end()) {
                if (out.nodes.size()>=max_nodes) { out.attempts.push_back({index,action,seconds,"state_limit"}); out.complete=false; return out; }
                target=out.nodes.size(); ids[next]=target; out.nodes.push_back(next); depths.push_back(depths[index]+1);
            } else target=found->second;
            out.edges.push_back({index,target,action,seconds,(long)s->stats.unique_nodes});
            out.attempts.push_back({index,action,seconds,"exact",(long)s->stats.unique_nodes});
        }
    }
    out.complete=all; return out;
}
}
