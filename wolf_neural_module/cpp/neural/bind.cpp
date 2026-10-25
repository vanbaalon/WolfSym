#include "neural/bind.hpp"
#include "neural/runtime.hpp"
#include "neural/controller.hpp"
#include <algorithm>
#include <cmath>
#include <nanobind/stl/map.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>
#include <nanobind/stl/shared_ptr.h>
namespace nb=nanobind;
namespace wolfsymb::neural {
nb::dict action_dict(const NativeAction& a) {
    nb::dict d; d["source"]=a.source; d["target"]=a.target; d["operation"]=a.operation;
    d["subset"]=a.subset; d["variable"]=a.variable?nb::cast(a.variable):nb::none();
    d["inner_op"]=a.inner_op; d["coeff_op"]=a.coeff_op; return d;
}
nb::dict result_dict(NativeResult& result) {
          nb::dict out; out["value"]=result.value; out["cost_before"]=result.cost_before; out["cost_after"]=result.cost_after;
          out["stop_reason"]=result.stop_reason; out["search_complete"]=result.complete;
          out["goal_satisfied"]=result.goal_satisfied; out["best_checked"]=result.best_checked;
          out["initial_goal_satisfied"]=result.initial_goal_satisfied;
          nb::list improvements;
          for (const auto& event:result.improvements) {
              nb::dict d; d["seconds"]=event.seconds; d["cost"]=event.cost; d["digest"]=event.digest; improvements.append(d);
          }
          out["improvements"]=improvements;
          nb::list trace;
          for (const auto& step:result.trace) { nb::dict d=action_dict(step.action); d["after"]=step.result; trace.append(d); }
          out["trace"]=trace;
          auto& s=result.stats; nb::dict stats;
          nb::list failures;if(!s.controller_fallback.empty()){nb::dict f;f["stage"]="controller_fallback";f["reason"]=s.controller_fallback;failures.append(f);}stats["failures"]=failures;
          stats["network_seconds"]=s.network_seconds; out["controller_fallback"]=s.controller_fallback;
          stats["states_expanded"]=s.states_expanded; stats["actions_attempted"]=s.actions_attempted;
          stats["max_depth_expanded"]=s.max_depth_expanded; stats["max_depth_reached"]=s.max_depth_reached;
          stats["cached_noops_skipped"]=s.cached_noops_skipped;stats["identity_results"]=s.identity_results;stats["distinct_children"]=s.distinct_children;
          stats["pending_queued"]=s.pending_queued;stats["pending_peak"]=s.pending_peak;stats["pending_discarded"]=s.pending_discarded;
          stats["baseline_reserved_actions"]=s.baseline_reserved_actions;
          stats["handoff_status"]=s.handoff_status;stats["handoff_actions"]=s.handoff_actions;
          stats["handoff_seconds"]=s.handoff_seconds;stats["handoff_scored"]=s.handoff_scored;stats["handoff_repriced"]=s.handoff_repriced;
          stats["handoff_reason"]=s.handoff_reason;stats["attempt_timeouts"]=s.attempt_timeouts;stats["attempt_overrun_seconds"]=s.attempt_overrun_seconds;
          stats["prepare_timeouts"]=s.prepare_timeouts;stats["check_timeouts"]=s.check_timeouts;
          stats["retry_deferred"]=s.retry_deferred;stats["retry_discarded"]=s.retry_discarded;stats["retry_pending_peak"]=s.retry_pending_peak;
          stats["attempt_retries"]=s.attempt_retries;stats["retry_successes"]=s.retry_successes;stats["retry_improvements"]=s.retry_improvements;
          stats["denominator_calls"]=s.denominator_calls;stats["denominator_cache_hits"]=s.denominator_cache_hits;
          stats["controller_calls"]=s.controller_calls;stats["controller_skips"]=s.controller_skips;stats["controller_abstentions"]=s.controller_abstentions;stats["oracle_hits"]=s.oracle_hits;
          stats["states_checked"]=s.states_checked; stats["duplicate_states"]=s.duplicate_states;
          stats["operation_failures"]=s.operation_failures; stats["enumeration_complete"]=s.enumeration_complete;
          stats["pruning"]=s.pruning; stats["elapsed_seconds"]=s.elapsed_seconds;
          stats["kernel_seconds"]=s.kernel_seconds; stats["apply_call_seconds"]=s.apply_call_seconds; stats["checker_seconds"]=s.checker_seconds;
          stats["kernel_timing"]="algebra-boundary/1";
          stats["native_call_overrun_seconds"]=s.native_call_overrun_seconds;
          stats["budget_limit"]=s.budget_limit.empty()?nb::none():nb::cast(s.budget_limit);
          if(result.decision_tracing){
              nb::dict log;nb::list events;
              for(const auto& e:result.decision_events){
                  nb::dict row;row["sequence"]=e.sequence;row["kind"]=e.kind;row["source"]=e.source;
                  row["action_id"]=e.action;row["operation"]=e.operation;row["outcome"]=e.outcome;row["child"]=e.child;
                  row["depth"]=e.depth;row["priority"]=e.priority;row["queue_size"]=e.queue_size;row["cost"]=e.cost;
                  row["elapsed_seconds"]=e.elapsed;row["remaining_seconds"]=e.remaining;row["duration_seconds"]=e.duration;
                  if(!e.state_cbor.empty())row["state_cbor"]=nb::bytes(e.state_cbor.data(),e.state_cbor.size());
                  if(!e.target.empty()){
                      row["target"]=e.target;row["subset"]=e.subset;row["variable"]=e.variable;
                      row["inner_op"]=e.inner_op;row["coeff_op"]=e.coeff_op;
                  }
                  if(e.has_context){
                      const auto& c=e.context;nb::dict context;
                      context["schema"]="native-candidate-context/1";
                      context["recent"]=c.recent;context["parent"]=c.parent;context["stage"]=c.stage;
                      context["identity_root"]=c.identity_root;context["complete"]=c.complete;context["root_only"]=c.root_only;
                      context["profile"]=c.profile;context["catalogue"]=c.catalogue;
                      context["max_candidates"]=c.max_candidates;context["max_subsets"]=c.max_subsets;
                      context["actions_remaining"]=c.actions_remaining;context["states_remaining"]=c.states_remaining;
                      context["depth_remaining"]=c.depth_remaining;row["candidate_context"]=context;
                  }
                  events.append(row);
              }
              log["schema"]="native-decision-events/1";log["clock"]="native-search-steady-elapsed";
              log["duration_accounting"]="nested-non-additive";log["state_encoding"]="raw-cbor";
              log["events"]=events;log["omitted_events"]=result.decision_omitted;log["storage_bytes"]=result.decision_bytes;
              stats["decision_trace"]=log;
          }
          out["stats"]=stats; return out;
}
void bind(nb::module_ m) {
    m.def("version",[] { return "0.3.10"; });
    m.def("capabilities",[] { nb::dict d; d["catalogues"]=nb::make_tuple("v1","v2","v3"); d["action_version"]="rational-macros/2.1"; d["action_versions"]=nb::make_tuple("rational-macros/1","rational-macros/2.1","rational-macros/3"); d["strategies"]=nb::make_tuple("b0","b1","b2","b3","b4","neural"); d["native_inference"]=true; d["controller"]="arithmetic-controller/2"; d["controller_features"]="arithmetic-relations/4"; d["controller_feature_versions"]=nb::make_tuple("arithmetic-relations/4","arithmetic-relations/5"); d["controller_versions"]=nb::make_tuple("arithmetic-controller/2","arithmetic-controller/3","arithmetic-controller/4"); d["timing_version"]="algebra-boundary/1"; d["baseline_reserve"]="retained-b2-periodic/1"; d["decision_trace"]="native-decision-events/1"; d["scheduler"]="joint-witness-scheduler/1"; d["proposal_schedule"]="primitive-prefix/1"; d["typed_proposals"]="structural-polynomial-prefix/1"; d["handoff"]="deterministic-plateau/1"; d["attempt_limits"]="cooperative-per-attempt/1"; d["attempt_retries"]="bounded-deferral/1"; d["proposal_memoization"]="owned-denominators/1"; d["candidate_context"]="native-candidate-context/1"; return d; });
    m.def("controller_predict",[](size_t width,const std::vector<float>& input,const std::vector<float>& bias,const std::vector<float>& output,const std::vector<float>& output_bias,const std::vector<std::vector<float>>& rows) {
        Controller model{width,input,bias,output,output_bias};model.validate();std::vector<std::vector<float>> results;
        for(const auto& row:rows){if(row.size()!=controller_dimension)throw std::invalid_argument("feature dimension mismatch");ControllerFeatures f{};std::copy(row.begin(),row.end(),f.begin());auto y=model.predict(f);results.emplace_back(y.begin(),y.end());}return results;
    });
    m.def("controller_predict_typed",[](size_t width,const std::vector<float>& input,const std::vector<float>& bias,const std::vector<float>& output,const std::vector<float>& output_bias,size_t dimension,const std::vector<float>& po,const std::vector<float>& pi,const std::vector<float>& pc,const std::vector<std::vector<float>>& rows) {
        Controller model{width,input,bias,output,output_bias,dimension,po,pi,pc};std::vector<std::vector<float>> results;
        for(const auto& row:rows){if(row.size()!=dimension)throw std::invalid_argument("feature dimension mismatch");ControllerFeatures f{};std::copy(row.begin(),row.end(),f.begin());auto y=model.predict(f);results.emplace_back(y.begin(),y.end());}return results;
    });
    m.def("ping",[](nb::object object) { (void)nb::cast<Expression>(object); return object; });
    m.def("scheduler_predict",[](const std::vector<float>& w,const std::vector<float>& b,const std::vector<float>& op,
        const std::vector<float>& inner,const std::vector<float>& coeff,const std::vector<std::vector<float>>& rows,long horizon){
        Scheduler model(w,b,op,inner,coeff);std::vector<std::vector<float>> results;
        for(const auto& row:rows){if(row.size()!=413)throw std::invalid_argument("scheduler feature dimension mismatch");
            ControllerFeatures f{};std::copy(row.begin(),row.end(),f.begin());auto y=model.predict(f,horizon);results.emplace_back(y.begin(),y.end());}return results;
    });
    m.def("scheduler_priority",[](double ratio,long prefix,const std::vector<float>& pair,long horizon,double log_seconds,double remaining){
        if(pair.size()!=2)throw std::invalid_argument("scheduler prediction dimension mismatch");
        return long(std::nearbyint(std::clamp(scheduler_score(ratio,prefix,{pair[0],pair[1]},horizon,log_seconds,remaining),-1000.,1e12)*1000000.));
    });
    m.def("same_node",[](const Expression& a,const Expression& b) { return a==b; });
    nb::class_<Controller>(m,"Controller")
      .def(nb::init<size_t,std::vector<float>,std::vector<float>,std::vector<float>,std::vector<float>>())
      .def(nb::init<size_t,std::vector<float>,std::vector<float>,std::vector<float>,std::vector<float>,size_t,std::vector<float>,std::vector<float>,std::vector<float>>());
    nb::class_<Scheduler>(m,"Scheduler")
      .def(nb::init<std::vector<float>,std::vector<float>,std::vector<float>,std::vector<float>,std::vector<float>>());
    nb::class_<Limits>(m,"Limits").def(nb::init<>())
      .def_rw("seconds",&Limits::seconds).def_rw("growth_factor",&Limits::growth_factor)
      .def_rw("max_states",&Limits::max_states).def_rw("max_actions",&Limits::max_actions)
      .def_rw("max_depth",&Limits::max_depth).def_rw("max_candidates",&Limits::max_candidates)
      .def_rw("max_nodes",&Limits::max_nodes).def_rw("max_terms",&Limits::max_terms)
      .def_rw("max_coefficient_bits",&Limits::max_coefficient_bits).def_rw("max_power",&Limits::max_power)
      .def_rw("catalogue",&Limits::catalogue).def_rw("max_subsets",&Limits::max_subsets);
    nb::class_<Session>(m,"Session").def(nb::init<size_t>(),nb::arg("max_bytes")=256u<<20)
      .def("set_incumbent_callback",[](Session& session,nb::object callback) {
          if(callback.is_none()){session.set_incumbent_sink({});return;}
          session.set_incumbent_sink([callback](const NativeResult& value){nb::gil_scoped_acquire acquire;auto copy=value;callback(result_dict(copy));});
      },nb::arg("callback").none())
      .def("install_controller",[](Session& session,size_t width,const std::vector<float>& input,const std::vector<float>& bias,const std::vector<float>& output,const std::vector<float>& output_bias) {
          auto model=std::make_shared<Controller>();model->width=width;model->input=input;model->bias=bias;model->output=output;model->output_bias=output_bias;session.install_controller(model);
      },nb::arg("width"),nb::arg("input"),nb::arg("bias"),nb::arg("output")=std::vector<float>{},nb::arg("output_bias")=std::vector<float>{})
      .def("use_controller",&Session::install_controller)
      .def("use_scheduler",&Session::install_scheduler,nb::arg("scheduler"),nb::arg("mode")="legacy")
      .def("clear_scheduler",&Session::clear_scheduler)
      .def("controller_schedule",&Session::controller_schedule)
      .def("baseline_reserve",&Session::baseline_reserve,nb::arg("every")=0)
      .def("decision_trace",&Session::decision_trace,nb::arg("events")=0,nb::arg("bytes")=0,nb::arg("capture_states")=false)
      .def("search_profile",&Session::search_profile,nb::arg("profile"),nb::arg("max_children")=64,nb::arg("max_pending")=16384)
      .def("proposal_schedule",&Session::proposal_schedule,nb::arg("mode")="legacy")
      .def("neural_handoff",&Session::neural_handoff,nb::arg("stall_actions")=16,nb::arg("stall_seconds")=.02,nb::arg("min_remaining")=.01,nb::arg("reprice")=256,nb::arg("on_timeout")=false)
      .def("attempt_limits",&Session::attempt_limits,nb::arg("seconds")=0,nb::arg("fraction")=0)
      .def("attempt_retries",&Session::attempt_retries,nb::arg("seconds")=0,nb::arg("fraction")=0,nb::arg("every")=4,nb::arg("max_pending")=64)
      .def("proposal_memoization",&Session::proposal_memoization,nb::arg("enabled")=false)
      .def("clear_handoff",&Session::clear_handoff)
      .def("pending_oracle",[](Session& session,nb::list path){
          std::vector<NativeAction> actions;
          for(auto item:path){auto d=nb::cast<nb::dict>(item);NativeAction a;
              a.source=nb::cast<Expression>(d["source"]);a.target=nb::cast<Expression>(d["target"]);a.operation=nb::cast<std::string>(d["operation"]);
              a.subset=nb::cast<std::vector<int>>(d["subset"]);a.variable=d["variable"].is_none()?Expression():nb::cast<Expression>(d["variable"]);
              a.inner_op=nb::cast<std::string>(d["inner_op"]);a.coeff_op=nb::cast<std::string>(d["coeff_op"]);actions.push_back(std::move(a));}
          session.pending_oracle(actions);
      })
      .def("clear_controller",&Session::clear_controller)
      .def("controller_panel",[](Session& session,const Expression& e,const Limits& b) {
          auto [actions,complete]=session.enumerate(e,b);auto rows=controller_features(e,actions,b);
          nb::list result;for(size_t i=0;i<actions.size();++i){auto d=action_dict(actions[i]);d["features"]=std::vector<float>(rows[i].begin(),rows[i].begin()+(b.catalogue=="v3"?413:412));d["action_id"]=controller_action_id(actions[i],e,b);result.append(d);}
          return nb::make_tuple(result,complete);
      })
      .def("clear",&Session::clear,nb::call_guard<nb::gil_scoped_release>())
      .def("cache_info",&Session::cache_info,nb::call_guard<nb::gil_scoped_release>())
      .def("graph",[](Session& session,const Expression& e,const Limits& b,size_t maximum,const std::string& policy) {
          NativeGraph graph;
          { nb::gil_scoped_release release; graph=session.graph(e,b,maximum,policy); }
          nb::dict d; d["nodes"]=graph.nodes; d["complete"]=graph.complete;
          d["timing_dependent"]=graph.timing_dependent; d["stop_reason"]=graph.stop_reason;
          nb::list edges,attempts;
          for (const auto& edge:graph.edges) {
              nb::dict item=action_dict(edge.action); item["source_index"]=edge.source; item["target_index"]=edge.target;
              item["seconds"]=edge.seconds; item["output_nodes"]=edge.output_nodes; edges.append(item);
          }
          for (const auto& attempt:graph.attempts) {
              nb::dict item=action_dict(attempt.action); item["source_index"]=attempt.source;
              item["seconds"]=attempt.seconds; item["status"]=attempt.status; attempts.append(item);
              item["output_nodes"]=attempt.output_nodes;
          }
          d["edges"]=edges; d["attempts"]=attempts; return d;
      },nb::arg("expr"),nb::arg("budget"),nb::arg("max_nodes")=64,nb::arg("policy")="bfs")
      .def("enumerate",[](Session& session,const Expression& e,const Limits& b,const std::string& stage,const std::vector<Expression>& recent,bool root_only) {
          std::pair<std::vector<NativeAction>,bool> result;
          { nb::gil_scoped_release release; result=session.enumerate_context(e,b,stage,recent,root_only); }
          nb::list actions; for (const auto& a:result.first) actions.append(action_dict(a));
          return nb::make_tuple(actions,result.second);
      },nb::arg("expr"),nb::arg("budget"),nb::arg("stage")="all",nb::arg("recent")=std::vector<Expression>{},nb::arg("root_only")=false)
      .def("apply",[](Session& session,const Expression& e,const Expression& target,const std::string& op,
                      const Limits& b,const std::vector<int>& subset,nb::object variable,const std::string& inner,const std::string& coefficient) {
          NativeAction a{e,target,op,subset,variable.is_none()?Expression():nb::cast<Expression>(variable),inner,coefficient};
          nb::gil_scoped_release release; return session.apply(e,a,b);
      },nb::arg("expr"),nb::arg("target"),nb::arg("operation"),nb::arg("budget"),nb::arg("subset")=std::vector<int>{},
        nb::arg("variable")=nb::none(),nb::arg("inner_op")="",nb::arg("coeff_op")="")
      .def("parent_search",[](Session& session,const Expression& e,const Limits& b,const std::string& measure,const std::string& form){
          NativeResult result;{nb::gil_scoped_release release;result=session.parent_search(e,b,measure,form);}return result_dict(result);
      },nb::arg("expr"),nb::arg("budget"),nb::arg("measure")="leaf_count",nb::arg("required_form")="")
      .def("search",[](Session& session,const Expression& e,const Limits& b,const std::string& measure,const std::string& strategy,const std::string& form) {
          NativeResult result;
          { nb::gil_scoped_release release; result=session.search(e,b,measure,strategy,form); }
          return result_dict(result);
      },nb::arg("expr"),nb::arg("budget"),nb::arg("measure")="leaf_count",nb::arg("strategy")="b2",nb::arg("required_form")="");
}
}
