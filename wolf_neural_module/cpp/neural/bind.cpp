#include "neural/bind.hpp"
#include "neural/runtime.hpp"
#include <nanobind/stl/map.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>
namespace nb=nanobind;
namespace wolfsymb::neural {
nb::dict action_dict(const NativeAction& a) {
    nb::dict d; d["source"]=a.source; d["target"]=a.target; d["operation"]=a.operation;
    d["subset"]=a.subset; d["variable"]=a.variable?nb::cast(a.variable):nb::none();
    d["inner_op"]=a.inner_op; d["coeff_op"]=a.coeff_op; return d;
}
void bind(nb::module_ m) {
    m.def("version",[] { return "0.1.5"; });
    m.def("capabilities",[] { nb::dict d; d["catalogues"]=nb::make_tuple("v1","v2"); d["action_version"]="rational-macros/2.1"; d["strategies"]=nb::make_tuple("b0","b1","b2","b3","b4"); d["native_inference"]=false; d["timing_version"]="algebra-boundary/1"; return d; });
    m.def("ping",[](nb::object object) { (void)nb::cast<Expression>(object); return object; });
    m.def("same_node",[](const Expression& a,const Expression& b) { return a==b; });
    nb::class_<Limits>(m,"Limits").def(nb::init<>())
      .def_rw("seconds",&Limits::seconds).def_rw("growth_factor",&Limits::growth_factor)
      .def_rw("max_states",&Limits::max_states).def_rw("max_actions",&Limits::max_actions)
      .def_rw("max_depth",&Limits::max_depth).def_rw("max_candidates",&Limits::max_candidates)
      .def_rw("max_nodes",&Limits::max_nodes).def_rw("max_terms",&Limits::max_terms)
      .def_rw("max_coefficient_bits",&Limits::max_coefficient_bits).def_rw("max_power",&Limits::max_power)
      .def_rw("catalogue",&Limits::catalogue).def_rw("max_subsets",&Limits::max_subsets);
    nb::class_<Session>(m,"Session").def(nb::init<size_t>(),nb::arg("max_bytes")=256u<<20)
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
      .def("enumerate",[](Session& session,const Expression& e,const Limits& b) {
          std::pair<std::vector<NativeAction>,bool> result;
          { nb::gil_scoped_release release; result=session.enumerate(e,b); }
          nb::list actions; for (const auto& a:result.first) actions.append(action_dict(a));
          return nb::make_tuple(actions,result.second);
      })
      .def("apply",[](Session& session,const Expression& e,const Expression& target,const std::string& op,
                      const Limits& b,const std::vector<int>& subset,nb::object variable,const std::string& inner,const std::string& coefficient) {
          NativeAction a{e,target,op,subset,variable.is_none()?Expression():nb::cast<Expression>(variable),inner,coefficient};
          nb::gil_scoped_release release; return session.apply(e,a,b);
      },nb::arg("expr"),nb::arg("target"),nb::arg("operation"),nb::arg("budget"),nb::arg("subset")=std::vector<int>{},
        nb::arg("variable")=nb::none(),nb::arg("inner_op")="",nb::arg("coeff_op")="")
      .def("search",[](Session& session,const Expression& e,const Limits& b,const std::string& measure,const std::string& strategy,const std::string& form) {
          NativeResult result;
          { nb::gil_scoped_release release; result=session.search(e,b,measure,strategy,form); }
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
          stats["states_expanded"]=s.states_expanded; stats["actions_attempted"]=s.actions_attempted;
          stats["max_depth_expanded"]=s.max_depth_expanded; stats["max_depth_reached"]=s.max_depth_reached;
          stats["states_checked"]=s.states_checked; stats["duplicate_states"]=s.duplicate_states;
          stats["operation_failures"]=s.operation_failures; stats["enumeration_complete"]=s.enumeration_complete;
          stats["pruning"]=s.pruning; stats["elapsed_seconds"]=s.elapsed_seconds;
          stats["kernel_seconds"]=s.kernel_seconds; stats["apply_call_seconds"]=s.apply_call_seconds; stats["checker_seconds"]=s.checker_seconds;
          stats["kernel_timing"]="algebra-boundary/1";
          stats["native_call_overrun_seconds"]=s.native_call_overrun_seconds;
          stats["budget_limit"]=s.budget_limit.empty()?nb::none():nb::cast(s.budget_limit);
          out["stats"]=stats; return out;
      },nb::arg("expr"),nb::arg("budget"),nb::arg("measure")="leaf_count",nb::arg("strategy")="b2",nb::arg("required_form")="");
}
}
