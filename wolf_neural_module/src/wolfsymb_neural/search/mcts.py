"""Uniform-prior PUCT reference with deterministic progressive widening."""
import math
import time
from dataclasses import replace

from .. import kernel
from ..actions import StateCache, enumerate_actions, execute
from ..check import domain_conditions, verify
from ..contracts import Budget, Check, Goal, SimplifyResult, Statistics, Step
from ..errors import ResourceLimit, VerificationError
from ..measures import measure


def search(expr, *, goal=None, budget=None, **_):
    goal, budget = goal or Goal(), budget or Budget()
    started = time.monotonic()
    def deadline():
        if time.monotonic() - started >= budget.seconds:
            raise ResourceLimit("wall_time")
    kernel.validate(expr, budget)
    initial_conditions = kernel.conditions(expr, budget)
    initial_cost = measure(expr, goal, budget)
    identity = Check(True,"true","exact","identity",0)
    stats, cache = Statistics(), StateCache(budget)
    def state(value, depth, trace, cost, check):
        return dict(value=value,depth=depth,trace=trace,cost=cost,check=check,actions=None,
                    cursor=0,children=[],visits=0,total=0.,closed=False)
    states = [state(expr,0,(),initial_cost,identity)]
    seen = {expr}
    best, best_goal = 0, 0 if kernel.form_satisfied(expr,goal) else None
    stats.improvements.append({'seconds':0.,'cost':initial_cost,'digest':kernel.digest(expr)})
    stop, reason = "frontier_exhausted", None
    try:
        while not states[0]["closed"]:
            deadline()
            path, index = [], 0
            while True:
                node = states[index]; path.append(index)
                if node["depth"] >= budget.max_depth:
                    node["closed"] = True
                    stats.pruning = True
                    break
                if node["actions"] is None:
                    if stats.states_expanded >= budget.max_states:
                        raise ResourceLimit("max_states")
                    node["actions"], complete = enumerate_actions(node["value"],budget=budget,memo=cache,
                                                                  conditions=initial_conditions,deadline=deadline)
                    stats.enumeration_complete &= complete
                    stats.states_expanded += 1
                    stats.max_depth_expanded=max(stats.max_depth_expanded,node['depth'])
                children = [i for i in node["children"] if not states[i]["closed"]]
                widen = max(1,int(math.sqrt(node["visits"]+1)))
                if node["cursor"] < len(node["actions"]) and (not children or len(node["children"]) < widen):
                    if stats.actions_attempted >= budget.max_actions:
                        raise ResourceLimit("max_actions")
                    action = node["actions"][node["cursor"]]; node["cursor"] += 1
                    stats.actions_attempted += 1
                    t = time.monotonic()
                    try:
                        child = execute(node["value"],action,budget=budget,memo=cache,conditions=initial_conditions,deadline=deadline)
                    except kernel.operation_error_types():
                        stats.operation_failures += 1; stats.pruning = True
                        break
                    except ResourceLimit as error:
                        if str(error)=='wall_time': raise
                        stats.pruning=True
                        break
                    finally:
                        stats.kernel_seconds += time.monotonic()-t
                    deadline()
                    if child in seen:
                        stats.duplicate_states += 1
                        break
                    try: kernel.validate(child,budget)
                    except ResourceLimit:
                        stats.pruning=True
                        break
                    if kernel.node_stats(child)[0] > kernel.node_stats(expr)[0]*budget.growth_factor:
                        stats.pruning=True
                        break
                    t=time.monotonic()
                    check=verify(expr,child,budget=budget,deadline=deadline)
                    stats.checker_seconds+=time.monotonic()-t
                    if not check.accepted:
                        raise VerificationError("MCTS endpoint failed checking")
                    cost=measure(child,goal,budget)
                    trace=node["trace"]+(Step(action,kernel.digest(child)),)
                    new=len(states); states.append(state(child,node["depth"]+1,trace,cost,check))
                    stats.max_depth_reached=max(stats.max_depth_reached,node['depth']+1)
                    seen.add(child); node["children"].append(new); stats.states_checked+=1
                    if cost<states[best]["cost"]:
                        best=new
                        stats.improvements.append({'seconds':time.monotonic()-started,'cost':cost,'digest':kernel.digest(child)})
                    if kernel.form_satisfied(child,goal) and (best_goal is None or cost<states[best_goal]["cost"]): best_goal=new
                    path.append(new)
                    break
                if not children:
                    node["closed"]=True
                    break
                prior=1/max(1,len(node["actions"]))
                index=max(children,key=lambda i: states[i]["total"]/max(1,states[i]["visits"])
                          +1.5*prior*math.sqrt(node["visits"]+1)/(1+states[i]["visits"]))
            leaf=states[path[-1]]
            reward=max(-1.,min(1.,1-leaf["cost"]/max(1,initial_cost)))
            if not kernel.form_satisfied(leaf["value"],goal): reward=-1.
            for i in path:
                states[i]["visits"]+=1; states[i]["total"]+=reward
    except ResourceLimit as error:
        stop,reason="budget_exhausted",str(error)
    selected=states[best_goal if best_goal is not None else best]
    stats.elapsed_seconds=time.monotonic()-started
    stats.budget_overrun_seconds=max(0.,stats.elapsed_seconds-budget.seconds)
    stats.budget_limit=reason
    stats.orchestration_seconds=max(0.,stats.elapsed_seconds-stats.kernel_seconds-stats.checker_seconds)
    return SimplifyResult(selected["value"],selected["trace"],initial_cost,selected["cost"],selected["check"],
        domain_conditions(expr,selected["value"],budget),stats,stop,goal,"b3",False,kernel.encode(expr),kernel.digest(expr),
        budget,best_goal is not None,"not_claimed",kernel.encode(states[best]["value"]))
