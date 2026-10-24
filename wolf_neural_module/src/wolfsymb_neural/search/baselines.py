"""B0 identity, B1 root sweep, B2 bounded deterministic best-first search."""

import heapq
import time

from .. import kernel
from ..actions import StateCache, enumerate_actions, execute
from ..check import domain_conditions, verify
from ..contracts import Budget, Check, Goal, SimplifyResult, Statistics, Step
from ..errors import ResourceLimit, VerificationError
from ..measures import measure


def search(expr, *, goal=None, budget=None, strategy="b2", _rank_actions=None,
           _frontier_priority=None, _priority_active=None):
    if strategy not in {"b0", "b1", "b2", "b4"}:
        raise ValueError("strategy must be b0, b1, b2 or b4")
    budget, goal = budget or Budget(), goal or Goal()
    started = time.monotonic()
    deadline_at = started + budget.seconds

    def deadline():
        if time.monotonic() >= deadline_at:
            raise ResourceLimit("wall_time")

    # Input validation and preservation are mandatory even with a zero search
    # budget. Time is recorded; expensive native operations are cooperative.
    kernel.validate(expr, budget)
    before = measure(expr, goal, budget)
    initial_nodes = int(kernel.node_stats(expr)[0])
    source_digest, source_cbor = kernel.digest(expr), kernel.encode(expr)
    initial_conditions = kernel.conditions(expr, budget)
    memo = StateCache(budget)
    stats = Statistics()
    stats.improvements.append({"seconds": time.monotonic() - started, "cost": before, "digest": source_digest})
    best, best_cost, best_trace = expr, before, ()
    best_check = Check(True, "true", "exact", "identity", 0)
    goal_best = None
    if kernel.form_satisfied(expr, goal):
        goal_best = (expr, before, (), best_check, initial_conditions)
    best_conditions = initial_conditions
    states = {source_digest: (expr, 0, ())}
    visited = {source_digest: 0}
    frontier = [(before, source_digest, 0)]
    stop_reason = "baseline_complete" if strategy == "b0" else "frontier_exhausted"
    if strategy != "b0":
        try:
            while frontier:
                deadline()
                if _frontier_priority is not None and _priority_active is not None and not _priority_active():
                    # A failed learner falls back in this run, without a new
                    # allowance or leaving old learned priorities in the heap.
                    frontier=[(measure(states[key][0],goal,budget,deadline),key,d)
                              for _,key,d in frontier if states[key][1]==d]
                    heapq.heapify(frontier);_frontier_priority=None
                _, state_id, queued_depth = heapq.heappop(frontier)
                current, depth, trace = states[state_id]
                if queued_depth != depth:
                    continue  # superseded by a shorter path to this state
                if depth >= budget.max_depth:
                    stats.pruning |= strategy != "b4"
                    continue
                if stats.states_expanded >= budget.max_states:
                    raise ResourceLimit("max_states")
                actions, complete = enumerate_actions(current, budget=budget,
                                                     root_only=strategy == "b1", deadline=deadline,
                                                     memo=memo, conditions=initial_conditions)
                stats.enumeration_complete &= complete
                if _rank_actions is not None:
                    actions = _rank_actions(current, actions, initial_conditions, deadline)
                stats.states_expanded += 1
                stats.max_depth_expanded = max(stats.max_depth_expanded, depth)
                for action in actions:
                    deadline()
                    if stats.actions_attempted >= budget.max_actions:
                        raise ResourceLimit("max_actions")
                    stats.actions_attempted += 1
                    op_started = time.monotonic()
                    try:
                        child = execute(current, action, budget=budget, deadline=deadline,
                                        memo=memo, conditions=initial_conditions)
                    except kernel.operation_error_types() as error:
                        stats.operation_failures += 1
                        stats.failures.append({"action": action.id, "code": error.code})
                        stats.pruning = True
                        continue
                    finally:
                        stats.kernel_seconds += time.monotonic() - op_started
                    deadline()
                    try:
                        kernel.validate(child, budget, deadline)
                        child_nodes = int(kernel.node_stats(child)[0])
                        if child_nodes > initial_nodes * budget.growth_factor:
                            stats.pruning = True
                            continue
                        child_id = kernel.digest(child)
                        previous_depth = visited.get(child_id)
                        if previous_depth is not None and previous_depth <= depth + 1:
                            stats.duplicate_states += 1
                            continue
                        cost = measure(child, goal, budget, deadline)
                        check_started = time.monotonic()
                        try:
                            check = verify(expr, child, budget=budget, deadline=deadline)
                        finally:
                            stats.checker_seconds += time.monotonic() - check_started
                        if not check.accepted:
                            raise VerificationError(f"kernel operation failed checking: {check.reason}")
                        stats.states_checked += 1
                        conditions = domain_conditions(expr, child, budget)
                        deadline()
                    except ResourceLimit as error:
                        if str(error) == "wall_time":
                            raise
                        stats.pruning = True
                        stats.failures.append({"action": action.id, "code": "resource_limit", "reason": str(error)})
                        continue
                    child_trace = trace + (Step(action, child_id),)
                    visited[child_id] = depth + 1
                    stats.max_depth_reached = max(stats.max_depth_reached, depth + 1)
                    if kernel.form_satisfied(child, goal) and (goal_best is None or cost < goal_best[1]):
                        goal_best = (child, cost, child_trace, check, conditions)
                    # Keep the input for equal costs. This avoids arbitrary
                    # changes when the chosen measure cannot distinguish forms.
                    if cost < best_cost:
                        best, best_cost, best_trace = child, cost, child_trace
                        best_check, best_conditions = check, conditions
                        stats.improvements.append({"seconds": time.monotonic() - started,
                                                   "cost": cost, "digest": child_id})
                    if strategy in {"b2", "b4"}:
                        states[child_id] = (child, depth + 1, child_trace)
                        priority=depth+1 if strategy=='b4' else cost
                        if strategy=='b2' and _frontier_priority is not None:
                            priority=_frontier_priority(child,cost,initial_conditions,deadline)
                        heapq.heappush(frontier, (priority, child_id, depth + 1))
                if strategy == "b1":
                    stop_reason = "baseline_complete"
                    break
        except ResourceLimit as error:
            stop_reason = "budget_exhausted"
            stats.budget_limit = str(error)
    stats.elapsed_seconds = time.monotonic() - started
    stats.budget_overrun_seconds=max(0.,stats.elapsed_seconds-budget.seconds)
    stats.orchestration_seconds = max(0.0, stats.elapsed_seconds - stats.kernel_seconds - stats.checker_seconds)
    complete = (strategy in {"b2", "b4"} and stop_reason == "frontier_exhausted"
                and stats.enumeration_complete and not stats.pruning)
    best_checked_cbor = kernel.encode(best)
    if goal_best is not None:
        best, best_cost, best_trace, best_check, best_conditions = goal_best
    return SimplifyResult(best, best_trace, before, best_cost, best_check, best_conditions,
                          stats, stop_reason, goal, strategy, complete, source_cbor,
                          source_digest, budget, goal_best is not None,
                          "bounded_catalogue_depth" if strategy == "b4" and complete and goal_best is not None else "not_claimed",
                          best_checked_cbor)
