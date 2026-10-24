"""Exact kernel proof plus independent Fraction evaluation; no rewrite calls."""

import random
from dataclasses import asdict
from fractions import Fraction
from math import prod

from . import kernel
from .contracts import Budget, Check
from .errors import ResourceLimit


def evaluate_fraction(expr, substitutions, *, budget=None, deadline=None, nodes=None):
    """Evaluate arithmetic ourselves, including coefficients omitted by children.

    Independent samples are a bug detector, never a proof of equality. The
    kernel's exact verdict is separately required before a result is accepted.
    """
    budget = budget or Budget()
    nodes = kernel.validate(expr, budget, deadline) if nodes is None else nodes
    values = {}
    for node in nodes:
        if deadline:
            deadline()
        if node.kind == "number":
            value = kernel.rational_value(node)
        elif node.kind == "symbol":
            value = Fraction(substitutions[node])
        elif node.kind == "add":
            value = sum((values[arg] for arg in node.args), Fraction(0))
        elif node.kind == "mul":
            value = prod((values[arg] for arg in node.args), start=Fraction(1))
        else:  # validate() already restricted powers to bounded integers.
            base, exponent = node.args
            power = int(kernel.rational_value(exponent))
            operand = values[base]
            estimate = max(operand.numerator.bit_length(), operand.denominator.bit_length()) * abs(power)
            if estimate > budget.max_coefficient_bits:
                raise ResourceLimit("independent evaluation power exceeds coefficient bound")
            value = operand**power
        if max(value.numerator.bit_length(), value.denominator.bit_length()) > budget.max_coefficient_bits:
            raise ResourceLimit("independent evaluation exceeds coefficient bound")
        values[node] = value
    return values[expr]


class _FractionProgram:
    """Ephemeral owning traversal reused across independent sample points.

    Lower only already validated nodes. No algebra, result cache or raw pointer
    identity is involved; the original evaluator remains a differential oracle.
    """
    def __init__(self, nodes, deadline=None):
        self.nodes = tuple(nodes)
        indices = {node: i for i, node in enumerate(self.nodes)}
        self.instructions = []
        for node in self.nodes:
            if deadline:
                deadline()
            kind = node.kind
            if kind == 'number':
                payload = kernel.rational_value(node)
            elif kind == 'symbol':
                payload = node
            elif kind == 'pow':
                base, exponent = node.args
                payload = (indices[base], int(kernel.rational_value(exponent)))
            else:
                payload = tuple(indices[arg] for arg in node.args)
            self.instructions.append((kind, payload))

    def evaluate(self, substitutions, budget, deadline=None):
        values = []
        for kind, payload in self.instructions:
            if deadline:
                deadline()
            if kind == 'number':
                value = payload
            elif kind == 'symbol':
                value = Fraction(substitutions[payload])
            elif kind == 'add':
                value = sum((values[i] for i in payload), Fraction(0))
            elif kind == 'mul':
                value = prod((values[i] for i in payload), start=Fraction(1))
            else:
                index, power = payload
                operand = values[index]
                estimate = max(operand.numerator.bit_length(), operand.denominator.bit_length()) * abs(power)
                if estimate > budget.max_coefficient_bits:
                    raise ResourceLimit('independent evaluation power exceeds coefficient bound')
                value = operand ** power
            if max(value.numerator.bit_length(), value.denominator.bit_length()) > budget.max_coefficient_bits:
                raise ResourceLimit('independent evaluation exceeds coefficient bound')
            values.append(value)
        return values[-1]


class EndpointVerifier:
    """Per-search owning source traversal and independent sample cache.

    No exact verdict is cached. A partial evaluation never becomes an accepted
    point; resource limits and the caller's original deadline remain in force.
    """
    def __init__(self, source, budget):
        self.source,self.budget=source,budget
        self.nodes=None;self.program=None;self.points={}

    def check(self, after, *, deadline=None):
        return verify(self.source,after,budget=self.budget,deadline=deadline,_prepared=self)


def verify(before, after, *, budget=None, samples=8, deadline=None, _prepared=None):
    budget = budget or Budget()
    if type(samples) is not int or samples < 1:
        raise ValueError("samples must be a positive integer")
    if _prepared is not None and (_prepared.source!=before or _prepared.budget!=budget):raise ValueError('verification source/budget differs')
    left_nodes = _prepared.nodes if _prepared is not None and _prepared.nodes is not None else kernel.validate(before, budget, deadline)
    if _prepared is not None:_prepared.nodes=left_nodes
    right_nodes = kernel.validate(after, budget, deadline)
    if before.context != after.context:
        return Check(False, "not_run", "none", "not_run", 0, "context_mismatch")
    if before == after:
        return Check(True, "true", "exact", "identity", 0)
    if deadline:
        deadline()
    evidence = kernel.equivalent(before, after)
    if deadline:
        deadline()
    verdict = evidence["value"]
    if verdict is not True:
        return Check(False, "false" if verdict is False else "unknown", evidence["trust"],
                     "not_run", 0, "kernel_did_not_prove_equality")
    variables = sorted(set(kernel.symbols(before)) | set(kernel.symbols(after)),
                       key=lambda s: (s.name, s.assumptions))
    rng = random.Random(int(kernel.digest(before)[:16], 16))
    left_program = _prepared.program if _prepared is not None and _prepared.program is not None else _FractionProgram(left_nodes, deadline)
    if _prepared is not None:_prepared.program=left_program
    right_program = _FractionProgram(right_nodes, deadline)
    checked = 0
    for attempt in range(samples * 16):
        if deadline:
            deadline()
        span = 7 + attempt
        point = {symbol: Fraction(rng.randint(-span, span), rng.randint(1, 7)) for symbol in variables}
        try:
            key=(tuple(variables),attempt)
            if _prepared is not None and key in _prepared.points:left=_prepared.points[key]
            else:
                left = left_program.evaluate(point, budget, deadline)
                if _prepared is not None:_prepared.points[key]=left
            right = right_program.evaluate(point, budget, deadline)
        except ZeroDivisionError:
            continue  # A pole gives no evidence; require enough defined points.
        if left != right:
            return Check(False, "true", evidence["trust"], "failed", checked,
                         "independent_evaluation_disagrees")
        checked += 1
        if checked == samples:
            return Check(True, "true", evidence["trust"], "passed", checked)
    return Check(False, "true", evidence["trust"], "inconclusive", checked,
                 "insufficient_defined_samples")


def domain_conditions(before, after, budget=None):
    budget = budget or Budget()
    conditions = {item["digest"]: item for expr in (before, after)
                  for item in kernel.conditions(expr, budget)}
    return tuple(conditions[key] for key in sorted(conditions))


def replay(document):
    """Re-execute a JSON trace, rejecting stale actions and mutated endpoints."""
    from .actions import execute
    from .contracts import Action, Goal, Step
    from .errors import InvalidTrace
    from .measures import measure
    from .serialization import SCHEMA

    try:
        if document["schema"] != SCHEMA:
            raise InvalidTrace("unsupported trace schema")
        # Replay input may tighten, never enlarge, local safety limits.
        recorded_budget = Budget(**document["budget"])
        limits = Budget()
        budget = Budget(**{name: (getattr(recorded_budget,name) if name == "catalogue" else
                                 min(recorded_budget.max_depth, 256) if name == "max_depth" else
                                 min(getattr(recorded_budget, name), getattr(limits, name)))
                           for name in recorded_budget.__dataclass_fields__})
        goal = Goal(**document["goal"])
        if document["goal_digest"] != goal.digest:
            raise InvalidTrace("goal digest mismatch")
        initial = kernel.decode(document["source_cbor"])
        kernel.validate(initial, budget)
        if kernel.digest(initial) != document["source_digest"]:
            raise InvalidTrace("source digest mismatch")
        trace = document["trace"]
        if not isinstance(trace, list) or len(trace) > min(budget.max_depth, 256):
            raise InvalidTrace("invalid or excessive trace length")
        current = initial
        path_conditions={c['digest']:c for c in kernel.conditions(initial,budget)}
        for raw in trace:
            if not isinstance(raw, dict) or set(raw) != {"action", "after"}:
                raise InvalidTrace("invalid step fields")
            step = Step(Action.from_dict(raw["action"]), raw["after"])
            current = execute(current, step.action, budget=budget, conditions=kernel.conditions(initial, budget))
            kernel.validate(current, budget)
            path_conditions.update((c['digest'],c) for c in kernel.conditions(current,budget))
            if kernel.digest(current) != step.after:
                raise InvalidTrace("step endpoint mismatch")
            check = verify(initial, current, budget=budget)
            if not check.accepted:
                raise InvalidTrace(f"step check rejected: {check.reason}")
        expected = kernel.decode(document["output_cbor"])
        if current != expected or kernel.digest(current) != document["output_digest"]:
            raise InvalidTrace("output endpoint mismatch")
        if kernel.text(current) != document["value"]:
            raise InvalidTrace("output text mismatch")
        if measure(initial, goal, budget) != document["complexity_before"] or measure(current, goal, budget) != document["complexity_after"]:
            raise InvalidTrace("complexity mismatch")
        if document["conditions"] not in (list(domain_conditions(initial,current,budget)),[path_conditions[k] for k in sorted(path_conditions)]):
            raise InvalidTrace("domain conditions mismatch")
        final_check = verify(initial, current, budget=budget)
        if not final_check.accepted or asdict(final_check) != document["check"]:
            raise InvalidTrace("verification metadata mismatch")
        if "goal_satisfied" in document and kernel.form_satisfied(current, goal) != document["goal_satisfied"]:
            raise InvalidTrace("hard-goal claim mismatch")
        return current
    except InvalidTrace:
        raise
    except (KeyError, TypeError, ValueError, ResourceLimit) as error:
        raise InvalidTrace(str(error)) from error
