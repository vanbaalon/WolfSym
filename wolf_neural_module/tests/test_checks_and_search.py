import copy
import json
from fractions import Fraction

import pytest

from wolfsymb_neural import Budget, Goal, kernel, simplify
from wolfsymb_neural.check import evaluate_fraction, replay, verify
from wolfsymb_neural.errors import InvalidTrace, VerificationError
from wolfsymb_neural.measures import leaf_count


@pytest.mark.parametrize(("source", "expected"), [
    ("1/2", 3), ("x", 1), ("2*x", 3), ("x+y", 3),
    ("x^2 + x + 1", 6), ("(x+y)^2", 5), ("1/2*x", 5),
])
def test_leaf_count_includes_coefficients_and_heads(source, expected):
    assert leaf_count(kernel.parse(source)) == expected


def test_fraction_evaluator_includes_stored_coefficients():
    expr = kernel.parse("(2*x^2 - 3*y + 1/2)/(x + y)")
    values = {symbol: {"x": Fraction(2), "y": Fraction(3)}[symbol.name] for symbol in kernel.symbols(expr)}
    assert evaluate_fraction(expr, values) == Fraction(-1, 10)


def test_independent_checker_rejects_false_kernel_claim(monkeypatch):
    before, after = kernel.parse("x + 1"), kernel.parse("x + 2")
    monkeypatch.setattr(kernel, "equivalent", lambda a, b: {"value": True, "trust": "exact"})
    result = verify(before, after)
    assert not result.accepted
    assert result.reason == "independent_evaluation_disagrees"


def test_unknown_kernel_verdict_never_accepted(monkeypatch):
    class Unknown:
        def __bool__(self):
            raise AssertionError("tri-state verdict coerced to bool")

    monkeypatch.setattr(kernel, "equivalent", lambda a, b: {"value": Unknown(), "trust": "none"})
    assert not verify(kernel.parse("x+1"), kernel.parse("x+2")).accepted


@pytest.mark.parametrize("strategy", ["b0", "b1", "b2"])
def test_baselines_checked_and_replayable(strategy):
    expr = kernel.parse("(x^2 - 1)/(x - 1)")
    result = simplify(expr, strategy=strategy, budget=Budget(seconds=5, max_actions=32))
    assert result.check.accepted and result.check.trust == "exact"
    assert result.complexity_after <= result.complexity_before
    assert result.conditions
    assert result.conditions[0]["expression"] == "x - 1"
    assert replay(json.loads(json.dumps(result.to_dict()))) == result.value
    if strategy != "b0":
        assert result.value == kernel.parse("x+1")
        assert result.check.samples == 8
        assert result.trace


@pytest.mark.parametrize("budget", [
    Budget(seconds=0), Budget(max_states=0), Budget(max_actions=0),
])
def test_zero_budgets_return_checked_input(budget):
    expr = kernel.parse("(x+y)^2")
    result = simplify(expr, budget=budget)
    assert result.value == expr
    assert result.check.accepted and result.trace == ()
    assert result.stop_reason == "budget_exhausted"
    assert not result.search_complete


def test_truncation_and_depth_are_not_complete_search():
    expr = kernel.parse("(x+y)^2")
    truncated = simplify(expr, budget=Budget(max_candidates=0))
    assert not truncated.stats.enumeration_complete
    assert not truncated.search_complete
    limited = simplify(expr, budget=Budget(max_depth=0))
    assert limited.stats.pruning
    assert not limited.search_complete


def test_same_structural_choices_with_sufficient_walltime():
    expr = kernel.parse("x^4 - 2*x^2 + 1")
    budget = Budget(seconds=10, max_actions=40)
    a, b = (simplify(expr, budget=budget) for _ in range(2))
    assert a.value == b.value
    assert a.trace == b.trace
    assert a.stats.actions_attempted == b.stats.actions_attempted


def test_dag_measure_does_not_increase():
    result = simplify(kernel.parse("x^4-2*x^2+1"), goal=Goal("dag_size"),
                      budget=Budget(max_actions=20))
    assert result.complexity_after <= result.complexity_before


@pytest.mark.parametrize("mutation", ["source", "target", "id", "after", "output", "conditions", "cost", "trust"])
def test_trace_mutations_rejected(mutation):
    result = simplify(kernel.parse("(x^2-1)/(x-1)"), strategy="b1")
    document = copy.deepcopy(result.to_dict())
    if mutation in {"source", "target", "id"}:
        document["trace"][0]["action"][mutation] = "0" * 64
    elif mutation == "after":
        document["trace"][0]["after"] = "0" * 64
    elif mutation == "output":
        document["output_cbor"] = kernel.encode(kernel.parse("x+2"))
    elif mutation == "conditions":
        document["conditions"] = []
    elif mutation == "trust":
        document["check"]["trust"] = "certified"
    else:
        document["complexity_after"] += 1
    with pytest.raises(InvalidTrace):
        replay(document)


def test_search_blocks_faulty_operation(monkeypatch):
    monkeypatch.setattr(kernel, "apply_operation", lambda node, operation, **kwargs: node + 1)
    with pytest.raises(VerificationError):
        simplify(kernel.parse("x^2 - 1"), strategy="b1", backend="python")


def test_models_are_not_silently_ignored():
    with pytest.raises(ValueError,match="requires strategy"):
        simplify(kernel.parse("x"), model="missing.safetensors")
