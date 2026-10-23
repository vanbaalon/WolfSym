import json
from dataclasses import replace

import pytest

from wolfsymb_neural import Budget, Goal, kernel
from wolfsymb_neural.actions import enumerate_actions, execute
from wolfsymb_neural.contracts import Action
from wolfsymb_neural.errors import InvalidTrace, ResourceLimit, UnsupportedFragment
from wolfsymb_neural.serialization import canonical_json, digest_json, load_json


@pytest.mark.parametrize("kwargs", [
    {"seconds": -1}, {"seconds": float("nan")}, {"seconds": float("inf")},
    {"max_states": -1}, {"max_actions": 1.5}, {"max_depth": True},
    {"growth_factor": 0.5}, {"max_nodes": 0}, {"max_power": 0},
])
def test_invalid_budgets(kwargs):
    with pytest.raises(ValueError):
        Budget(**kwargs)


def test_canonical_json_and_nonfinite_rejection(tmp_path):
    assert canonical_json({"b": 1, "a": "η"}) == '{"a":"η","b":1}'
    assert digest_json({"a": 1, "b": 2}) == digest_json({"b": 2, "a": 1})
    with pytest.raises(ValueError):
        canonical_json({"score": float("nan")})
    path = tmp_path / "bad.json"
    for content in ('{"x":1,"x":2}', '{"x":NaN}'):
        path.write_text(content)
        with pytest.raises(ValueError):
            load_json(path)


def test_action_identity_and_stale_source():
    expr = kernel.parse("(x + 1)^2")
    actions, complete = enumerate_actions(expr)
    assert complete
    assert len({action.id for action in actions}) == len(actions)
    for action in actions:
        assert Action.from_dict(json.loads(json.dumps(action.to_dict()))) == action
    action = next(a for a in actions if a.operation == "expand")
    with pytest.raises(InvalidTrace, match="stale"):
        execute(kernel.parse("(x + 2)^2"), action)
    bad = action.to_dict()
    bad["operation"] = "factor"
    with pytest.raises(ValueError, match="ID mismatch"):
        Action.from_dict(bad)
    with pytest.raises(InvalidTrace, match="absent"):
        execute(expr, replace(action, target="0" * 64))


def test_all_equal_occurrences_are_replaced():
    expr = kernel.parse("(x^2 - 1)*y + (x^2 - 1)^2")
    target = kernel.parse("x^2 - 1")
    actions, _ = enumerate_actions(expr)
    action = next(a for a in actions if a.target == kernel.digest(target) and a.operation == "factor")
    actual = execute(expr, action)
    expected = kernel.parse("(x - 1)*(x + 1)*y + ((x - 1)*(x + 1))^2")
    assert actual == expected


def test_context_and_assumptions_bound_into_digest():
    x = kernel.ws.symbol("x", context=kernel.ws.context(testconvention="a"))
    y = kernel.ws.symbol("x", context=kernel.ws.context(testconvention="b"))
    positive = kernel.ws.symbol("x", positive=True)
    assert len({kernel.digest(x), kernel.digest(y), kernel.digest(positive), kernel.digest(kernel.parse("x"))}) == 4
    assert kernel.decode(kernel.encode(x)) == x
    assert kernel.decode(kernel.encode(positive)) == positive


@pytest.mark.parametrize("source", ["sin(x)", "sqrt(x)", "I*x", "x^y"])
def test_unsupported_fragment_rejected(source):
    with pytest.raises(UnsupportedFragment):
        kernel.validate(kernel.parse(source), Budget())


def test_node_coefficient_and_power_limits():
    for expr, budget in [
        (kernel.parse("x+y+z"), Budget(max_nodes=2)),
        (kernel.parse("1024*x"), Budget(max_coefficient_bits=4)),
        (kernel.parse("x^20"), Budget(max_power=10)),
    ]:
        with pytest.raises(ResourceLimit):
            kernel.validate(expr, budget)


def test_goal_and_excessive_encoding_rejected():
    with pytest.raises(ValueError):
        Goal("mma_default")  # Never pretend the unvalidated measure is ready.
    with pytest.raises(ValueError):
        kernel.decode("A" * 100, max_bytes=2)


def test_content_action_does_not_factor_compound_polynomials():
    from wolfsymb_neural.contracts import ActionArguments
    cases={
        '6*x^2+4*x':'2*x*(3*x+2)',
        '2*(x+y)*t+4*(x+y)*z':'2*((x+y)*t+2*(x+y)*z)',
        't*(x+y)+z*(x+y)':'t*(x+y)+z*(x+y)',
        '2/3*x^2+4/5*x':'2/15*x*(5*x+6)',
        '-2*x^2-4*x-6':'-2*(x^2+2*x+3)',
    }
    for source,expected in cases.items():
        assert kernel.transform(kernel.parse(source),'factor_content',ActionArguments(),10000)==kernel.parse(expected)
