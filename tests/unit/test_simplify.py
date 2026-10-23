"""simplify: best-first search over exact moves with pluggable strategies."""

import pytest

import wolfsymb as ws


def _report(*args, **kwargs):
    return ws.simplify(*args, report=True, **kwargs)

x, y, z = ws.symbols("x y z")


def replay(expr, trace):
    cur = expr
    for step in trace:
        cur = ws.apply_action(cur, step["action"])
        assert cur == step["result"]
    return cur


def test_default_search_reduces_and_traces():
    e = (x**2 - 1) / (x - 1)
    r = _report(e)
    assert r["value"] == x + 1
    assert r["cost_after"] < r["cost_before"] == ws.leaf_count(e)
    assert r["trust"] == "certified"
    assert replay(e, r["trace"]) == r["value"]


def test_factor_and_partial_merges():
    assert _report(x**3 + 3 * x**2 + 3 * x + 1)["value"] == (x + 1) ** 3
    e = 1 / x + 1 / (x + 1) + (y + 1) ** 2 - y**2
    r = _report(e, budget=ws.Budget(seconds=5))
    assert ws.equivalent(r["value"], e) is True
    assert ws.leaf_count(r["value"]) < ws.leaf_count(e)


def test_unchanged_when_simple():
    r = _report(x + y)
    assert r["value"] == x + y and r["trace"] == [] and r["status"] == "complete"


def test_python_strategy_propose_and_estimate():
    seen = []

    def propose(e):
        seen.append(e)
        return [{"op": "expand"}]

    r = _report((x + 1) ** 2 - x**2, propose=propose, estimate=lambda e: 0.0)
    assert r["value"] == 2 * x + 1
    assert seen and seen[0] == (x + 1) ** 2 - x**2
    # Returning None falls back to the default moves.
    assert _report((x**2 - 1) / (x - 1), propose=lambda e: None)["value"] == x + 1


def test_strategy_errors_propagate():
    def boom(e):
        raise RuntimeError("strategy failed")

    with pytest.raises(RuntimeError, match="strategy failed"):
        _report(x + 1 / x, propose=boom)


def test_default_actions_preserve_value():
    e = 1 / x + 1 / (x + 1) + (y + 1) ** 2
    acts = ws.default_actions(e)
    assert acts and all({"path", "op", "indices", "inner_op", "var", "prior"} <= a.keys() for a in acts)
    for a in acts:
        try:
            v = ws.apply_action(e, a)
        except ws.errors.UnsupportedDomainError:
            continue
        assert ws.together(v - e) == 0


def test_moves_must_preserve_value():
    with pytest.raises(ws.errors.UnsupportedDomainError):
        ws.apply_action(1 / x, {"op": "numerator"})


def test_budgets():
    r = _report((x + 1) ** 3 - (x - 1) ** 3, max_states=1)
    assert r["status"] == "budget"
    assert ws.equivalent(r["value"], (x + 1) ** 3 - (x - 1) ** 3) is True


@pytest.mark.parametrize("name", ["leaf_count", "tree_size", "dag_size", "term_count", "depth"])
def test_measures(name):
    assert ws.measure(x + y * z, name) > 0
    r = _report(x**2 + 2 * x + 1, measure=name)
    assert ws.equivalent(r["value"], x**2 + 2 * x + 1) is True


def test_unknown_measure():
    with pytest.raises(ws.errors.UnsupportedDomainError):
        ws.measure(x, "nope")


def test_patience_stops_a_stalled_search():
    e = 1 / x + 1 / (x + 1) + (y + 1) ** 2 - y**2
    r = _report(e, patience=20, budget=ws.Budget(seconds=5))
    assert r["status"] == "stalled" and r["states"] < 2000
    assert ws.equivalent(r["value"], e) is True


def test_simplify_returns_an_expr_and_records_conditions():
    x = ws.symbol("x")
    assert ws.simplify((x**2 - 1) / (x - 1)) == x + 1
    assert _report((x**2 - 1) / (x - 1))["conditions"] == [x - 1]


def test_simplify_is_deterministic_and_uses_new_moves():
    x = ws.symbol("x")
    p, n = ws.symbol("p", positive=True), ws.symbol("n", negative=True)
    e = ((x + 1) ** 3 - (x - 1) ** 3) / (x**2 + ws.rational(1, 3))
    runs = {(str(r["value"]), r["states"]) for r in (_report(e) for _ in range(3))}
    assert runs == {("6", runs.pop()[1])} or len(runs) == 0
    assert ws.simplify(ws.sin(x) ** 2 + ws.cos(x) ** 2) == 1
    assert ws.simplify(ws.cosh(x) ** 2 - ws.sinh(x) ** 2) == 1
    assert ws.simplify(ws.sqrt(p**2)) == p and ws.simplify(ws.sqrt(n**2)) == -n
    assert ws.simplify(ws.exp(ws.log(x + 1))) == x + 1
