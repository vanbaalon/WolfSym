"""simplify: best-first search over exact moves with pluggable strategies."""

import pytest

import wolfsymb as ws

x, y, z = ws.symbols("x y z")


def replay(expr, trace):
    cur = expr
    for step in trace:
        cur = ws.apply_action(cur, step["action"])
        assert cur == step["result"]
    return cur


def test_default_search_reduces_and_traces():
    e = (x**2 - 1) / (x - 1)
    r = ws.simplify(e)
    assert r["value"] == x + 1
    assert r["cost_after"] < r["cost_before"] == ws.leaf_count(e)
    assert r["trust"] == "exact"
    assert replay(e, r["trace"]) == r["value"]


def test_factor_and_partial_merges():
    assert ws.simplify(x**3 + 3 * x**2 + 3 * x + 1)["value"] == (x + 1) ** 3
    e = 1 / x + 1 / (x + 1) + (y + 1) ** 2 - y**2
    r = ws.simplify(e, budget=ws.Budget(seconds=5))
    assert ws.equivalent(r["value"], e) is True
    assert ws.leaf_count(r["value"]) < ws.leaf_count(e)


def test_unchanged_when_simple():
    r = ws.simplify(x + y)
    assert r["value"] == x + y and r["trace"] == [] and r["status"] == "complete"


def test_python_strategy_propose_and_estimate():
    seen = []

    def propose(e):
        seen.append(e)
        return [{"op": "expand"}]

    r = ws.simplify((x + 1) ** 2 - x**2, propose=propose, estimate=lambda e: 0.0)
    assert r["value"] == 2 * x + 1
    assert seen and seen[0] == (x + 1) ** 2 - x**2
    # Returning None falls back to the default moves.
    assert ws.simplify((x**2 - 1) / (x - 1), propose=lambda e: None)["value"] == x + 1


def test_strategy_errors_propagate():
    def boom(e):
        raise RuntimeError("strategy failed")

    with pytest.raises(RuntimeError, match="strategy failed"):
        ws.simplify(x + 1 / x, propose=boom)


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
    r = ws.simplify((x + 1) ** 3 - (x - 1) ** 3, max_states=1)
    assert r["status"] == "budget"
    assert ws.equivalent(r["value"], (x + 1) ** 3 - (x - 1) ** 3) is True


@pytest.mark.parametrize("name", ["leaf_count", "tree_size", "dag_size", "term_count", "depth"])
def test_measures(name):
    assert ws.measure(x + y * z, name) > 0
    r = ws.simplify(x**2 + 2 * x + 1, measure=name)
    assert ws.equivalent(r["value"], x**2 + 2 * x + 1) is True


def test_unknown_measure():
    with pytest.raises(ws.errors.UnsupportedDomainError):
        ws.measure(x, "nope")


def test_patience_stops_a_stalled_search():
    e = 1 / x + 1 / (x + 1) + (y + 1) ** 2 - y**2
    r = ws.simplify(e, patience=20, budget=ws.Budget(seconds=5))
    assert r["status"] == "stalled" and r["states"] < 2000
    assert ws.equivalent(r["value"], e) is True
