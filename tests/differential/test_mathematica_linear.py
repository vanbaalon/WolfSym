"""Compare solve_linear with recorded Mathematica answers."""

import json

import pytest

import wolfsymb as ws

from .mathematica_linear import CASES, RESULTS
from .integrity import load_results

pytestmark = pytest.mark.differential


def _pairs():
    if not CASES.exists() or not RESULTS.exists():
        return []
    by_id = {r["id"]: r["output"] for r in load_results(RESULTS, CASES)}
    return [(c, by_id[c["id"]]) for c in json.loads(CASES.read_text()) if c["id"] in by_id]


PAIRS = _pairs()


def _split_top(body):
    items, depth, cur = [], 0, ""
    for ch in body:
        if ch in "([{":
            depth += 1
        elif ch in ")]}":
            depth -= 1
        if ch == "," and depth == 0:
            items.append(cur)
            cur = ""
        else:
            cur += ch
    if cur.strip():
        items.append(cur)
    return [i.strip() for i in items]


@pytest.mark.skipif(not PAIRS, reason="no recorded Mathematica results")
@pytest.mark.parametrize("case,mma", PAIRS, ids=[f"{c['kind']}-{c['id']}" for c, _ in PAIRS])
def test_linear_agrees_with_mathematica(case, mma):
    X = [ws.symbol(u) for u in case["unknowns"]]
    eqs = [ws.from_mathematica(e) for e in case["equations"]]
    rank_a, rank_ab, sols = _split_top(mma.strip()[1:-1])
    rank_a, rank_ab = int(rank_a), int(rank_ab)
    ours = ws.solve_linear(eqs, X)
    assert ours.consistent == (rank_a == rank_ab), (ours, mma)
    if not ours.consistent:
        return
    assert ours.rank == rank_a
    if sols != "{}":
        theirs = [ws.from_mathematica(v) for v in _split_top(sols[1:-1])]
        for xv, tv in zip(X, theirs):
            assert ws.together(ours[xv] - tv) == 0, (xv, ours[xv], tv)
    # Every solution satisfies the equations exactly.
    sub = dict(ours)
    for e in eqs:
        assert ws.together(ws.substitute(e, sub)) == 0
