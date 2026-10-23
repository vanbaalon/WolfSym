"""Compare the algebra layer with recorded Mathematica answers."""

import json

import pytest

import wolfsymb as ws

from .mathematica_algebra import CASES, GRADED_WEIGHTS, RESULTS
from .integrity import load_results

pytestmark = pytest.mark.differential

x, y, u = ws.symbols("x y u")


def _pairs():
    if not CASES.exists() or not RESULTS.exists():
        return []
    by_id = {r["id"]: r["output"] for r in load_results(RESULTS, CASES)}
    return [(c, by_id[c["id"]]) for c in json.loads(CASES.read_text()) if c["id"] in by_id]


PAIRS = _pairs()


def _ring(case):
    return ws.quotient_ring([x, y], [ws.from_mathematica(r) for r in case["relations"]])


def _mma_list(text):
    """Parse a Mathematica list {a, b, ...} of expressions (top-level commas only)."""
    body = text.strip()[1:-1]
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
    return [ws.from_mathematica(s) for s in items]


def _scalar_multiple(p, q):
    r = ws.together(p / q)
    return not ({x, y} & ws.free_symbols(r))


@pytest.mark.skipif(not PAIRS, reason="no recorded Mathematica results")
@pytest.mark.parametrize("case,mma", PAIRS, ids=[f"{c['op']}-{c['id']}" for c, _ in PAIRS])
def test_algebra_agrees_with_mathematica(case, mma):
    op = case["op"]
    if op == "GB":
        ours = _ring(case).basis
        theirs = _mma_list(mma)
        assert len(ours) == len(theirs), (ours, theirs)
        for p in ours:
            assert any(_scalar_multiple(p, q) for q in theirs), (p, theirs)
    elif op == "Reduce":
        ours = _ring(case).reduce(ws.from_mathematica(case["input"]))
        assert ws.together(ours - ws.from_mathematica(mma)) == 0, (ours, mma)
    elif op == "Member":
        R = _ring(case)
        num, den = ws.from_mathematica(case["num"]), ws.from_mathematica(case["den"])
        try:
            ours = R.reduce(num / den)
        except ws.errors.DivisionByZeroError:
            pytest.skip("denominator is a zero divisor in this quotient")
        # num - den * ours lies in the ideal of Mathematica's basis.
        gb = _mma_list(mma.strip()[1:mma.strip().index("}") + 1])
        S = ws.quotient_ring([x, y], gb)
        assert S.is_zero(num - den * ours)
    elif op == "Branch":
        rel = ws.from_mathematica(case["relation"])
        R = ws.quotient_ring([x], [rel])
        b = R.branch(x, u, leading=ws.from_mathematica(case["leading"]), order=case["order"])
        theirs = ws.series(ws.from_mathematica(mma), u, ws.oo, case["order"])
        assert ws.together(b.truncate() - theirs.truncate()) == 0, (b, mma)
    elif op == "Graded":
        weights, points = GRADED_WEIGHTS[case["index"]]
        w = {ws.symbol(k): v for k, v in weights.items()}
        p = {ws.symbol(k): ws.oo for k, v in points.items()}
        ours = ws.series_weighted(ws.from_mathematica(case["input"]), w, case["order"], points=p)
        assert ws.together(ours.truncate() - ws.from_mathematica(mma)) == 0, (ours, mma)
