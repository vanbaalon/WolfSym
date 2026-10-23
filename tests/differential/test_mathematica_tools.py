"""Compare the search tools with recorded Mathematica answers."""

import json

import pytest

import wolfsymb as ws

from .mathematica_tools import CASES, RESULTS
from .integrity import load_results

pytestmark = pytest.mark.differential

X = ws.symbol("x")


def _pairs():
    if not CASES.exists() or not RESULTS.exists():
        return []
    by_id = {r["id"]: r["output"] for r in load_results(RESULTS, CASES)}
    return [(c, by_id[c["id"]]) for c in json.loads(CASES.read_text()) if c["id"] in by_id]


PAIRS = _pairs()


@pytest.mark.skipif(not PAIRS, reason="no recorded Mathematica results")
@pytest.mark.parametrize("case,mma", PAIRS, ids=[f"{c['op']}-{c['id']}" for c, _ in PAIRS])
def test_tools_agree_with_mathematica(case, mma):
    e = ws.from_mathematica(case["input"])
    op = case["op"]
    if op == "LeafCount":
        assert ws.leaf_count(e) == int(mma), (case, ws.to_mathematica(e, full_form=True))
        return
    theirs = ws.from_mathematica(mma)
    if op == "Apart":
        ours = ws.apart(e, X)
        assert ws.equivalent(ours, theirs) is True, (case, ws.to_mathematica(ours), mma)
        assert ws.is_apart(ours, X)
    elif op == "Collect":
        ours = ws.collect(e, X)
        assert ws.equivalent(ours, theirs) is True, (case, ws.to_mathematica(ours), mma)
    elif op in ("Numerator", "Denominator"):
        ours = ws.numerator(e) if op == "Numerator" else ws.denominator(e)
        # Same polynomial up to the joint sign convention of the two systems.
        assert ws.expand(ours - theirs) == 0 or ws.expand(ours + theirs) == 0, (case, ws.to_mathematica(ours), mma)
