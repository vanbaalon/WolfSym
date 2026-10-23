"""Compare asymptotic expansions (Gamma, polygamma, zeta) with Mathematica."""

import json

import pytest

import wolfsymb as ws

from .mathematica_asymptotic import CASES, RESULTS
from .integrity import load_results

pytestmark = pytest.mark.differential


def _pairs():
    if not CASES.exists() or not RESULTS.exists():
        return []
    by_id = {r["id"]: r["output"] for r in load_results(RESULTS, CASES)}
    return [(c, by_id[c["id"]]) for c in json.loads(CASES.read_text()) if c["id"] in by_id]


PAIRS = _pairs()


@pytest.mark.skipif(not PAIRS, reason="no recorded Mathematica results")
@pytest.mark.parametrize("case,mma", PAIRS, ids=[f"asym-{c['id']}" for c, _ in PAIRS])
def test_asymptotic_agrees_with_mathematica(case, mma):
    var = ws.symbol(case["var"])
    f = ws.from_mathematica(case["input"])
    point = ws.oo if case["point"] == "Infinity" else ws.number(0)
    ours = ws.series(f, var, point, case["order"]).truncate()
    theirs = ws.from_mathematica(mma)
    # Both truncations agree through the leading orders: compare at a far point.
    at = ws.number(10**6) if point is ws.oo else ws.rational(1, 10**6)
    # The relative difference in ball arithmetic (values like exp(3u log u) overflow floats).
    d = ws.evaluate(ws.substitute(ours / theirs - 1, {var: at}), backend="arb", digits=30)
    rel = abs(complex(d))
    assert rel < 1e-15, (case, ws.to_mathematica(ours), mma, rel)
