"""Compare WolfSymb series and limits with recorded Mathematica answers."""

import json

import pytest

import wolfsymb as ws

from .mathematica_series import CASES, RESULTS, X
from .integrity import load_results

pytestmark = pytest.mark.differential


def _pairs():
    if not CASES.exists() or not RESULTS.exists():
        return []
    cases = json.loads(CASES.read_text())
    by_id = {r["id"]: r["output"] for r in load_results(RESULTS, CASES)}
    return [(c, by_id[c["id"]]) for c in cases if c["id"] in by_id]


PAIRS = _pairs()

MMA_LIMITS = {"Infinity": ws.oo, "-Infinity": -ws.oo, "ComplexInfinity": ws.zoo, "Indeterminate": ws.Indeterminate}

SAMPLES = [ws.rational(3, 17), ws.rational(5, 23), ws.rational(2, 3)]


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


def _numerically_equal(a, b, sample_points=SAMPLES):
    for p in sample_points:
        v = ws.evaluate(ws.substitute(a - b, {X: p}), backend="arb", digits=30)
        if abs(complex(v)) > 1e-18 * max(1.0, abs(complex(ws.evaluate(ws.substitute(a, {X: p}), backend="arb")))):
            return False
    return True


@pytest.mark.skipif(not PAIRS, reason="no recorded Mathematica results")
@pytest.mark.parametrize("case,mma", PAIRS, ids=[f"{c['kind']}-{c['id']}" for c, _ in PAIRS])
def test_agrees_with_mathematica(case, mma):
    e = ws.from_mathematica(case["input"])
    point = ws.oo if case["point"] == "Infinity" else ws.number(int(case["point"]))
    if case["kind"] == "series":
        ours = ws.series(e, X, point, case["order"]).truncate()
        if mma.startswith("Piecewise["):
            # A branch cut at the expansion point: Mathematica distinguishes
            # the side of approach. WolfSymb's principal-branch convention is
            # the real axis: the piece whose condition Im[...] <= 0 (or >= 0)
            # holds at Im = 0, else the default piece.
            args = _split_top(mma[len("Piecewise["):-1])
            chosen = args[-1]
            for piece in _split_top(args[0][1:-1]):
                value, cond = _split_top(piece[1:-1])
                if "<=" in cond or ">=" in cond:
                    chosen = value
                    break
            mma = chosen
        if "Sqrt[Log[" in mma:
            pytest.xfail("Mathematica also expands log-dependent coefficients in 1/log(x) and truncates them")
        theirs = ws.from_mathematica(mma)
        # Mathematica sometimes returns terms beyond the order (Puiseux series),
        # so compare to the requested order: the expansion of the difference
        # must vanish there.
        diff = ws.series(theirs - ours, X, point, case["order"]).truncate()
        verdict = ws.equivalent(diff, 0)
        assert verdict is not False, (case, ws.to_mathematica(ours), mma, diff)
        if verdict is ws.Unknown:
            # e.g. zeta(2) against Pi^2/6, or log rewrites: values must agree
            points = [ws.rational(37, 10), ws.rational(51, 10)] if case["point"] == "Infinity" else SAMPLES
            assert _numerically_equal(diff, ws.number(0), points), (case, ws.to_mathematica(ours), mma)
    else:
        ours = ws.limit(e, X, point)
        if ours is ws.Unknown:
            # Sound non-answer: recorded, never counted as agreement.
            pytest.xfail(f"WolfSymb leaves this limit undecided; Mathematica: {mma}")
        if mma in MMA_LIMITS:
            assert ours is MMA_LIMITS[mma], (case, ours, mma)
        elif mma.startswith("DirectedInfinity["):
            assert isinstance(ours, ws.DirectedInfinity), (case, ours, mma)
            assert ws.equivalent(ours.direction, ws.from_mathematica(mma[len("DirectedInfinity["):-1])) is True
        else:
            theirs = ws.from_mathematica(mma)
            assert isinstance(ours, ws.Expr), (case, ours, mma)
            verdict = ws.equivalent(ours, theirs)
            assert verdict is not False, (case, ours, mma)
            if verdict is ws.Unknown:
                assert abs(complex(ws.evaluate(ours - theirs, backend="arb"))) < 1e-20, (case, ours, mma)
