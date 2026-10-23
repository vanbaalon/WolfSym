"""Compare factorisation and gcd over Q(i) with recorded Mathematica answers."""

import json

import pytest

import wolfsymb as ws

from .mathematica_gaussian import CASES, RESULTS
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
    return items


def _factor_list(text):
    """{{f1, k1}, {f2, k2}, ...} -> [(f, k)] without constants."""
    out = []
    for item in _split_top(text.strip()[1:-1]):
        f, k = _split_top(item.strip()[1:-1])
        e = ws.from_mathematica(f)
        if not e.is_number():
            out.append((e, int(k)))
    return out


def _ours(e):
    f = ws.factor(e, gaussian=True)
    factors = f.args if f.kind == "mul" else [f]
    out = []
    for g in factors:
        if g.is_number():
            continue
        if g.kind == "pow":
            out.append((g.args[0], int(g.args[1])))
        else:
            out.append((g, 1))
    return f, out


def _same_up_to_unit(a, b):
    r = ws.together(a / b)
    return r.is_number()


@pytest.mark.skipif(not PAIRS, reason="no recorded Mathematica results")
@pytest.mark.parametrize("case,mma", PAIRS, ids=[f"{c['op']}-{c['id']}" for c, _ in PAIRS])
def test_gaussian_agrees_with_mathematica(case, mma):
    if case["op"] == "FactorList":
        e = ws.from_mathematica(case["input"])
        f, ours = _ours(e)
        assert ws.expand(f - e) == 0
        theirs = _factor_list(mma)
        assert sorted(k for _, k in ours) == sorted(k for _, k in theirs), (ours, mma)
        for h, k in ours:
            assert any(k == kk and _same_up_to_unit(h, g) for g, kk in theirs), (h, k, mma)
    else:
        a, b = ws.from_mathematica(case["a"]), ws.from_mathematica(case["b"])
        g = ws.gcd_poly(a, b)
        theirs = ws.from_mathematica(mma)
        assert _same_up_to_unit(g, theirs) if not theirs.is_number() else g.is_number(), (g, mma)
