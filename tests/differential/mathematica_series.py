"""Differential tests of series and limits against Mathematica.

    python -m tests.differential.mathematica_series generate
writes series_cases.json and series_cases.wl; evaluate the .wl program in a
Wolfram kernel (it returns JSON) and save the result as
series_results.json. test_mathematica_series.py compares the answers.
"""

from __future__ import annotations

import json
import random
import sys
from pathlib import Path

import wolfsymb as ws

HERE = Path(__file__).parent
CASES = HERE / "series_cases.json"
RESULTS = HERE / "series_results.json"

X = ws.symbol("x")


def _leaf(rng):
    r = rng.random()
    if r < 0.5:
        return X
    if r < 0.8:
        return ws.number(rng.choice([1, 2, 3, -1, -2]))
    return ws.rational(rng.choice([1, -1, 3]), rng.choice([2, 3, 4]))


def _expr(rng, depth):
    if depth == 0 or rng.random() < 0.2:
        return _leaf(rng)
    op = rng.choice(["+", "*", "/", "^", "f", "f", "f"])
    a = _expr(rng, depth - 1)
    if op == "+":
        return a + _expr(rng, depth - 1)
    if op == "*":
        return a * _expr(rng, depth - 1)
    if op == "/":
        b = _expr(rng, depth - 1)
        return a if b == 0 else a / b
    if op == "^":
        return a ** rng.choice([2, 3, -1, ws.rational(1, 2)])
    fn = rng.choice([ws.exp, ws.sin, ws.cos, ws.atan, ws.sinh, lambda v: ws.log(1 + v), lambda v: ws.sqrt(1 + v)])
    return fn(a)


def generate(n_series=1000, n_limits=500, seed=20261023):
    rng = random.Random(seed)
    cases = []
    while len(cases) < n_series:
        e = _expr(rng, 3)
        if not ws.free_symbols(e) or "Log[0]" in ws.to_mathematica(e):
            continue
        point = rng.choice(["0", "0", "0", "1", "Infinity"])
        order = rng.choice([2, 3, 4])
        try:
            p = ws.oo if point == "Infinity" else ws.number(int(point))
            ws.series(e, X, p, order)
        except ws.errors.WolfSymbError:
            continue
        cases.append({"id": len(cases), "kind": "series", "input": ws.to_mathematica(e), "point": point, "order": order})
    made = 0
    while made < n_limits:
        e = _expr(rng, 3)
        if not ws.free_symbols(e) or "Log[0]" in ws.to_mathematica(e):
            continue
        # Make 0/0 and oo/oo forms likely: f(x)/x^k or (f(x) - f(0))/x.
        k = rng.choice([0, 1, 2])
        point = rng.choice(["0", "0", "Infinity"])
        if point == "0" and k:
            try:
                f0 = ws.limit(e, X, 0)
                if not isinstance(f0, ws.Expr):
                    continue
                e = (e - f0) / X**k
            except ws.errors.WolfSymbError:
                continue
        try:
            ws.limit(e, X, ws.oo if point == "Infinity" else 0)
        except ws.errors.WolfSymbError:
            continue
        cases.append({"id": len(cases), "kind": "limit", "input": ws.to_mathematica(e), "point": point})
        made += 1
    return cases


def wolfram_program(cases) -> str:
    items = []
    for c in cases:
        f = json.dumps(c["input"])
        if c["kind"] == "series":
            items.append('{%d, "series", %s, %s, %d}' % (c["id"], f, c["point"], c["order"]))
        else:
            items.append('{%d, "limit", %s, %s, 0}' % (c["id"], f, c["point"]))
    return (
        "ExportString[Map[Function[c, <|\"id\" -> c[[1]], \"output\" -> ToString[TimeConstrained[If[c[[2]] == \"series\", "
        "Normal[Series[ToExpression[c[[3]]], {x, c[[4]], c[[5]]}]], Limit[ToExpression[c[[3]]], x -> c[[4]]]], 20, "
        "\"Timeout\"], InputForm]|>], {" + ", ".join(items) + "}], \"JSON\", \"Compact\" -> True]"
    )


def main(argv):
    if argv[1:] == ["generate"]:
        cases = generate()
        CASES.write_text(json.dumps(cases, indent=1))
        (HERE / "series_cases.wl").write_text(wolfram_program(cases))
        print(f"wrote {len(cases)} cases")
        return 0
    print(__doc__)
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
