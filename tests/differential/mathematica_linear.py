"""Differential tests of solve_linear against Mathematica.

    python -m tests.differential.mathematica_linear generate
writes linear_cases.json and linear_cases.wl; evaluate the .wl program in a
Wolfram kernel and save its JSON output as linear_results.json.
Unique solutions are compared exactly; underdetermined systems by rank.
"""

from __future__ import annotations

import json
import random
import sys
from pathlib import Path

import wolfsymb as ws

HERE = Path(__file__).parent
CASES = HERE / "linear_cases.json"
RESULTS = HERE / "linear_results.json"

g, h = ws.symbols("g h")


def _coef(rng, kind):
    c = ws.number(rng.randint(-5, 5))
    if kind == "gauss":
        c = c + rng.randint(-3, 3) * ws.I
    if kind == "g":
        c = c + rng.randint(-2, 2) * g + rng.randint(0, 1) * g**2
    if kind == "gh":
        c = c + rng.randint(-2, 2) * g + rng.randint(-1, 1) * h
    return c


def generate(seed=20261024):
    rng = random.Random(seed)
    m = ws.to_mathematica
    cases = []
    plan = [("num", 8, 8)] * 80 + [("num", 25, 25)] * 20 + [("gauss", 6, 6)] * 60 + [("g", 6, 6)] * 60 + \
           [("gh", 4, 4)] * 40 + [("num", 5, 7)] * 40
    for kind, neq, nunk in plan:
        X = [ws.symbol(f"x{i}") for i in range(nunk)]
        eqs = []
        for _ in range(neq):
            cols = rng.sample(range(nunk), min(nunk, rng.randint(2, 5)))
            eqs.append(ws.add([_coef(rng, kind) * X[j] for j in cols] + [_coef(rng, kind)]))
        cases.append({"id": len(cases), "kind": kind, "unknowns": [str(v) for v in X],
                      "equations": [m(e) for e in eqs]})
    return cases


def wolfram_program(cases) -> str:
    items = []
    for c in cases:
        # CoefficientArrays of the expressions themselves: an equation that is
        # identically 0 would otherwise become True.
        exprs = "{" + ", ".join(f"({e})" for e in c["equations"]) + "}"
        eqs = "Thread[" + exprs + " == 0]"
        xs = "{" + ", ".join(c["unknowns"]) + "}"
        expr = (f"Module[{{cm = Normal[CoefficientArrays[{exprs}, {xs}]]}}, "
                f"{{MatrixRank[cm[[2]]], MatrixRank[Join[cm[[2]], Transpose[{{cm[[1]]}}], 2]], "
                f"If[MatrixRank[cm[[2]]] == {len(c['unknowns'])} && MatrixRank[cm[[2]]] == "
                f"MatrixRank[Join[cm[[2]], Transpose[{{cm[[1]]}}], 2]], Together[{xs} /. First[Solve[{eqs}, {xs}]]], {{}}]}}]")
        items.append(f"<|\"id\" -> {c['id']}, \"output\" -> ToString[{expr}, InputForm]|>")
    return "ExportString[{" + ",\n".join(items) + "}, \"JSON\", \"Compact\" -> True]"


def main(argv):
    if argv[1:] == ["generate"]:
        cases = generate()
        CASES.write_text(json.dumps(cases, indent=1))
        (HERE / "linear_cases.wl").write_text(wolfram_program(cases))
        print(f"wrote {len(cases)} cases")
        return 0
    print(__doc__)
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
