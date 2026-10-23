"""Differential testing against Mathematica (V1 §8.1).

Cases are random exact expressions sent to Mathematica as InputForm. The
Mathematica side can be any Wolfram kernel: run `wolfram_program()` in a
notebook (for example through Wolfbook) or with wolframscript, and save the
JSON it returns as tests/differential/mathematica_results.json. The pytest
module compares every Mathematica answer with WolfSymb's by `equivalent`.

    python -m tests.differential.mathematica generate   # writes cases.json and cases.wl
"""

from __future__ import annotations

import json
import random
import sys
from pathlib import Path

import wolfsymb as ws

HERE = Path(__file__).parent
CASES = HERE / "cases.json"
RESULTS = HERE / "mathematica_results.json"

OPERATIONS = ["Expand", "Together", "Cancel", "Factor", "D"]


def _random_rational(rng: random.Random, depth: int, syms):
    if depth == 0 or rng.random() < 0.25:
        r = rng.random()
        if r < 0.55:
            return rng.choice(syms)
        if r < 0.85:
            return ws.number(rng.randint(-4, 4))
        if r < 0.95:
            return ws.rational(rng.randint(-3, 3), rng.randint(1, 4))
        return ws.I
    op = rng.choice(["+", "+", "*", "*", "^", "/"])
    a = _random_rational(rng, depth - 1, syms)
    if op == "^":
        return a ** rng.randint(2, 4)
    b = _random_rational(rng, depth - 1, syms)
    if op == "+":
        return a + b
    if op == "*":
        return a * b
    if b == 0:
        return a
    return a / b


def _random_transcendental(rng: random.Random, depth: int, syms):
    base = _random_rational(rng, depth, syms)
    fn = rng.choice([ws.sin, ws.exp, ws.log, ws.cos, ws.atan, ws.sqrt])
    inner = _random_rational(rng, 1, syms)
    try:
        return base * fn(inner) + _random_rational(rng, 1, syms)
    except ws.errors.WolfSymbError:
        return base


def wolfsymb_result(op: str, e):
    x = ws.symbol("x")
    return {
        "Expand": ws.expand,
        "Together": ws.together,
        "Cancel": ws.cancel,
        "Factor": ws.factor,
        "D": lambda v: ws.diff(v, x),
    }[op](e)


def generate(n_per_op: int = 1000, seed: int = 20261022):
    rng = random.Random(seed)
    syms = list(ws.symbols("x y z"))
    cases = []
    for op in OPERATIONS:
        made = 0
        while made < n_per_op:
            try:
                e = (_random_transcendental if op == "D" and made % 2 else _random_rational)(rng, 4, syms)
                if e.is_number() or ws.describe(e)["unique_nodes"] < 7:
                    continue
                if "Log[0]" in ws.to_mathematica(e):
                    continue  # log(0) is a singular value (Mathematica evaluates it to -Infinity)
                wolfsymb_result(op, e)
            except ws.errors.WolfSymbError:
                continue
            cases.append({"id": len(cases), "op": op, "input": ws.to_mathematica(e)})
            made += 1
    return cases


def wolfram_program(cases) -> str:
    """A Wolfram Language expression that returns the results as a JSON string."""
    items = ", ".join(
        "{%d, %s, %s}" % (c["id"], c["op"] if c["op"] != "D" else "Function[e, D[e, x]]",
                          json.dumps(c["input"]))
        for c in cases
    )
    return (
        "ExportString[Map[<|\"id\" -> #[[1]], \"output\" -> ToString[#[[2]][ToExpression[#[[3]]]], InputForm]|> &, "
        "{" + items + "}], \"JSON\", \"Compact\" -> True]"
    )


def main(argv):
    if argv[1:] == ["generate"]:
        cases = generate()
        CASES.write_text(json.dumps(cases, indent=1))
        (HERE / "cases.wl").write_text(wolfram_program(cases))
        print(f"wrote {len(cases)} cases to {CASES} and the program to cases.wl")
        return 0
    print(__doc__)
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
