"""Differential tests of factorisation and gcd over Q(i) against Mathematica.

    python -m tests.differential.mathematica_gaussian generate
writes gaussian_cases.json and gaussian_cases.wl; evaluate the .wl program in
a Wolfram kernel and save its JSON output as gaussian_results.json.
"""

from __future__ import annotations

import json
import random
import sys
from pathlib import Path

import wolfsymb as ws

HERE = Path(__file__).parent
CASES = HERE / "gaussian_cases.json"
RESULTS = HERE / "gaussian_results.json"

x, y, z = ws.symbols("x y z")


def _gauss(rng):
    return ws.number(rng.randint(-3, 3)) + rng.randint(-3, 3) * ws.I


def _factor_poly(rng, syms, deg):
    e = ws.number(0)
    for _ in range(rng.randint(2, 3)):
        m = ws.number(1)
        for v in syms:
            m = m * v ** rng.randint(0, deg)
        e = e + _gauss(rng) * m
    return e


def generate(n=150, seed=20261024):
    rng = random.Random(seed)
    m = ws.to_mathematica
    cases = []
    while len(cases) < n:
        syms = rng.choice([[x], [x, y], [x, y, z]])
        parts = [_factor_poly(rng, syms, 2) for _ in range(rng.randint(2, 3))]
        if any(ws.expand(p).is_number() for p in parts):
            continue
        e = ws.expand(parts[0] * parts[1] ** rng.randint(1, 2) * (parts[2] if len(parts) > 2 else 1))
        cases.append({"id": len(cases), "op": "FactorList", "input": m(e)})
        a = ws.expand(parts[0] * parts[1])
        b = ws.expand(parts[0] * _factor_poly(rng, syms, 2))
        cases.append({"id": len(cases), "op": "GCD", "a": m(a), "b": m(b)})
    # Real polynomials that split only over Q(i).
    for k in range(10):
        e = ws.expand((x**2 + (k + 1) ** 2) * (x**2 + y**2) ** (k % 2 + 1) * (x - k))
        cases.append({"id": len(cases), "op": "FactorList", "input": m(e), "gaussian": True})
    return cases


def wolfram_program(cases) -> str:
    items = []
    for c in cases:
        if c["op"] == "FactorList":
            expr = f"FactorList[{c['input']}, GaussianIntegers -> True]"
        else:
            expr = f"PolynomialGCD[{c['a']}, {c['b']}, Extension -> I]"
        items.append(f"<|\"id\" -> {c['id']}, \"output\" -> ToString[{expr}, InputForm]|>")
    return "ExportString[{" + ",\n".join(items) + "}, \"JSON\", \"Compact\" -> True]"


def main(argv):
    if argv[1:] == ["generate"]:
        cases = generate()
        CASES.write_text(json.dumps(cases, indent=1))
        (HERE / "gaussian_cases.wl").write_text(wolfram_program(cases))
        print(f"wrote {len(cases)} cases")
        return 0
    print(__doc__)
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
