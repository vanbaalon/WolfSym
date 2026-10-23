"""Differential tests of asymptotic expansions with Gamma, polygamma and zeta.

    python -m tests.differential.mathematica_asymptotic generate
writes asymptotic_cases.json and asymptotic_cases.wl; evaluate the .wl
program in a Wolfram kernel and save its JSON output as
asymptotic_results.json. Truncations are compared numerically at points
where the expansions are evaluated exactly (they are the same truncation).
"""

from __future__ import annotations

import json
import random
import sys
from pathlib import Path

import wolfsymb as ws

HERE = Path(__file__).parent
CASES = HERE / "asymptotic_cases.json"
RESULTS = HERE / "asymptotic_results.json"

u, eps = ws.symbols("u eps")


def generate(seed=20261024):
    rng = random.Random(seed)
    m = ws.to_mathematica
    shifts = [ws.rational(1, 2), ws.I / 2, ws.number(2), ws.rational(-1, 3), 1 + ws.I, ws.rational(3, 4)]
    cases = []
    for _ in range(12):
        a, b = rng.sample(shifts, 2)
        f = ws.gamma(u + a) / ws.gamma(u + b)
        cases.append({"id": len(cases), "input": m(f), "var": "u", "point": "Infinity", "order": 4})
    for k in (1, 2, 3):
        cases.append({"id": len(cases), "input": m(ws.gamma(k * u)), "var": "u", "point": "Infinity", "order": 3})
    for mm in range(4):
        f = ws.parse(f"polygamma({mm}, u + 1/2)")
        cases.append({"id": len(cases), "input": m(f), "var": "u", "point": "Infinity", "order": 6})
    for f in [ws.zeta(1 + eps), ws.zeta(1 + eps) * ws.gamma(eps), ws.zeta(1 + 2 * eps) / ws.zeta(1 + eps)]:
        cases.append({"id": len(cases), "input": m(f), "var": "eps", "point": "0", "order": 3})
    return cases


def wolfram_program(cases) -> str:
    items = []
    for c in cases:
        expr = f"Normal[Series[{c['input']}, {{{c['var']}, {c['point']}, {c['order']}}}]]"
        items.append(f"<|\"id\" -> {c['id']}, \"output\" -> ToString[{expr}, InputForm]|>")
    return "ExportString[{" + ",\n".join(items) + "}, \"JSON\", \"Compact\" -> True]"


def main(argv):
    if argv[1:] == ["generate"]:
        cases = generate()
        CASES.write_text(json.dumps(cases, indent=1))
        (HERE / "asymptotic_cases.wl").write_text(wolfram_program(cases))
        print(f"wrote {len(cases)} cases")
        return 0
    print(__doc__)
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
