"""Differential tests of the search tools against Mathematica.

    python -m tests.differential.mathematica_tools generate
writes tools_cases.json and tools_cases.wl; evaluate the .wl program in a
Wolfram kernel and save its JSON output as tools_results.json.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import wolfsymb as ws

from .mathematica import _random_rational  # same generator as the algebra cases

HERE = Path(__file__).parent
CASES = HERE / "tools_cases.json"
RESULTS = HERE / "tools_results.json"

OPS = {
    "Apart": "Function[e, Apart[e, x]]",
    "Collect": "Function[e, Collect[e, x]]",
    # LeafCount of WolfSymb's own structure: the held FullForm, not re-evaluated.
    "LeafCount": "Function[ff, LeafCount[ToExpression[ff, InputForm, Hold]] - 1]",
    "Numerator": "Function[e, Numerator[Together[e]]]",
    "Denominator": "Function[e, Denominator[Together[e]]]",
}


def generate(n_per_op=200, seed=20261024):
    import random

    rng = random.Random(seed)
    syms = list(ws.symbols("x y z"))
    cases = []
    for op in OPS:
        made = 0
        while made < n_per_op:
            e = _random_rational(rng, 4, syms)
            if e.is_number() or ws.describe(e)["unique_nodes"] < 6:
                continue
            if op in ("Apart", "Numerator", "Denominator") and "I" in ws.to_text(e):
                continue  # Q(i) partial fractions and Gaussian normalisation differ by design
            text = ws.to_mathematica(e, full_form=True) if op == "LeafCount" else ws.to_mathematica(e)
            cases.append({"id": len(cases), "op": op, "input": text})
            made += 1
    return cases


def wolfram_program(cases) -> str:
    items = ", ".join("{%d, %s, %s, %s}" % (c["id"], OPS[c["op"]], json.dumps(c["input"]),
                                            "True" if c["op"] == "LeafCount" else "False") for c in cases)
    return ("ExportString[Map[<|\"id\" -> #[[1]], \"output\" -> ToString[If[#[[4]], #[[2]][#[[3]]], "
            "#[[2]][ToExpression[#[[3]]]]], InputForm]|> &, {" + items + "}], \"JSON\", \"Compact\" -> True]")


def main(argv):
    if argv[1:] == ["generate"]:
        cases = generate()
        CASES.write_text(json.dumps(cases, indent=1))
        (HERE / "tools_cases.wl").write_text(wolfram_program(cases))
        print(f"wrote {len(cases)} cases")
        return 0
    print(__doc__)
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
