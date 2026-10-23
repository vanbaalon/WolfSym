"""Differential tests of the algebra layer against Mathematica.

    python -m tests.differential.mathematica_algebra generate
writes algebra_cases.json and algebra_cases.wl; evaluate the .wl program in a
Wolfram kernel and save its JSON output as algebra_results.json.

Cases:
  GB      reduced Groebner basis over Q(i)(parameters), lex order
  Reduce  remainder of a polynomial modulo that basis (unique over the field)
  Member  (numerator - denominator * ours) lies in the ideal, for rational elements
  Branch  the explicit root with a given leading term, expanded at u -> Infinity
  Graded  weighted expansion via a grading variable
"""

from __future__ import annotations

import json
import random
import sys
from fractions import Fraction
from pathlib import Path

import wolfsymb as ws

HERE = Path(__file__).parent
CASES = HERE / "algebra_cases.json"
RESULTS = HERE / "algebra_results.json"

x, y, a, b, u, g = ws.symbols("x y a b u g")


def _coef(rng):
    r = rng.random()
    c = ws.rational(rng.randint(-3, 3), rng.randint(1, 3))
    if r < 0.4:
        return c
    if r < 0.7:
        return c + rng.choice([a, b, a * b, a - 1])
    if r < 0.85:
        return c * rng.choice([a, b]) + rng.randint(-2, 2)
    return ws.number(rng.randint(-2, 2)) + rng.choice([ws.I, 2 * ws.I, ws.I / 2])


def _poly(rng, gens, deg, terms):
    e = ws.number(0)
    for _ in range(terms):
        m = ws.number(1)
        for v in gens:
            m = m * v ** rng.randint(0, deg)
        e = e + _coef(rng) * m
    return ws.expand(e)


def _system(rng):
    """A zero-dimensional system in x, y (triangular or generic)."""
    kind = rng.random()
    if kind < 0.5:
        f = x ** rng.randint(2, 3) + _poly(rng, [x], 1, 2) + _coef(rng)
        h = y ** rng.randint(2, 3) + _poly(rng, [x, y], 1, 3)
    else:
        f = x**2 + _poly(rng, [x, y], 1, 3)
        h = y**2 + _poly(rng, [x, y], 1, 3)
    return [ws.expand(f), ws.expand(h)]


def generate(n=80, seed=20261023):
    rng = random.Random(seed)
    m = ws.to_mathematica
    cases = []
    made = 0
    while made < n:
        rels = _system(rng)
        try:
            R = ws.quotient_ring([x, y], rels)
        except ws.errors.WolfSymbError:
            continue
        if R.trivial or R.dimension is None or R.dimension > 6:
            continue
        rel_text = [m(r) for r in rels]
        cases.append({"id": len(cases), "op": "GB", "relations": rel_text})
        e = _poly(rng, [x, y], 3, 4)
        cases.append({"id": len(cases), "op": "Reduce", "relations": rel_text, "input": m(e)})
        num = _poly(rng, [x, y], 2, 3)
        den = _poly(rng, [x, y], 1, 2) + rng.randint(1, 3)
        cases.append({"id": len(cases), "op": "Member", "relations": rel_text, "num": m(num), "den": m(den)})
        made += 1
    # Branches of random quadratics at u -> oo.
    for k in range(20):
        c2 = rng.choice([g, ws.number(1), g**2, 2 * g])
        c1 = -(u + rng.choice([ws.I / 2, -ws.I / 2, ws.number(1), ws.rational(1, 3)]))
        c0 = rng.choice([g, ws.number(1), g**2, -g])
        rel = c2 * x**2 + c1 * x + c0
        lead = rng.choice([u / c2, c0 / u])
        cases.append({"id": len(cases), "op": "Branch", "relation": m(rel), "leading": m(lead), "order": 4})
    # Weighted expansions.
    fs = [1 / (u - g**2), ws.exp(g * x) / (1 - x), ws.log(1 + g**2 / u) * u, 1 / (1 - g * x - x**2)]
    for k, f in enumerate(fs):
        cases.append({"id": len(cases), "op": "Graded", "input": m(f), "order": 3, "index": k})
    return cases


GRADED_WEIGHTS = [
    ({"g": Fraction(1, 2), "u": 1}, {"u": "oo"}),
    ({"g": 1, "x": 1}, {}),
    ({"g": Fraction(1, 2), "u": 1}, {"u": "oo"}),
    ({"g": 1, "x": 2}, {}),
]


def _graded_wl(c):
    weights, points = GRADED_WEIGHTS[c["index"]]
    subs = []
    for v, w in weights.items():
        tw = f"t^({w.numerator}/{w.denominator})" if isinstance(w, Fraction) else f"t^{w}"
        subs.append(f"{v} -> {v}/{tw}" if points.get(v) == "oo" else f"{v} -> {v}*{tw}")
    return (f"Normal[Series[({c['input']}) /. {{{', '.join(subs)}}}, {{t, 0, {c['order']}}}]] /. t -> 1")


def wolfram_program(cases) -> str:
    lines = []
    for c in cases:
        op = c["op"]
        if op in ("GB", "Reduce", "Member"):
            gb = f"GroebnerBasis[{{{', '.join(c['relations'])}}}, {{x, y}}, CoefficientDomain -> RationalFunctions, MonomialOrder -> Lexicographic]"
            if op == "GB":
                expr = gb
            elif op == "Reduce":
                expr = f"Last[PolynomialReduce[{c['input']}, {gb}, {{x, y}}, CoefficientDomain -> RationalFunctions, MonomialOrder -> Lexicographic]]"
            else:
                expr = f"{{{gb}, {c['num']}, {c['den']}}}"
        elif op == "Branch":
            # The explicit root whose ratio to the leading term tends to 1.
            expr = (f"Module[{{sols = x /. Solve[({c['relation']}) == 0, x]}}, Normal[Series[First[Select[sols, "
                    f"Limit[#/({c['leading']}), u -> Infinity] === 1 &]], {{u, Infinity, {c['order']}}}]]]")
        else:
            expr = _graded_wl(c)
        lines.append(f"<|\"id\" -> {c['id']}, \"output\" -> ToString[{expr}, InputForm]|>")
    return "ExportString[{" + ",\n".join(lines) + "}, \"JSON\", \"Compact\" -> True]"


def main(argv):
    if argv[1:] == ["generate"]:
        cases = generate()
        CASES.write_text(json.dumps(cases, indent=1))
        (HERE / "algebra_cases.wl").write_text(wolfram_program(cases))
        print(f"wrote {len(cases)} cases")
        return 0
    print(__doc__)
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
