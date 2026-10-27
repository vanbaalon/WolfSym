"""CAD and real quantifier elimination (core plan C5b). Decompositions are checked against their input formula at
random rational points (30-digit balls; points within 1e-20 of a boundary are skipped); quantifier elimination
against Mathematica's Resolve results (tests/differential/cad/ proves all 29 corpus rows equivalent there)."""
import random

import pytest

from wolfsymb import evaluate, parse, rational, substitute, symbol
from wolfsymb.cad import (cylindrical_decomposition, decompose, find_instance_real, reduce_real, resolve_real,
                          solve_always)
from wolfsymb.algebraic import to_algnum
from wolfsymb.script import run_text

x, y, z, a, b, c = (symbol(s) for s in "xyzabc")


class _Boundary(Exception):
    pass


def _roots_to_rationals(e):
    """root objects by 40-digit rationals (evaluate has no numerical value for root yet, plan §6)."""
    from fractions import Fraction
    from wolfsymb import api
    for r in _roots_in(e):
        q = Fraction(to_algnum(r).enclosure(40)[0])
        e = api.replace(e, r, rational(q.numerator, q.denominator))
    return e


def _roots_in(e):
    from wolfsymb.algebraic import is_root
    if e.kind in ("number", "symbol", "constant"):
        return set()
    return {e} if is_root(e) else set().union(set(), *[_roots_in(t) for t in e.args])


def _num(e, pt):
    v = complex(evaluate(substitute(_roots_to_rationals(e), pt), backend="arb", digits=30))
    if abs(v) < 1e-20:
        raise _Boundary
    return v.real


def truth(f, pt):
    """Truth of a quantifier-free formula at a rational point."""
    if f.kind != "call":
        raise TypeError(f)
    n = f.name
    if n in ("true", "false"):
        return n == "true"
    if n == "and":
        return all(truth(g, pt) for g in f.args)
    if n == "or":
        return any(truth(g, pt) for g in f.args)
    if n == "not":
        return not truth(f.args[0], pt)
    d = _num(f.args[0] - f.args[1], pt)
    return {"lt": d < 0, "le": d <= 0, "eq": False, "ne": True}[n]


def exact_truth(f, pt):
    """Truth at a point with algebraic coordinates, every sign decided by exact qqbar arithmetic."""
    n = f.name
    if n == "and":
        return all(exact_truth(g, pt) for g in f.args)
    if n == "or":
        return any(exact_truth(g, pt) for g in f.args)
    s = to_algnum(substitute(f.args[0] - f.args[1], pt)).sign()
    return {"lt": s < 0, "le": s <= 0, "eq": s == 0, "ne": s != 0}[n]


def same_set(f, g, vs, n=300, seed=1):
    rng = random.Random(seed)
    checked = 0
    for _ in range(n):
        pt = {v: rational(rng.randint(-250, 250), rng.choice([37, 64, 101])) for v in vs}
        try:
            assert truth(f, pt) == truth(g, pt), (pt, f, g)
            checked += 1
        except _Boundary:
            continue
    assert checked > n // 2


DECOMPOSITIONS = [
    ("x^2 + y^2 < 1", "x y"),
    ("x^2 + y^2 <= 1", "x y"),
    ("x*y > 1 && x + y < 4", "x y"),
    ("(x^2 + y^2 - 1)*(x - y) < 0", "x y"),          # wrong before the merge fix (cells merged across x = 1/sqrt(2))
    ("y^2 < x^3 && x < 2", "x y"),
    ("x^2 + y^2 < 4 && (x - 1)^2 + y^2 > 1", "x y"),
    ("(x^2 - y)*(y - x - 1) > 0 || x^2 + y^2 < 1/4", "x y"),
    ("x^2 + y^2 + z^2 < 1", "x y z"),
    ("z^2 < x*y && x^2 + y^2 < 1", "x y z"),
]


@pytest.mark.parametrize("f,vs", DECOMPOSITIONS)
def test_decomposition_equals_formula(f, vs):
    F = parse(f)
    V = [symbol(v) for v in vs.split()]
    same_set(cylindrical_decomposition(F, V), F, V)


def test_disc_form():
    assert str(cylindrical_decomposition(parse("x^2 + y^2 < 1"), [x, y])) == \
        "-1 < x && x < 1 && y < sqrt(1 - x^2) && -sqrt(1 - x^2) < y"
    assert str(reduce_real(parse("x^2 + y^2 < 1 && x + y > 2"), [x, y])) == "false"


def test_cells_have_exact_samples():
    cells = decompose(parse("x^2 + y^2 < 1"), [x, y])
    assert len(cells) == 13 and sum(cl.truth for cl in cells) == 1
    assert all(len(cl.sample) == 2 for cl in cells)


# Mathematica Resolve results (15.0.1), in WolfSymb syntax
QE = [
    ("a*x^2 + b*x + c > 0", [("forAll", [x])], [a, b, c], "eq(a, 0) && eq(b, 0) && c > 0 || a > 0 && 4*a*c - b^2 > 0"),
    ("eq(x^2 + a*x + 1, 0)", [("exists", [x])], [a], "a <= -2 || a >= 2"),
    ("x^2 + a*x + b >= 0", [("forAll", [x])], [a, b], "a^2 - 4*b <= 0 && b >= 0"),
    ("eq(x^2 + y^2, 1) && eq(x + y, a)", [("exists", [x, y])], [a], "-sqrt(2) <= a && a <= sqrt(2)"),
    # wrong sign of the bound before the fix (sqrt(-a^3) had been written a*sqrt(-a))
    ("eq(x^3 + a*x + b, 0) && x > 0", [("exists", [x])], [a, b],
     "a < 0 && b <= 2*sqrt(-a^3)/(3*sqrt(3)) || a >= 0 && b < 0"),
    ("x^2 + y^2 >= 2*a*x*y", [("forAll", [x, y])], [a], "-1 <= a && a <= 1"),
    # wrong before the merge fix
    ("x^4 + a*x^2 + b > 0", [("forAll", [x])], [a, b], "a^2 - 4*b < 0 && b > 0 || a > 0 && b > 0"),
]


@pytest.mark.parametrize("f,prefix,free,expected", QE)
def test_quantifier_elimination_matches_mathematica(f, prefix, free, expected):
    same_set(resolve_real(parse(f), prefix, free=free), parse(expected), free, n=200)


def test_closed_sentences():
    assert str(resolve_real(parse("x*y^2 >= 0"), [("exists", [x]), ("forAll", [y])])) == "true"
    assert str(resolve_real(parse("eq(y^2, x + a)"), [("forAll", [x]), ("exists", [y])], free=[a])) == "false"


@pytest.mark.parametrize("f,vs", [
    ("eq(x^2 + y^2, 1) && x*y > 1/4", "x y"),
    ("eq(x^3 + y^3, 1) && x > 1", "x y"),
    ("x^2 + y^2 + z^2 < 1 && x + y + z > 3/2", "x y z"),
    ("eq(x^2 - 2, 0) && eq(y^2 - 3*x, 0) && y > 0", "x y"),
])
def test_find_instance_witness_is_exact(f, vs):
    V = [symbol(v) for v in vs.split()]
    (w,) = find_instance_real(parse(f), V)
    assert exact_truth(parse(f), w)


def test_find_instance_none():
    assert find_instance_real(parse("x^2 + y^2 < 0"), [x, y]) == []


def test_solve_always():
    assert solve_always([parse("a*x + b - 2*x - 3")], [x]) == [{a: 2, b: 3}]
    assert solve_always([parse("a*x^2 + b*x + c")], [x]) == [{a: 0, b: 0, c: 0}]


def test_script_names(capsys):
    run_text('cylindricalDecomposition({x^2 + y^2 = 1, x > 0}, {x, y})\n'
             'resolve(x^2 + a*x + 1 = 0, {{"exists", {x}}})\n'
             'solveAlways(a*x + b = 2*x + 3, {x})')
    out = capsys.readouterr().out
    assert "2 <= a || a <= -2" in out and "a: 2" in out and "sqrt(1 - x^2)" in out
