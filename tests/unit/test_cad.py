"""CAD and real quantifier elimination (core plan C5b). Decompositions are checked against their input formula at
random rational points (30-digit balls; points within 1e-20 of a boundary are skipped); quantifier elimination
against Mathematica's Resolve results (tests/differential/cad/ proves all 65 corpus rows equivalent there); the
cells of decompositions with equations are checked at their exact samples with qqbar arithmetic."""
import random

import pytest

from wolfsymb import evaluate, parse, rational, substitute, symbol
from wolfsymb.cad import (cylindrical_decomposition, decompose, find_instance_real, reduce_real, resolve_real,
                          solve_always)
from wolfsymb.algebraic import to_algnum
from wolfsymb.script import run_text

x, y, z, a, b, c, w, g, k, v = (symbol(s) for s in "xyzabcwgkv")


class _Boundary(Exception):
    pass


class _Undefined(Exception):
    """A bound that is not defined at the point (only allowed in a conjunction that is false there)."""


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


def _indexed_in(e):
    if e.kind in ("number", "symbol", "constant"):
        return set()
    if e.kind == "call" and e.name == "indexedRoot":
        return {e}
    return set().union(set(), *[_indexed_in(t) for t in e.args])


def _indexed_to_rationals(e, pt):
    """indexedRoot(p, v, j) at the point: the j-th real root of the rational polynomial p(pt, v), as a 40-digit
    rational (points where it is a multiple root are skipped)."""
    from fractions import Fraction
    from math import lcm
    from wolfsymb import api
    from wolfsymb._core import AlgNum
    for r in _indexed_in(e):
        p, v, j = r.args
        cs = api.coefficients(substitute(p, {s: q for s, q in pt.items() if str(s) != str(v)}), v)
        fr = [Fraction(cs[i].to_python()) if i in cs else Fraction(0) for i in range(max(cs) + 1)]
        while fr and fr[-1] == 0:
            fr.pop()
        if len(fr) < 2:
            raise _Undefined
        L = lcm(*[q.denominator for q in fr])
        roots = AlgNum.all_roots([str(int(q * L)) for q in fr])
        if len(roots) < len(fr) - 1:
            raise _Boundary
        real = sorted((t for t in roots if t.is_real()), key=lambda t: Fraction(t.enclosure(40)[0]))
        if int(j.to_python()) > len(real):
            raise _Undefined
        q = Fraction(real[int(j.to_python()) - 1].enclosure(40)[0])
        e = api.replace(e, r, rational(q.numerator, q.denominator))
    return e


def _num(e, pt):
    v = complex(evaluate(substitute(_roots_to_rationals(_indexed_to_rationals(e, pt)), pt), backend="arb", digits=30))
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
        undefined = False
        for g in f.args:
            try:
                if not truth(g, pt):
                    return False
            except _Undefined:
                undefined = True
        if undefined:
            raise _Undefined
        return True
    if n == "or":
        return any(truth(g, pt) for g in f.args)
    if n == "not":
        return not truth(f.args[0], pt)
    try:
        d = _num(f.args[0] - f.args[1], pt)
    except (ValueError, ZeroDivisionError) as ex:
        raise _Undefined from ex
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
    # wave 6 (validated-numerics lifting in C++)
    ("x*y*z > 1 && x^2 + y^2 + z^2 < 4", "x y z"),       # degenerate stacks over Q(alpha), exact gcds there
    ("(x^2 + y^2)^2 < 2*(x^2 - y^2)", "x y"),           # lemniscate: double roots at the node
    ("x^3 - 3*x*y^2 > 1/2", "x y"),
    ("x*y > 1 && y*z > 1 && x*z < 2", "x y z"),
    ("x + y + z + w < 1 && x > 0 && y > 0 && z > 0 && w > 0", "x y z w"),
    ("x^2 + y^2 + z^2 + w^2 < 1", "x y z w"),
    ("1 - a^2 > 0 && 1 + 2*a*b*c - a^2 - b^2 - c^2 > 0", "a b c"),
]


@pytest.mark.parametrize("f,vs", DECOMPOSITIONS)
def test_decomposition_equals_formula(f, vs):
    F = parse(f)
    V = [symbol(v) for v in vs.split()]
    same_set(cylindrical_decomposition(F, V), F, V)


def test_four_variables_two_irrational_coordinates():
    # stacks over samples with two irrational coordinates (D5 tower Q(alpha)[beta]/(phi) with splitting); the Python
    # exact path took 0.3 s here
    F = parse("x*y*z*w > 1 && x^2 + y^2 + z^2 + w^2 < 5")
    V = [x, y, z, w]
    same_set(cylindrical_decomposition(F, V), F, V, n=200)


# formulas with equations: every cell's truth is checked at its exact sample
EXACT_CELLS = [
    ("eq(x^2 + y^2, 1) && x > 0", "x y"),
    ("eq(y^2, x^3 - x)", "x y"),
    ("eq(y^2, x^2*(x + 1))", "x y"),
    ("eq(x^3 + y^3 - 3*x*y, 0)", "x y"),
    ("eq(x^2 + y^2, 1) && eq(y^2, x^3)", "x y"),          # the non-lifted y^2 - x^3 vanishes on equation sections
    ("eq(x^2 + y^2 + z^2, 1) && x + y + z > 0", "x y z"),
    ("eq(z^2, x^2 + y^2) && z > 0 && x + y + z < 2", "x y z"),
]


@pytest.mark.parametrize("f,vs", EXACT_CELLS)
def test_cells_true_at_exact_samples(f, vs):
    F = parse(f)
    V = [symbol(v) for v in vs.split()]
    cells = decompose(F, V)
    assert any(cl.truth for cl in cells)
    for cl in cells:
        assert exact_truth(F, dict(zip(V, cl.sample))) == cl.truth, cl


def test_output_forms():
    # a section over a point is written as a value (Mathematica style), cells grouped by the outer condition
    assert str(cylindrical_decomposition(parse("eq(x^2 + y^2, 1) && x > 0"), [x, y])) == \
        "eq(0, y) && eq(1, x) || 0 < x && x < 1 && (eq(y, sqrt(1 - x^2)) || eq(y, -sqrt(1 - x^2)))"
    # Reduce style: symmetric bounds as |a| <= c, two open pieces around a point as !=
    assert str(resolve_real(parse("eq(x^2 + y^2, 1) && eq(x + y, a)"), [("exists", [x, y])], free=[a])) == \
        "abs(a) <= sqrt(2)"
    r = resolve_real(parse("eq(a*x^2 + b*x + c, 0)"), [("exists", [x])], free=[a, b, c])
    assert "!=" in str(r) or "ne(" in str(r)
    same_set(r, parse("eq(a, 0) && (b > 0 || b < 0 || eq(c, 0)) || b^2 - 4*a*c >= 0 && (a > 0 || a < 0)"),
             [a, b, c], n=200)
    # binomial roots as radicals, simple sector samples
    (wit,) = find_instance_real(parse("eq(x^3 + y^3, 1) && x > 1"), [x, y])
    assert str(wit[y]) == "-7^(1/3)"
    (wit,) = find_instance_real(parse("x^2 + y^2 + z^2 < 1 && x + y + z > 3/2"), [x, y, z])
    assert all(v.kind == "number" and len(str(v)) <= 4 for v in wit.values())


def test_not_well_oriented_inputs_use_lazard():
    # k y^2 + 2 g x y + k x^2 vanishes identically over g = k = 0 (a cell of positive dimension in (g, k, x)): not
    # well oriented for McCallum; the Lazard projection is complete (before wave 7: Collins-Hong fallback)
    r = resolve_real(parse("k*x^2 + 2*g*x*y + k*y^2 >= 0"), [("forAll", [x, y])], free=[g, k])
    same_set(r, parse("k >= g && k >= -g"), [g, k], n=200)
    r = resolve_real(parse("a*x^2 + 2*b*x*y + c*y^2 > 0 || (eq(x, 0) && eq(y, 0))"), [("forAll", [x, y])],
                     free=[a, b, c])
    same_set(r, parse("a > 0 && a*c - b^2 > 0"), [a, b, c], n=200)
    # x y + z w - 1 vanishes identically over the curve x y = 1, z = 0: 4.9 s and 60000 cells with Collins-Hong,
    # about 2900 nodes with Lazard (Mathematica 64 ms)
    from wolfsymb import cad
    F = parse("x^3 + y^3 + z^3 + w^3 < 1 && x*y + z*w > 1")
    eng = cad._Engine(F, [x, y, z, w], use_ec=False)
    eng.core.build(4)
    assert eng.core.stats()["nodes"] < 5000
    same_set(cylindrical_decomposition(F, [x, y, z, w]), F, [x, y, z, w], n=120)


# a projection factor vanishes identically over a point below the last level: its Lazard residue (a derivative in
# the lower variables) gives the sections that keep the cells Lazard invariant
LAZARD = [
    ("(x*z - y)*w > 0 && x^2 + y^2 + z^2 + w^2 < 4", "x y z w"),
    ("(x*z + y*z - x)*w + z > 1 && w^2 < 2", "x y z w"),
    ("(x^2*z + y^2*z - y)*w > x && w < z", "x y z w"),
    ("eq((x*z - y)*w, 1) && x + y + z > 0", "x y z w"),
]


@pytest.mark.parametrize("f,vs", LAZARD)
def test_lazard_residues(f, vs):
    from wolfsymb import cad
    F = parse(f)
    V = [symbol(v) for v in vs.split()]
    eng = cad._Engine(F, V, use_ec=False)
    eng.core.build(len(V), False)
    assert eng.core.stats()["lazard"] >= 1
    same_set(cylindrical_decomposition(F, V), F, V, n=150)


# closed formulas decided by the cylindrical algebraic covering, against the full CAD
DECISIONS = [
    ("x^2 + y^2 + z^2 >= x*y + y*z + z*x", [("forAll", "x y z")], True),
    ("eq(x^2 + y^2 + z^2, 1) && x*y*z > 1/5", [("exists", "x y z")], False),
    ("eq(x^2 + y^2 + z^2, 1) && x*y*z > 1/6", [("exists", "x y z")], True),
    ("x^4*y^2 + x^2*y^4 - 3*x^2*y^2 + 1 >= 0", [("forAll", "x y")], True),
    ("x*y^2 >= 0", [("exists", "x"), ("forAll", "y")], True),
    ("eq(y^2, x + a)", [("forAll", "a x"), ("exists", "y")], False),
    ("eq(x^2 + y^2, 1) && eq(z^2 + w^2, 1) && x*z + y*w > 1", [("exists", "x y z w")], False),
    # exists-forall over six coefficients: 0.26 s as a CAD, about 1 ms as a covering (generic samples after a
    # projection factor vanished identically over the first, all-zero, sample)
    ("a*x^2 + 2*b*x*y + c*y^2 + 2*d*x + 2*e*y + f > 0", [("exists", "a b c d e f"), ("forAll", "x y")], True),
]


@pytest.mark.parametrize("f,prefix,expected", DECISIONS)
def test_covering_decisions(f, prefix, expected):
    from wolfsymb import cad
    pre = [(q, [symbol(v) for v in vs.split()]) for q, vs in prefix]
    assert str(resolve_real(parse(f), pre)) == ("true" if expected else "false")
    V = [v for _q, vs in pre for v in vs]
    quant = ["E" if q == "exists" else "A" for q, vs in pre for _v in vs]
    r = cad._cover(cad._Formula(parse(f), V), V, quant)
    assert r is not None and r[0] == expected
    if len(V) <= 5:
        eng = cad._Engine(parse(f), V, quant=quant)
        assert eng.core.decide_root() == expected


@pytest.mark.parametrize("f,vs", [
    ("x*y + z*w > 1 && x^3 + y^3 + z^3 + w^3 < 1 && x + y + z + w > 1", "x y z w"),
    ("eq(x^2 + y^2 + z^2 + w^2 + v^2, 1) && x*y*z*w*v > 1/400", "x y z w v"),
    ("x^2 + y^2 + z^2 + w^2 + v^2 < 1 && x + y + z + w + v > 2", "x y z w v"),
    ("eq(x^5 + y^5 - 5*x*y, 1) && x > 2", "x y"),
])
def test_covering_witnesses(f, vs):
    V = [symbol(s) for s in vs.split()]
    (wit,) = find_instance_real(parse(f), V)
    assert exact_truth(parse(f), wit)


@pytest.mark.parametrize("f,vs", [
    ("x*y > 1 && x + y < 2 && x > 0", "x y"),
    ("x^2 + y^2 + z^2 + w^2 < 1 && x + y + z + w > 2", "x y z w"),
    ("eq(x^4 + y^4, 1) && x^2 + y^2 > 3/2", "x y"),
    ("eq(x*y*z*w, 1) && x + y + z + w < 4 && x > 0 && y > 0 && z > 0", "x y z w"),
])
def test_covering_no_instance(f, vs):
    V = [symbol(s) for s in vs.split()]
    assert find_instance_real(parse(f), V) == []
    assert str(cylindrical_decomposition(parse(f), V)) == "false"


def test_linear_elimination_in_existential_blocks():
    m, s = symbol("m"), symbol("s")
    f = parse("eq(s, x + y) && x > m && y > m && eq(x*y, 1)")
    r = resolve_real(f, [("exists", [x, y])], free=[m, s])
    assert "y" not in str(r) and "x" not in str(r)
    same_set(r, parse("(m < 1 && s >= 2 && (m <= 0 || m*s < m^2 + 1)) || (m < -1 && s <= -2 && m*s < m^2 + 1)"),
             [m, s], n=200)


def test_equational_constraint_with_quantifiers():
    # the non-lifted x^2 + y^2 - 1 vanishes at a sector sample of the equation x + y = a: the conjunction is
    # decided by the equation first (before: an exact sign callback)
    r = resolve_real(parse("eq(x^2 + y^2, 1) && eq(x + y, a)"), [("forAll", [x]), ("exists", [y])], free=[a])
    assert str(r) == "false"
    r = resolve_real(parse("eq(x^2 + y^2 + z^2, 1) && x + y + z > a"), [("exists", [x, y, z])], free=[a])
    same_set(r, parse("a < sqrt(3)"), [a], n=100)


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


# ---------------------------------------------------------------------------------------------------- wave 8

def test_projection_honours_the_deadline():
    """The fuzz-found 5-variable input whose CAD projection ran for minutes inside single FLINT discriminants: a
    2 s limit gives the coded budget error (or an answer) within 2.5 s."""
    import time
    from wolfsymb import api
    from wolfsymb.errors import WolfSymbError
    f = parse("v^2 + z^2 + x^2 + y^2 + w^2 < 1 && x*y*z*v*w - 1/2 > 0 && x^2*z - 2*w - 3*y^2 > 0 && w^3 - w < y")
    t = time.perf_counter()
    try:
        with api.time_limit(2):
            find_instance_real(f, [x, y, z, w, v])
    except WolfSymbError as ex:
        assert getattr(ex, "code", "E_BUDGET_TIME") in ("E_BUDGET_TIME", "E_BUDGET_EXPANSION")
    assert time.perf_counter() - t < 2.5


@pytest.mark.parametrize("f,free,qv,want", [
    ("eq(a*x + b*y, 1) && x^2 + y^2 < 1", "a b", "x y", "1 < a^2 + b^2"),               # nw03
    ("eq(a*x + b*y + c, 0) && eq(x^2 + y^2, 1)", "a b c", "x y", "0 <= a^2 + b^2 - c^2"),  # nw06
])
def test_virtual_substitution_answers(f, free, qv, want):
    out = resolve_real(parse(f), [("exists", [symbol(s) for s in qv.split()])], free=[symbol(s) for s in free.split()])
    assert str(out) == str(parse(want))


@pytest.mark.parametrize("f,free,qv", [
    ("eq(a*x + b*y, 1) && x^2 + y^2 < 1", "a b", "x y"),
    ("eq(a*x + b*y + c, 0) && eq(x^2 + y^2, 1)", "a b c", "x y"),
    ("x^2 + y^2 < 1 && a*x + b*y > 1", "a b", "x y"),
    ("eq(x^2 + y^2, r^2) && eq((x - d)^2 + y^2, s^2)", "d r s", "x y"),
    ("eq(a*x + b*y, c) && eq(d*x - y, 0) && x > 0", "a b c d", "x y"),
    ("eq(x^2 + a*y^2, 1) && eq(x + y, b)", "a b", "x y"),
    ("eq(a*x^2 + b*x + c, 0)", "a b c", "x"),
    ("eq(s, x + y) && x > m && y > m && eq(x*y, 1)", "m s", "x y"),
])
def test_virtual_substitution_is_exact(f, free, qv):
    """The answer at rational parameter points equals the exact decision of the specialised closed formula."""
    from fractions import Fraction
    from wolfsymb import api
    rng = random.Random(7)
    F = parse(f)
    fv = [symbol(s) for s in free.split()]
    pre = [("exists", [symbol(s) for s in qv.split()])]
    out = resolve_real(F, pre, free=fv)
    for k in range(25):
        pt = {p: api.number(Fraction(rng.randint(-4, 4), rng.choice([1, 2, 3])) if k > 5 else rng.choice([-1, 0, 1]))
              for p in fv}
        want = resolve_real(substitute(F, pt), pre, free=[])
        got = substitute(out, pt)
        if str(got) not in ("true", "false"):
            got = resolve_real(got, [], free=[])
        assert str(got) == str(want), (pt, out)


def test_virtual_substitution_gives_way_above_degree_two():
    # x^3: the decomposition answers (as before)
    out = resolve_real(parse("eq(x^3 + a*x + b, 0) && x > 0 && eq(y, x)"), [("exists", [x, y])], free=[a, b])
    assert out is not None and str(out) not in ("true", "false")


def test_closed_formula_after_linear_elimination():
    # every quantified variable is eliminated by the linear equations: the number is decided directly
    assert str(resolve_real(parse("eq(2*y + 1, 0) && eq(x - 3, 0) && x + y > 2"), [("exists", [x, y])], free=[])) == "true"
    assert str(resolve_real(parse("eq(2*y + 1, 0) && eq(x - 3, 0) && x + y > 3"), [("exists", [x, y])], free=[])) == "false"


def test_substituted_bound_is_evaluated():
    # hd05: over a = -2 the bounding polynomial is b^3 (3125 b^3 - 46656); its roots are written exactly
    out = str(resolve_real(parse("x^6 + a*x^3 + b*x + 1 > 0"), forall=[x], free=[a, b]))
    assert "3125*b^6 - 46656*b^3" not in out.replace(" ", "")
