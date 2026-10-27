"""Track C6b: asymptotic expansions in the exp-log scale and Newton-polygon branches of algebraic equations."""
import mpmath
import pytest

import wolfsymb as ws
from wolfsymb import api

x, y = ws.symbol("x"), ws.symbol("y")


def asy(text, point, n):
    return ws.asymptotic(ws.run(text, "mathematica"), x, point, n)


def test_nested_exponential_terms():
    r = asy("Exp[x+Exp[-x]]", ws.oo, 3)
    assert api.equivalent(r, ws.run("Exp[x] + 1 + Exp[-x]/2", "mathematica")) is True
    r = asy("Exp[Exp[x]]/Exp[Exp[x-Exp[-x]]]", ws.oo, 2)
    assert api.equivalent(r, ws.run("E - E Exp[-x]/2", "mathematica")) is True
    r = asy("Log[1+Exp[x]]", ws.oo, 3)
    assert api.equivalent(r, ws.run("x + Exp[-x] - Exp[-2x]/2", "mathematica")) is True


def test_power_log_matches_mathematica_values():
    assert api.equivalent(asy("Sqrt[x^2+x]", ws.oo, 4), ws.run("x + 1/2 - 1/(8x) + 1/(16 x^2)", "mathematica")) is True
    assert api.equivalent(asy("Exp[x]/(1+x)", 0, 3), ws.run("1 + x^2/2 - x^3/3", "mathematica")) is True
    assert api.equivalent(asy("1/Sin[x]^2", 0, 3), ws.run("x^-2 + 1/3 + x^2/15", "mathematica")) is True


def test_loglog_term():
    r = asy("Log[Log[x]]/x", ws.oo, 1)
    assert api.equivalent(r, ws.run("Log[Log[x]]/x", "mathematica")) is True


def test_error_is_small_numerically():
    f = ws.run("Log[x + Sqrt[x]]", "mathematica")
    s = ws.asymptotic(f, x, ws.oo, 3)
    for X in (50, 100, 200):
        a = api.evaluate(f, {x: ws.number(X)}, backend="arb", digits=30)
        b = api.evaluate(s, {x: ws.number(X)}, backend="arb", digits=30)
        assert abs(mpmath.mpf(a.real) - mpmath.mpf(b.real)) < 3.0 / X ** 1.5


def test_keyword_compatibility_with_api():
    r = ws.asymptotic(ws.run("x Sin[1/x]", "mathematica"), x, ws.oo, terms=2)
    assert api.equivalent(r, ws.run("1 - 1/(6 x^2)", "mathematica")) is True


def test_oscillation_raises():
    with pytest.raises(Exception):
        ws.asymptotic(ws.run("Sin[x]/x + 1/x^2", "mathematica"), x, ws.oo, 2)


SOLVE = [("y^2 - x y - 1", 2, ["x + 1/x", "-1/x + 1/x^3"]),
         ("y^2 - x", 1, ["Sqrt[x]", "-Sqrt[x]"]),
         ("(y-x)^2 - x", 2, ["x + Sqrt[x]", "x - Sqrt[x]"]),
         ("y^3 - x y + 1", 1, ["1/x", "Sqrt[x]", "-Sqrt[x]"]),
         ("x y^2 - y - x^3", 1, ["x", "-x"])]


@pytest.mark.parametrize("eq,n,expected", SOLVE)
def test_asymptotic_solve(eq, n, expected):
    got = ws.asymptotic_solve(ws.run(eq, "mathematica"), y, x, n)
    assert len(got) == len(expected)
    rest = list(got)
    for e in expected:
        ev = ws.run(e, "mathematica")
        i = next(i for i, g in enumerate(rest) if api.equivalent(g, ev) is True)
        rest.pop(i)


def test_asymptotic_solve_branches_satisfy_equation():
    F = ws.run("y^3 + x y + x^3 + 1", "mathematica")
    for b in ws.asymptotic_solve(F, y, x, 3):
        v = api.evaluate(api.substitute(F, {y: b}), {x: ws.number(1000)}, backend="arb", digits=40)
        scale = abs(mpmath.mpf(1000)) ** 3
        assert abs(mpmath.mpc(mpmath.mpf(v.real), mpmath.mpf(v.imag))) < scale * 1e-3
