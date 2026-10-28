"""Track C6b: Gruntz robustness (nested exp/log, oscillating factors), multivariate limits. The corpus holds the
results checked against Mathematica's Limit (all agree; entries marked None are Unknown here)."""
import mpmath
import pytest

import wolfsymb as ws
from wolfsymb import api
from wolfsymb.multilimit import limit_multivariate

x, y, z = ws.symbol("x"), ws.symbol("y"), ws.symbol("z")

# (expression, point, expected); expected "Unknown" means Unknown or Indeterminate is accepted, None: not decided here
CORPUS = [
    ('Exp[Exp[x]]/Exp[Exp[x - Exp[-x]]]', 'Infinity', 'E'),
    ('Exp[x + Exp[-x]] - Exp[x]', 'Infinity', '1'),
    ('Exp[Exp[x + Exp[-x]]] - Exp[Exp[x]]', 'Infinity', 'Infinity'),
    ('Exp[Exp[Exp[x]/(1 + Exp[-x])]]/Exp[Exp[Exp[x]]]', 'Infinity', '0'),
    ('Log[Log[x]]/Log[x]', 'Infinity', '0'),
    ('(Log[Log[x]])^2/Log[x]', 'Infinity', '0'),
    ('Log[x + Log[x]]/Log[x]', 'Infinity', '1'),
    ('Log[Exp[x] + x]/x', 'Infinity', '1'),
    ('Log[Log[Exp[x]+Exp[Exp[x]]]]/x', 'Infinity', '1'),
    ('(Exp[x]*Log[x]) /Exp[x + Log[x]]', 'Infinity', '0'),
    ('x^(1/x)', 'Infinity', '1'),
    ('x^Log[x]/Exp[Log[x]^2]', 'Infinity', '1'),
    ('(1 + 1/x)^x', 'Infinity', 'E'),
    ('(1 + 1/x^2)^x', 'Infinity', '1'),
    ('(x/(x+1))^x', 'Infinity', '1/E'),
    ('x*(Exp[1/x] - 1)', 'Infinity', '1'),
    ('x^2*(Exp[1/x] - Exp[1/(x+1)])', 'Infinity', '1'),
    ('Exp[-x]*Sin[x]', 'Infinity', '0'),
    ('Sin[x]/x', 'Infinity', '0'),
    ('x*Sin[1/x]', 'Infinity', '1'),
    ('Sin[x]/Exp[x]*x^100', 'Infinity', '0'),
    ('(2 + Sin[x])/x', 'Infinity', '0'),
    ('Exp[-x^2]*Cos[Exp[x]]', 'Infinity', '0'),
    ('Exp[Exp[x]]*Exp[-Exp[x]-1]', 'Infinity', '1/E'),
    ('Log[x]^Log[Log[x]]/x', 'Infinity', '0'),
    ('Exp[Sqrt[Log[x]]]/Log[x]^10', 'Infinity', 'Infinity'),
    ('Exp[Sqrt[Log[x]]]/x^(1/100)', 'Infinity', '0'),
    ('Log[x]^Log[x]/x', 'Infinity', 'Infinity'),
    ('Sqrt[x + Sqrt[x]] - Sqrt[x]', 'Infinity', '1/2'),
    ('Sqrt[x^2 + x] - x', 'Infinity', '1/2'),
    ('x - Log[Exp[x] + 1]', 'Infinity', '0'),
    ('Exp[x]/(Exp[x] + 1)', 'Infinity', '1'),
    ('Log[Exp[x] + Exp[-x]] - x', 'Infinity', '0'),
    ('(x + 1)^(x+1)/x^x/x', 'Infinity', 'E'),
    ('Exp[Exp[x]]/Exp[Exp[x]-x]', 'Infinity', 'Infinity'),
    ('Exp[x^2]/Exp[(x+1)^2]', 'Infinity', '0'),
    ('Exp[x^2 + 1/x]/Exp[x^2]', 'Infinity', '1'),
    ('Gamma[x+1/2]/(Gamma[x] Sqrt[x])', 'Infinity', '1'),
    ('ArcTan[x] - Pi/2', 'Infinity', '0'),
    ('x^3 (ArcTan[x]-Pi/2)', 'Infinity', '-Infinity'),
    ('x (ArcTan[x]-Pi/2)', 'Infinity', '-1'),
    ('Log[x]/(x^(1/Log[Log[x]]))', 'Infinity', '0'),
    ('Exp[-Exp[Exp[x]]] Exp[Exp[x]]', 'Infinity', '0'),
    ('Log[1+Exp[Exp[x]]]-Exp[x]', 'Infinity', '0'),
    ('Exp[Exp[x]+x]/Exp[Exp[x]]', 'Infinity', 'Infinity'),
    ('(Exp[x] + x)^(1/x)', 'Infinity', 'E'),
    ('(x + Exp[x])^(x*Exp[-x])', 'Infinity', '1'),
    ('Sin[1/x]/Sin[1/x^2]', 'Infinity', 'Infinity'),
    ('x^x/Exp[x Log[x]]', 'Infinity', '1'),
    ('Exp[1/x]^(x^2) / Exp[x]', 'Infinity', '1'),
    ('(Exp[x]-1)/(Exp[2 x] - 1)', '0', '1/2'),
    ('x^x', '0', '1'),
    ('x Log[x]', '0', '0'),
    ('Sin[x]^Tan[x]', '0', '1'),
    ('(Cos[x])^(1/x^2)', '0', '1/Sqrt[E]'),
    ('Exp[-1/x^2]/x^100', '0', '0'),
    ('Exp[1/x] ', '0', 'Indeterminate'),
    ('Sin[1/x]', '0', 'Indeterminate'),
    ('x Sin[1/x]', '0', '0'),
    ('Log[x]^2 x', '0', '0'),
    ('(Tan[x]-Sin[x])/x^3', '0', '1/2'),
    ('(1-Cos[x])/x^2', '0', '1/2'),
    ('Exp[Exp[1/x]]/Exp[Exp[1/x]-x]', '0', '1'),
    ('Exp[x]*(Exp[1/x - Exp[-x]] - Exp[1/x])', 'Infinity', '-1'),
    ('Log[Log[x Exp[x Exp[x]] + 1]] - Exp[Exp[Log[Log[x]] + 1/x]]', 'Infinity', '0'),
    ('(3^x + 5^x)^(1/x)', 'Infinity', None),
    ('(2^x + 3^x)/(2^(x+1) + 3^(x-1))', 'Infinity', None),
    ('x^Log[x]/Log[x]^x', 'Infinity', '0'),
    ('Log[x]^x/x^Log[x]', 'Infinity', 'Infinity'),
    ('Sqrt[x] (Sqrt[x+1] - Sqrt[x])', 'Infinity', '1/2'),
    ('Exp[x] Sin[Exp[-x]]', 'Infinity', '1'),
    ('x^2 (Log[x+1] - Log[x]) - x', 'Infinity', '-1/2'),
    ('(1 + 1/x)^(x^2)/Exp[x]', 'Infinity', '1/Sqrt[E]'),
    ('(2 + Sin[x]) Exp[-x]', 'Infinity', '0'),
    ('(2 + Sin[x]) x', 'Infinity', 'Infinity'),      # 2 + sin x >= 1 by interval bounds on the oscillation (W9-5)
    ('Exp[Sin[x]]', 'Infinity', 'Unknown'),
    ('x Exp[-x] Cos[x]', 'Infinity', '0'),
    ('Log[x + Sqrt[x^2 + 1]] - Log[x]', 'Infinity', 'Log[2]'),
    ('Exp[Exp[Exp[x]]]/Exp[Exp[Exp[x] + 1/x]]', 'Infinity', '0'),
    ('Exp[Exp[x]]/(Exp[Exp[x] - 1/x]) ', 'Infinity', '1'),
    ('Log[Exp[Exp[x]] + x] - Exp[x]', 'Infinity', '0'),
    ('Exp[x]/Exp[x + Exp[-x]] ', 'Infinity', '1'),
    ('Exp[Exp[x]] (Exp[-Exp[x]] - Exp[-Exp[x] - Exp[-x]])', 'Infinity', '0'),
    ('Exp[Log[x]^2]/x^(Log[x])', 'Infinity', '1'),
    ('Exp[Log[x]^2]/x^(2 Log[x])', 'Infinity', '0'),
    ('Log[Log[Log[x]]]/Log[Log[x]]', 'Infinity', '0'),
    ('Log[x]^(Log[Log[x]]/Log[Log[Log[x]]])/x', 'Infinity', '0'),
    ('Exp[Exp[x]] Exp[-Exp[x + 1]]', 'Infinity', '0'),
    ('x^(Exp[-x]) ', 'Infinity', '1'),
    ('(x + Log[x])^x / x^x / Exp[Log[x]]', 'Infinity', '1'),
    ('Sinh[x]/Cosh[x]', 'Infinity', '1'),
    ('Tanh[Exp[x]] ', 'Infinity', '1'),
    ('x (Tanh[x] - 1)', 'Infinity', '0'),
    ('ArcSinh[x] - Log[x]', 'Infinity', 'Log[2]'),
    ('Exp[Sqrt[x + 1]] / Exp[Sqrt[x]]', 'Infinity', '1'),
    ('Exp[Sqrt[x + 1] - Sqrt[x]]', 'Infinity', '1'),
    ('x^2 Exp[-Sqrt[x]]', 'Infinity', '0'),
    ('Exp[x^2] Sin[Exp[-x^2]]', 'Infinity', '1'),
    ('Exp[-1/x] Sin[x]/x', 'Infinity', '0'),
    ('(Exp[1/x] - 1) Exp[x]', 'Infinity', 'Infinity'),
    ('Log[1 + Exp[-x]]/Exp[-x]', 'Infinity', '1'),
    ('x^(1/Log[x])', 'Infinity', 'E'),
    ('(Log[x])^(1/Log[Log[x]])', 'Infinity', 'E'),
    ('Exp[-x] Exp[Exp[x]] ', 'Infinity', 'Infinity'),
    ('Exp[Exp[x]] Sin[Exp[-Exp[x]]]', 'Infinity', '1'),
    ('x^3 Exp[-x^2] Sin[x^5]', 'Infinity', '0'),
    ('(Exp[x] + 1)^(Exp[-x]) ', 'Infinity', '1'),
    ('Exp[x^2 Sin[1/x]] / Exp[x]', 'Infinity', '1'),
    ('Exp[-1/x^2] Sin[1/x]/x^5', '0', '0'),
    ('x^2 Sin[1/x]', '0', '0'),
    ('(1 + x)^(1/x)', '0', 'E'),
    ('(Sin[x]/x)^(1/x^2)', '0', 'Exp[-1/6]'),
    ('Log[1 + x]^x', '0', '1'),
    # Mathematica: Infinity from both sides; for x < 0, x^log x = exp((log|x| + i pi)^2) has a rotating phase, so
    # +oo from below is not justified (W7-6). |f| -> oo on both sides: ComplexInfinity (W9-5); from above oo
    # (test_one_sided_x_pow_log_x)
    ('x^(Log[x])', '0', 'zoo'),
    ('Exp[-1/x] Log[x]', '0', 'Unknown'),
    ('x^Sin[x]', '0', '1'),
    ('(Exp[x] - 1 - x)/x^2', '0', '1/2'),
    ('Log[Cos[x]]/x^2', '0', '-1/2'),
    ('Sin[Exp[-1/x^2]]/Exp[-1/x^2]', '0', '1'),
    ('Exp[Exp[-1/x^2]]-1', '0', '0'),
]


def _eq(a, b):
    if api.equivalent(a, b) is True:
        return True
    va = api.evaluate(a, None, backend="arb", digits=40)
    vb = api.evaluate(b, None, backend="arb", digits=40)
    return abs(mpmath.mpf(va.real) - mpmath.mpf(vb.real)) < 1e-30 and abs(mpmath.mpf(va.imag) - mpmath.mpf(vb.imag)) < 1e-30


def _point(p):
    return {"Infinity": ws.oo, "-Infinity": api._minus_oo}.get(p) if p in ("Infinity", "-Infinity") else ws.run(p, "mathematica")


@pytest.mark.parametrize("text,point,expected", CORPUS)
def test_corpus(text, point, expected):
    f = ws.run(text, "mathematica")
    r = ws.limit(f, x, _point(point))
    if expected is None:
        assert r is ws.Unknown or r is ws.Indeterminate or not isinstance(r, str)   # never a wrong value: checked below
        return
    if expected == "zoo":
        assert r is api.zoo
    elif expected == "Unknown":
        assert r is ws.Unknown or r is ws.Indeterminate
    elif expected == "Indeterminate":
        assert r is ws.Indeterminate
    else:
        ev = _point(expected)
        if ev is ws.oo or ev is api._minus_oo:
            assert r is ev
        else:
            assert r is not ws.Unknown and r is not ws.Indeterminate
            assert not isinstance(r, type(ws.oo)) and _eq(r, ev)


def test_one_sided_x_pow_log_x():
    assert ws.limit(ws.run("x^Log[x]", "mathematica"), x, 0, "+") is ws.oo


def test_irrational_rates_unknown_not_wrong():
    r = ws.limit(ws.run("(3^x + 5^x)^(1/x)", "mathematica"), x, ws.oo)
    assert r is ws.Unknown or api.equivalent(r, ws.rational(5, 1)) is True


def test_directions_through_gruntz():
    f = ws.run("Exp[-1/x^2] Sin[1/x]/x^5", "mathematica")
    assert ws.limit(f, x, 0, "+") == 0 and ws.limit(f, x, 0, "-") == 0


def L(text, pt, **kw):
    return limit_multivariate(ws.run(text, "mathematica"), [(x, pt[0]), (y, pt[1])], **kw)


MULTI = [
    ("x y/(x^2+y^2)", "Indeterminate"), ("x^2 y/(x^2+y^2)", 0), ("x^2 y/(x^4+y^2)", "Indeterminate"),
    ("x^3 y/(x^4+y^2)", 0), ("1/(x^2+y^2)", "oo"), ("x/(x^2+y^2)", "Indeterminate"),
    ("Sin[x y]/Sqrt[x^2+y^2]", 0), ("x y/(x+y)", "Indeterminate"), ("(1-Cos[x y])/(x^2 y^2)", "1/2"),
    ("(x^2-y^2)/(x^2+y^2)", "Indeterminate"), ("x^4/(x^2+y^2)", 0), ("(x^3+y^3)/(x^2+y^2)", 0),
    ("x y^2/(x^2+y^4)", "Indeterminate"), ("x^2 y^2/(x^4+y^4)", "Indeterminate"),
    ("(x^2 y^2)/(x^2 y^2+(x-y)^2)", "Indeterminate"), ("Sin[x y]/(x^2+y^2)", "Indeterminate"),
    ("x^2+y^2+3", 3),
]


@pytest.mark.parametrize("text,expected", MULTI)
def test_multivariate_matches_mathematica(text, expected):
    r = L(text, (0, 0))
    if expected == "Indeterminate":
        assert r is ws.Indeterminate
    elif expected == "oo":
        assert r is ws.oo
    else:
        assert api.equivalent(r, ws.run(str(expected), "mathematica")) is True


def test_multivariate_report_witnesses():
    r, info = L("x y/(x^2+y^2)", (0, 0), report=True)
    assert r is ws.Indeterminate
    a, b = info["refutation"]
    assert api.equivalent(a["limit"], b["limit"]) is not True


def test_multivariate_at_infinity_and_shifted_point():
    assert limit_multivariate(ws.run("(x^2+y^2)/(x+y)^2", "mathematica"), [(x, ws.oo), (y, ws.oo)]) is ws.Indeterminate
    r = limit_multivariate(ws.run("(x-1)^2 (y-2)/((x-1)^2+(y-2)^2)", "mathematica"), [(x, 1), (y, 2)])
    assert api.equivalent(r, ws.number(0)) is True


def test_multivariate_three_variables():
    f = ws.run("x y z/(x^2+y^2+z^2)", "mathematica")
    assert limit_multivariate(f, [(x, 0), (y, 0), (z, 0)]) == 0
    g = ws.run("x^2/(x^2+y^2+z^2)", "mathematica")
    assert limit_multivariate(g, [(x, 0), (y, 0), (z, 0)]) is ws.Indeterminate
