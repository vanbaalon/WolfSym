"""Hyperlogarithms in several variables (cpp/hyperlog): integration over (0, oo)^n with symbolic letters, the
fibration basis, primitives and series; Feynman periods (HyperInt-style, Panzer arXiv:1403.3385)."""
from fractions import Fraction

import mpmath as mp
import pytest

import wolfsymb as ws
from wolfsymb import citations, parse
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.feynman_graph import graph_polynomial, linear_reducible_orders, second_polynomial
from wolfsymb.hyperlog import fibration_basis, g_series, hyperint, primitive

x, y, z = parse("x"), parse("y"), parse("z")


def num(e, **vals):
    m = {parse(k): parse(str(Fraction(v).limit_denominator(10**12))) for k, v in vals.items()}
    return complex(ws.evaluate(ws.substitute(e, m) if m else e, backend="arb", digits=25))


def same(a, b):
    return str(ws.zeta_reduce(ws.expand(ws.together(a - b)))) == "0"


def test_one_dimensional_values():
    assert same(hyperint(parse("log(1+x)/(x*(1+x))"), [x]), parse("zeta(2)"))
    assert same(hyperint(parse("log(x)^2/(1+x)^2"), [x]), parse("pi^2/3"))
    assert same(hyperint(parse("log(x)/(1+x)^2"), [x]), parse("0"))
    assert same(hyperint(parse("1/((1+x)*(x+y))"), [x], keep=[y]), parse("log(y)/(y - 1)"))
    assert same(hyperint(parse("x/(1+x)^3"), [(x, 0, 1)]), parse("1/8"))  # int_0^1 x/(1+x)^3... via x = t/(1+t)


def test_against_quadrature_with_parameters():
    f = parse("log(x + y)/((1 + x)^2*(x + 2))")
    F = hyperint(f, [x], keep=[y])
    for yv in (0.3, 2.5):
        q = mp.quad(lambda t: mp.log(t + yv) / ((1 + t) ** 2 * (t + 2)), [0, 1, mp.inf])
        assert abs(num(F, y=yv) - complex(q)) < 1e-12
    g = parse("log(1 + x + y)/((1 + x)^2*(1 + y)^2)")
    G = hyperint(g, [x, y])
    q = mp.quad(lambda s, t: mp.log(1 + s + t) / ((1 + s) ** 2 * (1 + t) ** 2), [0, 1, mp.inf], [0, 1, mp.inf])
    assert abs(num(G) - complex(q)) < 1e-10


def test_fibration_basis_identities():
    for e in ["mpl(x, -y)", "polyLog(2, -x/y)", "log(x + y)*log(1 + x)", "mpl(x, -y, -1)", "hpl(x/(x+y), 0, 1)"]:
        E = parse(e)
        F = fibration_basis(E, [y, x])
        for xv, yv in ((0.3, 0.7), (2.1, 0.4)):
            assert abs(num(E, x=xv, y=yv) - num(F, x=xv, y=yv)) < 1e-15, e
    assert same(fibration_basis(parse("log(x + y)"), [x, y]), parse("log(y) + mpl(x, -y)"))


def test_primitive_and_series():
    f = parse("log(x)*log(1 + x)/(x + 2)^2")
    F = primitive(f, x)
    assert abs(num(ws.diff(F, x) - f, x=0.37)) < 1e-15
    assert same(g_series(parse("mpl(x, a, 0, b)"), x, 2), parse("x^2/(2*a*b)"))


def test_feynman_periods():
    kite = [(1, 2), (2, 4), (1, 3), (3, 4), (2, 3)]
    psi = graph_polynomial(kite)
    phi = second_polynomial(kite, momenta={1: "p", 4: "-p"}, kinematics={"p^2": 1})
    f = ws.substitute(1 / (psi * phi), {parse("x5"): 1})
    assert same(hyperint(f, ["x1", "x2", "x3", "x4"]), parse("6*zeta(3)"))
    for n, val in ((3, "6*zeta(3)"), (4, "20*zeta(5)")):  # wheel periods
        E = [(1, k) for k in range(2, n + 2)] + [(k, k + 1) for k in range(2, n + 1)] + [(n + 1, 2)]
        p1 = ws.substitute(graph_polynomial(E), {parse("x%d" % len(E)): 1})
        assert same(hyperint(1 / p1**2, ["x%d" % i for i in range(1, len(E))], order="auto"), parse(val))


def test_errors_and_citations():
    with pytest.raises(UnsupportedDomainError) as e:
        hyperint(parse("1/(x*(1+x))"), [x])
    assert e.value.code == "E_DIVERGENT"
    with pytest.raises(UnsupportedDomainError) as e:
        hyperint(parse("1/((x - 1)^2 + 1)"), [x])  # x^2 - 2x + 2 does not factor over Q: not linear
    assert e.value.code == "E_NOT_LINEARLY_REDUCIBLE"
    with pytest.raises(UnsupportedDomainError) as e:
        fibration_basis(parse("log(1 - x)"), [x])
    assert e.value.code == "E_CONTOUR"
    assert hyperint(parse("1/(x*(1+x))"), [x], allow_divergent=True) is not None
    with citations.track() as c:
        hyperint(parse("log(1+x)/(x*(1+x))"), [x])
    assert {"Panzer2015HyperInt", "Brown2009massless"} <= set(c.keys)
