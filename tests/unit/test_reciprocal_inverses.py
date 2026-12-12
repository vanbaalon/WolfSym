"""The reciprocal inverse functions (maintenance queue of the open-items plan): Mathematica's ArcCoth, ArcSec,
ArcCsc, ArcSech, ArcCsch are read on its principal branches as atanh(1/x), acos(1/x), ... and integrate by parts;
the antiderivatives were checked against Mathematica 14 (D[F, x] - f = 0 at real points inside and outside
|x| < 1). ArcSech integrates through Mathematica's whole-plane form of its derivative; polynomial and rational
multipliers with a rational antiderivative integrate by parts too."""

import io

import pytest

from wolfsymb import api
from wolfsymb.mathematica_bridge import Server


@pytest.fixture(scope="module")
def session():
    return Server(out=io.StringIO()).session


@pytest.mark.parametrize("head, want", [
    ("ArcSec", "x*ArcCos[1/x] - ArcTanh[Sqrt[1 - 1/x^2]]"),
    ("ArcCsc", "x*ArcSin[1/x] + ArcTanh[Sqrt[1 - 1/x^2]]"),
    ("ArcCsch", "x*ArcSinh[1/x] + ArcTanh[Sqrt[1/x^2 + 1]]"),
    ("ArcCoth", "x*ArcTanh[1/x] + Log[x^2 - 1]/2"),
])
def test_integrals(session, head, want):
    r = session.eval(f"Integrate[{head}[x], x]")
    assert r["ok"] and r["output"] == want


def test_values_and_derivatives(session):
    assert session.eval("ArcSec[2]")["output"] == "Pi/3"
    assert session.eval("ArcCsc[2]")["output"] == "Pi/6"
    assert session.eval("Simplify[D[ArcCoth[x], x] - 1/(1 - x^2)]")["output"] == "0"
    assert session.eval("Integrate[ArcTan[x^2], x]")["ok"]
    assert api.from_mathematica("ArcSech[x]") == api.acosh(1 / api.symbol("x"))


@pytest.mark.parametrize("f", ["ArcSech[x]", "x ArcSech[x]", "x^2 ArcSech[x]", "ArcSech[2 x + 1]", "ArcSech[x]/x^2",
                               "x ArcCoth[x]", "x^2 ArcCoth[x]", "(1 + x)^2 ArcCot[x]", "x ArcTan[x^2]", "x ArcSec[x]"])
def test_by_parts_antiderivatives_are_exact(f):
    import mpmath
    import wolfsymb as w
    x = api.symbol("x")
    g = api.from_mathematica(f)
    d = w.diff(w.integrate(g, x), x) - g
    for t in ("1/3", "7/10", "-2/5", "3/2 + I/3", "-1/4 - I"):      # inside, outside |x| < 1 and complex
        v = w.evaluate(api.substitute(d, {x: api.from_mathematica(t)}), backend="arb", digits=25)
        assert abs(complex(v)) < 1e-20, (f, t, v)
