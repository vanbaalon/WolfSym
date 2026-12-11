"""The reciprocal inverse functions (maintenance queue of the open-items plan): Mathematica's ArcCoth, ArcSec,
ArcCsc, ArcSech, ArcCsch are read on its principal branches as atanh(1/x), acos(1/x), ... and integrate by parts;
the antiderivatives were checked against Mathematica 14 (D[F, x] - f = 0 at real points inside and outside
|x| < 1). ArcSech's antiderivative is not verified yet (sqrt branch products) and stays refused."""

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
