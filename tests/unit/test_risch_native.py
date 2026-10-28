"""The C++ Risch core (wolfsymb.risch_native, W10-3) gives the same results as the Python reference."""
import pytest

import wolfsymb as w
from wolfsymb import risch, risch_native
from wolfsymb import _core

pytestmark = pytest.mark.skipif(not hasattr(_core, "risch_integrate_core"), reason="no C++ Risch core")

x = w.symbol("x")
P = w.parse

CASES = [
    # rational: Hermite reduction, Rothstein-Trager / Lazard-Rioboo-Trager, arctangents
    "1/(x^2+1)^2", "1/(x^3-x)", "x/(x^4+1)", "(x^2+1)/(x^4+x^2+1)", "1/(x^4+1)", "(3*x+2)/((x+1)*(x+3))",
    "x^2/(x^3+1)^3", "1/((x-1)^3*(x^2+x+1)^2)", "(x^5+1)/(x^3-3*x+1)^2", "1/(x^6-1)", "1/(x^2+a)",
    "1/(x^3+a*x+1)", "(x^3+2)/(x^2-2)^2",
    # exponential and logarithmic towers, Risch differential equation
    "x*exp(x)", "x^3*exp(2*x)", "exp(x)/(1+exp(x))", "exp(2*x)/(exp(x)+1)^2", "1/(exp(x)+1)", "log(x)^2", "x*log(x)^3",
    "1/(x*log(x))", "log(x)/x^2", "x*exp(x^2)", "(2*x^2-1)*exp(x^2)", "exp(x)*log(x)+exp(x)/x", "log(log(x))/x",
    "exp(x)*sin(x)", "x*cos(x)^2", "sin(x)^2*cos(x)^2", "1/(2+cos(x))", "tan(x)^2", "sinh(x)*exp(x)",
    "x*atan(x)", "atan(x)/(x^2+1)", "log(x+1)/(x+1)^2", "exp(exp(x))*exp(x)",
    # non-elementary
    "exp(x^2)", "exp(x)/x", "1/log(x)", "sin(x)/x", "exp(x^3)", "x^x", "log(x)/(1-x)", "exp(sin(x))", "1/(exp(x)+x)",
]


def run(f, on, **kw):
    old = risch_native.set_enabled(on)
    try:
        return risch.risch_integrate(f, x, **kw)
    finally:
        risch_native.set_enabled(old)


@pytest.mark.parametrize("text", CASES)
def test_risch_integrate_parity(text):
    f = P(text)
    a, b = run(f, False), run(f, True)
    assert a[0] == b[0] and str(a[1]) == str(b[1]) and a[1] == b[1]
    if a[0] == "elementary" and "a" not in text.replace("atan", "").replace("cos", "").replace("exp", ""):
        d = w.diff(a[1], x) - f
        assert w.calculus.is_zero(d, positive=True) or abs(complex(w.evaluate(
            w.substitute(d, {x: w.rational(3, 10)}), backend="arb", digits=20))) < 1e-12


NORMAN = ["x*exp(x)*sin(x)", "exp(x)/x", "sin(x)/x", "exp(x^2)", "log(x)/(x+1)", "x*tan(x)", "exp(-x^2)",
          "cos(x)*exp(x)", "1/log(x)", "sin(x^2)"]


@pytest.mark.parametrize("text", NORMAN)
@pytest.mark.parametrize("special", [False, True])
def test_risch_norman_parity(text, special):
    f = P(text)
    out = []
    for on in (False, True):
        old = risch_native.set_enabled(on)
        try:
            out.append(risch.risch_norman(f, x, special, max_unknowns=120))
        finally:
            risch_native.set_enabled(old)
    assert out[0] == out[1] and str(out[0]) == str(out[1])


def test_switch_and_reference():
    assert risch.risch_integrate.reference is not risch.risch_integrate
    old = risch_native.set_enabled(False)
    assert risch_native.set_enabled(True) is False
    risch_native.set_enabled(old)


def test_integrate_is_unchanged():
    for text, want in [("x*exp(x)", "x*exp(x) - exp(x)"), ("1/(x^2+1)^2", "atan(x)/2 + x/(2*(x^2+1))")]:
        for on in (False, True):
            old = risch_native.set_enabled(on)
            try:
                assert w.calculus.is_zero(w.integrate(P(text), x) - P(want), positive=True)
            finally:
                risch_native.set_enabled(old)
