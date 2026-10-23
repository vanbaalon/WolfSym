"""Interchange with SymPy and FORM (M5)."""

import pytest
from hypothesis import given, settings

import wolfsymb as ws

sp = pytest.importorskip("sympy")

x, y, z = ws.symbols("x y z")


POINT = {x: ws.rational(3, 7), y: ws.rational(-5, 4), z: ws.rational(2, 9)}


def roundtrip(e):
    back = ws.from_sympy(ws.to_sympy(e))
    if back == e or ws.equivalent(back, e) is True:
        return
    # SymPy evaluates on construction (sin(I) -> I*sinh(1)): compare values.
    try:
        d = ws.evaluate(ws.substitute(back - e, POINT), backend="arb", digits=25)
    except (ws.errors.DivisionByZeroError, ws.errors.NumericalPrecisionError):
        return
    except ws.errors.UnsupportedDomainError:  # user functions have no value: let SymPy compare
        assert sp.simplify(ws.to_sympy(back) - ws.to_sympy(e)) == 0, (e, back)
        return
    assert abs(complex(d)) < 1e-15, (e, back)


def test_sympy_roundtrip_examples():
    f = ws.function("f", 1)
    for e in [x**2 * ws.sin(x) / 3 + ws.I * y, ws.exp(x) * ws.gamma(x + 1), ws.parse("polygamma(1, x)"),
              ws.diff(f(x**2), x), ws.diff(f(x), x, 2), ws.sqrt(x + 1) / (y - 2), ws.pi * ws.EulerGamma,
              ws.atanh(x) + ws.zeta(3), (2 + 3 * ws.I) * x / 5, ws.parse("stieltjesGamma(2)")]:
        roundtrip(e)


def test_from_sympy_rejects_floats():
    with pytest.raises(ws.errors.ExactnessError):
        ws.from_sympy(sp.Float("0.5") * sp.Symbol("x"))


def test_values_agree_with_sympy():
    e = ws.expand((x + 2 * y) ** 5)
    assert sp.expand(ws.to_sympy(e) - sp.expand((sp.Symbol("x") + 2 * sp.Symbol("y")) ** 5)) == 0


def test_form_program_and_output():
    prog = ws.to_form(ws.expand((x + ws.I * y) ** 2) + ws.sin(x))
    assert "Symbols x,y;" in prog and "CFunctions sin;" in prog and "Local F = " in prog and "i_" in prog
    assert ws.from_form("F =\n      x^2 + 2*i_*x*y - y^2;") == x**2 + 2 * ws.I * x * y - y**2
    assert ws.from_form("pi_*x^3") == ws.pi * x**3


from tests.property.strategies import expressions  # noqa: E402


@given(expressions())
@settings(max_examples=150, deadline=None)
def test_sympy_roundtrip_random(e):
    roundtrip(e)
