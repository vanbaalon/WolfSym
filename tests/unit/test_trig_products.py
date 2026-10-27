"""Products and sums of circular functions at rational multiples of pi are evaluated exactly (W3-2)."""

import pytest

import wolfsymb as ws
from wolfsymb.trig import trig_simplify

P = ws.parse


@pytest.mark.parametrize("text,expected", [
    ("cos(pi/9)*cos(2*pi/9)*cos(4*pi/9)", "1/8"),
    ("sin(pi/7)*sin(2*pi/7)*sin(3*pi/7)", "sqrt(7)/8"),
    ("cos(pi/7)+cos(3*pi/7)+cos(5*pi/7)", "1/2"),
    ("cos(2*pi/7)+cos(4*pi/7)+cos(6*pi/7)", "-1/2"),
    ("cos(pi/5)-cos(2*pi/5)", "1/2"),
    ("tan(pi/9)*tan(2*pi/9)*tan(4*pi/9)", "sqrt(3)"),
    ("tan(pi/7)*tan(2*pi/7)*tan(3*pi/7)", "sqrt(7)"),
    ("cos(pi/15)*cos(2*pi/15)*cos(4*pi/15)*cos(8*pi/15)", "-1/16"),
    ("sin(pi/9)*sin(2*pi/9)*sin(4*pi/9)", "sqrt(3)/8"),
])
def test_exact_value(text, expected):
    out = trig_simplify(P(text))
    assert out == P(expected)
    import math
    env = {"cos": math.cos, "sin": math.sin, "tan": math.tan, "pi": math.pi, "sqrt": math.sqrt}
    assert abs(eval(text, env) - eval(expected, env)) < 1e-12


def test_simplify_reaches_it():
    assert ws.simplify(P("cos(pi/9)*cos(2*pi/9)*cos(4*pi/9)")) == P("1/8")


@pytest.mark.parametrize("text", ["sin(pi/11)+sin(2*pi/11)", "cos(pi/9)^3", "cos(pi/7)"])
def test_not_rational_left_alone(text):
    out = trig_simplify(P(text))
    assert ws.equivalent(out, P(text)) is True
    assert out.kind != "number"
