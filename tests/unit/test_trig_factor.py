"""trig_factor (TrigFactor) and the quarter-turn shifts: every result agrees numerically with the input."""

import cmath
import random

import pytest

import wolfsymb as ws
from wolfsymb.trig import shift_reduce, trig_factor

P = ws.parse


def _ev(e, env):
    k = e.kind
    if k == "number":
        return 1j if e == ws.I else float(e.to_python())
    if k == "constant":
        return cmath.pi
    if k == "symbol":
        return env[e.name]
    if k == "add":
        return sum(_ev(a, env) for a in e.args)
    if k == "mul":
        r = 1
        for a in e.args:
            r *= _ev(a, env)
        return r
    if k == "pow":
        return _ev(e.args[0], env) ** _ev(e.args[1], env)
    f = {"sin": cmath.sin, "cos": cmath.cos, "tan": cmath.tan, "sinh": cmath.sinh, "cosh": cmath.cosh,
         "tanh": cmath.tanh, "cot": lambda z: 1 / cmath.tan(z), "sec": lambda z: 1 / cmath.cos(z),
         "csc": lambda z: 1 / cmath.sin(z), "exp": cmath.exp}[e.name]
    return f(*[_ev(a, env) for a in e.args])


def _same(a, b, names="xy", n=8):
    rng = random.Random(4)
    for _ in range(n):
        env = {v: complex(rng.uniform(-1, 1), rng.uniform(-0.3, 0.3)) for v in names}
        x, y = _ev(a, env), _ev(b, env)
        assert abs(x - y) <= 1e-9 * (1 + abs(y)), (str(a), str(b), env)


CASES = [
    ("sin(x) + sin(y)", "2*cos(x/2 - y/2)*sin(x/2 + y/2)"),
    ("sin(x) - sin(y)", None),
    ("cos(x) + cos(y)", "2*cos(x/2 - y/2)*cos(x/2 + y/2)"),
    ("cos(x) - cos(y)", "-2*sin(x/2 - y/2)*sin(x/2 + y/2)"),
    ("sinh(x) + sinh(y)", "2*cosh(x/2 - y/2)*sinh(x/2 + y/2)"),
    ("cosh(x) + cosh(y)", None),
    ("cosh(x) - cosh(y)", "2*sinh(x/2 - y/2)*sinh(x/2 + y/2)"),
    ("sin(x)^2 - sin(y)^2", "sin(x - y)*sin(x + y)"),
    ("cos(x)^2 - sin(y)^2", "cos(x - y)*cos(x + y)"),
    ("cosh(x)^2 - cosh(y)^2", "sinh(x - y)*sinh(x + y)"),
    ("tan(x) + tan(y)", "sin(x + y)/(cos(x)*cos(y))"),
    ("tan(x) - tan(y)", "sin(x - y)/(cos(x)*cos(y))"),
    ("tanh(x) + tanh(y)", "sinh(x + y)/(cosh(x)*cosh(y))"),
    ("cot(x) + cot(y)", "sin(x + y)/(sin(x)*sin(y))"),
    ("1 - cos(x)", "2*sin(x/2)^2"),
    ("1 + cos(x)", "2*cos(x/2)^2"),
    ("cosh(x) - 1", "2*sinh(x/2)^2"),
    ("2*sin(x) + 2*sin(y)", "4*cos(x/2 - y/2)*sin(x/2 + y/2)"),
    ("sin(x) + sin(2*x) + sin(3*x)", "sin(2*x)*(2*cos(x) + 1)"),
    ("x*sin(x) + x*sin(y)", None),
    ("1 - sin(x)^2", "cos(x)^2"),
]


@pytest.mark.parametrize("src,want", CASES, ids=[c[0] for c in CASES])
def test_trig_factor(src, want):
    e = P(src)
    r = trig_factor(e)
    assert r != e, "not factored"
    _same(e, r, "xy")
    if want is not None:
        assert r == P(want), (str(r), want)
    # a factored form: a product, a power or a quotient of such, not a plain sum of the original terms
    assert r.kind in ("mul", "pow"), str(r)


def test_trig_factor_leaves_what_it_cannot_factor():
    for src in ("sin(x) + cos(y)*2", "sin(x)*cos(y) + cos(x)*sin(y)", "x + y", "sin(x)", "tan(x) + sin(y)"):
        e = P(src)
        _same(e, trig_factor(e), "xy")
    assert trig_factor(P("sin(x)")) == P("sin(x)")


def test_trig_factor_inside_larger_expressions():
    e = P("exp(sin(x) + sin(y)) + (cos(x) - cos(y))/z")
    r = trig_factor(e)
    _same(e, r, "xyz")
    assert r != e
    assert "sin(x / 2 + y / 2)" in str(r) and "sin(x / 2 - y / 2)" in str(r)


def test_script_name(capsys):
    from wolfsymb.script import Interpreter
    Interpreter().run("trigFactor(sin(x) + sin(y))")
    assert "2 * cos(x / 2 - y / 2) * sin(x / 2 + y / 2)" in capsys.readouterr().out


QUARTER = [("tan(x + pi)", "tan(x)"), ("cot(x - pi)", "cot(x)"), ("sin(x + pi/2)", "cos(x)"), ("cos(x + pi/2)", "-sin(x)"),
           ("sin(x + pi)", "-sin(x)"), ("cos(x + pi)", "-cos(x)"), ("tan(x + pi/2)", "-cot(x)"),
           ("sec(x + pi/2)", "-csc(x)"), ("csc(x + pi/2)", "sec(x)"), ("sin(x + 3*pi/2)", "-cos(x)"),
           ("cos(x - pi/2)", "sin(x)"), ("sin(x + 2*pi)", "sin(x)"), ("cos(x + 7*pi/2)", "sin(x)")]


@pytest.mark.parametrize("src,want", QUARTER)
def test_shift_reduce_quarter_turns(src, want):
    e = P(src)
    r = shift_reduce(e)
    assert r == P(want), str(r)
    _same(e, r, "x")


def test_shift_reduce_keeps_growing_results_out():
    e = P("sin(x + 5*pi/6)")          # a rational part left over: the result must not be larger
    assert ws.leaf_count(shift_reduce(e)) <= ws.leaf_count(e)
    _same(e, shift_reduce(e), "x")


def test_shift_reduce_integers_need_the_fact():
    a = ws.Assumptions(None, "element(n, Integers) && element(m, Integers)")
    for src, want in (("cos(n*pi)", "(-1)^n"), ("sin(x + n*pi)", "(-1)^n*sin(x)"), ("cos(2*n*pi + x)", "cos(x)"),
                      ("cos(x + 3*n*pi)", "(-1)^n*cos(x)"), ("tan(x + n*pi)", "tan(x)"), ("sin(x + (n + m)*pi)", "(-1)^(n + m)*sin(x)")):
        assert shift_reduce(P(src), a) == P(want), src
    assert shift_reduce(P("cos(n*pi)")) == P("cos(n*pi)")
    assert shift_reduce(P("cos(n*pi/2)"), a) == P("cos(n*pi/2)")      # n/2 is not an integer
