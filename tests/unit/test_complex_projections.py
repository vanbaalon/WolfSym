"""Typed complex projections, modulus, phase and atan2 (GFX-CORE-001)."""

import numpy as np
import pytest

import wolfsymb as w
from wolfsymb import codegen
from wolfsymb.errors import UndefinedValueError


def has_derivative_head(e) -> bool:
    """True when an unevaluated derivative head (f', fderiv(...)) occurs in e (structurally, not by
    printed text)."""
    stack = [e]
    while stack:
        n = stack.pop()
        if n.kind == "call" and n.head.orders:
            return True
        stack.extend(n.args)
    return False


I, r, pi = w.I, w.rational, w.pi
u, v = w.symbols("u v")
x = w.symbol("x", real=True)
p = w.symbol("p", positive=True)


def num(e, digits=25):
    b = w.evaluate(e, backend="arb", digits=digits)
    return complex(float(b.real), float(b.imag) if b.imag else 0.0)


def test_exact_values():
    z = 3 + 4 * I
    assert (w.re(z), w.im(z), w.conjugate(z), w.abs(z)) == (3, 4, 3 - 4 * I, 5)
    assert w.abs(1 + I) == w.sqrt(2) and w.abs(-r(3, 2)) == r(3, 2)
    assert w.arg(I) == pi / 2 and w.arg(-I) == -pi / 2
    assert w.arg(-1) == pi                     # the negative real axis belongs to the upper side
    assert w.arg(1 + I) == pi / 4 and w.arg(-2 - 2 * I) == -3 * pi / 4
    assert w.arg(1 + 2 * I) == w.atan(2) and w.arg(-1 + 2 * I) == pi - w.atan(2)


def test_atan2_quadrants_and_axes():
    assert w.atan2(1, 1) == pi / 4 and w.atan2(1, -1) == 3 * pi / 4
    assert w.atan2(-1, -1) == -3 * pi / 4 and w.atan2(-1, 1) == -pi / 4
    assert w.atan2(1, 0) == pi / 2 and w.atan2(-1, 0) == -pi / 2
    assert w.atan2(0, 2) == 0 and w.atan2(0, -2) == pi
    assert w.atan2(2, 1) == w.atan(2) and w.atan2(-2, -1) == w.atan(2) - pi


def test_undefined_phase_is_not_zero():
    assert str(w.arg(0)) == "arg(0)" and str(w.atan2(0, 0)) == "atan2(0, 0)"
    with pytest.raises(UndefinedValueError):
        w.evaluate(w.arg(0), backend="arb")
    with pytest.raises(UndefinedValueError):
        w.evaluate(w.atan2(0, 0), backend="arb")
    f = codegen.compile([w.atan2(u, v), w.arg(u)], [u, v])
    assert np.isnan(f(np.array([[0.0, 0.0]]))).all()


def test_values_next_to_the_cut():
    eps = r(1, 10 ** 20)
    assert abs(num(w.arg(-1 + eps * I)) - np.pi) < 1e-15
    assert abs(num(w.arg(-1 - eps * I)) + np.pi) < 1e-15
    assert abs(num(w.atan2(-eps, -1)) + np.pi) < 1e-15


def test_folding_on_assumptions_and_structure():
    assert (w.re(x), w.im(x), w.conjugate(x)) == (x, 0, x)
    assert w.abs(p) == p and w.arg(p) == 0 and w.abs(-p) == p
    assert w.conjugate(w.conjugate(u)) == u and w.re(w.conjugate(u)) == w.re(u)
    assert w.im(w.conjugate(u)) == -w.im(u) and w.abs(w.conjugate(u)) == w.abs(u)
    assert w.re(3 * u) == 3 * w.re(u) and w.abs(-2 * u) == 2 * w.abs(u)
    assert w.re(w.re(u)) == w.re(u) and w.im(w.abs(u)) == 0


def test_round_trips_keep_identity_and_assumptions():
    e = w.re(u) + w.abs(u - I) * w.arg(x) + w.atan2(x, v) + w.conjugate(u)
    assert w.deserialize(w.serialize(e)) == e
    assert w.digest(w.deserialize(w.serialize(e))) == w.digest(e)
    assert w.parse(w.to_text(e), symbols={"x": x}) == e
    assert w.from_mathematica(w.to_mathematica(e), symbols={"x": x}) == e
    assert "ArcTan[v, x]" in w.to_mathematica(e)         # atan2(y, x) is ArcTan[x, y]
    assert w.substitute(e, {u: 2 + I, v: 1}) == w.together(w.substitute(e, {u: 2 + I, v: 1}))
    assert w.re(x) != w.re(w.symbol("x"))                 # real x and plain x stay distinct
    latex = w.latex(e)
    assert r"\operatorname{Re}" in latex and r"\overline{u}" in latex and r"\left|" in latex


def test_arb_and_generated_code_agree():
    pts = [(0.3, -1.7), (-2.0, 0.5), (1.25, 2.0)]
    exprs = [w.atan2(u, v), w.abs(u), w.arg(u)]
    f = codegen.compile(exprs, [u, v])
    got = f(np.array(pts))
    for (a, b), row in zip(pts, got):
        sub = {u: r(int(a * 100), 100), v: r(int(b * 100), 100)}
        for e, g in zip(exprs, row):
            assert abs(num(w.substitute(e, sub)).real - g) < 1e-12
    zs = [2 + 3j, -1 + 0.5j, -0.75 - 2j]
    exprs = [w.re(u), w.im(u), w.conjugate(u), w.abs(u), w.arg(u)]
    g = codegen.compile(exprs, [u], complex=True)
    got = g(np.array([[z] for z in zs]))
    for z, row in zip(zs, got):
        zz = r(int(z.real * 100), 100) + r(int(z.imag * 100), 100) * I
        for e, val in zip(exprs, row):
            assert abs(num(w.substitute(e, {u: zz})) - val) < 1e-12


def test_derivatives_need_a_real_variable():
    f = x ** 2 - 1 + I * x
    d = w.diff(w.abs(f), x)
    x0 = r(7, 10)
    h = r(1, 10 ** 15)
    quotient = (w.substitute(w.abs(f), {x: x0 + h}) - w.substitute(w.abs(f), {x: x0 - h})) / (2 * h)
    fd = num(quotient, digits=50)      # one exact expression: no cancellation in floating point
    assert abs(num(w.substitute(d, {x: x0})) - fd) < 1e-12
    assert w.diff(w.re(x ** 2 + I * x ** 3), x) == 2 * x
    assert w.diff(w.arg(x + I), x) == w.together(w.im(1 / (x + I)))
    assert w.diff(w.atan2(x ** 2, x), x) == x ** 2 / (x ** 4 + x ** 2)
    # a variable not known to be real: no holomorphic rule, the derivative stays unevaluated
    assert has_derivative_head(w.diff(w.re(u ** 2), u))
    with pytest.raises(Exception):
        w.evaluate(w.substitute(w.diff(w.re(u ** 2), u), {u: 1}), backend="arb")
