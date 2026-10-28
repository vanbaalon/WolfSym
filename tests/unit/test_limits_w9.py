"""Wave 9 (W9-5): limits of complex-valued functions (wolfsymb.gruntz_complex): branch tracking of the principal log,
DirectedInfinity directions, ComplexInfinity for a growing modulus with a turning phase, Indeterminate proved for
oscillations on one argument. Expected values are checked numerically (certified Arb samples, the limits fuzz) and
against Mathematica's Limit; rows marked MMA_WRONG are where Mathematica 15 answers differently and the samples
show it is wrong."""
import mpmath
import pytest

import wolfsymb as ws
from wolfsymb import api

x = ws.symbol("x")
oo, moo = ws.oo, api._minus_oo


def _pt(p):
    return {"oo": oo, "-oo": moo}[p] if p in ("oo", "-oo") else ws.parse(p)


def _same(r, expected):
    if expected.startswith("DirectedInfinity("):
        return isinstance(r, api.DirectedInfinity) and api.equivalent(
            r.direction, ws.parse(expected[len("DirectedInfinity("):-1])) is True
    if expected in ("oo", "-oo", "zoo", "Indeterminate", "Unknown"):
        return r is {"oo": oo, "-oo": moo, "zoo": api.zoo, "Indeterminate": ws.Indeterminate,
                     "Unknown": ws.Unknown}[expected]
    return isinstance(r, ws.Expr) and api.equivalent(r, ws.parse(expected)) is True


CASES = [
    # branch tracking: parts of a complex function, Mathematica agrees
    ("sin(x + I)/x", "oo", "both", "0"),
    ("exp(x*log(x + 1) - x)^(1/x)", "-oo", "both", "oo"),
    ("exp(x*log(x + 1) - x)^(1/x)/x", "-oo", "both", "-exp(-1)"),
    ("exp(x*log(x + 2))^(1/x)", "-oo", "both", "oo"),
    ("log(x - exp(x*(x + 1)) + 1) - exp(pi/4 - x^2 + 2*x + 4)", "oo", "both", "oo"),
    ("(I*(x - 1)^(1/3) + 1)^(1/sinh(3*x^2))", "oo", "both", "1"),
    ("cos(sqrt(log(x)))", "0", "+", "oo"),
    ("atan(exp(x)) - atan((-1)^x - x + 1)", "oo", "both", "pi"),
    # directions (Mathematica: DirectedInfinity[...]; the C++ engine said ComplexInfinity)
    ("(x + (x + I))^(1/3)", "-oo", "both", "DirectedInfinity(1/2 + I*sqrt(3)/2)"),
    ("x*(1 + I)", "oo", "both", "DirectedInfinity((1 + I)/sqrt(2))"),
    ("sinh(log(log(-x))) - sqrt(x/3 - exp(x + 1) + I/3)", "oo", "both", "DirectedInfinity(-I)"),
    ("sqrt(x)/x", "0", "-", "DirectedInfinity(-I)"),
    # a turning phase on a growing modulus: ComplexInfinity (Mathematica: Indeterminate)
    ("x*exp(I*x)", "oo", "both", "zoo"),
    ("8*x^2*exp(-2*I*x^2)", "-oo", "both", "zoo"),
    # oscillation on one argument, proved: Indeterminate (Mathematica agrees)
    ("exp(I*x)", "oo", "both", "Indeterminate"),
    ("(-1)^x*sqrt(2)", "oo", "both", "Indeterminate"),
    ("sin(x + 1) - sin(x - 1)", "-oo", "both", "Indeterminate"),
    ("x*sin(x)", "oo", "both", "Indeterminate"),
    ("sqrt(x + 1)*cos(x)", "oo", "both", "Indeterminate"),
    # bounded oscillation kept away from 0 by interval bounds (2 + sin x >= 1)
    ("(sin(x) + 2)^(1/x)", "oo", "both", "1"),
    ("x*(sin(x) + 2)", "oo", "both", "oo"),
    ("(sin(x) - 2)*x", "oo", "both", "-oo"),
    # MMA_WRONG: Mathematica 15 answers Infinity / DirectedInfinity / Indeterminate; the phase turns (samples)
    ("(x^3 - 3*I*log(x))^(x^3 + x)", "oo", "both", "zoo"),                 # Mathematica: Infinity
    ("(2*x + 1)^((x^2 + x)/(x - 1/x + I))", "oo", "both", "zoo"),          # Mathematica: DirectedInfinity[E^(-I log 2)]
    ("((1/x^3 + 1)^(1/x))^(1/x)", "0", "both", "zoo"),                     # Mathematica: Infinity
    ("x^log(x)", "0", "-", "zoo"),                                          # Mathematica: Infinity
    ("(exp(I*x) - 2*x + 1)/(sin(x - 1/2)*(x - 1/2)^3)", "1/2", "both",
     "DirectedInfinity(cos(1/2) + I*sin(1/2))"),                            # Mathematica: Indeterminate
]


@pytest.mark.parametrize("f,pt,side,expected", CASES)
def test_complex_limits(f, pt, side, expected):
    r = ws.limit(ws.parse(f), x, _pt(pt), side)
    assert _same(r, expected), (f, pt, side, r)


def test_split_is_exact_at_large_x():
    """The cartesian split u + i v of wolfsymb.gruntz_complex equals f at large x (certified enclosures)."""
    from wolfsymb import gruntz as g, gruntz_complex as gc
    for text in ("tan(x + I*x^2)", "tanh(x + 2*I)", "coth(x/3 + I*x)", "log(I*x - x^3)", "(x - 2*I)^(1/3)",
                 "atan(x + I/x)", "(-x)^(I + 1/2)", "abs(x + I)*exp(I/x)"):
        f = ws.parse(text)
        ctx = g._Ctx(x)
        u, v = gc._Split(ctx).split(f)
        for xv in ("exp(5)", "exp(23)"):
            a = api.evaluate(f, {x: ws.parse(xv)}, backend="arb", digits=30)
            b = api.evaluate(u + ws.parse("I") * v, {x: ws.parse(xv)}, backend="arb", digits=30)
            with mpmath.workdps(40):
                d = abs(mpmath.mpc(mpmath.mpf(a.real) - mpmath.mpf(b.real), mpmath.mpf(a.imag) - mpmath.mpf(b.imag)))
                assert d < mpmath.mpf(10) ** -20 * max(1, abs(mpmath.mpf(a.real)) + abs(mpmath.mpf(a.imag))), text


def test_undecided_stays_unknown():
    # two independent oscillations: no proof of non-existence, no value
    assert ws.limit(ws.parse("sin(x + 1) - cos(x^2)"), x, oo) is ws.Unknown
    # a modulus that touches 0 on the oscillation (x sin(x)^2): neither oo nor a proof of Indeterminate
    assert ws.limit(ws.parse("x*sin(x)^2"), x, oo) is ws.Unknown


def test_two_sided_combination():
    from wolfsymb.gruntz import _two_sided
    D = api.DirectedInfinity
    assert _two_sided(oo, oo) is oo
    assert _two_sided(oo, moo) is ws.Indeterminate
    assert _two_sided(D(ws.parse("I")), D(ws.parse("I"))) == D(ws.parse("I"))
    assert _two_sided(D(ws.parse("I")), D(ws.parse("-I"))) is ws.Indeterminate
    assert _two_sided(api.zoo, oo) is api.zoo
    assert _two_sided(api.zoo, ws.parse("1")) is ws.Indeterminate
    assert _two_sided(ws.parse("1"), None) is None
