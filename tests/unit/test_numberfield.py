"""Number fields and factoring over algebraic extensions (core plan C1c)."""
from io import StringIO

import pytest

from wolfsymb import api, parse, script
from wolfsymb import _core
from wolfsymb.algebraic import to_algnum
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.numberfield import (factor_over, number_field, primitive_element, splitting_field, _poly_from_expr)

# (polynomial, extension, sorted degrees of the irreducible factors in Mathematica 15.0.1's FactorList[p, Extension -> e])
CASES = [
    ('x^4+1', 'sqrt(2)', [2, 2]),   # Mathematica Extension -> Sqrt[2]
    ('x^4+1', 'I', [2, 2]),   # Mathematica Extension -> I
    ('x^4+1', 'sqrt(-2)', [2, 2]),   # Mathematica Extension -> Sqrt[-2]
    ('x^4-10*x^2+1', 'sqrt(2)+sqrt(3)', [1, 1, 1, 1]),   # Mathematica Extension -> Sqrt[2]+Sqrt[3]
    ('x^4-10*x^2+1', '[sqrt(2),sqrt(3)]', [1, 1, 1, 1]),   # Mathematica Extension -> {Sqrt[2],Sqrt[3]}
    ('x^4-10*x^2+1', 'sqrt(2)', [2, 2]),   # Mathematica Extension -> Sqrt[2]
    ('x^2-2*y^2', 'sqrt(2)', [1, 1]),   # Mathematica Extension -> Sqrt[2]
    ('x^2+y^2', 'I', [1, 1]),   # Mathematica Extension -> I
    ('x^4-4', 'sqrt(2)', [1, 1, 2]),   # Mathematica Extension -> Sqrt[2]
    ('x^8-1', 'sqrt(2)', [1, 1, 2, 2, 2]),   # Mathematica Extension -> Sqrt[2]
    ('x^8-1', '[I,sqrt(2)]', [1, 1, 1, 1, 1, 1, 1, 1]),   # Mathematica Extension -> {I,Sqrt[2]}
    ('x^4+x^3+x^2+x+1', 'sqrt(5)', [2, 2]),   # Mathematica Extension -> Sqrt[5]
    ('x^4-x^2+1', 'sqrt(3)', [2, 2]),   # Mathematica Extension -> Sqrt[3]
    ('x^4-x^2+1', '[I,sqrt(3)]', [1, 1, 1, 1]),   # Mathematica Extension -> {I,Sqrt[3]}
    ('x^6-1', 'sqrt(-3)', [1, 1, 1, 1, 1, 1]),   # Mathematica Extension -> Sqrt[-3]
    ('x^6+x^3+1', 'sqrt(-3)', [3, 3]),   # Mathematica Extension -> Sqrt[-3]
    ('x^3-2', '2^(1/3)', [1, 2]),   # Mathematica Extension -> 2^(1/3)
    ('x^6-2', '2^(1/3)', [2, 4]),   # Mathematica Extension -> 2^(1/3)
    ('x^6-2', '[2^(1/3),sqrt(-3)]', [2, 2, 2]),   # Mathematica Extension -> {2^(1/3),Sqrt[-3]}
    ('x^4-2', '2^(1/4)', [1, 1, 2]),   # Mathematica Extension -> 2^(1/4)
    ('x^4+4', 'I', [1, 1, 1, 1]),   # Mathematica Extension -> I
    ('x^2-5*y^2+2*x*y', 'sqrt(6)', [1, 1]),   # Mathematica Extension -> Sqrt[6]
    ('x^4-6*x^2+1', 'sqrt(2)', [1, 1, 1, 1]),   # Mathematica Extension -> Sqrt[2]
    ('x^3-3*x+1', 'sqrt(3)', [3]),   # Mathematica Extension -> Sqrt[3]
    ('x^12-1', '[I,sqrt(3)]', [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),   # Mathematica Extension -> {I,Sqrt[3]}
    ('x^4+y^4', '[sqrt(2),I]', [1, 1, 1, 1]),   # Mathematica Extension -> {Sqrt[2],I}
    ('x^10-1', 'sqrt(5)', [1, 1, 2, 2, 2, 2]),   # Mathematica Extension -> Sqrt[5]
    ('x^8+1', '[I,sqrt(2)]', [2, 2, 2, 2]),   # Mathematica Extension -> {I,Sqrt[2]}
]


def _ext(e):
    return [parse(t) for t in e[1:-1].split(",")] if e.startswith("[") else parse(e)


def _degrees(r, names):
    out = []
    for f in (r.args if r.kind == "mul" else [r]):
        b = f.args[0] if f.kind == "pow" else f
        if b.kind == "number" or (f.kind == "pow" and f.args[1].to_python() < 0):
            continue
        d = max(sum(k) for k in _poly_from_expr(b, names, []))
        out += [d] * (int(f.args[1].to_python()) if f.kind == "pow" else 1)
    return sorted(d for d in out if d > 0)


@pytest.mark.parametrize("p,e,degs", CASES)
def test_factor_matches_mathematica(p, e, degs):
    P = parse(p)
    r = factor_over(P, _ext(e))
    names = sorted(s.name for s in _core.free_symbols(P))
    assert _degrees(r, names) == degs
    for pt in [(2, 3), (-1, 5), (7, -4)]:
        mp = {api.symbol(n): api.number(v) for n, v in zip(names, pt)}
        assert to_algnum(api.substitute(r, mp)).equals(to_algnum(api.substitute(P, mp)))


def test_factor_option_and_script():
    x = api.symbol("x")
    assert api.factor(parse("x^4+1"), extension=parse("sqrt(2)")) == factor_over(parse("x^4+1"), parse("sqrt(2)"))
    buf = StringIO()
    script.Interpreter(out=buf, echo=True).run("print(factor(x^2-2*y^2, extension -> sqrt(2)))", "t")
    assert "sqrt(2) * y" in buf.getvalue()


def test_automatic_extension():
    r = factor_over(parse("x^2 - 2"), "automatic")
    assert r == parse("x^2 - 2")           # nothing algebraic in the coefficients: stays over Q
    r = factor_over(parse("x^2 - 2*sqrt(2)*x + 2"), "automatic")
    assert r == parse("(x - sqrt(2))^2")


def test_primitive_element():
    pe = primitive_element([parse("sqrt(2)"), parse("sqrt(3)")])
    assert pe.degree == 4 and pe.verify()
    pe = primitive_element([parse("2^(1/3)"), parse("sqrt(-3)")])
    assert pe.degree == 6 and pe.verify()
    pe = primitive_element([parse("sqrt(2)"), parse("sqrt(8)")])      # dependent generators
    assert pe.degree == 2 and pe.verify()


def test_number_field_arithmetic():
    K = number_field(parse("sqrt(2)"))
    a = K.element(parse("1 + sqrt(2)"))
    assert K.degree == 2
    assert (a * a.inverse()) == 1
    assert (a * a).to_expr() == parse("3 + 2*sqrt(2)")
    assert a.minimal_polynomial() == parse("x^2 - 2*x - 1")
    assert to_algnum(a.to_expr()).equals(a.embedding())
    K2 = number_field([parse("sqrt(2)"), parse("I")])
    b = K2.element(parse("sqrt(2) + I"))
    assert (b ** -2 * b ** 2) == 1


def test_splitting_field():
    assert splitting_field(parse("x^3 - 2")).degree == 6
    assert splitting_field(parse("x^4 + 1")).degree == 4
    assert splitting_field(parse("x^2 - 2")).degree == 2
    assert splitting_field(parse("x^3 - 3*x + 1")).degree == 3
    with pytest.raises(UnsupportedDomainError):
        splitting_field(parse("x^5 - x - 1"))


def test_script_names():
    buf = StringIO()
    script.Interpreter(out=buf, echo=True).run("print(primitiveElement(sqrt(2), sqrt(3)))\nprint(splittingField(x^3-2))", "t")
    assert "x^4 - 10 * x^2 + 1" in buf.getvalue() and "x^6 + 108" in buf.getvalue()
