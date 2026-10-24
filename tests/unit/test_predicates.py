"""Typed predicates, Boolean combinations and lazy piecewise expressions (GFX-CORE-002)."""

import numpy as np
import pytest

import wolfsymb as w
from wolfsymb import codegen
from wolfsymb.errors import UnsupportedDomainError

x, y = w.symbols("x y")
r = w.rational
Unknown = w.api.Unknown


def at(e, **values):
    return w.truth(e, {w.symbol(k): v for k, v in values.items()})


def test_folding_and_canonical_forms():
    assert w.lt(1, 2) == w.true and w.le(2, 2) == w.true and w.lt(2, 2) == w.false
    assert w.gt(x, 0) == w.lt(0, x) and w.ge(x, y) == w.le(y, x)          # > and >= are stored swapped
    assert w.eq(y, x) == w.eq(x, y) and w.ne(3, 3) == w.false and w.eq(x, x) == w.true
    assert w.not_(w.not_(w.lt(x, 1))) == w.lt(x, 1) and w.not_(w.true) == w.false
    assert w.and_(w.lt(x, 1), w.true, w.gt(x, 0), w.lt(x, 1)) == w.and_(w.gt(x, 0), w.lt(x, 1))
    assert w.and_() == w.true and w.or_() == w.false
    assert w.or_(w.lt(x, 1), w.true) == w.true and w.and_(w.lt(x, 1), w.false) == w.false
    with pytest.raises(UnsupportedDomainError):
        w.lt(1 + w.I, 2)                                                   # no ordering of non-real values


def test_regions_with_strict_and_non_strict_boundaries():
    half_plane = w.lt(x + y, 1)
    disk = w.le(x ** 2 + y ** 2, 1)
    open_disk = w.lt(x ** 2 + y ** 2, 1)
    annulus = w.and_(w.le(r(1, 4), x ** 2 + y ** 2), w.lt(x ** 2 + y ** 2, 1))
    assert at(half_plane, x=0, y=0) is True and at(half_plane, x=r(1, 2), y=r(1, 2)) is False
    assert at(disk, x=1, y=0) is True and at(open_disk, x=1, y=0) is False      # on the boundary
    assert at(annulus, x=r(1, 2), y=r(1, 2)) is True and at(annulus, x=r(1, 10), y=0) is False
    assert at(annulus, x=r(1, 2), y=0) is True and at(annulus, x=1, y=0) is False
    nested = w.or_(w.and_(open_disk, w.not_(w.lt(x, 0))), w.gt(y, 2))
    assert at(nested, x=r(1, 2), y=0) is True and at(nested, x=r(-1, 2), y=0) is False
    assert at(nested, x=-5, y=3) is True


def test_unknown_stays_unknown():
    assert w.truth(w.lt(x, 1)) is Unknown
    with pytest.raises(Exception):
        bool(w.truth(w.lt(x, 1)))
    assert w.truth(w.lt(w.pi, r(22, 7))) is True
    assert w.truth(w.eq(w.sqrt(2) * w.sqrt(3), w.sqrt(6))) is True
    assert w.truth(w.eq((w.sqrt(2) + 1) ** 2, 3 + 2 * w.sqrt(2))) is True            # exact zero test
    # a nested radical (denesting needs a numerical sign argument): never claimed false
    assert w.truth(w.eq(w.sqrt(2) + w.sqrt(3), w.sqrt(5 + 2 * w.sqrt(6)))) is not False
    assert w.truth(w.ne(w.pi, r(355, 113))) is True


def test_piecewise_is_lazy():
    pw = w.piecewise([(0, w.le(x, 0))], default=w.log(x))
    assert w.substitute(pw, {x: -1}) == 0 or w.evaluate(w.substitute(pw, {x: -1}), backend="arb").real.startswith("0")
    # arg(0) raises when evaluated: the branch that is not chosen must never be evaluated
    lazy = w.piecewise([(1, w.le(x, 0))], default=w.arg(x))
    for v in (0, -1):
        assert w.evaluate(w.substitute(lazy, {x: v}), backend="arb").real.startswith("1")
    assert abs(float(w.evaluate(w.substitute(pw, {x: r(1, 2)}), backend="arb").real) + 0.6931471805599453) < 1e-15
    f = codegen.compile([pw], [x])
    got = f(np.array([[-1.0], [0.0], [2.0]])).ravel()
    assert got[0] == 0 and got[1] == 0 and abs(got[2] - np.log(2)) < 1e-15
    source = w._core.generate_code([pw], [x], "c", False, "f")
    assert source.index("log(") > source.index("else")                     # log only in its branch


def test_piecewise_folding_order_and_default():
    assert w.piecewise([(1, w.false), (2, w.true), (3, w.lt(x, 1))], default=4) == 2
    assert w.piecewise([(1, w.false)], default=5) == 5
    pw = w.piecewise([(x ** 2, w.lt(x, 0)), (x, w.lt(x, 1))], default=1)
    assert w.substitute(pw, {x: r(-1, 2)}) == r(1, 4)
    assert w.substitute(pw, {x: r(1, 2)}) == r(1, 2) and w.substitute(pw, {x: 3}) == 1
    assert w.diff(pw, x) == w.piecewise([(2 * x, w.lt(x, 0)), (1, w.lt(x, 1))], default=0)
    with pytest.raises(UnsupportedDomainError):
        w.diff(w.lt(x, 1) * x, x)                                          # a step function: use piecewise


def test_round_trips_keep_order_default_and_conditions():
    pw = w.piecewise([(x ** 2, w.lt(x, 0)), (w.log(x), w.and_(w.le(1, x), w.ne(x, 2)))], default=y)
    assert w.deserialize(w.serialize(pw)) == pw
    assert w.digest(w.deserialize(w.serialize(pw))) == w.digest(pw)
    assert w.parse(w.to_text(pw)) == pw
    assert w.from_mathematica(w.to_mathematica(pw)) == pw
    assert w.from_mathematica("Piecewise[{{x, x > 0}}]") == w.piecewise([(x, w.gt(x, 0))], default=0)
    assert w.from_mathematica("0 < x < 1 && !(y == 2)") == w.and_(w.lt(0, x), w.lt(x, 1), w.not_(w.eq(y, 2)))
    assert w.free_symbols(pw) == {x, y}
    assert w.substitute(pw, {y: 7}) == w.piecewise([(x ** 2, w.lt(x, 0)), (w.log(x), w.and_(w.le(1, x), w.ne(x, 2)))],
                                                     default=7)
    latex = w.latex(pw)
    assert r"\begin{cases}" in latex and r"\land" in latex and r"\ne" in latex


def test_generated_code_predicates_and_nan_policy():
    annulus = w.and_(w.le(r(1, 4), x ** 2 + y ** 2), w.lt(x ** 2 + y ** 2, 1))
    f = codegen.compile([annulus, w.or_(w.lt(x, 0), w.gt(y, 1)), w.not_(w.eq(x, y))], [x, y])
    got = f(np.array([[0.5, 0.5], [0.1, 0.0], [np.nan, 0.5], [2.0, 2.0]]))
    assert got[0].tolist() == [1.0, 0.0, 0.0] and got[1].tolist() == [0.0, 0.0, 1.0]
    assert np.isnan(got[2]).all()                                           # NaN operands: undecided
    assert got[3].tolist() == [0.0, 1.0, 0.0]
    g = codegen.compile([w.piecewise([(1, w.lt(x, 0))], default=2)], [x], complex=True)
    assert np.isnan(g(np.array([[1 + 1j]])).real).all()                     # ordering a non-real value


def test_scripts_and_converted_notebooks():
    import io
    from wolfsymb.convert import convert_text
    from wolfsymb.script import run_text
    ws = convert_text("f[x_] := Piecewise[{{x^2, x < 0}, {x, x < 1}}, 1]\na = f[-2]\nb = f[1/2]\n")
    out = io.StringIO()
    it = run_text(ws + """g(x) := if(x > 0, log(x), 0)
h := g(t)
check(h /. t -> 3 = log(3))
check(g(-2) = 0)
check(a = 4)
check(b = 1/2)
d := t > 0 && t < 1
check(d /. t -> 1/2)
check(pi < 22/7)
""", out=out)
    assert it.failed == [] and it.passed == 6, out.getvalue()
    assert str(it.env["h"]) == "piecewise(log(t), 0 < t, 0)" and str(it.env["d"]) == "0 < t && t < 1"
