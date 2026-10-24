"""Real scalar helpers: floor, ceil, truncate, round, fractionalPart, sign, unitStep, min, max, clamp
(GFX-CORE-003)."""

import numpy as np
import pytest

import wolfsymb as w
from wolfsymb import codegen
from wolfsymb.errors import NumericalPrecisionError, UnsupportedDomainError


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


r, pi, I = w.rational, w.pi, w.I
x, y = w.symbol("x", real=True), w.symbol("y", real=True)
n = w.symbol("n", integer=True)


def arb(e, digits=25):
    return w.evaluate(e, backend="arb", digits=digits).real


def test_exact_values_and_conventions():
    h = r(7, 2)
    assert (w.floor(h), w.ceil(h), w.truncate(h), w.round(h), w.fractionalPart(h)) == (3, 4, 3, 4, r(1, 2))
    assert (w.floor(-h), w.ceil(-h), w.truncate(-h), w.round(-h), w.fractionalPart(-h)) == (-4, -3, -3, -4, -r(1, 2))
    assert [w.round(r(k, 2)) for k in (-5, -3, -1, 1, 3, 5)] == [-2, -2, 0, 0, 2, 2]     # ties to even
    assert (w.sign(-3), w.sign(0), w.sign(r(1, 9))) == (-1, 0, 1)
    assert (w.unitStep(-1), w.unitStep(0), w.unitStep(2)) == (0, 1, 1)                     # 1 at 0
    with pytest.raises(UnsupportedDomainError):
        w.floor(1 + I)
    with pytest.raises(UnsupportedDomainError):
        w.sign(I)                                                     # not the complex phase


def test_folding_on_integers_and_assumptions():
    assert w.floor(n) == n and w.round(n + 1) == n + 1 and w.ceil(2 * n ** 2 - 3) == 2 * n ** 2 - 3
    assert w.fractionalPart(n - 4) == 0 and w.floor(w.ceil(x)) == w.ceil(x)
    assert w.floor(n / 2) != n / 2                                    # n/2 need not be an integer
    p, m = w.symbol("p", positive=True), w.symbol("m", negative=True)
    assert (w.sign(p), w.sign(m), w.unitStep(p), w.unitStep(m)) == (1, -1, 1, 0)
    assert w.sign(w.sign(x)) == w.sign(x)


def test_min_max_and_clamp():
    assert w.min(3, x, r(1, 2), w.min(y, x)) == w.min(r(1, 2), x, y)       # flattened, numbers reduced
    assert w.max(2, 5) == 5 and w.minimum(x) == x and w.max(x, x) == x
    assert w.clamp(x, 0, 1) == w.min(w.max(x, 0), 1)
    assert w.substitute(w.clamp(x, 0, 1), {x: r(5, 2)}) == 1 and w.substitute(w.clamp(x, 0, 1), {x: r(1, 3)}) == r(1, 3)
    assert w.min([4, 2]) == 2 and w.max(1, 7) == 7 and w.round(2.5) == 2   # Python numbers: the builtins
    with pytest.raises(UnsupportedDomainError):
        w.max(x, I)


def test_arb_values_and_jumps():
    assert arb(w.floor(pi)).startswith("3.0") and arb(w.ceil(-pi)).startswith("-3.0")
    assert arb(w.round(10 * pi)).startswith("31.0") and arb(w.sign(1 - pi)).startswith("-1.0")
    assert arb(w.fractionalPart(-pi)).startswith("-0.14159265358979323846")
    assert arb(w.max(pi, 3, w.E)).startswith("3.14159") and arb(w.unitStep(pi - 3)).startswith("1.0")
    # next to a jump: decided at a higher precision, never guessed
    assert float(arb(w.floor(1 - pi / 10 ** 40), digits=10)) == 0
    assert float(arb(w.floor(1 + pi / 10 ** 40), digits=10)) == 1
    # exactly on a jump but not exact in balls: no value is claimed
    on_jump = w.floor(w.sin(pi / 7) ** 2 + w.cos(pi / 7) ** 2)
    with pytest.raises(NumericalPrecisionError):
        w.evaluate(on_jump, backend="arb")


def test_generated_code_and_nan_policy():
    exprs = [w.floor(x), w.ceil(x), w.truncate(x), w.round(x), w.fractionalPart(x), w.sign(x), w.unitStep(x),
             w.max(x, y), w.clamp(x, 0, 1)]
    f = codegen.compile(exprs, [x, y])
    got = f(np.array([[2.5, 0.0], [-2.5, 1.0], [0.0, -1.0], [-0.7, np.nan], [np.nan, 1.0]]))
    assert got[0].tolist() == [2, 3, 2, 2, 0.5, 1, 1, 2.5, 1]
    assert got[1].tolist() == [-3, -2, -2, -2, -0.5, -1, 0, 1, 0]
    assert got[2].tolist() == [0, 0, 0, 0, 0, 0, 1, 0, 0]
    assert np.isnan(got[3][7]) and got[3][8] == 0                     # max(x, NAN) is NAN, unlike fmax
    assert np.isnan(got[4]).all()
    inf = f(np.array([[np.inf, 0.0], [-np.inf, 0.0]]))                  # non-finite input: C semantics
    assert inf[0].tolist()[:4] == [np.inf] * 4 and inf[0][5:7].tolist() == [1, 1] and inf[0][8] == 1
    assert inf[1].tolist()[:4] == [-np.inf] * 4 and inf[1][5:7].tolist() == [-1, 0] and inf[1][7] == 0
    assert np.isnan(inf[0][4])                                        # fractionalPart(inf) = inf - inf
    g = codegen.compile([w.floor(w.re(x)), w.min(x, 1)], [x], complex=True)
    out = g(np.array([[2.5 + 0j], [1 + 1j]]))
    assert out[0].tolist() == [2, 1] and np.isnan(out[1].real).all()   # non-real input: NAN


def test_derivatives_series_and_discontinuities():
    assert has_derivative_head(w.diff(w.floor(x ** 2), x))          # never a zero derivative across a jump
    assert w.diff(w.max(x ** 2, x), x) == w.piecewise([(1, w.le(x ** 2, x))], default=2 * x)
    with pytest.raises(UnsupportedDomainError):
        w.series(w.floor(1 + x), x, 0, 2)
    e = w.floor(2 * x) + w.max(x, y) + w.piecewise([(1, w.lt(x, 0))], default=0) + w.sign(y) + w.round(x)
    jumps = w.discontinuities(e, x)
    assert w.eq(w.fractionalPart(2 * x), 0) in jumps and w.eq(x, y) in jumps and w.eq(x, 0) in jumps
    assert w.eq(w.fractionalPart(x + r(1, 2)), 0) in jumps and w.eq(y, 0) not in jumps


def test_round_trips():
    e = w.floor(x) + w.ceil(y) + w.truncate(x) + w.round(x * y) + w.fractionalPart(x) + w.sign(x) + \
        w.unitStep(y) + w.clamp(x, 0, 1) + w.max(x, y, 2)
    syms = {"x": x, "y": y}
    assert w.deserialize(w.serialize(e)) == e and w.digest(w.deserialize(w.serialize(e))) == w.digest(e)
    assert w.parse(w.to_text(e), symbols=syms) == e
    assert w.from_mathematica(w.to_mathematica(e), symbols=syms) == e
    assert "IntegerPart[x]" in w.to_mathematica(e) and "Ceiling[y]" in w.to_mathematica(e)
    assert w.from_mathematica("Clip[x, {0, 1}]", symbols=syms) == w.clamp(x, 0, 1)
    latex = w.latex(e)
    assert r"\lfloor" in latex and r"\lceil" in latex and r"\operatorname{sgn}" in latex and r"\max" in latex


def test_scripts_and_converted_notebooks():
    import io
    from wolfsymb.convert import convert_text
    from wolfsymb.script import run_text
    ws = convert_text("a = Floor[Pi]\nb = Max[Pi, 3]\nc = Clip[5/2, {0, 1}]\n"
                      "d = IntegerPart[-7/2] + FractionalPart[-7/2]\ne = UnitStep[0] + Sign[-2]\nf[x_] := Max[x, 0]\n")
    out = io.StringIO()
    it = run_text(ws + "check(a = 3)\ncheck(b = pi)\ncheck(c = 1)\ncheck(d = -7/2)\ncheck(e = 0)\n"
                  "g := f(t)\ncheck(round(10^30 + 1/2) = 10^30)\ncheck(floor(-pi) = -4)\n", out=out)
    assert it.failed == [] and it.passed == 7, out.getvalue()
    assert str(it.env["g"]) == "max(0, t)"
