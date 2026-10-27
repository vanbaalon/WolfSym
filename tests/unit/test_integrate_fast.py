"""integrate_fast (wave 6, W6-6 and W6-9): every closed form is verified by differentiation, on random cases."""
import random

import pytest

import wolfsymb as w
from wolfsymb.calculus import diff, is_zero
from wolfsymb.integrate_fast import fast_antiderivative, numeric_check

x = w.parse("x")
rng = random.Random(20261027)


def _check(f_text):
    f = w.parse(f_text)
    F = fast_antiderivative(f, x)
    assert F is not None, f_text
    assert is_zero(diff(F, x) - f, positive=True) or numeric_check(F, f, x, need=3), f_text
    return F


def _r(lo, hi):
    return rng.randint(lo, hi)


def _pts(text):
    """Sample points inside the real domain of g(m x + n) for the by-parts cases (None: the default points)."""
    import re
    g = re.search(r"(asin|acos|atanh|log|atan|asinh)\((\d)\*x \+ \((-?\d)\)\)", text)
    if not g:
        return None
    m, n = int(g.group(2)), int(g.group(3))
    ts = ([w_ for w_ in (-3, -2, -1, 1, 2, 3)] if g.group(1) in ("asin", "acos", "atanh") else [1, 2, 3, 5, 7, 9])
    den = 4 if g.group(1) in ("asin", "acos", "atanh") else 2
    from fractions import Fraction
    return [(Fraction(t, den) - n) / m for t in ts]


def _random_cases():
    out = []
    for _ in range(25):                                   # powers of sin/cos/sinh/cosh, mixed angles
        a, b = _r(0, 4), _r(0, 4)
        c1, c2 = _r(1, 3), _r(1, 3)
        if a + b == 0:
            a = 2
        out.append(f"sin({c1}*x)^{a}*cos({c2}*x)^{b}")
    for _ in range(10):
        a, b = _r(1, 4), _r(0, 4)
        out.append(f"sinh(x)^{a}*cosh({_r(1, 2)}*x)^{b}")
    for _ in range(30):                                   # quadratic radicals
        a, b, c = _r(1, 5), _r(-4, 4), _r(-5, 6)
        q = f"({a}*x^2 + ({b})*x + ({c}))"
        out += [f"1/sqrt{q}", f"(({_r(-3, 3)})*x + {_r(-3, 3)})/sqrt{q}", f"sqrt{q}", f"(({_r(1, 3)})*x + {_r(-2, 2)})*sqrt{q}"]
    for _ in range(8):
        a, c = _r(1, 4), _r(-4, 5)
        out.append(f"1/(x*sqrt({a}*x^2 + ({c})))")
    for g in ("atan", "atanh", "asin", "acos", "asinh", "log"):
        for _ in range(6):                                # polynomial times inverse function of a linear argument
            m, n = _r(1, 3), _r(-2, 2)
            out.append(f"({_r(-3, 3)} + {_r(-3, 3)}*x + {_r(0, 3)}*x^2 + {_r(0, 2)}*x^3)*{g}({m}*x + ({n}))")
    return out


CASES = []
for t in _random_cases():
    CASES.append(t)


@pytest.mark.parametrize("text", CASES)
def test_random_verified_by_differentiation(text):
    f = w.parse(text)
    F = fast_antiderivative(f, x)
    if F is None:                                          # outside the classes (degenerate draws): nothing to check
        return
    assert is_zero(diff(F, x) - f, positive=True) or numeric_check(F, f, x, need=3, points=_pts(text)), text


def test_enough_cases_ran():
    hits = sum(fast_antiderivative(w.parse(t), x) is not None for t in CASES)
    assert hits >= 100, hits


@pytest.mark.parametrize("text,printed", [
    ("sin(x)^2*cos(x)^2", "x / 8 - sin(4 * x) / 32"),
    ("sin(x)^4", "3 * x / 8 - sin(2 * x) / 4 + sin(4 * x) / 32"),
    ("1/sqrt(x^2+1)", "asinh(x)"),
    ("1/sqrt(1-x^2)", "asin(x)"),
    ("1/sqrt(x^2-1)", "log(x + sqrt(x^2 - 1))"),
    ("1/(x*sqrt(x^2+1))", "-atanh(1 / sqrt(x^2 + 1))"),
    ("x*atan(x)", "atan(x) * (x^2 + 1) / 2 - x / 2"),
])
def test_mathematica_shapes(text, printed):
    assert str(_check(text)) == printed


def test_dispatch():
    for text in ("1/sqrt(x^2+1)", "atan(x)", "sin(x)^2*cos(x)^2", "x*asin(x)", "sqrt(x^2+4*x+9)"):
        f = w.parse(text)
        assert is_zero(diff(w.integrate(f, x), x) - f, positive=True) or numeric_check(w.integrate(f, x), f, x, need=3)
