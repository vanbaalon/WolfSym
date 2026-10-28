"""Integration plan P8, D2: hyperlogarithm integration (wolfsymb.hyperint).

Values come out exactly in multiple zeta values and alternating sums reduced to the Data Mine basis (pi,
log 2, zeta(3), zeta(5), ...), Dirichlet beta values (Catalan's G) and dilogarithms at points of Q(i). Each
result is compared with the expected closed form and with certified quadrature to 35 digits.
"""

import warnings

import pytest

import wolfsymb as w
from wolfsymb import asin, atan, hpl, log, oo, pi, zeta
from wolfsymb.definite import catalan, evaluable, lastMethod
from wolfsymb.hyperint import (NotReducible, hyperlogIntegrate, hyperlogValue, iteratedIntegral, li2exact,
                               toHyperlogs)
from wolfsymb.integration import integrate_numeric

x, y, z = w.symbols("x y z")
q = w.rational
G = catalan()
Li2 = w.function("PolyLog", 2)


def num(e, digits=40):
    return complex(w.evaluate(e, backend="arb", digits=digits))


def close(got, want, digits=30):
    g, e = num(got, digits + 10), num(want, digits + 10)
    return abs(g - e) <= 10.0 ** (-digits) * max(1.0, abs(e))


CASES = [
    (log(x) * log(1 - x) / x, 0, 1, zeta(3)),
    (log(1 + x) / x, 0, 1, pi ** 2 / 12),
    (log(x) ** 2 / (1 + x), 0, 1, 3 * zeta(3) / 2),
    (hpl(x, 0, 1) / x, 0, 1, zeta(3)),
    (Li2(2, x) / x, 0, 1, zeta(3)),
    (Li2(2, -x) / x, 0, 1, -3 * zeta(3) / 4),
    (log(1 - x) / x, 0, 1, -pi ** 2 / 6),
    (log(x) / (1 - x), 0, 1, -pi ** 2 / 6),
    (log(x) / (1 + x), 0, 1, -pi ** 2 / 12),
    (log(1 - x) ** 2 / x, 0, 1, 2 * zeta(3)),
    (log(x) * log(1 + x) / x, 0, 1, -3 * zeta(3) / 4),
    (log(x) ** 3 / (1 - x), 0, 1, -pi ** 4 / 15),
    (log(x) * log(1 - x) ** 2 / x, 0, 1, -pi ** 4 / 180),
    (log(1 - x) * log(1 + x) / x, 0, 1, -5 * zeta(3) / 8),
    (log(x) ** 2 * log(1 - x) / x, 0, 1, -pi ** 4 / 45),
    (log(1 + x) ** 2 / x, 0, 1, zeta(3) / 4),
    (log(x) ** 4 / (1 + x), 0, 1, 45 * zeta(5) / 2),
    (hpl(x, 0, 1) / (1 + x), 0, 1, pi ** 2 * log(2) / 6 - 5 * zeta(3) / 8),
    (hpl(x, 0, 0, 1) / x, 0, 1, pi ** 4 / 90),
    (hpl(x, 0, 1) ** 2 / x, 0, 1, pi ** 2 * zeta(3) / 3 - 3 * zeta(5)),
    (hpl(x, 0, 1) * log(1 - x) / x, 0, 1, -pi ** 4 / 72),
    (log(x) * log(1 + x) / (1 - x), 0, 1, zeta(3) - pi ** 2 * log(2) / 4),
    (log(x) / (1 + x) ** 2, 0, 1, -log(2)),
    (x * log(x) / (1 + x), 0, 1, pi ** 2 / 12 - 1),
    (log(1 - x) * log(x), 0, 1, 2 - pi ** 2 / 6),
    (log(x) / w.sqrt(x), 0, 1, -4),
    (hpl(x, 0, 1) / x, 0, q(1, 2), 7 * zeta(3) / 8 - pi ** 2 * log(2) / 12 + log(2) ** 3 / 6),
    # letters +-I: Catalan's constant, dilogarithms at (1 +- I)/2
    (atan(x) / x, 0, 1, G),
    (log(x) / (1 + x ** 2), 0, 1, -G),
    (log(1 + x) / (1 + x ** 2), 0, 1, pi * log(2) / 8),
    (atan(x) / (x * (1 + x ** 2)), 0, 1, G / 2 + pi * log(2) / 8),
    (asin(x) / x, 0, 1, pi * log(2) / 2),
    # (0, oo): (0, 1) and x = 1/t
    (log(x) / (1 + x) ** 2, 0, oo, 0),
    (log(1 + x ** 2) / x ** 2, 0, oo, pi),
    (log(1 + x ** 2) / (1 + x ** 2), 0, oo, pi * log(2)),
]


@pytest.mark.parametrize("f,lo,hi,want", CASES, ids=[f"{c[0]}|{c[1]}..{c[2]}"[:60] for c in CASES])
def test_hyperlog_integrals(f, lo, hi, want):
    r = hyperlogIntegrate(f, x, lo, hi)
    assert close(r, want), (r, want)
    ref = integrate_numeric(evaluable(f), x, lo, hi, 35)
    assert abs(num(r, 45) - complex(ref)) < 1e-32 * max(1.0, abs(complex(ref))) + 10 * ref.radius


@pytest.mark.parametrize("f,want", [
    (log(x) * log(1 - x) / x, zeta(3)),
    (log(1 + x) / x, pi ** 2 / 12),
    (log(x) ** 2 / (1 + x), 3 * zeta(3) / 2),
    (hpl(x, 0, 1) / x, zeta(3)),
    (hpl(x, 0, 1) ** 2 / x, pi ** 2 * zeta(3) / 3 - 3 * zeta(5)),
])
def test_integrate_returns_the_data_mine_basis(f, want):
    r = w.integrate(f, x, 0, 1)
    assert w.expand(r - want) == 0, r
    assert lastMethod()["method"] in ("hyperlogarithms", "dilogarithm")    # log(1 + x)/x: the closed form (W9-3)


def test_unreduced_constants_are_identified_with_the_exact_form_kept():
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        r = w.integrate(atan(x) / (x * w.sqrt(1 - x ** 2)), x, 0, 1)
    assert close(r, pi * log(1 + w.sqrt(2)) / 2)
    msgs = [m.message for m in seen if getattr(m.message, "code", "") == "W_IDENTIFIED"]
    assert msgs and "mpl" in msgs[0].data["exact"]


ITERATED = [
    (1 / (1 - x * y), [(y, 0, 1), (x, 0, 1)], pi ** 2 / 6),
    (-log(x * y) / (1 - x * y), [(y, 0, 1), (x, 0, 1)], 2 * zeta(3)),
    (log(1 - x * y) / (x * y), [(y, 0, 1), (x, 0, 1)], -zeta(3)),
    (1 / (1 + x * y), [(y, 0, 1), (x, 0, 1)], pi ** 2 / 12),
    (log(x * y) ** 2 / (1 - x * y), [(y, 0, 1), (x, 0, 1)], pi ** 4 / 15),
    (1 / (1 - x * y * z), [(z, 0, 1), (y, 0, 1), (x, 0, 1)], zeta(3)),
    (1 / ((1 + x) * (x + y)), [(y, 0, 1), (x, 0, 1)], pi ** 2 / 12 + log(2) ** 2 / 2),
]


@pytest.mark.parametrize("f,ranges,want", ITERATED, ids=[str(c[0])[:40] for c in ITERATED])
def test_iterated_integrals_one_variable_at_a_time(f, ranges, want):
    r = iteratedIntegral(f, ranges)
    assert close(r, want), r


def test_parametric_letters_are_rescaled():
    # int_0^1 log(y)/(1 - x y) dy = Li2(x)/x: the letter 1/x gives G(0, 1/x; 1) = G(0, 1; x)
    r = w.definite.simp(hyperlogIntegrate(log(y) / (1 - x * y), y, 0, 1, sample={x: q(1, 3)}))
    assert close(w.substitute(r, {x: q(1, 3)}), w.substitute(-hpl(x, 0, 1) / x, {x: q(1, 3)}))
    assert "hpl" in str(r) and "mpl" not in str(r)


def test_words_and_regularisation():
    one = w.number(1)
    assert w.expand(hyperlogValue([0, 1]) + zeta(2)) == 0           # G(0, 1; 1) = -Li2(1)
    assert w.expand(hyperlogValue([1, 0]) - zeta(2)) == 0           # shuffle-regularised
    assert hyperlogValue([1]) == 0 and hyperlogValue([0]) == 0
    assert close(hyperlogValue([2, 1]), pi ** 2 / 12)               # t -> 1 - t: letters 0, 1, 2
    assert close(hyperlogValue([0, 0, -1]), 3 * zeta(3) / 4)        # -Li3(-1)
    assert toHyperlogs(log(1 - x), x) == {(one,): one}
    d = toHyperlogs(log(x) * log(1 + x), x)
    assert set(d) == {(w.number(0), w.number(-1)), (w.number(-1), w.number(0))}


def test_dilogarithm_table():
    I = w.I
    assert close(li2exact(I), -pi ** 2 / 48 + I * G)
    assert close(li2exact((1 + I) / 2), 5 * pi ** 2 / 96 - log(2) ** 2 / 8 + I * (G - pi * log(2) / 8))
    assert close(li2exact(w.number(2)), pi ** 2 / 4 - I * pi * log(2))
    assert li2exact(w.number(3)) is None


def test_not_linearly_reducible():
    with pytest.raises(NotReducible):
        hyperlogIntegrate(log(x) / (x ** 3 + x + 1), x, 0, 1)    # an irreducible cubic letter
