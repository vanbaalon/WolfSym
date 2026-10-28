"""Integration plan P8: definite integrals beyond antiderivatives (wolfsymb.definite).

Contour integration (D4), Euler integrals, numerical identification (D5) and the dispatch. Every value is
compared with the expected closed form to 30 digits; wolfsymb.integrate has already compared it with the
numerical integral (certified quadrature, or mpmath for oscillatory tails) at sample parameter values.
"""

import warnings

import pytest

import wolfsymb as w
from wolfsymb import cos, exp, log, oo, pi, sin, sqrt
from wolfsymb.definite import catalan, dirichletBeta, identifyIntegral, lastMethod

x, a, b, k = w.symbols("x a b k")
q = w.rational
G = catalan()


def close(got, want, sample=None, digits=30):
    """got == want to `digits` digits (parameters at sample)."""
    if sample:
        got, want = w.substitute(got, sample), w.substitute(want, sample)
    g = complex(w.evaluate(got, backend="arb", digits=digits + 10))
    e = complex(w.evaluate(want, backend="arb", digits=digits + 10))
    return abs(g - e) <= 10.0 ** (-digits) * max(1.0, abs(e))


def run(f, lo, hi, assume=None):
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        r = w.integrate(f, x, lo, hi, assume=assume)
    codes = [getattr(m.message, "code", None) for m in seen]
    return r, codes


# (integrand, a, b, assume, expected, sample for parameters)
RESIDUES = [
    (1 / (1 + x ** 2), -oo, oo, None, pi, None),
    (1 / (1 + x ** 4), -oo, oo, None, pi / sqrt(2), None),
    (x ** 2 / (1 + x ** 4), -oo, oo, None, pi / sqrt(2), None),
    (1 / (1 + x ** 2) ** 2, -oo, oo, None, pi / 2, None),
    (1 / (1 + x ** 2) ** 3, -oo, oo, None, 3 * pi / 8, None),
    (1 / ((1 + x ** 2) * (4 + x ** 2)), -oo, oo, None, pi / 6, None),
    (1 / (x ** 2 + 2 * x + 2), -oo, oo, None, pi, None),
    (1 / (1 + x ** 6), -oo, oo, None, 2 * pi / 3, None),
    (1 / (x ** 2 + a ** 2), -oo, oo, "a > 0", pi / a, {a: q(3, 2)}),
    (1 / ((x ** 2 + a ** 2) * (x ** 2 + b ** 2)), -oo, oo, "a > 0 && b > 0", pi / (a * b * (a + b)),
     {a: q(3, 2), b: q(5, 7)}),
    (x ** 2 / (x ** 2 + a ** 2) ** 2, -oo, oo, "a > 0", pi / (2 * a), {a: q(2, 3)}),
    (1 / (x ** 4 + a ** 4), -oo, oo, "a > 0", pi / (sqrt(2) * a ** 3), {a: q(5, 4)}),
    # Jordan's lemma
    (cos(x) / (1 + x ** 2), -oo, oo, None, pi / w.E, None),
    (cos(k * x) / (x ** 2 + a ** 2), -oo, oo, "k > 0 && a > 0", pi * exp(-k * a) / a, {a: q(3, 2), k: q(1, 3)}),
    (x * sin(x) / (1 + x ** 2), -oo, oo, None, pi / w.E, None),
    (cos(x) / (1 + x ** 2) ** 2, -oo, oo, None, pi / w.E, None),
    (cos(2 * x) / (1 + x ** 2), 0, oo, None, pi * exp(-2) / 2, None),
    (x * sin(a * x) / (x ** 2 + 1), 0, oo, "a > 0", pi * exp(-a) / 2, {a: q(7, 3)}),
    # poles on the axis (removable for the whole integrand)
    (sin(x) / x, -oo, oo, None, pi, None),
    (sin(x) / x, 0, oo, None, pi / 2, None),
    (sin(x) ** 2 / x ** 2, -oo, oo, None, pi, None),
    ((1 - cos(x)) / x ** 2, -oo, oo, None, pi, None),
    (sin(x) ** 3 / x ** 3, 0, oo, None, 3 * pi / 8, None),
    # a period: z = exp(I t)
    (1 / (2 + cos(x)), 0, 2 * pi, None, 2 * pi / sqrt(3), None),
    (1 / (a + b * cos(x)), 0, 2 * pi, "a > b && b > 0", 2 * pi / sqrt(a ** 2 - b ** 2), {a: q(5, 2), b: q(3, 2)}),
    (cos(2 * x) / (5 - 4 * cos(x)), 0, 2 * pi, None, pi / 6, None),
    (1 / (1 - 2 * a * cos(x) + a ** 2), 0, 2 * pi, "0 < a < 1", 2 * pi / (1 - a ** 2), {a: q(1, 3)}),
    (1 / (1 + a * cos(x)), 0, 2 * pi, "0 < a < 1", 2 * pi / sqrt(1 - a ** 2), {a: q(1, 3)}),
    (1 / (2 - cos(x)), 0, pi, None, pi / sqrt(3), None),
    (sin(x) ** 2 / (5 + 3 * cos(x)), 0, 2 * pi, None, 2 * pi / 9, None),
    (1 / (3 + sin(x)), -pi, pi, None, pi / sqrt(2), None),
    (1 / (5 - 3 * sin(x)) ** 2, 0, 2 * pi, None, 5 * pi / 32, None),
    (cos(3 * x) ** 2 / (5 - 4 * cos(2 * x)), 0, 2 * pi, None, 3 * pi / 8, None),
    # keyhole
    (1 / (sqrt(x) * (1 + x)), 0, oo, None, pi, None),
    (x ** q(-1, 3) / (1 + x), 0, oo, None, 2 * pi / sqrt(3), None),
    (sqrt(x) / (1 + x) ** 2, 0, oo, None, pi / 2, None),
    (1 / (1 + x ** 3), 0, oo, None, 2 * pi / (3 * sqrt(3)), None),
    (log(x) / (1 + x ** 2), 0, oo, None, 0, None),
    (log(x) ** 2 / (1 + x ** 2), 0, oo, None, pi ** 3 / 8, None),
    (log(x) / (1 + x) ** 2, 0, oo, None, 0, None),
    (log(x) / ((1 + x) * (2 + x)), 0, oo, None, log(2) ** 2 / 2, None),
    (sqrt(x) * log(x) / (1 + x) ** 2, 0, oo, None, pi, None),
    (x ** 2 / (x ** 4 + a ** 4), 0, oo, "a > 0", pi / (2 * sqrt(2) * a), {a: q(5, 4)}),
]


@pytest.mark.parametrize("f,lo,hi,assume,want,sample", RESIDUES, ids=[f"{c[0]}|{c[1]}..{c[2]}"[:60] for c in RESIDUES])
def test_contour_integrals(f, lo, hi, assume, want, sample):
    r, codes = run(f, lo, hi, assume)
    assert close(r, want, sample), (r, want)
    # rational integrands without parameters take the (cheaper) antiderivative route first (W9-3)
    assert lastMethod()["method"] in ("residues", "rational antiderivative", "binomial (Euler)")
    assert "W_PRINCIPAL" not in codes


def test_parametric_root_without_assumption_is_piecewise():
    r, _ = run(1 / (x ** 2 + a ** 2), -oo, oo)
    assert r.kind == "call" and r.name == "piecewise"
    assert close(r.args[0], pi / a, {a: q(3, 2)})


@pytest.mark.parametrize("f,want,pole", [
    (cos(x) / (x - 1), -pi * sin(1), 1),
    (1 / ((x - 1) * (x ** 2 + 1)), -pi / 2, 1),
])
def test_principal_values_are_flagged(f, want, pole):
    r, codes = run(f, -oo, oo)
    assert close(r, want)
    assert "W_PRINCIPAL" in codes
    assert lastMethod()["principal value"] is True


def test_double_pole_on_the_axis_is_refused():
    from wolfsymb.definite import Problem, NotApplicable
    from wolfsymb import residues
    p = Problem(cos(x) / x ** 2, x, -oo, oo, None)
    try:
        v = residues.route(p)
    except NotApplicable:
        v = None
    assert v is None


EULER = [
    (x ** 2 * exp(-x ** 2 + x), -oo, oo, 3 * sqrt(pi) * exp(q(1, 4)) / 4),
    (cos(x) * exp(-x ** 2), -oo, oo, sqrt(pi) * exp(q(-1, 4))),
    (exp(-x) / sqrt(x), 0, oo, sqrt(pi)),
    (x ** 3 * exp(-2 * x), 0, oo, q(3, 8)),
]


@pytest.mark.parametrize("f,lo,hi,want", EULER, ids=[str(c[0])[:40] for c in EULER])
def test_euler_integrals(f, lo, hi, want):
    r, _ = run(f, lo, hi)
    assert close(r, want), r


IDENTIFIED = [
    (log(sin(x)), 0, pi / 2, -pi * log(2) / 2),
    (x / sin(x), 0, pi / 2, 2 * G),
    (x / (exp(x) - 1), 0, oo, pi ** 2 / 6),
    (exp(-x) * log(x), 0, oo, -w.EulerGamma),
    (log(1 + w.tan(x)), 0, pi / 4, pi * log(2) / 8),
]


@pytest.mark.parametrize("f,lo,hi,want", IDENTIFIED, ids=[str(c[0])[:40] for c in IDENTIFIED])
def test_numerical_identification_is_marked(f, lo, hi, want):
    r, codes = run(f, lo, hi)
    assert close(r, want, digits=40)
    assert "W_IDENTIFIED" in codes
    assert lastMethod()["trust"] == "identified (numerical)"


def test_identify_integral_directly():
    assert close(identifyIntegral(log(w.cos(x)), x, 0, pi / 2), -pi * log(2) / 2, digits=40)


def test_constants():
    assert close(G, w.parse("915965594177219015054603514932384110774149374281672134266498/10^60"), digits=50)
    for n, want in [(1, pi / 4), (3, pi ** 3 / 32), (5, 5 * pi ** 5 / 1536)]:
        assert close(dirichletBeta(n), want)
    import mpmath as mp
    with mp.workdps(40):
        ref = mp.nsum(lambda j: (-1) ** j / (2 * j + 1) ** 4, [0, mp.inf])
    assert abs(float(w.evaluate(dirichletBeta(4), backend="arb", digits=30)) - float(ref)) < 1e-14


def test_routes_leave_unrelated_integrals_alone():
    # elementary antiderivatives keep the old path (and its convergence conditions)
    r, _ = run(exp(-a * x), 0, oo)
    assert r.kind == "call" and r.name == "piecewise"
    assert w.integrate(x ** 2, x, 0, 1) == q(1, 3)


def test_divergent_integral_is_not_regularised():
    from wolfsymb.hyperint import NotReducible, hyperlogIntegrate
    with pytest.raises(NotReducible):
        hyperlogIntegrate(log(x) / x, x, 0, 1)
    with pytest.raises(NotReducible):
        hyperlogIntegrate(1 / (1 - x), x, 0, 1)
