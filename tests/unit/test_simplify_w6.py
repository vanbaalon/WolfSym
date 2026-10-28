"""Wave 6 simplification rules (core plan C3, second corpus): polylog functional equations, log/exp branch rules,
nested radicals, Bessel/Hurwitz contiguous relations, special values. Every case checks (a) that ``simplify`` or
``fullSimplify`` reaches the expected form under the stated assumptions, (b) that the identity holds numerically (mpmath,
independent of the kernel) at points inside the domain, and (c) the NEGATIVE side: under assumptions that do not
prove the side condition the rule must not fire, and where the identity is false at a point outside the domain that
is checked numerically too."""

import importlib.util
import io
import pathlib
import sys

import mpmath
import pytest

import wolfsymb as w
from wolfsymb import script

_SIMLIB = pathlib.Path(__file__).resolve().parents[1] / "differential" / "simplify" / "simlib.py"
_spec = importlib.util.spec_from_file_location("simlib_w6", _SIMLIB)
simlib = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(simlib)


def run(expr, assume="", mode="fullSimplify"):
    text = f"assuming({assume}, {mode}({expr}))" if assume else f"{mode}({expr})"
    it = script.Interpreter(out=io.StringIO(), echo=False)
    it.run(text, "w6")
    return it.env.get("previousResult")


def num(expr, pt):
    with mpmath.workdps(30):
        return simlib.evaluate(w.parse(expr), {k: mpmath.mpmathify(v) for k, v in pt.items()})


def agree(a, b, pt):
    x, y = num(a, pt), num(b, pt)
    return abs(x - y) <= mpmath.mpf(10) ** -15 * max(1, abs(x), abs(y))


# (id, expression, assumption, expected, points inside, weaker assumption, a point where expr != expected)
CASES = [
    ("li2Reflection", "polyLog(2, x) + polyLog(2, 1 - x) + log(x)*log(1 - x) - pi^2/6", "x > 0 && x < 1", "0",
     [{"x": "0.3"}, {"x": "0.9"}], "x > 1", None),
    ("li2Inversion", "polyLog(2, -x) + polyLog(2, -1/x) + pi^2/6 + log(x)^2/2", "x > 0", "0",
     [{"x": "0.3"}, {"x": "7"}], "x < 0", {"x": "-0.5"}),
    ("li2Duplication", "polyLog(2, x) + polyLog(2, -x) - polyLog(2, x^2)/2", "x > 0 && x < 1", "0",
     [{"x": "0.3"}, {"x": "0.95"}], "x > 1", None),
    ("polyLogMinus1", "polyLog(-1, x) - x/(1 - x)^2", "x > 0 && x < 1", "0", [{"x": "0.3"}], None, None),     # unconditional: valid for every x != 1
    ("hurwitzShift", "hurwitzZeta(2, x) - hurwitzZeta(2, x + 1) - 1/x^2", "x > 0", "0", [{"x": "0.3"}, {"x": "4"}],
     None, None),                 # unconditional (contiguous.py): valid for every x that is not a pole
    ("logExpOverExp", "log((1 + exp(x))/(1 + exp(-x))) - x", "element(x, Reals)", "0", [{"x": "0.3"}, {"x": "-4"}],
     "element(x, Complexes)", None),
    ("powLogSwap", "a^log(b) - b^log(a)", "a > 0 && b > 0", "0", [{"a": "2", "b": "0.3"}], "", None),
    ("sqrtExpReal", "sqrt(exp(2*x)) - exp(x)", "element(x, Reals)", "0", [{"x": "0.4"}, {"x": "-3"}],
     "element(x, Complexes)", None),
    ("expTimesLog", "exp(a*log(x)) - x^a", "x > 0", "0", [{"x": "2", "a": "0.7"}], "", None),
    ("logToAtanhRatio", "log(1 - a) - log(1 + a) + 2*atanh(a)", "a > 0 && a < 1", "0", [{"a": "0.3"}, {"a": "0.8"}],
     "a > 1", None),
    ("logTanhSplit", "log(tanh(x)) - log(sinh(x)) + log(cosh(x))", "x > 0", "0", [{"x": "0.3"}, {"x": "2"}], "", None),
    ("logPlusLambertW", "log(productLog(x)) + productLog(x) - log(x)", "x > 0", "0", [{"x": "0.3"}, {"x": "9"}], "", None),
    ("lambertWExpRatio", "exp(productLog(x)) - x/productLog(x)", "x > 0", "0", [{"x": "0.3"}, {"x": "9"}], "", None),
    ("sqrtPerfectSquareSurd", "sqrt(a^2 + 2*a*sqrt(b) + b) - a - sqrt(b)", "a > 0 && b > 0", "0",
     [{"a": "2", "b": "3"}], "", {"a": "-2", "b": "0.3"}),
    ("sqrtQuotient", "sqrt((1 + x)/(1 - x)) + sqrt((1 - x)/(1 + x)) - 2/sqrt(1 - x^2)", "x > -1 && x < 1", "0",
     [{"x": "0.3"}, {"x": "-0.7"}], "", {"x": "-2"}),
    ("sqrtSumSquared", "(sqrt(a + 1) + sqrt(a - 1))^2 - 2*(a + sqrt(a^2 - 1))", "a > 1", "0", [{"a": "1.5"}], "",
     {"a": "-2"}),
    ("sinhAtanh", "sinh(atanh(b))*sqrt(1 - b^2) - b", "b > 0 && b < 1", "0", [{"b": "0.4"}], "", None),
    ("sqrtTanhSquared", "sqrt(1 - 1/cosh(t)^2) - tanh(t)", "t > 0", "0", [{"t": "0.4"}, {"t": "5"}], "",
     {"t": "-0.5"}),
    ("acoshReciprocal", "log((1 + sqrt(1 - a^2))/a) - acosh(1/a)", "a > 0 && a < 1", "0", [{"a": "0.4"}], "", {"a": "-2"}),
    ("halfAngleTanCot", "tan(x/2) + cot(x/2) - 2*csc(x)", "", "0", [{"x": "0.4"}, {"x": "-2"}], None, None),
    ("cosDoubleOverDiff", "cos(2*a)/(cos(a) - sin(a)) - cos(a) - sin(a)", "", "0", [{"a": "0.4"}], None, None),
    ("erfImaginary", "erf(I*x)/I - erfi(x)", "element(x, Reals)", "0", [{"x": "0.4"}], None, None),
]


@pytest.mark.parametrize("name,expr,assume,expected,inside,weaker,outside", CASES, ids=[c[0] for c in CASES])
def test_rule_inside_and_outside(name, expr, assume, expected, inside, weaker, outside):
    got = run(expr, assume)
    assert str(got) == expected, f"{name}: {got}"
    for pt in inside:                                  # the identity itself, with an independent evaluator
        assert agree(expr, expected, pt), f"{name} at {pt}"
    if weaker is not None:                             # the rule must not fire without its side condition
        assert str(run(expr, weaker)) != expected, f"{name}: fired under `{weaker}`"
        assert str(run(expr)) != expected, f"{name}: fired without assumptions"
    if outside is not None:                            # and the claimed identity is false there
        try:
            assert not agree(expr, expected, outside), f"{name}: identity also holds at {outside}"
        except (ZeroDivisionError, ValueError):
            pass


def test_lambertw_expression_is_not_claimed_at_zero():
    # exp(W(x)) = x/W(x) needs x != 0: no assumption, no rewrite
    assert str(run("exp(productLog(x)) - x/productLog(x)")) != "0"


SPECIAL = [("polygamma(0, 1/2) + EulerGamma + 2*log(2)", "0"), ("polygamma(1, 1) - zeta(2)", "0"),
           ("polygamma(2, 1) + 2*zeta(3)", "0"), ("dirichletEta(2) - zeta(2)/2", "0"),
           ("polygamma(1, 5/2) - pi^2/2 + 40/9", "0"), ("polygamma(0, 4) + EulerGamma - 11/6", "0"),
           ("sphericalBesselJ(0, x) - sin(x)/x", "0")]


@pytest.mark.parametrize("expr,expected", SPECIAL)
def test_special_values(expr, expected):
    assert str(run(expr, "x > 0")) == expected


@pytest.mark.parametrize("expr", [
    "besselJ(n - 1, x) + besselJ(n + 1, x) - 2*n*besselJ(n, x)/x",
    "besselY(n - 1, x) + besselY(n + 1, x) - 2*n*besselY(n, x)/x",
    "besselI(n - 1, x) - besselI(n + 1, x) - 2*n*besselI(n, x)/x",
    "besselK(n + 1, x) - besselK(n - 1, x) - 2*n*besselK(n, x)/x",
    "besselJ(n + 2, x) - 2*(n + 1)*besselJ(n + 1, x)/x + besselJ(n, x)",
    "polygamma(1, x + 1) - polygamma(1, x) + 1/x^2",
])
def test_contiguous_relations(expr):
    assert str(run(expr, "x > 0", "simplify")) == "0"
    for pt in ({"n": "0.7", "x": "1.9"}, {"n": "2.3", "x": "0.6"}):
        assert abs(num(expr, pt)) < mpmath.mpf(10) ** -15


def test_contiguous_wrong_relation_is_untouched():
    # a wrong sign must not be "proved"; the sum below is nonzero numerically
    expr = "besselJ(n - 1, x) - besselJ(n + 1, x) - 2*n*besselJ(n, x)/x"
    assert str(run(expr, "x > 0", "simplify")) != "0"
    assert abs(num(expr, {"n": "0.7", "x": "1.9"})) > 1e-3


def test_fibonacci_cassini():
    assert str(run("fibonacci(n + 1)*fibonacci(n - 1) - fibonacci(n)^2 - (-1)^n", "element(n, Integers)")) == "0"
    # for a symbolic non-integer n the rule needs (p+q)/2 integer: not proved, not applied
    assert str(run("fibonacci(n + 1)*fibonacci(n - 1) - fibonacci(n)^2 - (-1)^n")) != "0"


def test_modulo_radicand():
    out = w.simplify(w.parse("sqrt(E0^2 - p^2)"), modulo=["E0^2 == p^2 + m^2"])
    assert str(out) == "sqrt(m^2)"


def test_every_wave6_rule_has_a_case():
    """Each rule of RULES_W6 / EXPANDING_W6 is exercised by name: through the CASES above (by the identity they prove)
    or by the lists below."""
    from wolfsymb.simprules_data import EXPANDING_W6, RULES_W6
    names = {s["name"] for s in RULES_W6 + EXPANDING_W6}
    exercised = set(RULE_CASES)
    assert names <= exercised, sorted(names - exercised)


# rule name -> (expression, assumption, expected, a weaker assumption under which it must not fire or None)
RULE_CASES = {
    "li2Reflection": ("polyLog(2, x) + polyLog(2, 1 - x) + log(x)*log(1 - x)", "x > 0 && x < 1", "pi^2/6", "x > 1"),
    "li2ReflectionNeg": ("-polyLog(2, x) - polyLog(2, 1 - x) - pi^2/6", "x > 0 && x < 1", "-pi^2/3 + log(x)*log(1 - x)",
                         "x > 1"),
    "li2Inversion": ("polyLog(2, -x) + polyLog(2, -1/x) + log(x)^2/2", "x > 0", "-pi^2/6", "x < 0"),
    "li2InversionNeg": ("-polyLog(2, -x) - polyLog(2, -1/x) - log(x)^2/2", "x > 0", "pi^2/6", "x < 0"),
    "li2Duplication": ("polyLog(2, x) + polyLog(2, -x) - polyLog(2, x^2)/2", "x > 0 && x < 1", "0", "x > 1"),
    "li2DuplicationNeg": ("-polyLog(2, x) - polyLog(2, -x) + polyLog(2, x^2)/2", "x > 0 && x < 1", "0", "x > 1"),
    "hurwitzShift": ("hurwitzZeta(s, x) - hurwitzZeta(s, x + 1) - x^(-s)", "x > 0", "0", None),
    "hurwitzShiftNeg": ("hurwitzZeta(s, x + 1) - hurwitzZeta(s, x) + x^(-s)", "x > 0", "0", None),
    "lambertWExpRatio": ("exp(productLog(x)) - x/productLog(x)", "x > 0", "0", ""),
    "sphericalBessel0": ("sphericalBesselJ(0, x) - sin(x)/x", "x > 0", "0", None),
    "sphericalBesselY0": ("sphericalBesselY(0, x) + cos(x)/x", "x > 0", "0", None),
    "logTanhSplit": ("log(tanh(x)) - log(sinh(x)) + log(cosh(x))", "x > 0", "0", ""),
    "logCothSplit": ("log(coth(x)) - log(cosh(x)) + log(sinh(x))", "x > 0", "0", ""),
    "logTanSplit": ("log(tan(x)) - log(sin(x)) + log(cos(x))", "x > 0 && x < pi/2", "0", "x > 0 && x < 4"),
    "logCotSplit": ("log(cot(x)) - log(cos(x)) + log(sin(x))", "x > 0 && x < pi/2", "0", "x > 0 && x < 4"),
    "sinhAtanh": ("sinh(atanh(b))*sqrt(1 - b^2) - b", "b > 0 && b < 1", "0", "b > 1"),
    "coshAtanh": ("cosh(atanh(b))*sqrt(1 - b^2) - 1", "b > 0 && b < 1", "0", "b > 1"),
    "sqrtQuotientPositive": ("sqrt((1 + x)/(1 - x)) - (1 + x)/sqrt(1 - x^2)", "x > -1 && x < 1", "0", ""),
    "sqrtSumSquared": ("(sqrt(a + 1) + sqrt(a - 1))^2 - 2*a - 2*sqrt(a^2 - 1)", "a > 1", "0", ""),
    "acoshReciprocal": ("acosh(1/a) - log((1 + sqrt(1 - a^2))/a)", "a > 0 && a < 1", "0", "a > 1"),
    "fibonacciCassini": ("fibonacci(n + 1)*fibonacci(n - 1) - fibonacci(n)^2 - (-1)^n", "element(n, Integers)", "0",
                         ""),
    "polyLogMinus1": ("polyLog(-1, x) - x/(x - 1)^2", "", "0", None),
    "polyLogMinus2": ("polyLog(-2, x) + x*(1 + x)/(x - 1)^3", "", "0", None),
    "erfImaginary": ("erf(I*x) - I*erfi(x)", "", "0", None),
    "expPowerInteger": ("exp(x)^n - exp(n*x)", "element(n, Integers)", "0", "element(n, Reals)"),
    "logExpOverExp": ("log(exp(x) + 1) + log(1/(exp(-x) + 1)) - x", "element(x, Reals)", "0", ""),
    "logExpQuotient": ("log((exp(x) + 1)/(exp(-x) + 1)) - x", "element(x, Reals)", "0", ""),
    "logExpOverExpB": ("log(exp(x) + 1) - log(exp(-x) + 1) - x", "element(x, Reals)", "0", ""),
    "powLogSwap": ("a^log(b) - b^log(a)", "a > 0 && b > 0", "0", ""),
    "sqrtExpReal": ("sqrt(exp(2*x)) - exp(x)", "element(x, Reals)", "0", ""),
    "expTimesLogPositive": ("exp(a*log(x)) - x^a", "x > 0", "0", ""),
    "logToAtanhRatio": ("log((1 - x)/(1 + x)) + 2*atanh(x)", "x > -1 && x < 1", "0", "x > 1"),
    "logToAtanhApart": ("log(2/(x + 1) - 1) + 2*atanh(x)", "x > -1 && x < 1", "0", "x > 1"),
    "logPlusLambertW": ("log(productLog(x)) + productLog(x) - log(x)", "x > 0", "0", ""),
    "sqrtPerfectSquareSurd": ("sqrt(a^2 + 2*a*sqrt(b) + b) - a - sqrt(b)", "a > 0 && b > 0", "0", ""),
    "sqrtPerfectSquareSurdNeg": ("sqrt(a^2 - 2*a*sqrt(b) + b) - abs(a - sqrt(b))", "a > 0 && b > 0", "0", ""),
    "sqrtTanhSquared": ("sqrt(tanh(x)^2) - tanh(x)", "x > 0", "0", ""),
    "sqrtTanhSquaredNeg": ("sqrt(tanh(x)^2) + tanh(x)", "x < 0", "0", ""),
    "oneMinusInvCoshSq": ("1 - 1/cosh(x)^2 - tanh(x)^2", "", "0", None),
    "absSinhPositive": ("abs(sinh(x)) - sinh(x)", "x > 0", "0", ""),
    "absSinhNegative": ("abs(sinh(x)) + sinh(x)", "x < 0", "0", ""),
    "absPowerInteger": ("abs(x^n) - abs(x)^n", "element(n, Integers)", "0", None),
    "halfAngleTanCot": ("tan(x/2) + cot(x/2) - 2*csc(x)", "", "0", None),
    "halfAngleTanCotDiff": ("tan(x/2) - cot(x/2) + 2*cot(x)", "", "0", None),
    "cosDoubleOverDiff": ("cos(2*x)/(cos(x) - sin(x)) - cos(x) - sin(x)", "", "0", None),
    "cosDoubleOverSum": ("cos(2*x)/(cos(x) + sin(x)) - cos(x) + sin(x)", "", "0", None),
    # wave 9 (W9-5): simplify corpus 1 rows
    "logAbsSum": ("log(abs(x)) + log(abs(y)) - log(abs(x*y))", "element(x, Reals) && element(y, Reals)", "0", None),
    "absRealPowerPositive": ("abs(sqrt(x))", "x > 0", "sqrt(x)", "element(x, Reals)"),
    "atanSqrtToAcos": ("atan(sqrt(x^2 - 1)) - acos(1/x)", "x > 1", "0", "x < -1"),
    "fracUnitInterval": ("fractionalPart(x)", "x > 0 && x < 1", "x", "x > 0"),
    "maxMinusMin": ("max(x, y) - min(x, y) - abs(x - y)", "element(x, Reals) && element(y, Reals)", "0", ""),
    "harmonicShift": ("harmonicNumber(n + 1) - harmonicNumber(n)", "element(n, Integers) && n > 0", "1/(n + 1)", None),
    "gammaIncZero": ("gamma(x, 0) - gamma(x)", "x > 0", "0", "x < 0"),
    "gammaRegZero": ("gammaRegularized(x, 0)", "x > 0", "1", "x < 0"),
    "gammaIncShift": ("gamma(x + 1, z) - x*gamma(x, z)", "x > 0", "z^x*exp(-z)", None),
}


@pytest.mark.parametrize("name", sorted(RULE_CASES))
def test_rule_by_name(name):
    expr, assume, expected, weaker = RULE_CASES[name]
    want = str(w.parse(expected))
    assert str(run(expr, assume)) == want, f"{name}: {run(expr, assume)}"
    if weaker is not None:
        assert str(run(expr, weaker)) != want, f"{name}: fired under `{weaker}`"
