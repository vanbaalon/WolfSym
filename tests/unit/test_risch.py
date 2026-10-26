"""Integration plan P7 (wolfsymb.risch): Risch-Norman, the transcendental Risch algorithm (a decision:
NonElementaryError with a proof) and special-function answers, through ``integrate``."""

import pytest

import wolfsymb as w
from wolfsymb import risch
from wolfsymb.errors import NonElementaryError, UnsupportedDomainError
from wolfsymb.integration import integrate_numeric

x = w.symbol("x")
P = w.parse
R = w.rational


def numeric_check(F, f, a, b):
    """F(b) - F(a) against the certified numerical integral of f over [a, b]."""
    q = complex(integrate_numeric(f, x, a, b, 20))
    v = complex(w.evaluate(w.substitute(F, {x: b}) - w.substitute(F, {x: a}), backend="arb", digits=20))
    assert abs(q - v) < 1e-12 * max(1.0, abs(q)), (F, q, v)


def assert_antiderivative(F, f):
    assert w.calculus.is_zero(w.diff(F, x) - f, positive=True), F


# (integrand, interval for the numerical comparison)
ELEMENTARY = [
    ("log(x)^2", (R(1, 2), 3)),
    ("x^2*log(x)^3", (R(1, 2), 3)),
    ("x^3*log(x)^4", (R(1, 2), 2)),
    ("log(x)^5", (R(1, 2), 2)),
    ("x^m*log(x)^2", None),
    ("atan(x)", (-1, 2)),
    ("x*atan(x)", (-1, 2)),
    ("atan(x)/x^2", (R(1, 2), 2)),
    ("asin(x)", (R(-1, 2), R(1, 2))),
    ("x*asin(x)", (R(-1, 2), R(1, 2))),
    ("1/cos(x)", (R(-1, 2), 1)),
    ("cos(x)^(-3)", (R(-1, 2), 1)),
    ("tan(x)^2", (R(-1, 2), 1)),
    ("tan(x)", (R(-1, 2), 1)),
    ("1/(1+exp(x))", (-1, 2)),
    ("exp(x)/(1+exp(2*x))", (-1, 2)),
    ("x*exp(x)*cos(x)", (-1, 2)),
    ("log(log(x))/x", (2, 4)),
    ("1/(x*log(x))", (2, 4)),
    ("exp(x)*log(x) + exp(x)/x", (R(1, 2), 2)),
    ("log(x^2 + 1)", (-1, 2)),
    ("1/(2 + cos(x))", (R(-1, 2), 2)),
    ("exp(x)/(exp(x) + 1)^2", (-1, 2)),
    ("(x*exp(x) + 1)/(x*(exp(x) + log(x)))", (1, 2)),
    ("exp(2*x)/(1 + exp(x))", (-1, 2)),
    ("log(x)*atan(x)/x^0", None),
    ("x*log(x + 1)", (0, 2)),
    ("exp(x)*sin(x)*x^2", (-1, 1)),
]


@pytest.mark.parametrize("src,interval", ELEMENTARY)
def test_elementary_antiderivatives(src, interval):
    f = P(src)
    if src.startswith("log(x)*atan(x)"):
        pytest.skip("needs Li2 with complex arguments")
    F = w.integrate(f, x)
    assert not risch.has_special(F), F
    assert_antiderivative(F, f)
    if interval is not None:
        numeric_check(F, f, *interval)
    assert w.re(F) == F or not w.calculus._has_I(F), F       # real form for real integrands


def test_log_power_family():
    for n in range(1, 5):
        for m in range(0, 4):
            f = x ** m * w.log(x) ** n
            F = risch.decide(f, x)
            assert F is not None and not risch.has_special(F)
            assert_antiderivative(F, f)


@pytest.mark.parametrize("src,head,interval", [
    ("exp(x)/x", "expIntegralEi", (R(1, 2), 2)),
    ("exp(x)/x^2", "expIntegralEi", (R(1, 2), 2)),
    ("exp(-x)/x", "expIntegralEi", (R(1, 2), 2)),
    ("1/log(x)", "logIntegral", (2, 3)),
    ("x/log(x)", "expIntegralEi", (2, 3)),
    ("sin(x)/x", "sinIntegral", (R(1, 2), 2)),
    ("cos(x)/x", "cosIntegral", (R(1, 2), 2)),
    ("sinh(x)/x", "sinhIntegral", (R(1, 2), 2)),
    ("cosh(x)/x", "coshIntegral", (R(1, 2), 2)),
    ("exp(x^2)", "erfi", (0, 1)),
    ("exp(-x^2)", "erf", (0, 1)),
    ("sin(x^2)", "fresnelS", (0, 1)),
    ("log(x)/(1-x)", "polyLog", (R(1, 4), R(3, 4))),
    ("log(1+x)/x", "polyLog", (R(1, 4), 2)),
    ("log(x)/(x+1)", "polyLog", (R(1, 4), 2)),
    ("exp(exp(x))", "expIntegralEi", (-1, 1)),
    ("exp(x)*log(x)", "expIntegralEi", (R(1, 2), 2)),
    ("x*exp(x)/(1 + exp(x))", "polyLog", (-1, 1)),
])
def test_special_function_answers(src, head, interval):
    f = P(src)
    F = w.integrate(f, x)
    assert any(n.kind == "call" and n.name == head for n in risch._nodes(F)), F
    assert_antiderivative(F, f)
    if interval is not None:
        numeric_check(F, f, *interval)


def test_dilogarithm_forms():
    assert w.integrate(P("log(x)/(1-x)"), x) == w.polyLog(2, 1 - x)
    assert w.integrate(P("log(1+x)/x"), x) == -w.polyLog(2, -x)
    assert w.integrate(P("exp(exp(x))"), x) == w.expIntegralEi(w.exp(x))
    assert w.integrate(P("1/log(x)"), x) == w.logIntegral(x)
    assert w.integrate(P("sin(x)/x"), x) == w.sinIntegral(x)


@pytest.mark.parametrize("src", ["x^x", "exp(x^2)*x^0 + exp(exp(x))*x", "x^(x^2)", "exp(x)*tan(x)"])
def test_not_elementary_is_a_decision(src):
    f = P(src)
    with pytest.raises(NonElementaryError) as info:
        w.integrate(f, x)
    assert info.value.code == "E_NOT_ELEMENTARY"
    assert "not elementary" in str(info.value) and info.value.data["proof"]
    assert isinstance(info.value, UnsupportedDomainError)


@pytest.mark.parametrize("src,phrase", [
    ("exp(x^2)", "Risch differential equation"),
    ("exp(x)/x", "Risch differential equation"),
    ("1/log(x)", "residue criterion"),
    ("sin(x)/x", "Risch differential equation"),
    ("log(x)/(1-x)", "Liouville"),
    ("exp(exp(x))", "Risch differential equation"),
])
def test_proofs_without_special_functions(src, phrase):
    with pytest.raises(NonElementaryError) as info:
        w.integrate(P(src), x, special=False)
    assert phrase in info.value.data["proof"]


def test_special_false_keeps_elementary_answers():
    assert w.integrate(P("log(x)^2"), x, special=False) is not None
    with pytest.raises(NonElementaryError):
        w.integrate(P("exp(-x^2)"), x, special=False)        # the table rule's erf answer is not elementary


def test_parameters_are_generic():
    with pytest.raises(NonElementaryError) as info:
        w.integrate(P("log(x)^n"), x)
    assert "generic values of n" in str(info.value)
    F = w.integrate(P("x^a*log(x)"), x)
    assert_antiderivative(F, P("x^a*log(x)"))


def test_definite_integrals_do_not_raise_the_decision():
    v = w.integrate(P("exp(-x^2)"), x, 0, w.oo)
    assert abs(complex(w.evaluate(v, backend="arb")) - 0.886226925452758) < 1e-12


def test_risch_core_directly():
    st, F = risch.risch_integrate(P("exp(x)/(1+exp(2*x))"), x)
    assert st == "elementary" and F == w.atan(w.exp(x))
    st, proof = risch.risch_integrate(P("exp(x^2)"), x)
    assert st == "nonelementary" and "2 * x" in proof
    st, _ = risch.risch_integrate(P("sqrt(x)*exp(x)"), x)
    assert st == "undecided"                                   # algebraic: outside the transcendental case
    assert risch.integrate_elementary(P("sqrt(1 + x^3)"), x) is None


def test_rothstein_trager_quadratic_and_rioboo():
    F = w.integrate(P("exp(x)/(exp(2*x) + exp(x) + 1)"), x)
    assert_antiderivative(F, P("exp(x)/(exp(2*x) + exp(x) + 1)"))
    numeric_check(F, P("exp(x)/(exp(2*x) + exp(x) + 1)"), -2, 2)


def test_trigonometric_answers_are_real():
    for src in ["1/cos(x)", "cos(x)^(-3)", "1/(1 + tan(x))", "sin(x)^3/cos(x)^2"]:
        F = w.integrate(P(src), x)
        assert not w.calculus._has_I(F), (src, F)
        assert_antiderivative(F, P(src))


def test_small_generated_corpus():
    """Derivatives of random elementary expressions (deterministic): most integrate back."""
    import random
    import sys
    sys.path.insert(0, "tests/benchmarks")
    try:
        import risch_corpus as rc
    except ImportError:
        pytest.skip("benchmark module not on the path")
    items = rc.generate(12, 7)
    solved = 0
    for F, f in items:
        try:
            Rr = w.integrate(f, x)
        except Exception:  # noqa: BLE001
            continue
        solved += rc.numeric_constant_difference(Rr, F)
    assert solved >= 9


# ---------------------------------------------------------------- algebraic rewrites, real=True, lattice log-derivatives

@pytest.mark.parametrize("src,expect", [
    ("sin(atan(x))", "x/sqrt(1+x^2)"), ("cos(atan(x))", "1/sqrt(1+x^2)"), ("cos(asin(x))", "sqrt(1-x^2)"),
    ("sin(acos(x))", "sqrt(1-x^2)"), ("tan(acos(x))", "sqrt(1-x^2)/x"), ("tan(atan(x^2))", "x^2"),
    ("log(exp(x^2+1))", "x^2+1"), ("sinh(asinh(x))", "x"), ("cosh(asinh(x))", "sqrt(1+x^2)")])
def test_algebraic_rewrite(src, expect):
    g = risch.algebraic_rewrite(P(src), x)
    d = w.diff(g, x) - w.diff(P(expect), x)
    for p in (R(1, 3), R(3, 2), R(2, 7)):
        assert abs(complex(w.evaluate(w.substitute(d, {x: p}), backend="arb", digits=15))) < 1e-12
    assert risch.algebraic_rewrite(P("log(exp(a*x))"), x) == P("log(exp(a*x))")     # a is not known real


def test_integrate_through_rewrites():
    for src in ("sin(atan(x))", "x*cos(asin(x))", "log(exp(x^2))", "tan(atan(x^2)) + 1/(x^2+1)", "tan(acos(x))*x"):
        f = P(src)
        F = w.integrate(f, x)
        d = w.diff(F, x) - f
        for p in (R(1, 3), R(3, 2), R(2, 7)):
            assert abs(complex(w.evaluate(w.substitute(d, {x: p}), backend="arb", digits=15))) < 1e-12, F


def test_real_log_policy():
    assert w.integrate(1 / x, x) == w.log(x)
    F = w.integrate(1 / x, x, real=True)
    assert F == w.log(x ** 2) / 2
    for p in (R(-3, 2), R(2, 3)):
        assert abs(complex(w.evaluate(w.substitute(F, {x: p}), backend="arb", digits=15)).imag) < 1e-14
    G = w.integrate(1 / (x - 1), x, real=True)
    assert_antiderivative(G, 1 / (x - 1))
    assert w.integrate(x ** 2, x, real=True) == x ** 3 / 3        # nothing to change


def test_risch_parametric_log_derivative_lattice_sound():
    # several free integers: (exp(x)^2 ... ) derivatives of products of powers are recognised, never refused
    from tests.benchmarks import risch_corpus as rc
    res = rc.soundness(40, seeds=(7, 8))
    assert res["wrong"] == 0 and res["elementary"] >= res["n"] * 0.9
