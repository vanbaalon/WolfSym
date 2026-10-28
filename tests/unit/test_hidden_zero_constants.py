"""Constants that are zero only through relations the kernel does not canonicalise (W10-21).

sin(2)^2 + cos(2)^2 - 1, cos(4) - 2 cos(2)^2 + 1, log(4) - 2 log(2), exp(3) - exp(3/2)^2, sqrt(6) - sqrt(2) sqrt(3) keep
independent atoms, so a coefficient that is really zero was used as nonzero (division by an exponent's coefficient:
DivisionByZeroError, or a wrong exp(x c)/c). integrate zero-tests the x-free sums of its integrand (and the terms of a
sum that share their x-part) with the zero ladder and replaces a proved zero by 0 (risch.clear_hidden_zeros). Every
antiderivative is checked by differentiation against the integrand with the zero written as 0, and numerically
against the original integrand."""

import pytest

import wolfsymb as w
from wolfsymb import risch, risch_native
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.zerotest import is_zero

x = w.symbol("x")
P = w.parse
ZEROS = ["cos(4) - 2*cos(2)^2 + 1", "log(4) - 2*log(2)", "exp(3) - exp(3/2)^2", "sqrt(6) - sqrt(2)*sqrt(3)",
         "sin(2)^2 + cos(2)^2 - 1"]
# integrands with the placeholder Z (a hidden zero)
TEMPLATES = [
    "exp(x*(Z))", "exp(x*(Z))*x", "x*exp(x*(Z)) + exp(x)", "exp((Z)*x^2)*x", "(Z)*exp(x)*x + exp(x)",
    "exp(x)/(x*(Z + 2) + 1)", "1/((Z)*x + 1)", "1/((Z)*x^2 + x)", "(Z)*x^2 + x + 1", "sin((Z)*x + x)",
    "x/((Z) + x^2)", "log(x)*exp(x*(Z + 1))", "exp(x)/(x^2*(Z) + x)", "x*exp(x)*exp(x*(Z))",
]


def _num(e, at=0.7):
    return complex(w.evaluate(w.substitute(e, {x: w.rational(7, 10)}), backend="arb", digits=25))


def _check(f_text, z_text):
    f = P(f_text.replace("Z", z_text))
    f0 = P(f_text.replace("Z", "0"))
    F = w.integrate(f, x)
    d = w.diff(F, x)
    zt = is_zero(d - f0)
    if zt is not True:
        zt = is_zero(w.simplify(d - f0))
    assert zt is not False, (f, F)       # the zero ladder may stay undecided on a hidden zero inside the answer, never refute
    for v in ("7/10", "13/10"):
        at = {x: P(v)}
        got, want = (complex(w.evaluate(w.substitute(e, at), backend="arb", digits=25)) for e in (d, f))
        assert abs(got - want) < 1e-12 * (1 + abs(want)), (f, F)
    return F


@pytest.mark.parametrize("z", ZEROS)
@pytest.mark.parametrize("tpl", TEMPLATES)
def test_integrand_with_hidden_zero(tpl, z):
    _check(tpl, z)


@pytest.mark.parametrize("z", ZEROS)
def test_exponent_is_exactly_one(z):
    assert w.integrate(P(f"exp(x*({z}))"), x) == x
    assert w.integrate(P(f"exp(x*({z}))*x"), x) == P("x^2/2")


def test_reported_cases():
    assert w.integrate(P("exp(x*(cos(4) - 2*cos(2)^2 + 1))"), x) == x
    assert w.integrate(P("exp(x*(log(4) - 2*log(2)))"), x) == x


@pytest.mark.parametrize("text", ["exp(x*log(4) - 2*x*log(2))", "exp(x*log(4) - 2*x*log(2))*x",
                                  "exp(x)/(x*log(4) - 2*x*log(2) + 1)", "1/(x^2*log(4) - 2*x^2*log(2) + 1)",
                                  "exp(x*cos(4) - 2*x*cos(2)^2 + x)"])
def test_zero_spread_over_terms(text):
    f = P(text)
    F = w.integrate(f, x)
    assert abs(_num(w.diff(F, x)) - _num(f)) < 1e-12 * (1 + abs(_num(f)))


def test_real_zero_division_stays_an_error():
    with pytest.raises(Exception):
        w.integrate(P("exp(x)/(x*(log(4) - 2*log(2)))"), x)


def test_nonzero_relation_constants_unchanged():
    for z in ("cos(4) - 2*cos(2)^2 + 2", "log(4) - 2*log(2) + log(3)", "sqrt(6) - sqrt(2)*sqrt(3) + 1"):
        f = P(f"exp(x*({z}))")
        assert risch.clear_hidden_zeros(f, x) == f
        F = w.integrate(f, x)
        assert abs(_num(w.diff(F, x)) - _num(f)) < 1e-12 * (1 + abs(_num(f)))


def test_definite_bounds_and_values():
    z = P("log(4) - 2*log(2)")
    v = w.integrate(P("exp(x)"), x, z, w.number(1))
    assert is_zero(v - (w.exp(1) - 1)) is True
    v = w.integrate(P("exp(x*(log(4) - 2*log(2)))*x"), x, w.number(0), w.number(2))
    assert v == 2


def test_skipped_without_relation_atoms():
    for text in ("exp(x)/(x + 1)", "a*x^2 + b*x + 1", "x^3*exp(2*x)", "x/(x^2 + a^2)"):
        f = P(text)
        assert risch.clear_hidden_zeros(f, x) is f or risch.clear_hidden_zeros(f, x) == f
    # sums of rationals and symbols carry no atom to test: the zero test is never called
    import wolfsymb.zerotest as zt
    calls = []
    old = zt.is_zero
    zt.is_zero = lambda *a, **k: calls.append(a) or old(*a, **k)
    try:
        risch.clear_hidden_zeros(P("exp(x)*(a + 2*b)/(x + 1) + sqrt(x)"), x)
    finally:
        zt.is_zero = old
    assert not calls


@pytest.mark.parametrize("native", [False, True])
def test_risch_entry_points(native):
    old = risch_native.set_enabled(native)
    try:
        f = P("exp(x*(log(4) - 2*log(2)))*x + exp(x)")
        kind, F = risch.risch_integrate(f, x)
        assert kind == "elementary"
        assert is_zero(w.diff(F, x) - P("x + exp(x)")) is True or is_zero(w.simplify(w.diff(F, x) - P("x + exp(x)"))) is True
        G = risch.risch_norman(f, x)
        assert G is not None
        assert abs(_num(w.diff(G, x)) - _num(P("x + exp(x)"))) < 1e-12
    finally:
        risch_native.set_enabled(old)


def test_undecided_constant_is_a_clean_error(monkeypatch):
    import wolfsymb.zerotest as zt
    monkeypatch.setattr(zt, "is_zero", lambda e, seconds=None: None)
    with pytest.raises(UnsupportedDomainError):
        w.integrate(P("exp(x*(log(4) - 2*log(2)))"), x)
    kind, why = risch.risch_integrate(P("exp(x*(log(4) - 2*log(2)))"), x)
    assert kind == "undecided"


# ---- the other entry points that divide by a leading coefficient: apart and dsolve use the same cleaning

@pytest.mark.parametrize("z", ["log(4) - 2*log(2)", "cos(4) - 2*cos(2)^2 + 1", "sin(2)^2 + cos(2)^2 - 1"])
def test_apart_hidden_zero_leading_coefficient(z):
    assert w.apart(P(f"x/(({z})*x + 1)"), x) == x
    assert w.apart(P(f"1/(({z})*x^2 + x)"), x) == P("1/x")
    assert w.apart(P(f"(x^2 + 1)/(({z})*x^2 + x)"), x) == P("x + 1/x")


@pytest.mark.parametrize("z", ["log(4) - 2*log(2)", "cos(4) - 2*cos(2)^2 + 1", "sin(2)^2 + cos(2)^2 - 1"])
def test_dsolve_hidden_zero_coefficient(z):
    f = w.function("f", 1)
    fx = f(x)
    d1, d2 = w.diff(fx, x), w.diff(fx, x, 2)
    zz = P(z)
    s = w.dsolve(d2 - zz * fx, fx)              # y'' = 0, not a double root with one constant
    assert is_zero(w.diff(s, x, 2)) is True and "C2" in str(s) and "C1" in str(s)
    assert w.dsolve(zz * d2 + d1, fx) == P("C1")
    s = w.dsolve(d2 + zz * d1 + fx, fx)
    assert is_zero(w.simplify(w.diff(s, x, 2) + s)) is True
