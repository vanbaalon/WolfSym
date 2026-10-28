"""Wave 7 (W7-6): wrong limits found by the differential fuzz (tests/differential/limits_fuzz) and the coordinator,
with their fixes. Each row is the true value (checked numerically with certified Arb enclosures and, where it
decides, against Mathematica's Limit); `UNKNOWN_OK` rows may also answer Unknown, never anything else."""
import pytest

import wolfsymb as ws
from wolfsymb import api

x, n = ws.symbol("x"), ws.symbol("n")
oo, moo = ws.oo, api._minus_oo
UNKNOWN_OK = "unknown-ok"


def _pt(p):
    return {"oo": oo, "-oo": moo}[p] if p in ("oo", "-oo") else ws.parse(p)


def _same(r, expected):
    if expected.startswith("DirectedInfinity("):
        return isinstance(r, api.DirectedInfinity) and api.equivalent(
            r.direction, ws.parse(expected[len("DirectedInfinity("):-1])) is True
    if expected in ("oo", "-oo", "zoo", "Indeterminate"):
        return r is {"oo": oo, "-oo": moo, "zoo": api.zoo, "Indeterminate": ws.Indeterminate}[expected]
    if not isinstance(r, ws.Expr):
        return False
    return api.equivalent(r, ws.parse(expected)) is True


CASES = [
    # exp(h)^(1/x) with h ~ x log(x + 1): the C++ engine now expands log(exp(P) g) = P + log g for a real P;
    # Gruntz's rewriting splits log(1/w + 1) = -log w + log(1 + w) (it took exp(-x) for a lower-class coefficient)
    ("exp(n*log(n+1)-n)^(1/n)/n", "n", "oo", "both", "exp(-1)", False),
    ("exp(log(n+1)*(n+1/2))^(1/n)/n", "n", "oo", "both", "1", False),
    ("exp(n*log(n))^(1/n)/n", "n", "oo", "both", "1", False),
    ("log(exp(x*log(x+1)-x))/x", "x", "oo", "both", "oo", False),
    ("exp(x^2*log(x))^(1/x^2)/x", "x", "oo", "both", "1", False),
    ("exp(x*log(x+2)-2*x)^(1/x)/x", "x", "oo", "both", "exp(-2)", False),
    ("(exp(x*log(x+1)-x)*exp(2*x))^(1/x)/x", "x", "oo", "both", "exp(1)", False),
    # complex exponents: log(exp(h)) = h only for |Im h| < pi; these were -1 / -oo
    ("exp(x*log(-x))^(1/x)/x", "x", "oo", "both", "1", True),
    ("exp(x*log(x+2)-2*x)^(1/x)", "x", "-oo", "both", "oo", True),
    ("exp(x*log(x+1)-x)^(1/x)", "x", "-oo", "both", "oo", True),
    ("(exp(x*log(x+2)-2*x)*(1/2)^(1/3))^(1/x)", "x", "-oo", "both", "oo", True),
    ("exp(x*log(x))^(1/x)/(5/2)", "x", "-oo", "both", "oo", True),
    # 0^p with a variable exponent is 0 for p > 0, not exp(log(0) p) -> 1
    ("0^(1/x)", "x", "oo", "both", "0", True),
    ("exp(0^(1/x))", "x", "oo", "both", "1", True),
    ("0^x", "x", "0", "+", "0", True),
    # a closed negative lead cos(sqrt(3)) on the cut of ^(-1/2), approached from below the axis for x < 1/2
    ("cos(sqrt(sqrt(x - 1/2) + 3))^(-1/2)", "x", "1/2", "-", "-1/sqrt(cos(sqrt(3)))", False),
    ("cos(sqrt(sqrt(x - 1/2) + 3))^(-1/2)", "x", "1/2", "+", "1/sqrt(cos(sqrt(3)))", False),
    ("cos(sqrt(sqrt(x - 1/2) + 3))^(-1/2)", "x", "1/2", "both", "Indeterminate", False),
    # sin/cos of a complex argument are not bounded: these were 0
    ("sin(x + I*log(x))/x", "x", "oo", "both", "Indeterminate", True),
    ("cos(x + I*sqrt(x))*exp(-x^(1/4))", "x", "oo", "both", "Indeterminate", True),
    ("sin(1/x + I*log(x))*x", "x", "0", "+", "Indeterminate", True),
    # unevaluated singular constants are not finite numbers (Mathematica: ArcTan[I] = I Infinity)
    ("log(x^3) - atan(sqrt(-1))", "x", "0", "both", "DirectedInfinity(-I)", True),
    ("tan(pi/2)*x", "x", "0", "+", "(not decided: tan(pi/2) is not a number)", True),
    ("x*(log(6) - log(2) - log(3)) + 1", "x", "0", "both", "1", False),
    # growing with a turning phase (Mathematica: ComplexInfinity); these were +-oo
    ("(2*x)^(1/x)", "x", "0", "-", "zoo", False),
    ("(x + 7)/x^((x - 1)/x)", "x", "0", "-", "zoo", False),
    ("exp(sqrt(x) + log(-x) - 2*x)", "x", "-oo", "both", "zoo", False),
    ("(1 + x - (x + 1)^2)^(1/(x + 1)^3)", "x", "-1", "-", "zoo", False),
    # a coefficient that is a function of log x must not outgrow the leading power (was oo; Mathematica:
    # DirectedInfinity[(2 - I)/Sqrt[5]])
    ("(x + 1 - sin(I*log(x)))*((x - 1)/x)^(3/2)", "x", "oo", "both", "DirectedInfinity((2 - I)/sqrt(5))", True),
    ("x - 2*cosh(log(x))", "x", "oo", "both", "0", False),
    ("x - 3*sinh(log(x))", "x", "oo", "both", "-oo", False),
    # (1 + exp(exp(atan(2 x))))^(x^15): c^p with p -> oo decided directly (was 0.7 s and 700 MB of coefficients)
    ("(1 + exp(exp(atan(2*x))))^(x^15)", "x", "oo", "both", "oo", False),
    # still decided
    ("sin(sqrt(x - 1))/x", "x", "oo", "both", "0", False),
    ("x^log(x)", "x", "0", "+", "oo", False),
]


@pytest.mark.parametrize("f,v,pt,side,expected,unknown_ok", CASES)
def test_fuzz_regressions(f, v, pt, side, expected, unknown_ok):
    r = ws.limit(ws.parse(f), ws.parse(v), _pt(pt), side)
    if unknown_ok and r is ws.Unknown:
        return
    assert _same(r, expected), (f, pt, side, r)


def test_user_function_named_gamma_is_not_euler_gamma():
    # parse: gamma(...) is the built-in Gamma (as in scripts); a user function needs another name and stays opaque
    assert ws.parse("gamma(n+1)") == ws.parse("Gamma(n+1)")
    assert ws.limit(ws.parse("userFn(n+1)^(1/n)/n"), n, oo) is ws.Unknown
    assert ws.limit(ws.parse("f(n+1)^(1/n)/n"), n, oo) is ws.Unknown
    assert ws.limit(ws.parse("userFn(n+1)/(sqrt(2*pi*n)*(n/exp(1))^n)"), n, oo) is ws.Unknown
    assert api.equivalent(ws.limit(ws.parse("gamma(n+1)^(1/n)/n"), n, oo), ws.parse("exp(-1)")) is True
    assert api.equivalent(ws.limit(ws.parse("Gamma(n+1)^(1/n)/n"), n, oo), ws.parse("exp(-1)")) is True
    assert api.equivalent(ws.limit(ws.parse("factorial(n)^(1/n)/n"), n, oo), ws.parse("exp(-1)")) is True
    assert ws.limit(ws.parse("Gamma(n+1)/(sqrt(2*pi*n)*(n/exp(1))^n) - 1"), n, oo) == 0


def test_user_function_named_acot_is_opaque():
    # acot is not a kernel built-in: Gruntz must not take it for a real-valued scale function
    assert ws.limit(ws.parse("acot(exp(x))*x"), x, oo) is ws.Unknown
    assert ws.limit(ws.parse("acot(x)"), x, oo) is ws.Unknown
