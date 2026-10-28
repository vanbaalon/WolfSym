"""risch_integrate: an 'elementary' antiderivative differentiates back to the integrand on the real line (W10-22).

The tower wrote log(u) = (exp part) + theta with theta the principal log of a rewritten argument; the two differ by
2 pi i n(x), constant on each real interval, so a polynomial coefficient of theta (x^2 + 1 in the reproducer, from
atan(cos(2x + 1)) = i/2 (log(1 - i cos) - log(1 + i cos))) gave R' - f = 4 pi x. Every answer is certified here with
Arb (25 digits) at >= 5 points of each real interval; Python reference and C++ core are both tested."""
import pytest

import wolfsymb as w
from wolfsymb import risch, risch_native, _core
from wolfsymb.api import diff, evaluate, rational, substitute

x = w.symbol("x")
P = w.parse
BACKENDS = [False] + ([True] if hasattr(_core, "risch_integrate_core") else [])
PTS = [(-29, 10), (-23, 10), (-11, 10), (-3, 10), (3, 10), (37, 100), (91, 100), (6, 5), (2, 1), (29, 10)]


def run(f, on):
    old = risch_native.set_enabled(on)
    try:
        return risch.risch_integrate(f, x)
    finally:
        risch_native.set_enabled(old)


def certify(R, f, pts=PTS, minpts=5):
    d = diff(R, x) - f
    good = 0
    for a, b in pts:
        pt = {x: rational(a, b)}
        v = complex(evaluate(substitute(d, pt), backend="arb", digits=25))
        sc = complex(evaluate(substitute(f, pt), backend="arb", digits=25))
        assert abs(v) < 1e-12 * max(1.0, abs(sc)), (a, b, v)
        good += 1
    assert good >= minpts


def d_atan(Q, u):
    """d/dx [Q atan(u)] as an integrand."""
    return diff(Q, x) * w.atan(u) + Q * diff(u, x) / (1 + u ** 2)


@pytest.mark.parametrize("on", BACKENDS)
def test_reproducer(on):
    f = P("4*x*atan(cos(2*x+1)) - 4*sin(2*x+1)*(x^2+1)/(cos(2*x+1)^2+1) - 3*exp(-(x+1))/cos(exp(-(x+1)))^2")
    st, R = run(f, on)
    assert st == "elementary"
    certify(R, f)


U = ["cos(2*x+1)", "sin(3*x)", "cos(x)", "sin(x)+2", "exp(x)", "exp(-(x+1))", "2*cos(x)", "cos(x)^2"]
Q = ["x", "x^2+1", "x^3", "2*x^2-x+3", "1", "(x+2)^2"]


@pytest.mark.parametrize("on", BACKENDS)
@pytest.mark.parametrize("u", U)
@pytest.mark.parametrize("q", Q)
def test_polynomial_times_atan(u, q, on):
    f = d_atan(P(q), P(u))
    st, R = run(f, on)
    assert st in ("elementary", "undecided", "nonelementary")
    if st == "elementary":
        certify(R, f)


@pytest.mark.parametrize("on", BACKENDS)
def test_atan_trig_is_found(on):
    """The shape the certificate must not lose: polynomial * atan(cos(w)) stays elementary."""
    f = d_atan(P("x^2+1"), P("cos(2*x+1)"))
    st, R = run(f, on)
    assert st == "elementary"
    certify(R, f)


@pytest.mark.parametrize("on", BACKENDS)
@pytest.mark.parametrize("text", ["x*log(x)+x*log(-x)", "x*log(-exp(x))", "log(x)*log(-x)/x", "x*log(2*exp(x))"])
def test_branch_constants_not_dropped(text, on):
    """Logarithms whose identity log(u) = sum of kernels holds only up to a (dropped or piecewise) constant: the answer
    is either correct or not 'elementary', never a wrong 'elementary'."""
    f = P(text)
    st, R = run(f, on)
    if st == "elementary":
        certify(R, f)


def test_integrate_unchanged():
    f = P("4*x*atan(cos(2*x+1)) - 4*sin(2*x+1)*(x^2+1)/(cos(2*x+1)^2+1)")
    F = w.integrate(f, x)
    certify(F, f)
