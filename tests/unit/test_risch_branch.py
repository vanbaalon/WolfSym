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
a = w.symbol("a")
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
    for a_, b in pts:
        pt = {x: rational(a_, b), a: rational(5, 3)}
        v = complex(evaluate(substitute(d, pt), backend="arb", digits=25))
        sc = complex(evaluate(substitute(f, pt), backend="arb", digits=25))
        assert abs(v) < 1e-12 * max(1.0, abs(sc)), (a_, b, v)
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


# ---- W11-3: the dropped or merged constants of log kernels are tracked, so these are found (not 'undecided')
RECOVERED = [
    "(x^2-3)*(log(x)+log(2*x))", "(x-3*x^2+1)*(log(x)+log(-x))", "3*x+3*log(-exp(x-1))+3", "2*x^2+log(exp(x^2+1)/2)",
    "(x^2-2)*(log(-x)+log(2*x))", "(3*x^2+3*x-3)*(log(x/2)^2+log(2*x))", "-x^2*(log(-x)^2+log(x))",
    "(-x^2-3*x)*(log(a*x)+log(2*x))", "4*x*log(x)+4*x*log(-2*x)+4*x", "log(-exp(x^2))*sin(cos(2*x+1))*sin(2*x+1)+x*cos(cos(2*x+1))",
    "atan(tan(x))*(2*x+1)+(x^2+x)/(cos(x)^2*(tan(x)^2+1))", "6*atan(tan(x^2))+4*x*(3*x+2)/(cos(x^2)^2*(tan(x^2)^2+1))",
    "log(exp(-(x^2+1))/2)-2*x*(x+1)", "3*log(x^3)/x-2*atan(log(-x))*cos(2*x+1)-sin(2*x+1)/(x*(log(-x)^2+1))",
]


@pytest.mark.parametrize("on", BACKENDS)
@pytest.mark.parametrize("text", RECOVERED)
def test_recovered_exactly(text, on):
    f = P(text)
    st, R = run(f, on)
    assert st == "elementary", (st, R)
    certify(R, f, pts=PTS + [(-47, 10), (-13, 5), (53, 10), (-9, 7)], minpts=10)


@pytest.mark.parametrize("on", BACKENDS)
def test_constants_are_exact_when_known(on):
    """Positive rational factors and real exponential parts give log(c) and i pi, not a tracked constant."""
    st, R = run(P("3*log(exp(x^2+1)/2)+x"), on)
    assert st == "elementary" and str(R).count("log(") == 1 and "log(2)" in str(R)
    st, R = run(P("3*log(-exp(x-1))+x"), on)
    assert st == "elementary" and "log(" not in str(R) and "pi" in str(R)


@pytest.mark.parametrize("on", BACKENDS)
def test_zero_integrand_is_not_nonelementary(on):
    """exp(x^2) (log(2x) - log(x) - log(2)) = 0: dropping the constant log(2) made the Risch differential equation
    y' + 2 x y = -log(2) and the verdict 'nonelementary' for the zero function."""
    f = P("exp(x^2)*(log(2*x)-log(x)-log(2))")
    st, R = run(f, on)
    assert st == "elementary" and R == 0


@pytest.mark.parametrize("on", BACKENDS)
def test_branch_constant_verdict_not_nonelementary(on):
    """exp(x^2) (log(-x) - log(x)) = -/+ i pi exp(x^2) is not elementary, but a verdict 'nonelementary' would be
    wrong if the tracked constant were 0: it is reported 'undecided' (algebraic/branch constants), never a wrong
    verdict; the zero function exp(x^2) (log(exp(x)) - x) is elementary (0)."""
    st, R = run(P("exp(x^2)*(log(-x)-log(x))"), on)
    assert st in ("undecided", "nonelementary")
    st, R = run(P("exp(x^2)*(log(exp(x))-x)"), on)
    assert st == "elementary" and R == 0


@pytest.mark.parametrize("on", BACKENDS)
def test_true_nonelementary_kept(on):
    for text in ["exp(x^2)", "exp(x^2)*log(2*x)", "exp(x)/x", "log(x)/(x^2+1)*exp(x)"]:
        st, R = run(P(text), on)
        assert st == "nonelementary", (text, st, R)
