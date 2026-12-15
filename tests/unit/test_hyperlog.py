"""Hyperlogarithms in several variables (cpp/hyperlog): integration over (0, oo)^n with symbolic letters, the
fibration basis, primitives and series; Feynman periods (HyperInt-style, Panzer arXiv:1403.3385)."""
from fractions import Fraction

import mpmath as mp
import pytest

import wolfsymb as ws
from wolfsymb import citations, parse
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.feynman_graph import feynman_integral, graph_polynomial, linear_reducible_orders, second_polynomial
from wolfsymb.hyperlog import dimreg, fibration_basis, find_divergences, g_series, hyperint, hyperint_eps, primitive

x, y, z = parse("x"), parse("y"), parse("z")


def num(e, **vals):
    m = {parse(k): parse(str(Fraction(v).limit_denominator(10**12))) for k, v in vals.items()}
    return complex(ws.evaluate(ws.substitute(e, m) if m else e, backend="arb", digits=25))


def same(a, b):
    return str(ws.zeta_reduce(ws.expand(ws.together(a - b)))) == "0"


def test_one_dimensional_values():
    assert same(hyperint(parse("log(1+x)/(x*(1+x))"), [x]), parse("zeta(2)"))
    assert same(hyperint(parse("log(x)^2/(1+x)^2"), [x]), parse("pi^2/3"))
    assert same(hyperint(parse("log(x)/(1+x)^2"), [x]), parse("0"))
    assert same(hyperint(parse("1/((1+x)*(x+y))"), [x], keep=[y]), parse("log(y)/(y - 1)"))
    assert same(hyperint(parse("x/(1+x)^3"), [(x, 0, 1)]), parse("1/8"))  # int_0^1 x/(1+x)^3... via x = t/(1+t)


def test_against_quadrature_with_parameters():
    f = parse("log(x + y)/((1 + x)^2*(x + 2))")
    F = hyperint(f, [x], keep=[y])
    for yv in (0.3, 2.5):
        q = mp.quad(lambda t: mp.log(t + yv) / ((1 + t) ** 2 * (t + 2)), [0, 1, mp.inf])
        assert abs(num(F, y=yv) - complex(q)) < 1e-12
    g = parse("log(1 + x + y)/((1 + x)^2*(1 + y)^2)")
    G = hyperint(g, [x, y])
    q = mp.quad(lambda s, t: mp.log(1 + s + t) / ((1 + s) ** 2 * (1 + t) ** 2), [0, 1, mp.inf], [0, 1, mp.inf])
    assert abs(num(G) - complex(q)) < 1e-10


def test_fibration_basis_identities():
    for e in ["mpl(x, -y)", "polyLog(2, -x/y)", "log(x + y)*log(1 + x)", "mpl(x, -y, -1)", "hpl(x/(x+y), 0, 1)"]:
        E = parse(e)
        F = fibration_basis(E, [y, x])
        for xv, yv in ((0.3, 0.7), (2.1, 0.4)):
            assert abs(num(E, x=xv, y=yv) - num(F, x=xv, y=yv)) < 1e-15, e
    assert same(fibration_basis(parse("log(x + y)"), [x, y]), parse("log(y) + mpl(x, -y)"))


def test_primitive_and_series():
    f = parse("log(x)*log(1 + x)/(x + 2)^2")
    F = primitive(f, x)
    assert abs(num(ws.diff(F, x) - f, x=0.37)) < 1e-15
    assert same(g_series(parse("mpl(x, a, 0, b)"), x, 2), parse("x^2/(2*a*b)"))


def test_feynman_periods():
    kite = [(1, 2), (2, 4), (1, 3), (3, 4), (2, 3)]
    psi = graph_polynomial(kite)
    phi = second_polynomial(kite, momenta={1: "p", 4: "-p"}, kinematics={"p^2": 1})
    f = ws.substitute(1 / (psi * phi), {parse("x5"): 1})
    assert same(hyperint(f, ["x1", "x2", "x3", "x4"]), parse("6*zeta(3)"))
    for n, val in ((3, "6*zeta(3)"), (4, "20*zeta(5)")):  # wheel periods
        E = [(1, k) for k in range(2, n + 2)] + [(k, k + 1) for k in range(2, n + 1)] + [(n + 1, 2)]
        p1 = ws.substitute(graph_polynomial(E), {parse("x%d" % len(E)): 1})
        assert same(hyperint(1 / p1**2, ["x%d" % i for i in range(1, len(E))], order="auto"), parse(val))


def test_errors_and_citations():
    with pytest.raises(UnsupportedDomainError) as e:
        hyperint(parse("1/(x*(1+x))"), [x])
    assert e.value.code == "E_DIVERGENT"
    with pytest.raises(UnsupportedDomainError) as e:
        hyperint(parse("1/((x - 1)^2 + 1)"), [x])  # x^2 - 2x + 2 does not factor over Q: not linear
    assert e.value.code == "E_NOT_LINEARLY_REDUCIBLE"
    with pytest.raises(UnsupportedDomainError) as e:
        fibration_basis(parse("log(1 - x)"), [x])
    assert e.value.code == "E_CONTOUR"
    assert hyperint(parse("1/(x*(1+x))"), [x], allow_divergent=True) is not None
    with citations.track() as c:
        hyperint(parse("log(1+x)/(x*(1+x))"), [x])
    assert {"Panzer2015HyperInt", "Brown2009massless"} <= set(c.keys)


def test_contour_positive_letters():
    L = mp.log
    for text, f, pts in [
            ("log(x)/((x-1)*(x+2))", lambda t: L(t) / ((t - 1) * (t + 2)), [0, .5, 1, 2, 10, mp.inf]),
            ("log(x/2)*log(1+x)/((x-2)*(x+1)^2)", lambda t: L(t / 2) * L(1 + t) / ((t - 2) * (t + 1)**2), [0, 1, 2, 3, 10, mp.inf]),
            ("log((1+x)/3)/(x-2)*log(2*x)/(2*x-1)/(x+5)",
             lambda t: L((1 + t) / 3) / (t - 2) * L(2 * t) / (2 * t - 1) / (t + 5), [0, .01, .5, 1, 2, 3, 10, 100, mp.inf])]:
        v = num(hyperint(parse(text), [x]))
        assert abs(v - complex(mp.quad(f, pts))) < 1e-10 and v.imag == 0, text
    for text in ("1/(x-1)", "1/((1+x)^2*(x-1)^2)", "x/((1+x)^2*(x-2)*(x+3))"):  # truly singular
        with pytest.raises(UnsupportedDomainError) as e:
            hyperint(parse(text), [x])
        assert e.value.code == "E_DIVERGENT"


def test_contour_kept_variable_beyond_a_spurious_singularity():
    F = hyperint(parse("log(1+x)*log(x+y)/((x+2)*(1+x*y))"), [x], keep=[y])
    for yv in (Fraction(3, 10), Fraction(17, 10), Fraction(5)):  # letters at y = 1, 2: read at y + i0
        at = ws.substitute(F, {y: parse(f"{yv} + I/10^30")})
        v = complex(ws.evaluate(at, backend="arb", digits=25))
        q = mp.quad(lambda t: mp.log(1 + t) * mp.log(t + float(yv)) / ((t + 2) * (1 + t * float(yv))), [0, .1, 1, 3, 10, mp.inf])
        assert abs(v - complex(q)) < 1e-10


def test_wheel_in_every_linearly_reducible_order():
    E = [(1, k) for k in range(2, 6)] + [(2, 3), (3, 4), (4, 5), (5, 2)]
    p = ws.substitute(graph_polynomial(E), {parse("x8"): 1})
    for o in linear_reducible_orders([p], ["x%d" % i for i in range(1, 8)], 12):  # spurious quadratic letters cancel
        assert same(hyperint(1 / p**2, list(o)), parse("20*zeta(5)"))


def same_series(r, text, n):
    return same(r.normal(), ws.series(parse(text), parse("eps"), 0, n).normal())


def test_dimreg():
    assert [d for d, _ in find_divergences(parse("x^(eps-1)*y^eps*(1+x+y)^(-2-3*eps)"), [x, y])] == [{"x": 1}]
    assert find_divergences(parse("(1+x)^(-2+eps)"), [x]) == []
    for pref, g in dimreg(parse("x^(2*eps-2)*(1+x)^(-1-3*eps)"), [x]):
        assert find_divergences(g, [x]) == []
    assert same_series(hyperint_eps(parse("x^(2*eps-2)*(1+x)^(-1-3*eps)"), [x], eps_order=3),
                       "gamma(2*eps-1)*gamma(2+eps)/gamma(1+3*eps)", 3)
    assert same_series(hyperint_eps(parse("x^(eps-1)*y^(2*eps-1)*(1+x+y)^(-1-4*eps)"), [x, y], eps_order=2),
                       "gamma(eps)*gamma(2*eps)*gamma(1+eps)/gamma(1+4*eps)", 2)
    with pytest.raises(UnsupportedDomainError) as e:
        hyperint_eps(parse("x^(-1)*(1+x)^(-1-eps)"), [x])
    assert e.value.code == "E_DIVERGENT"


def test_feynman_integrals_in_dimreg():
    P, K = {1: "p", 2: "-p"}, {"p^2": 1}
    bub = "gamma(eps)*gamma(1-eps)^2/gamma(2-2*eps)"
    assert same_series(feynman_integral([(1, 2)] * 2, P, K, eps_order=3), "exp(eps*EulerGamma)*" + bub, 3)
    assert same_series(feynman_integral([(1, 2)] * 4, P, K, eps_order=2),
                       "exp(3*eps*EulerGamma)*gamma(3*eps-2)*gamma(1-eps)^4/gamma(4-4*eps)", 2)
    assert same_series(feynman_integral([(1, 2), (1, 3), (3, 2), (3, 2)], P, K, eps_order=1),  # a nested subdivergence
                       "exp(2*eps*EulerGamma)*" + bub + "*gamma(2*eps)*gamma(1-eps)*gamma(1-2*eps)/(gamma(1+eps)*gamma(2-3*eps))", 1)
    kin = {"p1^2": 0, "p2^2": 0, "p3^2": 0, "p1*p2": "s/2", "p2*p3": "t/2", "p1*p3": "-s/2-t/2"}
    with citations.track() as c:
        box = feynman_integral([(1, 2), (2, 3), (3, 4), (4, 1)], {1: "p1", 2: "p2", 3: "p3", 4: "-p1-p2-p3"}, kin)
    assert same(box.normal(), parse("(4/eps^2 - 2*(log(s) + log(t))/eps + 2*log(s)*log(t) - 4*pi^2/3)/(s*t)"))
    assert "Panzer2014divergences" in c.keys
    r = feynman_integral([(1, 2)] * 2, P, {"p^2": "s"}, masses=["m", "0"], eps_order=1)  # one massive line
    s, m2 = 0.7, 1.69
    D = lambda t: t * m2 + t * (1 - t) * s
    ref0 = mp.quad(lambda t: -mp.log(D(t)), [0, 1])
    ref1 = mp.quad(lambda t: mp.log(D(t))**2 / 2, [0, 1]) + mp.pi**2 / 12
    for k, ref in ((0, ref0), (1, ref1)):
        assert abs(num(r.coefficient(k), s=s, m=1.3) - complex(ref)) < 1e-9
