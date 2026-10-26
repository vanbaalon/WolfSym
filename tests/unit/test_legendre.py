"""Legendre heads legendreP / legendreQ (Mathematica LegendreP / LegendreQ conventions): construction rules,
Arb values against mpmath, derivatives, printing, links to the hypergeometric functions, holonomic telescoping."""

from fractions import Fraction

import mpmath as mp
import pytest

import wolfsymb as w
from wolfsymb import api
from wolfsymb.hypergeom import hyper_simplify, legendre_to_hyper

x, n, m, p, nu = w.symbols("x n m p nu")
r = w.rational
P, Q = w.legendreP, w.legendreQ


def ev(e, digits=30):
    return complex(w.evaluate(e, backend="arb", digits=digits))


def ex(v):
    v = Fraction(v)
    return r(v.numerator, v.denominator)


# ---------------------------------------------------------------------------------------------- construction

def test_integer_degree_expands_to_polynomials():
    assert w.expand(P(3, x) - (5 * x ** 3 - 3 * x) / 2) == 0
    assert w.expand(P(-4, x) - P(3, x)) == 0                                  # P_(-n-1) = P_n
    assert P(5, 1) == 1 and P(5, -1) == -1 and P(4, -1) == 1
    assert P(n, 1) == 1                                                        # P_nu(1) = 1 for every degree


def test_associated_functions_of_integer_degree():
    assert w.expand(P(2, 1, x) + 3 * x * w.sqrt(1 - x ** 2)) == 0              # Ferrers: Condon-Shortley phase
    assert w.together(P(1, 1, 3, x) - w.sqrt(x ** 2 - 1)) == 0                 # Hobson: no phase
    assert P(2, 3, x) == 0 and P(1, -2, x) == 0                                # |m| > n
    assert P(n, 0, x) == P(n, x) and P(n, m, 1, x) == P(n, m, x)               # the defaults
    # P_n^-m = (-1)^m (n - m)!/(n + m)! P_n^m
    assert w.together(P(3, -1, x) + P(3, 1, x) / 12) == 0


@pytest.mark.parametrize("deg", [0, 1, 2, 5, 9])
def test_legendre_equation_holds_for_the_expansions(deg):
    y = P(deg, x)
    assert w.expand((1 - x ** 2) * w.diff(y, x, 2) - 2 * x * w.diff(y, x) + deg * (deg + 1) * y) == 0


# ---------------------------------------------------------------------------------------------- values

CASES = [(Fraction(1, 2), Fraction(3, 10)), (Fraction(5, 3), Fraction(-1, 2)), (Fraction(1, 2), Fraction(2)),
         (Fraction(7, 3), Fraction(5, 2))]


@pytest.mark.parametrize("deg, pt", CASES)
def test_values_against_mpmath(deg, pt):
    d, z = float(deg), float(pt)
    t = 2 if abs(z) < 1 else 3
    assert abs(ev(P(ex(deg), ex(pt))) - complex(mp.legenp(d, 0, z, type=t))) < 1e-12
    assert abs(ev(P(ex(deg), ex(pt))) - complex(mp.legenp(d, 0, z, type=2))) < 1e-12 or abs(z) > 1
    if abs(z) < 1:
        assert abs(ev(Q(ex(deg), ex(pt))) - complex(mp.legenq(d, 0, z, type=2))) < 1e-12     # default: Ferrers in (-1, 1)
    else:
        assert abs(ev(Q(ex(deg), ex(pt))) - complex(mp.legenq(d, 0, z, type=3))) < 1e-12     # Hobson outside


@pytest.mark.parametrize("deg, order, pt", [(Fraction(3, 2), Fraction(1, 3), Fraction(3, 10)),
                                            (Fraction(3, 2), Fraction(1, 3), Fraction(5, 2)),
                                            (Fraction(3, 2), Fraction(1), Fraction(5, 2)),
                                            (Fraction(2, 3), Fraction(1, 2), Fraction(-1, 4))])
def test_associated_values_and_types(deg, order, pt):
    d, o, z = float(deg), float(order), float(pt)
    for typ, mt in ((2, 2), (3, 3)):
        want = complex(mp.legenp(d, o, z, type=mt))
        assert abs(ev(P(ex(deg), ex(order), typ, ex(pt))) - want) < 1e-12
        if typ == 2 and abs(z) > 1 and order.denominator > 1:
            continue                    # Arb's Ferrers Q has no enclosure there (documented limitation)
        wq = complex(mp.legenq(d, o, z, type=mt))
        assert abs(ev(Q(ex(deg), ex(order), typ, ex(pt))) - wq) < 1e-12
    # type 1 (the default) is the 3-argument head; for P it is the Ferrers form (type 2)
    assert P(ex(deg), ex(order), 1, ex(pt)) == P(ex(deg), ex(order), ex(pt))
    assert abs(ev(P(ex(deg), ex(order), ex(pt))) - complex(mp.legenp(d, o, z, type=2))) < 1e-12


def test_complex_arguments():
    z = r(1, 2) + w.I / 3
    assert abs(ev(P(r(1, 3), z)) - complex(mp.legenp(1 / 3, 0, mp.mpc(0.5, 1 / 3), type=3))) < 1e-12


# ---------------------------------------------------------------------------------------------- derivatives

@pytest.mark.parametrize("head", [P, Q])
@pytest.mark.parametrize("pt", [Fraction(3, 10), Fraction(5, 2)])
def test_derivative_by_the_recurrence(head, pt):
    d = w.diff(head(r(3, 2), r(1, 3), x), x)
    h = Fraction(1, 10 ** 6)
    num = (ev(head(r(3, 2), r(1, 3), ex(pt + h))) - ev(head(r(3, 2), r(1, 3), ex(pt - h)))) / (2 * float(h))
    assert abs(ev(w.substitute(d, {x: ex(pt)})) - num) < 1e-7


def test_symbolic_derivative_shape():
    d = w.diff(P(n, x), x)
    assert w.together(d - n * (x * P(n, x) - P(n - 1, x)) / (x ** 2 - 1)) == 0
    assert w.diff(P(n, m, 2, x), n) != 0                                        # derivative head in the degree


# ---------------------------------------------------------------------------------------------- printing, parsing

def test_printing_and_mathematica_round_trip():
    assert api.to_text(P(n, m, 3, x), "mathematica") == "LegendreP[n, m, 3, x]"
    assert api.to_text(Q(n, x), "mathematica") == "LegendreQ[n, x]"
    assert w.latex(P(n, x)) == r"P_{n}\left(x\right)"
    assert w.latex(Q(n, m, x)) == r"Q_{n}^{m}\left(x\right)"
    assert "mathsf" in w.latex(P(n, m, 2, x)) and "mathrm" in w.latex(Q(n, m, 3, x))
    e = w.from_mathematica("LegendreP[n, m, x] + LegendreQ[2, x] + LegendreP[n, m, 3, x] + LegendreP[n, x]")
    assert w.together(e - (P(n, x) + P(n, m, x) + P(n, m, 3, x) + Q(2, x))) == 0


def test_script_names():
    from wolfsymb.script import run_text
    import io
    out = io.StringIO()
    run_text("legendreP(3, 1/2)\nlegendreP(2, 1, 3, 2)\n", out=out)
    assert "-7/16" in out.getvalue()


# ---------------------------------------------------------------------------------------------- hypergeometric links

@pytest.mark.parametrize("typ", [1, 2, 3])
@pytest.mark.parametrize("deg, order, pt", [(r(3, 2), r(1, 3), r(3, 10)), (r(3, 2), r(1, 3), r(5, 2)),
                                            (r(1, 3), r(1, 2) + w.I, r(-1, 3) + w.I)])
def test_legendre_p_through_hypergeometric_functions(typ, deg, order, pt):
    e = P(deg, order, typ, pt)
    assert abs(ev(e) - ev(legendre_to_hyper(e))) < 1e-12


def test_legendre_q_hobson_through_2f1():
    for deg, order, pt in ((r(3, 2), r(1, 3), r(5, 2)), (r(1, 3), 0, r(3)), (r(3, 2), 1, r(5, 2))):
        e = Q(deg, order, 3, pt)
        assert abs(ev(e) - ev(legendre_to_hyper(e))) < 1e-12


def test_hyper_simplify_returns_legendre_p():
    f = w.hypergeometricPFQ([-nu, nu + 1], [1], (1 - x) / 2)
    assert hyper_simplify(f) == P(nu, x)
    assert hyper_simplify(legendre_to_hyper(P(nu, x))) == P(nu, x)


def test_sums_of_binomials_give_legendre_p():
    from wolfsymb.summation import closed_sum
    B = api.function("binomial", 2)
    k = w.symbol("k")
    s = closed_sum(B(n, k) * B(n + k, k) * 3 ** k, k, w.number(0), n)          # sum C(n,k) C(n+k,k) x^k = P_n(1 + 2 x)
    assert s == P(n, 7)


# ---------------------------------------------------------------------------------------------- integration

def test_antiderivative_of_p_nu():
    F = w.integrate(P(nu, x), x)                                                # (x P_nu - P_(nu-1))/(nu + 1)
    assert abs(ev(w.substitute(w.diff(F, x) - P(nu, x), {x: r(3, 10), nu: r(2, 3)}))) < 1e-12


def test_laplace_transform_of_p_nu_through_holonomic_telescoping():
    # G&R 7.141.5: int_1^oo exp(-p x) P_nu(x) dx = sqrt(2/(pi p)) K_(nu + 1/2)(p)
    v = w.integrate(w.exp(-p * x) * P(nu, x), x, 1, api.oo, assume="p > 0")
    for pv, nv in ((r(3, 2), r(1, 3)), (w.number(2), r(5, 2))):
        got = ev(w.substitute(v, {p: pv, nu: nv}))
        want = ev(w.sqrt(2 / (api.pi * pv)) * w.besselK(nv + r(1, 2), pv))
        assert abs(got - want) < 1e-12 * abs(want)


def test_holonomic_ode_of_the_legendre_kernel():
    from wolfsymb.telescoping import holonomicODE
    info = holonomicODE(w.exp(-p * x) * P(nu, x), x, w.number(1), api.oo, p, "p > 0")
    cs = [w.together(c) for c in info["operator"]]
    assert w.together(cs[0] + 1 + nu * (nu + 1) / p ** 2) == 0 and w.together(cs[1] - 2 / p) == 0 and cs[2] == 1
    assert info["inhomogeneity"] == 0
