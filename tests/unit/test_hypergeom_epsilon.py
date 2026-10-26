"""HG4: parameter derivatives of pFq and eps-expansions into HPLs/MZVs — gate H-B16.

H-B16: weight <= 4 eps-coefficients agree exactly with the literature / closed forms (Gauss, Dixon, the
2F1(a eps, b eps; 1 + c eps; z) formula) and numerically with certified Arb parameter series to 30 digits.
"""

import mpmath
import pytest

import wolfsymb as w
from wolfsymb import errors
from wolfsymb.hypergeom import (hyper_epsilon_expand, hyper_parameter_derivative, hyper_parameter_series,
                                pfq_parameter_derivative)
from wolfsymb.hypergeom.germ import hyper_germ

r = w.rational
I = w.I
e, z, a, b, c = w.symbols("e z a b c")


def hpl(*word):
    return w.hpl(z, *word)


def zero(x) -> bool:
    return w.zeta_reduce(w.expand(x)) == 0


# ---------------------------------------------------------------------------------------------- derivative nodes


def test_derivative_node_layout_and_printing():
    F = w.hypergeometricPFQ([a, b, c], [2, 3], z)
    D = w.diff(F, c)
    assert D.name == "hypergeometricPFQDerivative"
    assert w.to_mathematica(D) == "Derivative[{0, 0, 1}, {0, 0}, 0][HypergeometricPFQ][{a, b, c}, {2, 3}, z]"
    assert "partial" in w.latex(D)
    assert D == hyper_parameter_derivative(F, c)
    assert w.diff(D, c) == hyper_parameter_derivative(F, ("a", 2), 2)
    # L0: z = 0, the fixed heads, all orders zero
    assert w.substitute(D, {z: 0}) == 0
    d2 = hyper_parameter_derivative(w.hypergeometric2F1(a, b, c, z), ("b", 0))
    assert d2.head.orders == [0, 0, 1, 0]
    assert w.to_mathematica(d2) == "Derivative[0, 0, 1, 0][Hypergeometric2F1][a, b, c, z]"
    # d/dz of a parameter derivative: Leibniz on prod a/prod b F(a + 1; b + 1)
    Dz = w.diff(D, z)
    vals = {a: r(1, 3), b: r(1, 2), c: r(2, 3), z: r(1, 2)}
    h = r(1, 10 ** 6)
    num = (w.evaluate(w.substitute(D, {**vals, z: r(1, 2) + h}), backend="arb", digits=30)._re -
           w.evaluate(w.substitute(D, {**vals, z: r(1, 2) - h}), backend="arb", digits=30)._re) / 2e-6
    assert abs(w.evaluate(w.substitute(Dz, vals), backend="arb", digits=20)._re - num) < 1e-9


def test_derivative_numerics_inside():
    F = w.hypergeometricPFQ([a, b, c], [r(3, 2), r(7, 4)], z)
    vals = {a: r(1, 3), b: r(1, 2), c: r(2, 3), z: r(1, 2)}
    mpmath.mp.dps = 40
    f = mpmath.mpf
    D1 = w.evaluate(w.substitute(w.diff(F, a), vals), backend="arb", digits=30)
    ref = mpmath.diff(lambda t: mpmath.hyp3f2(t, f(1) / 2, f(2) / 3, f(3) / 2, f(7) / 4, f(1) / 2), f(1) / 3)
    assert abs(complex(D1) - complex(ref)) < 1e-28
    Dm = w.evaluate(w.substitute(w.diff(w.diff(w.diff(F, a), a), b), vals), backend="arb", digits=25)
    ref = mpmath.diff(lambda s, t: mpmath.hyp3f2(s, t, f(2) / 3, f(3) / 2, f(7) / 4, f(1) / 2), (f(1) / 3, f(1) / 2),
                      (2, 1))
    assert abs(complex(Dm) - complex(ref)) < 1e-20
    G = w.diff(w.hypergeometric2F1(a, b, c, z), c, 2)
    ref = mpmath.diff(lambda t: mpmath.hyp2f1(f(1) / 3, f(1) / 2, t, f(1) / 2), f(2) / 3, 2)
    assert abs(complex(w.evaluate(w.substitute(G, vals), backend="arb", digits=25)) - complex(ref)) < 1e-20
    with pytest.raises(errors.NoCertifiedMethod):      # q+1Fq at |z| >= 1: the transport route below
        w.evaluate(w.substitute(w.diff(F, a), {**vals, z: 2}), backend="arb")


def test_derivative_transport_outside():
    A, B = [r(1, 3), r(1, 2), r(1, 5)], [r(3, 2), r(7, 4)]
    zz = r(3, 2)
    v = pfq_parameter_derivative(A, B, zz, ("a", 0), 1, digits=30)

    def Fv(d):
        return hyper_germ(([A[0] + d] + A[1:], B), at=zz, digits=30).value.to_mpc(50)
    with mpmath.workdps(50):
        h = mpmath.mpf(1) / 1000
        d1 = (Fv(r(1, 1000)) - Fv(-r(1, 1000))) / (2 * h)
        d2 = (Fv(r(1, 2000)) - Fv(-r(1, 2000))) / h
        rich = (4 * d2 - d1) / 3
    assert abs(complex(v) - complex(rich)) < 1e-11
    assert abs(complex(v).imag) > 1e-3                 # on the cut, continuous from below


# ---------------------------------------------------------------------------------------------- eps-expansions


def test_li_family():
    E = hyper_epsilon_expand(w.hypergeometric2F1(1, e, 1 + e, z), e, 4)
    assert E.trust == "symbolically_certified"
    assert E.coefficients[1] == hpl(1) or zero(E.coefficients[1] - hpl(1))
    for k in range(2, 5):      # (-1)^(k+1) Li_k(z) = (-1)^(k+1) H(0^(k-1), 1)
        assert zero(E.coefficients[k] - (-1) ** (k + 1) * hpl(*([0] * (k - 1) + [1])))
    assert E.check(r(1, 3), digits=30)


def test_aeps_beps_ceps_literature():
    """2F1(a eps, b eps; 1 + c eps; z) = 1 + a b eps^2 Li2 + a b eps^3 ((a + b - c) S_{1,2} - c Li3) + O(eps^4)
    (Huber-Maitre / Kalmykov), and through eps^4 at z = 1 against Gauss's formula."""
    E = hyper_epsilon_expand(w.hypergeometric2F1(a * e, b * e, 1 + c * e, z), e, 4)
    assert E.trust == "symbolically_certified"
    assert zero(E.coefficients[1])
    assert zero(E.coefficients[2] - a * b * hpl(0, 1))
    assert zero(E.coefficients[3] - a * b * ((a + b - c) * hpl(0, 1, 1) - c * hpl(0, 0, 1)))
    E1 = hyper_epsilon_expand(w.hypergeometric2F1(a * e, b * e, 1 + c * e, 1), e, 4)
    G = w.gamma
    S = w.series(G(1 + c * e) * G(1 + (c - a - b) * e) / (G(1 + (c - a) * e) * G(1 + (c - b) * e)), e, 0, 4)
    for k in range(5):
        assert zero(S.coefficient(k) - E1.coefficients[k]), k
    # numerics at 30 digits for numeric directions
    En = hyper_epsilon_expand(w.hypergeometric2F1(2 * e, 3 * e, 1 + 5 * e, z), e, 4)
    assert En.check(r(1, 3), digits=30) and En.check(-r(1, 2), digits=30)


def test_dixon_at_unit_argument():
    E = hyper_epsilon_expand(w.hypergeometricPFQ([e, e, e], [1, 1], 1), e, 4)
    assert E.trust == "symbolically_certified"
    G = w.gamma
    dix = G(1 + e / 2) * G(1 - 3 * e / 2) / (G(1 + e) * G(1 - e / 2) ** 2 * G(1 - e))   # Dixon's theorem
    S = w.series(dix, e, 0, 4)
    for k in range(5):
        assert zero(S.coefficient(k) - E.coefficients[k]), k
    assert zero(E.coefficients[3] - w.zeta(3))


def test_3f2_family_and_poles():
    E = hyper_epsilon_expand(w.hypergeometricPFQ([1, 1, e], [2, 2], z), e, 3)
    assert E.trust == "symbolically_certified"
    # sum_n z^n/(n (n + 1)^2) = 2 + H(1) - (H(1) + H(0,1))/z
    assert zero(E.coefficients[1] - (2 + hpl(1) - (hpl(1) + hpl(0, 1)) / z))
    assert E.check(r(1, 3), digits=30)
    P = hyper_epsilon_expand(w.hypergeometric2F1(1, 1 + e, e, z), e, 2)     # 1/(1 - z) + z/(eps (1 - z)^2)
    assert P.valuation == -1 and P.trust == "symbolically_certified"
    assert w.together(P.coefficients[-1] - z / (1 - z) ** 2) == 0
    assert P.check(r(1, 3), digits=30)


def test_half_integer_is_holonomic_with_numerics():
    E = hyper_epsilon_expand(w.hypergeometric2F1(r(1, 2) + e, 1, r(3, 2), z), e, 2)
    assert E.trust == "holonomic" and all(v is None for v in E.coefficients.values())
    vals = E.evaluate(r(1, 4), digits=30)
    # F_0 = atanh(sqrt z)/sqrt z at z = 1/4
    assert vals[0].agrees(mpmath.atanh(mpmath.mpf(1) / 2) * 2, 25)
    v, balls = hyper_parameter_series(w.hypergeometric2F1(r(1, 2) + e, 1, r(3, 2), r(1, 4)), e, 2)
    assert v == 0 and len(balls) == 3
