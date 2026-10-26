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


def test_elliptic_half_integer_is_holonomic_with_numerics():
    # 2F1(1/2, 1/2; 1; z) = 2 K(z)/pi: no polylogarithmic form on any square-root cover -> holonomic
    E = hyper_epsilon_expand(w.hypergeometric2F1(r(1, 2), r(1, 2), 1 + e, z), e, 1)
    assert E.trust == "holonomic" and all(v is None for v in E.coefficients.values())
    vals = E.evaluate(r(1, 4), digits=30)
    mpmath.mp.dps = 40
    assert vals[0].agrees(mpmath.hyp2f1(mpmath.mpf(1) / 2, mpmath.mpf(1) / 2, 1, mpmath.mpf(1) / 4), 25)
    v, balls = hyper_parameter_series(w.hypergeometric2F1(r(1, 2) + e, 1, r(3, 2), r(1, 4)), e, 2)
    assert v == 0 and len(balls) == 3


# ---------------------------------------------------------------------------------------------- half-integer base points


def _mpf(x):
    q = w.evaluate(x, backend="arb", digits=45)
    return mpmath.mpf(q.real)


def _taylor_check(E, params, points, K, digits=13):
    """The closed-form coefficients against mpmath's eps-Taylor coefficients of 2F1 / pFq (independent numerics), at
    points inside and outside the unit disk (off the cut)."""
    mpmath.mp.dps = digits + 15
    for p in points:
        zc = complex(w.evaluate(p, backend="arb", digits=25))
        zz = mpmath.mpc(zc.real, zc.imag)
        up, lo = params

        def f(t):
            return mpmath.hyper([mpmath.mpf(x0) + al * t for x0, al in up],
                                [mpmath.mpf(x0) + al * t for x0, al in lo], zz)
        tay = mpmath.taylor(f, 0, K)
        for k in range(K + 1):
            v = complex(w.evaluate(w.substitute(E.coefficients[k], {z: p}), backend="arb", digits=digits))
            ref = complex(tay[k])
            assert abs(v - ref) <= 10.0 ** (-digits + 3) * max(1.0, abs(ref)), (p, k, v, ref)


POINTS = [r(1, 3), -3, 2 + I, -r(1, 2) + 3 * I, 3 - r(1, 10) * I]


def test_half_integer_maps_certified_and_valid_off_the_disk():
    """H-B16, half-integer base points: one map per square-root cover (sqrt(1 - z): y; sqrt(z): t; sqrt(z(1 - z)):
    w, optionally times sqrt(1 - z)); each expansion is certified by the eps-hierarchy in u and agrees with mpmath
    on the whole cut plane (|z| up to ~3.2, next to the cut)."""
    h = r(1, 2)
    cases = [  # (F, map, sigma, mpmath parameters)
        (w.hypergeometric2F1(h + 2 * e, 3 * e, 1 + 5 * e, z), "y", ([("0.5", 2), (0, 3)], [(1, 5)])),
        (w.hypergeometric2F1(h + e, 1, r(3, 2), z), "t", ([("0.5", 1), (1, 0)], [("1.5", 0)])),
        (w.hypergeometric2F1(r(3, 2) + e, -1 + 2 * e, r(5, 2), z), "t", ([("1.5", 1), (-1, 2)], [("2.5", 0)])),
        (w.hypergeometric2F1(2 * e, 3 * e, h + 5 * e, z), "w", ([(0, 2), (0, 3)], [("0.5", 5)])),
        (w.hypergeometric2F1(1, 1, r(3, 2) + e, z), "w", ([(1, 0), (1, 0)], [("1.5", 1)])),
        (w.hypergeometric2F1(h + e, h + 2 * e, r(3, 2) + e, z), "w", ([("0.5", 1), ("0.5", 2)], [("1.5", 1)])),
    ]
    for F, mp_name, params in cases:
        E = hyper_epsilon_expand(F, e, 2)
        assert E.trust == "symbolically_certified", F
        assert E.algebraic_map == mp_name and E.change is not None
        _taylor_check(E, params, POINTS, 2)
    # the certificate is not vacuous: a perturbed coefficient violates the eps-hierarchy identity in u
    from fractions import Fraction
    from wolfsymb.hypergeom import eps_algebraic as A
    from wolfsymb.hypergeom.continuation import hyper_spec
    from wolfsymb.hypergeom.epsilon import _linear_parameters
    data = _linear_parameters(hyper_spec(w.hypergeometric2F1(1, 1, r(3, 2) + e, z)), e)
    res = A.expand(data, 0, 2, [])
    fns = {k: A._fit_to_fn(f[()]) for k, f in res["fits"].items()}
    assert A.hierarchy_identity(data, fns, 0, 2, res["map"], res["sigma"])
    bad = dict(res["fits"][2][()])
    key = next(iter(bad))
    bad[key] += Fraction(1, 10 ** 9)
    fns[2] = A._fit_to_fn(bad)
    assert not A.hierarchy_identity(data, fns, 0, 2, res["map"], res["sigma"])
    # the sqrt(1 - z) factor: 2F1(1/2, 1/2; 3/2; z) = arcsin(sqrt z)/sqrt z = sqrt(1 - z) * (sqrt(z(1-z)) cover)
    E = hyper_epsilon_expand(w.hypergeometric2F1(h + e, h + 2 * e, r(3, 2) + e, z), e, 1)
    assert "sqrt(1 - z)" in " ".join(E.notes)


def test_half_integer_literature_closed_forms():
    h = r(1, 2)
    mpmath.mp.dps = 40
    # eps^0: 2F1(1/2, 1; 3/2; z) = artanh(sqrt z)/sqrt z, 2F1(1, 1; 3/2; z) = arcsin(sqrt z)/sqrt(z (1 - z)),
    # 3F2(1, 1, 1; 3/2, 2; z) = arcsin(sqrt z)^2 / z (an inverse binomial sum)
    zs = [r(1, 3), -r(5, 2)]
    for F, ref in [(w.hypergeometric2F1(h + e, 1, r(3, 2), z), lambda x: mpmath.atanh(mpmath.sqrt(x)) / mpmath.sqrt(x)),
                   (w.hypergeometric2F1(1, 1, r(3, 2) + e, z),
                    lambda x: mpmath.asin(mpmath.sqrt(x)) / mpmath.sqrt(x * (1 - x))),
                   (w.hypergeometricPFQ([1, 1, 1 + e], [r(3, 2), 2], z), lambda x: mpmath.asin(mpmath.sqrt(x)) ** 2 / x)]:
        E = hyper_epsilon_expand(F, e, 1)
        assert E.trust == "symbolically_certified"
        for x in zs:
            v = complex(w.evaluate(w.substitute(E.coefficients[0], {z: x}), backend="arb", digits=25))
            assert abs(v - complex(ref(_mpf(x)))) < 1e-13
    # Davydychev-Kalmykov: 2F1(a eps, b eps; 1/2 + c eps; z) = 1 + 2 a b arcsin(sqrt z)^2 eps^2 + O(eps^3)
    E = hyper_epsilon_expand(w.hypergeometric2F1(a * e, b * e, h + c * e, z), e, 2)
    assert E.trust == "symbolically_certified" and E.algebraic_map == "w"
    u = E.change[0]
    assert zero(E.coefficients[1]) and zero(E.u_coefficients[2] + a * b * w.hpl(u, 1, 1))  # H(1,1;u) = -2 arcsin^2
    # all orders, DLMF 15.4.11: 2F1(e, 1/2 + e; 1/2; z) = ((1 + sqrt z)^(-2e) + (1 - sqrt z)^(-2e)) / 2
    E = hyper_epsilon_expand(w.hypergeometric2F1(e, h + e, h, z), e, 3)
    assert E.trust == "symbolically_certified"
    for x in [r(1, 3), -2 + I]:
        t = complex(w.evaluate(w.sqrt(x), backend="arb", digits=30))
        tt = mpmath.mpc(t.real, t.imag)
        for k in range(4):
            ref = (-2) ** k / mpmath.factorial(k) * (mpmath.log(1 + tt) ** k + mpmath.log(1 - tt) ** k) / 2
            v = complex(w.evaluate(w.substitute(E.coefficients[k], {z: x}), backend="arb", digits=25))
            assert abs(v - complex(ref)) < 1e-13 * max(1, abs(complex(ref))), (x, k)
    # all orders, DLMF 15.4.16: 2F1(1 + e, 1 - e; 3/2; sin^2 th) = sin(2 e th) / (e sin(2 th))
    E = hyper_epsilon_expand(w.hypergeometric2F1(1 + e, 1 - e, r(3, 2), z), e, 3)
    assert E.trust == "symbolically_certified"
    for x in [r(1, 3), -r(3, 2)]:
        th = mpmath.asin(mpmath.sqrt(_mpf(x)))
        ser = mpmath.taylor(lambda t: mpmath.sin(2 * t * th) / (t * mpmath.sin(2 * th)) if t != 0 else
                            2 * th / mpmath.sin(2 * th), 0, 3)
        for k in range(4):
            v = complex(w.evaluate(w.substitute(E.coefficients[k], {z: x}), backend="arb", digits=25))
            assert abs(v - complex(ser[k])) < 1e-12, (x, k)


def test_half_integer_symbolic_directions_and_unit_argument():
    h = r(1, 2)
    E = hyper_epsilon_expand(w.hypergeometric2F1(h + a * e, b * e, 1 + c * e, z), e, 2)
    assert E.trust == "symbolically_certified" and E.algebraic_map == "y"
    u = E.change[0]
    assert zero(E.u_coefficients[1] - 2 * b * w.hpl(u, -1))      # 2 b log(1 + u)
    # z = 1 (map y: u = 1): Euler sums, against Gauss's theorem
    E1 = hyper_epsilon_expand(w.hypergeometric2F1(h + 2 * e, 3 * e, 1 + 5 * e, 1), e, 3)
    G = w.gamma
    S = w.series(G(1 + 5 * e) * G(h) / (G(h + 3 * e) * G(1 + 2 * e)), e, 0, 3)
    assert w.expand(E1.coefficients[1] - 6 * w.log(2)) == 0
    for k in range(4):
        d = w.evaluate(S.coefficient(k) - E1.coefficients[k], backend="arb", digits=30)
        assert abs(complex(d)) < 1e-25, k
    assert zero(E1.coefficients[3] - (36 * w.log(2) ** 3 - 3 * w.pi ** 2 * w.log(2) + 24 * w.zeta(3)))
    # on the cut the closed forms of the maps t, w are not used (side conventions): numerics
    Ec = hyper_epsilon_expand(w.hypergeometric2F1(1, 1, r(3, 2) + e, 3), e, 1)
    assert all(v is None for v in Ec.coefficients.values())


def test_weight_six_integer_base_points():
    """H-B16 weights 5-6: Dixon's 3F2 and Gauss's 2F1 at z = 1 through eps^6 (exact, MZVs reduced) and 2F1(2e, 3e;
    1 + 5e; z) through eps^5 against certified numerics."""
    G = w.gamma
    E = hyper_epsilon_expand(w.hypergeometricPFQ([e, e, e], [1, 1], 1), e, 6)
    assert E.trust == "symbolically_certified"
    dix = G(1 + e / 2) * G(1 - 3 * e / 2) / (G(1 + e) * G(1 - e / 2) ** 2 * G(1 - e))
    S = w.series(dix, e, 0, 6)
    for k in range(7):
        assert zero(S.coefficient(k) - E.coefficients[k]), k
    assert zero(E.coefficients[5] - 3 * w.zeta(5) / 2)
    assert zero(E.coefficients[6] - (5 * w.pi ** 6 / 3024 + w.zeta(3) ** 2 / 2))
    E = hyper_epsilon_expand(w.hypergeometric2F1(2 * e, 3 * e, 1 + 5 * e, z), e, 5)
    assert E.trust == "symbolically_certified"
    assert E.check(r(1, 3), digits=30) and E.check(-r(1, 2) + I / 3, digits=30)
