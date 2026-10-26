"""Integrals of Bessel and elliptic kernels (integration plan D3, gap 10 and the definite-integration gaps):
Mellin transforms of K, J, products; holonomic antiderivatives; boundary limits of K_n at 0; creative telescoping
with K_0 boundary terms and inhomogeneous parts that need integrals of K; Fourier integrals on finite intervals;
moments of K and E with rational weights (identified); level-3/4 constants. Values are compared with mpmath."""

import time
import warnings
from fractions import Fraction

import mpmath as mp
import pytest

import wolfsymb as w
from wolfsymb import api
from wolfsymb.besselint import bessel_limit, holonomicAntiderivative

x, t, s, a = w.symbols("x t s a")
r = w.rational


def ex(v):
    v = Fraction(v)
    return r(v.numerator, v.denominator) if v.denominator != 1 else w.number(v.numerator)
oo = api.oo
K0, K1 = (lambda z: w.besselK(0, z)), (lambda z: w.besselK(1, z))

pytestmark = pytest.mark.filterwarnings("ignore")


def num(e, sub=None, digits=25):
    return complex(w.evaluate(w.substitute(e, sub) if sub else e, backend="arb", digits=digits))


def timed(fn, limit=2.0):
    t0 = time.perf_counter()
    v = fn()
    assert time.perf_counter() - t0 < limit
    return v


# ---------------------------------------------------------------------------------------------- Mellin transforms

def test_mellin_transform_of_k0_with_a_symbolic_exponent():
    v = timed(lambda: w.integrate(K0(x) * x ** s, x, 0, oo, assume="s > 0"))          # 2^(s-1) Gamma((s+1)/2)^2
    for sv in (Fraction(1, 2), Fraction(3), Fraction(7, 3)):
        want = mp.quad(lambda u: mp.besselk(0, u) * u ** float(sv), [0, 1, mp.inf])
        assert abs(num(v, {s: ex(sv)}) - complex(want)) < 1e-12
    assert w.together(w.substitute(v, {s: 3}) - 4) == 0                                # int x^3 K0 = 4


@pytest.mark.parametrize("f, ref", [
    (K1(x) * x ** 2, 2),
    (x ** r(1, 2) * K0(x), lambda: mp.quad(lambda u: mp.sqrt(u) * mp.besselk(0, u), [0, 1, mp.inf])),
    (w.besselK(r(1, 3), x) * w.besselK(r(1, 2), x) * x,
     lambda: mp.quad(lambda u: u * mp.besselk(1 / 3, u) * mp.besselk(0.5, u), [0, 1, mp.inf])),
    (x * K0(x) * K1(x), lambda: mp.pi ** 2 / 8),
    (K0(x) ** 2, lambda: mp.pi ** 2 / 4),
])
def test_mellin_numbers(f, ref):
    v = timed(lambda: w.integrate(f, x, 0, oo))
    want = ref() if callable(ref) else ref
    assert abs(num(v) - complex(want)) < 1e-12


def test_mellin_with_scale_parameter_and_j():
    v = w.integrate(K0(a * x) * x ** s, x, 0, oo, assume="a > 0 && s > 0")
    assert abs(num(v, {a: r(5, 2), s: r(3, 2)}) - complex(mp.quad(lambda u: mp.besselk(0, 2.5 * u) * u ** 1.5, [0, 1, mp.inf]))) < 1e-12
    assert w.together(w.integrate(w.besselJ(1, x), x, 0, oo) - 1) == 0               # int J_1 = 1
    v = w.integrate(w.besselJ(1, a * x) * x ** r(-1, 2), x, 0, oo, assume="a > 0")
    assert abs(num(v, {a: 2}) - 0.67597846) < 1e-6


def test_mellin_refuses_divergent_exponents():
    from wolfsymb.errors import UnsupportedDomainError
    with pytest.raises(UnsupportedDomainError):
        w.integrate(K0(x) * x ** -1, x, 0, oo)                                      # mu = 0 <= |nu|


# ---------------------------------------------------------------------------------------------- antiderivatives

@pytest.mark.parametrize("f", [w.ellipticK(t * x), w.ellipticE(t * x), x * K0(t * x), x * w.besselJ(0, x),
                               x ** 2 * w.besselJ(1, x), w.legendreP(s, x)])
def test_holonomic_antiderivative(f):
    F = holonomicAntiderivative(f, x)
    assert F is not None
    sub = {t: r(1, 3), s: r(2, 3)}
    for p in (r(3, 10), r(7, 5)):
        assert abs(num(w.diff(F, x) - f, {**sub, x: p})) < 1e-12


def test_elliptic_k_and_e_antiderivatives_and_definite_integrals():
    v = timed(lambda: w.integrate(w.ellipticK(t * x), x, 0, 1, assume="0 < t < 1"))       # 2 (E(t) - (1 - t) K(t))/t
    for tv in (Fraction(1, 3), Fraction(4, 5)):
        want = mp.quad(lambda u: mp.ellipk(float(tv) * u), [0, 1])
        assert abs(num(v, {t: ex(tv)}) - complex(want)) < 1e-13
    v = w.integrate(w.ellipticE(t * x), x, 0, 1, assume="0 < t < 1")
    assert abs(num(v, {t: r(1, 3)}) - complex(mp.quad(lambda u: mp.ellipe(u / 3), [0, 1]))) < 1e-13


def test_no_antiderivative_in_the_module_is_refused():
    assert holonomicAntiderivative(w.besselJ(0, x), x) is None                        # needs Struve functions
    assert holonomicAntiderivative(K0(x), x) is None


# ---------------------------------------------------------------------------------------------- limits of K_n at 0

def test_limits_of_k_at_zero_are_series_not_taylor():
    assert bessel_limit(x * K1(x), x, w.number(0)) == 1
    assert bessel_limit(x * K1(t * x), x, w.number(0)) == 1 / t
    assert bessel_limit(x ** 2 * K0(x), x, w.number(0)) == 0
    assert bessel_limit(x ** 2 * w.besselK(2, x), x, w.number(0)) == 2
    with pytest.raises(w.errors.UnsupportedDomainError):
        w.series(K0(x), x, 0, 2)                                                        # singular: no Taylor series
    assert w.integrate(x * K0(t * x), x, 0, 1, assume="t > 0") is not None
    v = w.integrate(x * K0(t * x), x, 0, 1, assume="t > 0")                            # (1 - t K1(t))/t^2
    assert abs(num(v, {t: r(3, 2)}) - complex(mp.quad(lambda u: u * mp.besselk(0, 1.5 * u), [0, 1]))) < 1e-13


def test_negative_orders_are_canonical():
    assert w.besselK(-1, x) == w.besselK(1, x) and w.besselJ(-2, x) == w.besselJ(2, x)
    assert w.besselJ(-3, x) == -w.besselJ(3, x) and w.besselI(-1, x) == w.besselI(1, x)


# ---------------------------------------------------------------------------------------------- telescoping

TELESCOPING = [
    # (integrand, assumption, sample, reference)
    (K0(a * x) * w.cos(t * x), "a > 0 && t > 0", {a: r(3, 2), t: r(5, 4)},
     lambda: mp.pi / (2 * mp.sqrt(1.5 ** 2 + 1.25 ** 2))),                         # K0 cos: boundary term at 0
    (K0(x) * w.sin(t * x), "t > 0", {t: r(5, 4)}, lambda: mp.asinh(1.25) / mp.sqrt(1 + 1.25 ** 2)),
    (K0(x) * w.exp(-t * x), "0 < t < 1", {t: r(1, 2)}, lambda: mp.acos(0.5) / mp.sqrt(1 - 0.25)),
    (K0(t * x) * w.exp(-x), "t > 0", {t: r(1, 2)}, lambda: mp.quad(lambda u: mp.besselk(0, 0.5 * u) * mp.exp(-u), [0, 1, mp.inf])),
    (x * K0(x) * w.besselJ(0, t * x), "t > 0", {t: r(7, 5)}, lambda: 1 / (1 + 1.4 ** 2)),
    (x * K0(x) * w.exp(-t * x ** 2), "t > 0", {t: r(2, 3)},
     lambda: mp.quad(lambda u: u * mp.besselk(0, u) * mp.exp(-2 * u * u / 3), [0, 1, mp.inf])),
]


@pytest.mark.parametrize("f, asm, sub, ref", TELESCOPING, ids=[str(c[0])[:40] for c in TELESCOPING])
def test_telescoping_with_k0_boundary_terms(f, asm, sub, ref):
    v = timed(lambda: w.integrate(f, x, 0, oo, assume=asm), 3.0)
    assert abs(num(v, sub) - complex(ref())) < 1e-12


def test_inhomogeneous_odes_need_integrals_of_k():
    from wolfsymb.telescoping import holonomicODE
    info = holonomicODE(w.ellipticK(t * x), x, w.number(0), w.number(1), t, "0 < t < 1")
    assert w.together(info["inhomogeneity"] - w.ellipticK(t) / t) == 0
    v = w.integrate(w.ellipticK(t * x), x, 0, 1, assume="0 < t < 1")
    assert w.leaf_count(v) < 20


# ---------------------------------------------------------------------------------------------- Fourier integrals

FOURIER = [
    (w.cos(x) / (1 + x ** 2), 0, 1, lambda: mp.quad(lambda u: mp.cos(u) / (1 + u * u), [0, 1])),
    (x * w.sin(x) / (1 + x ** 2), 0, api.pi, lambda: mp.quad(lambda u: u * mp.sin(u) / (1 + u * u), [0, mp.pi])),
    (w.cos(2 * x) / (x ** 2 + 4), -1, 2, lambda: mp.quad(lambda u: mp.cos(2 * u) / (u * u + 4), [-1, 2])),
    (w.sin(x) / (x ** 2 + x + 1), 0, 1, lambda: mp.quad(lambda u: mp.sin(u) / (u * u + u + 1), [0, 1])),
    (w.cos(3 * x) / (x + 2), 0, 1, lambda: mp.quad(lambda u: mp.cos(3 * u) / (u + 2), [0, 1])),
    (w.exp(w.I * x) / (x ** 2 + 1), 0, 2, lambda: mp.quad(lambda u: mp.exp(1j * u) / (u * u + 1), [0, 2])),
    (w.cos(x) / (x - 2) ** 2, 3, 5, lambda: mp.quad(lambda u: mp.cos(u) / (u - 2) ** 2, [3, 5])),
    (w.sin(2 * x) * x / (x ** 2 + 1) ** 2, -1, 1, lambda: mp.quad(lambda u: mp.sin(2 * u) * u / (u * u + 1) ** 2, [-1, 1])),
]


@pytest.mark.parametrize("f, lo, hi, ref", FOURIER, ids=[str(c[0])[:36] for c in FOURIER])
def test_fourier_integrals_over_finite_intervals(f, lo, hi, ref):
    v = timed(lambda: w.integrate(f, x, w.number(lo) if isinstance(lo, int) else lo, w.number(hi) if isinstance(hi, int) else hi))
    assert abs(num(v) - complex(ref())) < 1e-13


def test_fourier_integral_with_a_pole_inside_is_refused():
    from wolfsymb.errors import UnsupportedDomainError
    with pytest.raises(UnsupportedDomainError):
        w.integrate(w.cos(x) / (x - 1), x, 0, 2)


# ---------------------------------------------------------------------------------------------- K, E moments

KE_MOMENTS = [
    (w.ellipticK(x ** 2) / (1 + x), lambda: mp.pi ** 2 / 8),
    (w.ellipticK(x ** 2) / (1 + x) ** 2, lambda: (mp.pi ** 2 + 4) / 16),
    (w.ellipticK(x ** 2) / (1 + x) ** 3, lambda: (5 * mp.pi ** 2 + 32) / 128),
    (w.ellipticE(x ** 2) / (1 + x) ** 2, lambda: (mp.pi ** 2 - 4) / 8),
]


@pytest.mark.parametrize("f, ref", KE_MOMENTS, ids=[str(c[0])[:30] for c in KE_MOMENTS])
def test_ke_moments_with_rational_weights_are_identified(f, ref):
    from wolfsymb.definite import lastMethod
    v = timed(lambda: w.integrate(f, x, 0, 1), 3.0)
    assert abs(num(v) - complex(ref())) < 1e-14
    assert "identified" in lastMethod()["trust"]


# ---------------------------------------------------------------------------------------------- cyclotomic letters

CYCLOTOMIC = [
    (w.log(x) / (x ** 2 + x + 1), 0, 1, lambda: mp.quad(lambda u: mp.log(u) / (u * u + u + 1), [0, 1])),
    (w.log(x) / (x ** 2 - x + 1), 0, 1, lambda: mp.quad(lambda u: mp.log(u) / (u * u - u + 1), [0, 1])),
    (w.log(1 + x) / (x ** 2 - x + 1), 0, 1, lambda: mp.quad(lambda u: mp.log(1 + u) / (u * u - u + 1), [0, 1])),
    (w.log(x) ** 2 / (x ** 2 + x + 1), 0, 1, lambda: mp.quad(lambda u: mp.log(u) ** 2 / (u * u + u + 1), [0, 1])),
    (w.log(x) / (x ** 3 + 1), 0, 1, lambda: mp.quad(lambda u: mp.log(u) / (u ** 3 + 1), [0, 1])),
    (w.log(x) ** 2 / (x ** 3 + 1), 0, 1, lambda: mp.quad(lambda u: mp.log(u) ** 2 / (u ** 3 + 1), [0, 1])),
    (w.log(1 - x) / (x ** 2 + x + 1), 0, 1, lambda: mp.quad(lambda u: mp.log(1 - u) / (u * u + u + 1), [0, 1])),
    (x * w.log(x) / (x ** 3 + 1), 0, 1, lambda: mp.quad(lambda u: u * mp.log(u) / (u ** 3 + 1), [0, 1])),
    (w.log(x) * w.log(1 - x) / (x ** 2 + x + 1), 0, 1, lambda: mp.quad(lambda u: mp.log(u) * mp.log(1 - u) / (u * u + u + 1), [0, 1])),
    # level 4, weight 3 and 4
    (w.log(x) ** 3 / (1 + x ** 2), 0, 1, lambda: mp.quad(lambda u: mp.log(u) ** 3 / (1 + u * u), [0, 1])),
    (w.log(1 - x) * w.log(x) / (1 + x ** 2), 0, 1, lambda: mp.quad(lambda u: mp.log(1 - u) * mp.log(u) / (1 + u * u), [0, 1])),
    (w.log(1 + x) ** 2 / (1 + x ** 2), 0, 1, lambda: mp.quad(lambda u: mp.log(1 + u) ** 2 / (1 + u * u), [0, 1])),
    (w.log(1 - x) ** 2 / (1 + x ** 2), 0, 1, lambda: mp.quad(lambda u: mp.log(1 - u) ** 2 / (1 + u * u), [0, 1])),
    (w.log(x) * w.log(1 + x) / (1 + x ** 2), 0, 1, lambda: mp.quad(lambda u: mp.log(u) * mp.log(1 + u) / (1 + u * u), [0, 1])),
    (w.atan(x) ** 2 / x, 0, 1, lambda: mp.quad(lambda u: mp.atan(u) ** 2 / u, [0, 1])),
]


@pytest.mark.parametrize("f, lo, hi, ref", CYCLOTOMIC, ids=[str(c[0])[:36] for c in CYCLOTOMIC])
def test_cyclotomic_letters(f, lo, hi, ref):
    mp.mp.dps = 40
    v = timed(lambda: w.integrate(f, x, w.number(lo), w.number(hi)), 2.0)
    assert abs(num(v, digits=35) - complex(ref())) < 1e-25


def test_level4_constants_of_weight_three_are_identified_with_stated_trust():
    from wolfsymb.definite import lastMethod
    v = w.integrate(w.log(1 - x) ** 2 / (1 + x ** 2), x, 0, 1)
    assert str(v) == "2 * im(polyLog(3, 1/2 + 1/2 * I))"
    assert "identified" in lastMethod()["trust"] and "digits" in lastMethod()["trust"]
